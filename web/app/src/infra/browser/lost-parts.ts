// The parts of LOSAT that load after its first script (a tab's code, a worker's script, a font), when the site once
// answered "not found" for one. The host gives that answer the headers of its path, so Chromium keeps it as long as the file
// itself (public/_headers), and "Reload the page" did not help. This is the one place that learns of every such failure: it asks
// the site for the file past the browser's cache, once in a page. A file that is still missing then is noted in the tab, and
// asked for before the next load of the page starts anything. Where all parts load, it asks for nothing.
//
// Not learnt of: the two scripts that the Engine worker starts (threads, their memory), as that worker is the package's and
// runs none of the application's code. Without them a search runs on one thread, with the reason (runtime.ts there).
import { IMMUTABLE_FOLDERS } from '../../domain/release';

/** Begins `window.name`, which a tab keeps through a reload, also where the browser blocks the site's data. */
const NOTE = 'losat-lost-parts ';
/** How long the start of a page waits at most for what an earlier load of it noted. */
const WAIT_MS = 5000;

/**
 * Called once in the page and in the Data worker, before they start a worker or load a part. Resolves once the parts that an
 * earlier load of this tab noted were asked for: at once where there are none.
 */
export async function askAgainForLostParts(): Promise<void> {
  const tab = typeof window === 'undefined' ? undefined : window;
  const asked = new Set<string>();
  const lost = new Set<string>();
  const ask = async (url: string): Promise<void> => {
    const { origin, pathname } = new URL(url, location.href);
    if (origin !== location.origin || asked.has(pathname) || !IMMUTABLE_FOLDERS.some((folder) => pathname.startsWith(folder))) return;
    asked.add(pathname);
    try {
      const answer = await fetch(pathname, { cache: 'reload' });
      // Read to its end, or the browser would keep a part of it.
      await answer.arrayBuffer();
      if (answer.ok) return;
    } catch {
      // No network now.
    }
    lost.add(pathname);
    if (tab !== undefined) tab.name = NOTE + [...lost].join(' ');
  };

  // Scripts, the scripts that these import, style sheets and fonts. What LOSAT fetches itself is asked again where it is fetched.
  // (WebKit names no script that did not load here; it keeps no "not found" either.)
  if (typeof PerformanceObserver !== 'undefined') {
    new PerformanceObserver((list) => {
      for (const entry of list.getEntries() as PerformanceResourceTiming[]) {
        if (entry.responseStatus >= 400 && entry.initiatorType !== 'fetch') void ask(entry.name);
      }
    }).observe({ type: 'resource', buffered: true });
  }
  // The browser tells of a worker's script to the Worker object alone: an error event without a message.
  globalThis.Worker = class extends Worker {
    constructor(url: string | URL, options?: WorkerOptions) {
      super(url, options);
      this.addEventListener('error', ({ message }) => {
        if (!message) void ask(String(url));
      });
    }
  };

  if (tab === undefined || !tab.name.startsWith(NOTE)) return;
  const noted = tab.name.slice(NOTE.length).split(' ');
  tab.name = '';
  await Promise.race([Promise.all(noted.map(ask)), new Promise((resolve) => setTimeout(resolve, WAIT_MS))]);
}
