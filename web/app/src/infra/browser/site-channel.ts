// The BroadcastChannel of the site's tabs, or undefined where there is none: a browser without
// BroadcastChannel, or one that refuses to open it. Firefox refuses it with SecurityError ("The
// operation is insecure.") where the site's data is blocked (cookies blocked), and the page did not
// start at all: the composition root opens the channels (found with the review of line WQA's sweep,
// D5, M2, 2026-11-19).
// Without a channel, no other tab is told.
export function siteChannel(name: string): BroadcastChannel | undefined {
  if (typeof BroadcastChannel !== 'function') return undefined;
  try {
    return new BroadcastChannel(name);
  } catch {
    return undefined;
  }
}

/**
 * Resolves once no tab holds the Web Lock `name` exclusively (a removal's own lock, infra/data/opfs-files.ts removeHeld):
 * a request in shared mode, let go at once, so it is granted after the holder's release, whether it ended, failed, or
 * its tab closed. The grant is held until this page runs it; it is of that lock alone, never of a store's lock, whose
 * holders in shared mode are runs that read the copy. At once where the browser has no Web Locks or refuses them.
 */
export function lockReleased(name: string): Promise<void> {
  const locks = (globalThis.navigator as Navigator | undefined)?.locks;
  if (typeof locks?.request !== 'function') return Promise.resolve();
  try {
    return locks.request(name, { mode: 'shared' }, () => undefined).then(
      () => undefined,
      () => undefined,
    );
  } catch {
    return Promise.resolve();
  }
}
