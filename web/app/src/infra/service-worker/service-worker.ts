// The service worker, /sw.js (web/app/build/release.ts builds it as one classic script): it answers the site's requests
// from the releases that the page keeps (rules.ts), so that LOSAT opens without a network and stays on the pinned
// release until the user updates. A new version waits until the tabs of the old one close (no skipWaiting): whichever
// runs, the pin decides the release.
import { keptAnswer, ruleOf } from './rules';

/** The part of ServiceWorkerGlobalScope used here; TypeScript's DOM library has no types of a service worker. */
interface ServiceWorkerScope {
  readonly location: { readonly origin: string };
  readonly caches: CacheStorage;
  readonly clients: { claim(): Promise<void> };
  addEventListener(type: 'activate', listener: (event: { waitUntil(work: Promise<unknown>): void }) => void): void;
  addEventListener(type: 'fetch', listener: (event: { readonly request: Request; respondWith(answer: Promise<Response>): void }) => void): void;
}

const scope = self as unknown as ServiceWorkerScope;

// The first visit's page is of the release that it then keeps, so the worker may answer it without a reload.
scope.addEventListener('activate', (event) => event.waitUntil(scope.clients.claim()));

scope.addEventListener('fetch', (event) => {
  const rule = ruleOf(event.request, scope.location.origin);
  // Without respondWith the browser asks the network itself, as without a service worker.
  if (rule.from === 'network') return;
  // The read has no time limit: a slow disk would then open the site's release instead of the pinned one, without the
  // user's Update, and that page would take the files whose names stay (icons, notices) from the kept release.
  event.respondWith(
    keptAnswer(rule, scope.caches)
      // Storage that the browser refuses to read must not keep the site from opening.
      .catch(() => undefined)
      .then((kept) => kept ?? fetch(event.request)),
  );
});
