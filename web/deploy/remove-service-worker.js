// The emergency service worker of LOSAT Web: served as /sw.js, it takes a browser off the release that it keeps, so that
// its next visit opens what the site serves. When and how to publish it: README.md beside this file. No build uses it;
// web/app/tests/e2e/offline.spec.ts runs it as it is here.

// Where the browser has no service worker of the site there is nothing to remove. The installation fails, so that a page
// that asks for the service worker says "Not available offline" and does not take this one for the real one.
self.addEventListener('install', (event) => {
  if (self.registration.active === null) event.waitUntil(Promise.reject(new Error('LOSAT is not kept in this browser at present')));
  else self.skipWaiting();
});

/** How long the browser may take to delete what it keeps. */
const DELETE_MS = 10_000;

async function deleteKept() {
  await Promise.allSettled((await caches.keys()).map((name) => caches.delete(name)));
}

// Storage that is broken can be why this script is needed, so the service worker goes whether or not the browser deletes
// what it keeps, or even answers.
self.addEventListener('activate', (event) => {
  event.waitUntil(
    (async () => {
      try {
        await Promise.race([deleteKept(), new Promise((resolve) => setTimeout(resolve, DELETE_MS))]);
      } finally {
        await self.registration.unregister();
      }
    })(),
  );
});
