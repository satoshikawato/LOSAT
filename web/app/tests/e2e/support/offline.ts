// What the tests of the site's service worker (offline.spec.ts, privacy-update.spec.ts, and privacy.spec.ts for opening the
// page) read in the page: the footer's word on use without a network, the notice of a new version, the page's release and
// the site's service workers in this browser.
import { expect, type Page } from '@playwright/test';
import { test, withStepTime } from './test';

/**
 * Keeping a release: with the engine, 18.5 MB are downloaded, checked and stored. Its time follows the machine's load: each
 * wait within it adds it to the test's time limit (`withStepTime`, tests/unit/e2e-waits.test.ts).
 */
export const KEEP_MS = 90_000;

/** What the page's footer says of use without a network, and the notice of a new version. */
export const offlineState = (page: Page) => page.getByTestId('offline-state');
export const notice = (page: Page) => page.getByTestId('update-notice');

/** The release that the page belongs to. */
export const releaseOf = (page: Page) => page.evaluate(() => document.querySelector<HTMLMetaElement>('meta[name="losat-release"]')?.content);

/** Waits until this browser keeps the page's release for use without a network and the service worker answers the page. */
export async function offlineReady(page: Page): Promise<void> {
  await withStepTime(KEEP_MS, () => expect(offlineState(page)).toHaveText('Works offline', { timeout: KEEP_MS }));
  await expect.poll(() => page.evaluate(() => navigator.serviceWorker.controller?.state)).toBe('activated');
}

/** Which service workers the site has in this browser; `look`: after the browser has looked for a new one on the site. */
export const workers = (page: Page, look = false) =>
  page.evaluate(async (look) => {
    const found = (await navigator.serviceWorker.getRegistration('/'))!;
    if (look) await found.update();
    // The new one is installed before it waits.
    for (let left = 100; found.installing !== null && left > 0; left--) await new Promise((next) => setTimeout(next, 50));
    return { active: found.active !== null, waiting: found.waiting !== null };
  }, look);

/**
 * Opens the site with `open` after its tabs were closed, and waits until its new service worker has taken over. A browser may
 * still hold a closed tab for a moment (a run in WebKit on macOS opened the site 0.4 s after the tab closed): a page opened
 * then belongs to the old service worker, and the new one waits for that page too, however long. It is closed, and the site
 * opened again a second later, at most twice; the test records that it was.
 */
export async function openTakenOver(open: () => Promise<Page>): Promise<Page> {
  for (let left = 2; ; left--) {
    const page = await open();
    let now = await workers(page);
    const waits = () => now.active && now.waiting;
    for (const end = Date.now() + 5_000; waits() && Date.now() < end; now = await workers(page)) await new Promise((next) => setTimeout(next, 100));
    if (!waits() || left === 0) {
      expect(now).toEqual({ active: true, waiting: false });
      return page;
    }
    test.info().annotations.push({ type: 'site opened again', description: 'the new service worker waited for a closed tab' });
    console.warn('site opened again: the new service worker waited for a closed tab');
    await page.close();
    await new Promise((next) => setTimeout(next, 1_000));
  }
}

/** Waits for the notice of a new version. */
export async function offered(page: Page): Promise<void> {
  await withStepTime(KEEP_MS, () => expect(notice(page)).toContainText('A new version of LOSAT is available.', { timeout: KEEP_MS }));
}

export const update = (page: Page) => notice(page).getByRole('button', { name: 'Update' }).click();

/** Waits until the page has reloaded with the release `id`. */
export async function opened(page: Page, id: string): Promise<void> {
  await withStepTime(KEEP_MS, () => expect.poll(() => releaseOf(page).catch(() => undefined), { timeout: KEEP_MS }).toBe(id));
}
