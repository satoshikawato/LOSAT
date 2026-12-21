// Usage statistics (docs/web/analytics.md) in the browser, on a site built for them that the test serves itself
// (support/site.ts): it takes the event as the visit counter does and keeps what came. Without the user's consent nothing is
// sent; with it one event per page load that holds nothing but the page's release and the random number; the footer
// changes the answer at once. A site built without the event's path shows and sends nothing.
import { mkdtempSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { expect, type Page } from '@playwright/test';
import { parseVisitBody, VISIT_PATH } from '../../src/domain/analytics';
import { RELEASE_META } from '../../src/domain/release';
import { ANALYTICS_STORAGE_KEY } from '../../src/infra/browser/analytics';
import { axeViolations } from './support/axe';
import { focused, listen, told } from './support/live';
import { navigate, reload } from './support/navigate';
import { described, paste, program, submit, waitStatus } from './support/search';
import { buildForStatistics, buildNextRelease, DeployedSite, DIST, releaseIn } from './support/site';
import { test as base } from './support/test';

/** Gives `use` the folder of a site that `build` makes, and deletes it afterwards. */
async function withSite(build: (to: string) => void, use: (dist: string) => Promise<void>): Promise<void> {
  const folder = mkdtempSync(join(tmpdir(), 'losat-statistics-'));
  try {
    build(join(folder, 'site'));
    await use(join(folder, 'site'));
  } finally {
    rmSync(folder, { recursive: true, force: true });
  }
}

const test = base.extend<{ site: DeployedSite; unmeasured: DeployedSite }, { measuring: string; next: string; plain: string }>({
  /** The folder of the site that measures. */
  measuring: [async ({}, use) => withSite((to) => buildForStatistics(DIST, to, true), use), { scope: 'worker' }],
  /** The folder of the release that this site deploys next. */
  next: [async ({ measuring }, use) => withSite((to) => buildNextRelease(measuring, to), use), { scope: 'worker' }],
  site: async ({ measuring }, use) => {
    const site = new DeployedSite(measuring);
    site.postAnswer = 204;
    await site.start();
    await use(site);
    await site.stop();
  },
  /** The folder of the site of a build without the event's path. */
  plain: [async ({}, use) => withSite((to) => buildForStatistics(DIST, to, false), use), { scope: 'worker' }],
  unmeasured: async ({ plain }, use) => {
    const site = new DeployedSite(plain);
    await site.start();
    await use(site);
    await site.stop();
  },
});
test.setTimeout(120_000);

const notice = (page: Page) => page.getByTestId('analytics-consent');
const setting = (page: Page) => page.getByTestId('analytics-setting');
const summary = (page: Page) => setting(page).locator('summary');
const allow = (page: Page) => page.getByRole('button', { name: 'Allow', exact: true });
const deny = (page: Page) => page.getByRole('button', { name: 'Do not allow', exact: true });
const stored = (page: Page) => page.evaluate((key) => localStorage.getItem(key), ANALYTICS_STORAGE_KEY);

/** Opens the site and waits until its search form is there; the page's own event, if any, has gone out before. */
async function open(site: DeployedSite, page: Page): Promise<void> {
  await navigate(page, `${site.origin}/`);
  await described(page, 'search-panel', 'ready');
}

async function openAgain(page: Page): Promise<void> {
  await reload(page);
  await described(page, 'search-panel', 'ready');
}

/** A path that only `visits` posts to. */
const MARK = '/visits-until-now';
/** What the page has posted, in order. */
const events = (site: DeployedSite) => site.posted.filter(({ path }) => path !== MARK);

/** Waits for the event `number` and checks that it is the fixed one, of a page of `release`; returns its random number. */
async function visit(site: DeployedSite, number: number, release = releaseIn(site.dist).id): Promise<string> {
  await expect.poll(() => events(site).length).toBeGreaterThanOrEqual(number);
  const { path, headers, body } = events(site)[number - 1]!;
  expect(path).toBe(VISIT_PATH);
  const { client } = parseVisitBody(body)!;
  expect(body).toBe(JSON.stringify({ v: 1, release, client }));
  expect(headers['content-type']).toBe('application/json');
  // The visit counter takes only what a page of the site itself posts.
  expect(headers.origin).toBe(site.origin);
  expect(headers).not.toHaveProperty('cookie');
  expect(headers).not.toHaveProperty('referer');
  return client;
}

/** Fails when more or less than `count` events have come: what the page sent before `visits` asks it to post MARK is there by the answer. */
async function visits(site: DeployedSite, page: Page, count: number): Promise<void> {
  await page.evaluate((path) => fetch(path, { method: 'POST' }).then(() => undefined, () => undefined), MARK);
  expect(events(site).map(({ path }) => path)).toEqual(Array<string>(count).fill(VISIT_PATH));
}

test('nothing is sent before the answer, and nothing after "Do not allow"', async ({ page, site }) => {
  await open(site, page);
  await expect(notice(page)).toBeVisible();
  await expect(setting(page)).toHaveCount(0);
  await openAgain(page);
  await expect(notice(page)).toBeVisible();
  expect(await stored(page)).toBeNull();
  await visits(site, page, 0);

  await deny(page).click();
  await expect(notice(page)).toHaveCount(0);
  await expect(summary(page)).toHaveText('Usage statistics: off');
  for (let loads = 0; loads < 2; loads++) {
    await openAgain(page);
    await expect(notice(page)).toHaveCount(0);
    await expect(summary(page)).toHaveText('Usage statistics: off');
  }
  expect(await stored(page)).toBe('{"v":1,"consent":"denied"}');
  await visits(site, page, 0);
});

test('"Allow" sends one event, and each page load one more; the footer takes the consent back at once', async ({ page, site }) => {
  await open(site, page);
  await allow(page).click();
  await expect(notice(page)).toHaveCount(0);
  await expect(summary(page)).toHaveText('Usage statistics: on');
  const client = await visit(site, 1);
  await visits(site, page, 1);
  await openAgain(page);
  await expect(notice(page)).toHaveCount(0);
  expect(await visit(site, 2)).toBe(client);
  await visits(site, page, 2);

  await summary(page).click();
  await deny(page).click();
  await expect(summary(page)).toHaveText('Usage statistics: off');
  // The random number is gone too.
  expect(await stored(page)).toBe('{"v":1,"consent":"denied"}');
  await openAgain(page);
  await expect(summary(page)).toHaveText('Usage statistics: off');
  await visits(site, page, 2);

  await summary(page).click();
  await allow(page).click();
  await expect(summary(page)).toHaveText('Usage statistics: on');
  expect(await visit(site, 3)).not.toBe(client);
  await visits(site, page, 3);
});

test('the random number holds the two random numbers of the browser and nothing else, no time', async ({ page, site }) => {
  // The browser's random numbers are fixed: 2 gives 2 and 2^31 gives 2^30 + 1, so the number is "2.1073741825" and a clock cannot be in it.
  await page.addInitScript(() => {
    const original = crypto.getRandomValues.bind(crypto);
    Object.defineProperty(crypto, 'getRandomValues', {
      configurable: true,
      value: (array: ArrayBufferView) => {
        if (!(array instanceof Uint32Array) || array.length !== 2) return original(array as Uint8Array<ArrayBuffer>);
        array[0] = 2;
        array[1] = 0x80000000;
        return array;
      },
    });
  });
  await open(site, page);
  await allow(page).click();
  expect(await visit(site, 1)).toBe('2.1073741825');
  expect(await stored(page)).toBe('{"v":1,"consent":"granted","client":"2.1073741825"}');
});

test('a site that does not measure shows and sends nothing, also with a consent from before', async ({ page, unmeasured }) => {
  await page.addInitScript(
    ([key, choice]) => localStorage.setItem(key, choice),
    [ANALYTICS_STORAGE_KEY, '{"v":1,"consent":"granted","client":"1503238553.92"}'] as const,
  );
  await open(unmeasured, page);
  await expect(page.getByTestId('licenses')).toBeVisible();
  await expect(page.getByText('statistics')).toHaveCount(0);
  await expect(allow(page)).toHaveCount(0);
  await openAgain(page);
  await visits(unmeasured, page, 0);
  expect(unmeasured.asked.filter((path) => path.startsWith('/api'))).toEqual([]);
});

test('the answer of one tab holds in the others', async ({ page, context, site }) => {
  const other = await context.newPage();
  await open(site, page);
  await open(site, other);
  await allow(page).click();
  const client = await visit(site, 1);
  await expect(notice(other)).toHaveCount(0);
  await expect(summary(other)).toHaveText('Usage statistics: on');
  await summary(other).click();
  // It is allowed already: no second visitor and no second event.
  await allow(other).click();
  expect(await stored(other)).toContain(client);
  await deny(other).click();
  await expect(summary(page)).toHaveText('Usage statistics: off');
  await visits(site, page, 1);
});

test('a browser that cannot keep the answer sends nothing, says so and asks again', async ({ page, site }) => {
  await page.addInitScript(() => {
    for (const name of ['getItem', 'setItem', 'removeItem'] as const) {
      Object.defineProperty(Storage.prototype, name, {
        value: () => {
          throw new DOMException('The operation is insecure.', 'SecurityError');
        },
      });
    }
  });
  await open(site, page);
  await allow(page).click();
  await expect(summary(page)).toHaveText(
    'Usage statistics: off. This browser could not keep your answer, so LOSAT will ask again at your next visit.',
  );
  await openAgain(page);
  await expect(notice(page)).toBeVisible();
  await visits(site, page, 0);
});

test.describe('with the service worker', () => {
  test.use({ serviceWorkers: 'allow' });

  /** Waits until this browser keeps LOSAT for use without a network and the service worker answers the page. */
  async function offlineReady(page: Page): Promise<void> {
    await expect(page.getByTestId('offline-state')).toHaveText('Works offline', { timeout: 60_000 });
    await expect.poll(() => page.evaluate(() => navigator.serviceWorker.controller?.state)).toBe('activated');
  }

  /** The requests for the event's path that this browser keeps, in any cache. */
  const keptOfVisits = (page: Page) =>
    page.evaluate(async (path) => {
      const requests = await Promise.all((await caches.keys()).map(async (name) => (await caches.open(name)).keys()));
      return requests.flat().map(({ url }) => url).filter((url) => new URL(url).pathname === path);
    }, VISIT_PATH);

  /** Whether a post of the page to the event's path gets any answer. */
  const postAnswered = (page: Page) => page.evaluate((path) => fetch(path, { method: 'POST' }).then(() => true, () => false), VISIT_PATH);

  /** The release that the page is of; undefined while it opens. */
  const release = (page: Page) =>
    page
      .evaluate((name) => document.querySelector<HTMLMetaElement>(`meta[name="${name}"]`)?.content, RELEASE_META)
      .catch(() => undefined);

  test('the event reaches the site; without a network the page opens, says nothing of it and sends it no later', async ({ page, site }) => {
    const errors: Error[] = [];
    page.on('pageerror', (error) => errors.push(error));
    await listen(page);
    await open(site, page);
    await allow(page).click();
    const client = await visit(site, 1);
    await offlineReady(page);
    await openAgain(page);
    expect(await visit(site, 2)).toBe(client);
    await visits(site, page, 2);
    expect(await keptOfVisits(page)).toEqual([]);

    await site.stop();
    await openAgain(page);
    await expect(summary(page)).toHaveText('Usage statistics: on');
    await expect(notice(page)).toHaveCount(0);
    await expect(page.getByTestId('offline-state')).toHaveText('Works offline');
    // The service worker opened the page, but it does not answer the event in the site's place.
    expect(await postAnswered(page)).toBe(false);
    expect(await told(page)).toEqual([]);
    expect(errors).toEqual([]);
    await site.start();
    // The browser says this when a network comes back; here only the site went away, so the test says it.
    await page.evaluate(() => window.dispatchEvent(new Event('online')));
    await visits(site, page, 2);
    await openAgain(page);
    expect(await visit(site, 3)).toBe(client);
    await visits(site, page, 3);
  });

  test('an answer given without a network holds, and the page does not ask again', async ({ page, site }) => {
    const errors: Error[] = [];
    page.on('pageerror', (error) => errors.push(error));
    await listen(page);
    await open(site, page);
    await offlineReady(page);
    await site.stop();
    await openAgain(page);
    await expect(notice(page)).toHaveCount(1);
    await expect(setting(page)).toHaveCount(0);
    await allow(page).click();
    await expect(summary(page)).toHaveText('Usage statistics: on');
    const choice = await stored(page);
    await openAgain(page);
    await expect(summary(page)).toHaveText('Usage statistics: on');
    await expect(notice(page)).toHaveCount(0);
    expect(await told(page, 'alert')).toEqual([]);
    expect(errors).toEqual([]);

    // The two loads without a network are never counted; the first one with the network is.
    await site.start();
    await page.evaluate(() => window.dispatchEvent(new Event('online')));
    await visits(site, page, 0);
    await openAgain(page);
    expect(choice).toContain(await visit(site, 1));
    await expect(notice(page)).toHaveCount(0);
    await visits(site, page, 1);
  });

  test('the question stands beside the notice of a new version, and the answer holds after the update', async ({ page, site, next }) => {
    const update = page.getByTestId('update-notice');
    const first = releaseIn(site.dist).id;
    await open(site, page);
    await offlineReady(page);
    site.dist = next;
    await openAgain(page);
    await expect(update).toContainText('A new version of LOSAT is available.', { timeout: 60_000 });
    await expect(notice(page)).toBeVisible();
    await visits(site, page, 0);
    await allow(page).focus();
    await page.keyboard.press('Enter');
    await expect(notice(page)).toHaveCount(0);
    expect(await focused(page)).toBe('tab-search');
    // The page is still of the release that it was opened with.
    const client = await visit(site, 1, first);
    await update.getByRole('button', { name: 'Update' }).click();
    expect(await visit(site, 2)).toBe(client);
    await described(page, 'search-panel', 'ready');
    await expect(summary(page)).toHaveText('Usage statistics: on');
    await visits(site, page, 2);
  });

  test('the update from a release that does not count asks, once; a refusal holds after the next update', async ({ page, site, measuring, plain, next }) => {
    /** Deploys the site in `dist` and updates to it by the notice. */
    const update = async (dist: string): Promise<void> => {
      site.dist = dist;
      await openAgain(page);
      await page.getByTestId('update-notice').getByRole('button', { name: 'Update' }).click({ timeout: 60_000 });
      const { id } = releaseIn(dist);
      await expect.poll(() => release(page), { timeout: 60_000 }).toBe(id);
      await described(page, 'search-panel', 'ready');
    };
    site.dist = plain;
    await open(site, page);
    await offlineReady(page);
    await expect(notice(page)).toHaveCount(0);
    await expect(setting(page)).toHaveCount(0);

    await update(measuring);
    await expect(notice(page)).toHaveCount(1);
    await deny(page).click();
    await expect(summary(page)).toHaveText('Usage statistics: off');

    await update(next);
    await expect(summary(page)).toHaveText('Usage statistics: off');
    await expect(notice(page)).toHaveCount(0);
    expect(await stored(page)).toBe('{"v":1,"consent":"denied"}');
    await visits(site, page, 0);
  });
});

for (const [name, answer] of [
  ['a site without the visit counter, as a preview', 404],
  ['a connection that breaks', undefined],
] as const) {
  test(`${name}: the page says nothing of it, and a search runs`, async ({ page, site }) => {
    site.postAnswer = answer;
    await listen(page);
    await open(site, page);
    await allow(page).click();
    await visit(site, 1);
    await program(page, 'blastn');
    await paste(page, 'query', '>q1\nGATTACAGGCTTACGATCGATTGCCATAGCTAGGCTAACGTTAGCCATGCAAGTCCGATAC\n');
    await paste(page, 'subject', '>s1\nGATTACAGGCTTACGATCGATTGCCATAGCTAGGCTAACGTTAGCCATGCAAGTCCGATAC\n');
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await expect(summary(page)).toHaveText('Usage statistics: on');
    expect(await told(page, 'alert')).toEqual([]);
    // No second try, and nothing of the search.
    await visits(site, page, 1);
  });
}

for (const [width, height] of [
  [1280, 800],
  [390, 844],
] as const) {
  test(`${width} px: the notice covers no control and takes no focus, and its answers are alike`, async ({ page, site, browserName }) => {
    await page.setViewportSize({ width, height });
    await listen(page);
    await open(site, page);
    await expect(notice(page)).toBeVisible();
    expect(await focused(page)).toBe('BODY');
    expect(await told(page)).toEqual([]);
    const covered = await notice(page).evaluate((element) => {
      const box = element.getBoundingClientRect();
      return [...document.querySelectorAll('a, button, input, select, summary, textarea')]
        .filter((control) => !element.contains(control))
        .filter((control) => {
          const { left, right, top, bottom } = control.getBoundingClientRect();
          return left < right && top < bottom && left < box.right && box.left < right && top < box.bottom && box.top < bottom;
        })
        .map((control) => control.outerHTML.slice(0, 120));
    });
    expect(covered).toEqual([]);
    const look = (testid: string) =>
      page.getByTestId(testid).evaluate((button) => {
        const { width, height } = button.getBoundingClientRect();
        const { backgroundColor, borderColor, color, fontSize, fontWeight } = getComputedStyle(button);
        return { width: Math.round(width), height: Math.round(height), backgroundColor, borderColor, color, fontSize, fontWeight };
      });
    expect(await look('analytics-allow')).toEqual(await look('analytics-deny'));
    const wide = () => page.evaluate(() => document.documentElement.scrollWidth > window.innerWidth);
    expect(await wide()).toBe(false);
    expect(await axeViolations(page, ['[data-testid="analytics-consent"]'])).toEqual([]);

    // By the keyboard: the button leaves the page with the notice, and the focus goes on to the tab shown.
    await allow(page).focus();
    await page.keyboard.press('Enter');
    await expect(notice(page)).toHaveCount(0);
    expect(await focused(page)).toBe('tab-search');
    await expect.poll(() => told(page)).toEqual(['Usage statistics: on']);

    // In the footer the button stays, with the focus.
    await summary(page).focus();
    await page.keyboard.press('Enter');
    await expect(setting(page)).toHaveAttribute('open', '');
    expect(await look('analytics-allow')).toEqual(await look('analytics-deny'));
    expect(await wide()).toBe(false);
    expect(await axeViolations(page, ['.page-footer'])).toEqual([]);
    await deny(page).focus();
    await page.keyboard.press('Enter');
    await expect(summary(page)).toHaveText('Usage statistics: off');
    expect(await focused(page)).toBe('analytics-deny');
    await expect.poll(() => told(page)).toEqual(['Usage statistics: on', 'Usage statistics: off']);

    const pictures = process.env['LOSAT_WEB_SCREENS'];
    if (pictures === undefined) return;
    await page.getByTestId('licenses').scrollIntoViewIfNeeded();
    await page.screenshot({ path: join(pictures, `setting-${width}-${browserName}.png`) });
    await summary(page).click();
    await page.screenshot({ path: join(pictures, `footer-${width}-${browserName}.png`) });
    await page.evaluate((key) => localStorage.removeItem(key), ANALYTICS_STORAGE_KEY);
    await openAgain(page);
    await page.screenshot({ path: join(pictures, `notice-${width}-${browserName}.png`) });
  });
}
