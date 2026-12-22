// Google Analytics (docs/web/analytics.md) on a built site with a measurement ID, which the test serves itself with the
// headers of its _headers (support/site.ts): the page asks for Google's tag once, hands it nothing but the ID, and works
// the same without it. A site built without an ID asks Google for nothing and says nothing of it.
//
// Nothing here reaches Google: whatever does not go to localhost goes to a proxy that does not exist, unless the test
// answers it itself (`google`).
import { mkdtempSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { expect, type Page, type Route } from '@playwright/test';
import { axeViolations } from './support/axe';
import { navigate, reload } from './support/navigate';
import { described, paste, program, submit, waitStatus } from './support/search';
import { buildWithAnalytics, DeployedSite, DIST } from './support/site';
import { test as base } from './support/test';

const ID = 'G-TEST000000';
const TAG = `https://www.googletagmanager.com/gtag/js?id=${ID}`;
/** What Google's tag may send its events to: the hosts that Google names for a site's policy. */
const COLLECT = [
  'https://www.google-analytics.com/g/collect?v=2',
  'https://region1.google-analytics.com/g/collect?v=2',
  'https://region1.analytics.google.com/g/collect?v=2',
  'https://www.googletagmanager.com/a?v=2',
];
const PIXEL = 'https://www.google-analytics.com/pixel.gif';
/** Stands in for Google's tag: it keeps the commands that it finds, and sends events as the tag does. */
const STAND_IN = `
  window.commands = window.dataLayer.map((command) => [String(command), ...command]);
  for (const url of ${JSON.stringify(COLLECT)}) void fetch(url, { method: 'POST', mode: 'no-cors', keepalive: true });
  new Image().src = ${JSON.stringify(PIXEL)};
`;

interface Google {
  /** What a request to another site than LOSAT's gets. */
  answer: (route: Route) => Promise<void>;
  /** The addresses of these requests, in order. */
  readonly asked: string[];
}

const test = base.extend<{ google: Google; site: DeployedSite; plain: DeployedSite }, { counting: string }>({
  /** The folder of the site that counts visits. */
  counting: [
    async ({}, use) => {
      const folder = mkdtempSync(join(tmpdir(), 'losat-analytics-'));
      buildWithAnalytics(DIST, join(folder, 'site'), ID);
      await use(join(folder, 'site'));
      rmSync(folder, { recursive: true, force: true });
    },
    { scope: 'worker' },
  ],
  site: async ({ counting }, use) => {
    const site = new DeployedSite(counting);
    await site.start();
    await use(site);
    await site.stop();
  },
  /** The site of a build without a measurement ID, as every build but that of losat.app is. */
  plain: async ({}, use) => {
    const site = new DeployedSite(DIST);
    await site.start();
    await use(site);
    await site.stop();
  },
  google: async ({ context }, use) => {
    const google: Google = {
      // As Google answers: any site may load it.
      answer: (route) =>
        route.fulfill({
          headers: { 'Cross-Origin-Resource-Policy': 'cross-origin', 'Content-Type': 'text/javascript' },
          body: route.request().url() === TAG ? STAND_IN : '',
        }),
      asked: [],
    };
    await context.route(
      // Not the page's own `blob:` files, which WebKit asks for too.
      (url) => url.protocol === 'https:',
      (route) => {
        google.asked.push(route.request().url());
        return google.answer(route);
      },
    );
    await use(google);
  },
});
test.use({ proxy: { server: 'http://127.0.0.1:1', bypass: 'localhost' } });

const sentence = (page: Page) => page.getByTestId('analytics');

/** Opens the site and waits for the page's `load` and its search form; returns the errors that the page throws from then on. */
async function open(site: DeployedSite, page: Page): Promise<string[]> {
  const errors: string[] = [];
  page.on('pageerror', (error) => errors.push(String(error)));
  await navigate(page, `${site.origin}/`);
  await described(page, 'search-panel', 'ready');
  return errors;
}

async function search(page: Page): Promise<void> {
  await program(page, 'blastn');
  await paste(page, 'query', '>q1\nGATTACAGGCTTACGATCGATTGCCATAGCTAGGCTAACGTTAGCCATGCAAGTCCGATAC\n');
  await paste(page, 'subject', '>s1\nGATTACAGGCTTACGATCGATTGCCATAGCTAGGCTAACGTTAGCCATGCAAGTCCGATAC\n');
  await submit(page);
  await waitStatus(page, 1, 'completed');
}

/** Runs "Test this browser" to its end, which it reaches at once in a build without the engine. */
async function selfTest(page: Page): Promise<void> {
  await page.getByTestId('self-test').click();
  await page.getByTestId('self-test-start').click();
  await expect(page.getByTestId('self-test-panel')).toHaveAttribute('data-status', 'finished', { timeout: 120_000 });
}

test("the page asks once for Google's tag, hands it the measurement ID alone, and lets it send its events", async ({ page, site, google }) => {
  test.setTimeout(150_000);
  await page.addInitScript(() => {
    const refused: string[] = [];
    Object.assign(window, { refused });
    document.addEventListener('securitypolicyviolation', (event) => refused.push(`${event.effectiveDirective} ${event.blockedURI}`));
  });
  const errors = await open(site, page);
  const sent = [TAG, ...COLLECT, PIXEL].sort();
  await expect.poll(() => google.asked.toSorted()).toEqual(sent);

  await search(page);
  await selfTest(page);
  // What the tag has got from the page, still after a search and the self-test, which sends nothing: the two commands of
  // Google's snippet (gtag.js takes them as `arguments`).
  const got = await page.evaluate(() => {
    const { commands, dataLayer, refused } = window as unknown as { commands: unknown[][]; dataLayer: ArrayLike<unknown>[]; refused: string[] };
    return { commands: commands.map((command) => command.map((word) => (word instanceof Date ? 'a time' : word))), length: dataLayer.length, refused };
  });
  expect(got).toEqual({
    commands: [
      ['[object Arguments]', 'js', 'a time'],
      ['[object Arguments]', 'config', ID],
    ],
    length: 2,
    refused: [],
  });
  expect(google.asked.toSorted()).toEqual(sent);
  expect(await page.evaluate(() => globalThis.crossOriginIsolated)).toBe(true);
  expect(errors).toEqual([]);

  await expect(sentence(page)).toHaveText('This site uses Google Analytics to count visits (how Google uses the data).');
  await expect(sentence(page).getByRole('link')).toHaveAttribute('href', 'https://www.google.com/policies/privacy/partners/');
  expect(await axeViolations(page, ['footer'])).toEqual([]);
});

for (const [what, answer] of [
  ['is blocked', (route: Route) => route.abort('blockedbyclient')],
  ['never answers', async () => {}],
] as const) {
  test(`the page opens and searches the same when Google's tag ${what}`, async ({ page, site, google }) => {
    google.answer = answer;
    const errors = await open(site, page);
    await expect.poll(() => google.asked).toEqual([TAG]);
    await search(page);
    expect(google.asked).toEqual([TAG]);
    expect(errors).toEqual([]);
  });
}

test('a site built without a measurement ID asks Google for nothing and says nothing of it', async ({ page, plain, google }) => {
  await open(plain, page);
  await search(page);
  expect(google.asked).toEqual([]);
  expect(await page.evaluate(() => 'dataLayer' in window)).toBe(false);
  await expect(page.getByTestId('licenses')).toBeVisible();
  await expect(sentence(page)).toHaveCount(0);
});

test.describe('with the service worker', () => {
  test.use({ serviceWorkers: 'allow' });
  // The browser keeps the site: with the engine, 18.5 MB.
  test.setTimeout(150_000);

  // Without `google`: a page whose requests Playwright answers gets nothing from its service worker.
  test('the page that the browser keeps opens and searches without a network', async ({ page, context, site }) => {
    await open(site, page);
    await expect(page.getByTestId('offline-state')).toHaveText('Works offline', { timeout: 90_000 });
    await expect.poll(() => page.evaluate(() => navigator.serviceWorker.controller?.state)).toBe('activated');
    await site.stop();
    // In a second tab: the test's browser is a private window, where WebKit forgets the site with its last page.
    const other = await context.newPage();
    const errors = await open(site, other);
    await search(other);
    await reload(other);
    await described(other, 'search-panel', 'ready');
    await expect(sentence(other)).toBeVisible();
    expect(errors).toEqual([]);
  });
});
