// V-PRIV (the head of privacy.spec.ts), the routes of the site's service worker: an update, and use without a network.
// The site is one that the test serves (support/privacy.ts, `site`), behind the proxy of `net`, so that it can deploy
// another release or be down while the browser still sees it as the site. The browser keeps what the site stores in a
// profile on disk, as a user's does (offline.spec.ts). Both checks read, from the sources that the head of privacy.spec.ts
// names, the requests of the pages and workers that the site's service worker answers, those of that service worker, of the
// new one that an update installs, and those that the browser sends while the site is down, which the proxy reads before it
// finds the site gone. The site's build asks for the reports of its policy itself, so that a kept page reports what the
// policy stops in it as a page from the site does. The first control shows each check reporting a leak at each of these
// places; the second, that a leak that a test does not read fails it here too.
import { appendFileSync, cpSync, mkdtempSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { expect, type Page } from '@playwright/test';
import { SERVICE_WORKER_PATH } from '../../src/domain/release';
import { navigate, reload } from './support/navigate';
import type { Problem } from './support/network-log';
import { KEEP_MS, notice, offered, offlineReady, opened, openTakenOver, releaseOf, update, workers } from './support/offline';
import { downloaded, jobTitle, MARKER, nucleotides, record, test as base } from './support/privacy';
import { openProfile, removeProfile } from './support/profile';
import { chooseRun, described, openFiles, paste, program, showOutput, submit, waitStatus } from './support/search';
import { buildNextRelease, releaseIn } from './support/site';
import { standInWakeLock, withStepTime } from './support/test';

/** Where the service worker that the site deploys in `leaky` sends the marker, when it installs. */
const INSTALLED = '/leak/new-service-worker/';

const test = base.extend<{ leaky: string }, { next: string }>({
  /** The folder of the release that the site deploys after the one of `reporting` (support/site.ts). */
  next: [
    async ({ reporting }, use) => {
      const folder = mkdtempSync(join(tmpdir(), 'losat-next-'));
      buildNextRelease(reporting, join(folder, 'site'));
      await use(join(folder, 'site'));
      rmSync(folder, { recursive: true, force: true });
    },
    { scope: 'worker' },
  ],
  /** `next`, but its service worker sends the marker when it installs: the controls' leak of an update. */
  leaky: async ({ next }, use) => {
    const folder = mkdtempSync(join(tmpdir(), 'losat-leaky-'));
    cpSync(next, folder, { recursive: true });
    appendFileSync(
      join(folder, SERVICE_WORKER_PATH),
      `\naddEventListener('install', (event) => event.waitUntil(fetch('${INSTALLED}?${MARKER.word}', { method: 'POST', body: '${MARKER.word}' })));\n`,
    );
    await use(folder);
    rmSync(folder, { recursive: true, force: true });
  },
  site: async ({ site, net, reporting, next }, use) => {
    // The service worker's script is no file of a release's list: the one of `leaky` has the path of the others.
    net.serveFrom(site.origin, [reporting, next]);
    await use(site);
  },
  // A profile on disk whose every request goes through the proxy; WebKit's wake lock is a stand-in (support/test.ts).
  context: async ({ net, playwright, browserName }, use, testInfo) => {
    const dir = testInfo.outputPath('profile');
    const context = await openProfile(playwright[browserName], dir, net.proxy);
    if (browserName === 'webkit') await context.addInitScript(standInWakeLock);
    // Not routed: as a user's browser, with its HTTP cache (network-log.ts, `watch`).
    await net.watch(context, false);
    await use(context);
    await context.close();
    removeProfile(dir);
  },
});
test.use({ serviceWorkers: 'allow' });
// Engine searches are slower in Firefox and WebKit than in Chromium; with the engine a release is 18.5 MB.
test.setTimeout(300_000);

/** Opens LOSAT on the site in `page`, and waits until its search form is there. */
async function open(page: Page): Promise<void> {
  await navigate(page, '/');
  await described(page, 'search-panel', 'ready');
}

async function openAgain(page: Page): Promise<void> {
  await reload(page);
  await described(page, 'search-panel', 'ready');
}

/** Opens LOSAT, and waits until this browser keeps its release and the site's service worker answers the page. */
async function keep(page: Page): Promise<void> {
  await open(page);
  await offlineReady(page);
}

const QUERY = record('q1', nucleotides(0)) + record('q2', nucleotides(1000));
const SUBJECT = { name: `${MARKER.word}-subject.fa`, text: record('s1', nucleotides(0) + nucleotides(1000)) };

/** Runs a search of the marked query and subject as run `run`, with the marked job title, and shows its results. */
async function search(page: Page, run: number): Promise<void> {
  await page.getByTestId('tab-search').click();
  await program(page, 'blastn');
  await paste(page, 'query', QUERY);
  await openFiles(page, 'subject', [SUBJECT]);
  await jobTitle(page);
  await submit(page);
  await waitStatus(page, run, 'completed');
  await chooseRun(page, run);
  await expect(page.getByTestId('results-job-title')).toContainText(MARKER.word);
}

test("an update: the site's new service worker installs and takes over, and Update downloads and opens the new release", async ({
  page,
  context,
  site,
  reporting,
  next,
  net,
}) => {
  const first = releaseIn(reporting);
  const second = releaseIn(next);
  await keep(page);
  expect(net.take()).toEqual([]);

  site.dist = next;
  await openAgain(page);
  await offered(page);
  // The browser looks for a new service worker by itself, some time after a visit; here at once. It waits for the tabs.
  expect(await workers(page, true)).toEqual({ active: true, waiting: true });
  await page.close();
  const tab = await openTakenOver(async () => {
    const opening = await context.newPage();
    await open(opening);
    return opening;
  });
  expect(await releaseOf(tab)).toBe(first.id);
  await offered(tab);
  expect(net.take()).toEqual([]);

  // The tab holds what the user gave, and the results of a search, when the user updates.
  await search(tab, 1);
  await update(tab);
  const reloads = notice(tab).getByRole('button', { name: 'Reload' });
  await withStepTime(KEEP_MS, () => expect(reloads).toBeVisible({ timeout: KEEP_MS }));
  await reloads.click();
  await opened(tab, second.id);
  await described(tab, 'search-panel', 'ready');
  await offlineReady(tab);
  expect(net.take()).toEqual([]);
});

test('without a network: LOSAT opens from what this browser keeps, searches, and saves the downloads of the results', async ({
  page,
  context,
  site,
  net,
}) => {
  await keep(page);
  expect(net.take()).toEqual([]);

  await site.stop();
  await page.close();
  const tab = await context.newPage();
  await keep(tab);
  await search(tab, 1);
  expect(net.take()).toEqual([]);

  // The Download of the hit sequences, whose code loads at its first press.
  await tab.getByTestId('subject-mark-all').check();
  for (const item of ['complete', 'aligned', 'flanking']) {
    await tab.getByTestId('subject-download').click();
    expect(await downloaded(tab, tab.getByTestId(`subject-download-${item}`))).toContain(`>${MARKER.word}_s1`);
  }
  expect(net.take()).toEqual([]);

  // Each format of the Outputs, the input file that LOSAT made, and each item of "Download All".
  await showOutput(tab, 1, 6, false);
  const format = tab.getByTestId('output-format');
  const formats = await format.locator('option').evaluateAll((all) => all.map((option) => (option as HTMLOptionElement).value));
  expect(formats.length).toBeGreaterThan(1);
  for (const value of formats) {
    await format.selectOption(value);
    await downloaded(tab, tab.getByTestId('export-output'));
  }
  // The input file that LOSAT made: the query, from the pasted text (the subject is the user's own file).
  expect(await downloaded(tab, tab.getByTestId('outputs-query-download'))).toContain(MARKER.nucleotide);
  const menu = tab.getByTestId('results-download-menu');
  await tab.getByTestId('results-download-all').click();
  const items = await menu.getByRole('button').count();
  expect(items).toBeGreaterThan(formats.length);
  await tab.getByTestId('results-download-all').click();
  for (let item = 0; item < items; item++) {
    await tab.getByTestId('results-download-all').click();
    await downloaded(tab, menu.getByRole('button').nth(item));
  }
  expect(net.take()).toEqual([]);
});

interface Leak {
  /**
   * Runs in the page: sends `marker` to `address`, which names the leak's kind, and ends when the request has its answer or
   * has failed, so that the events have reported it before the test goes on. Firefox's events report a request of a page
   * that the site's service worker controls only once that worker has had it (Playwright's build of Firefox,
   * juggler/content/NetworkObserver.js): when the worker leaves it to the browser, or when the worker's answer
   * starts. The proxy can then have it before the events, and the report of the events of a leak that the test did
   * not wait for would be read by the step after. In each browser the events report a request before its answer reaches the
   * page; the reports of the policy come by themselves, and `missing` waits for them.
   */
  readonly send: (to: { readonly address: string; readonly marker: string }) => Promise<void>;
  /** The reports of it that must come, each `<check> <source>`. */
  readonly reports: readonly string[];
  /** What its reports have in their text, where that is not its address. */
  readonly names?: RegExp;
}

const PROXY = ['allow-list proxy', 'marker proxy'];
const POLICY = ['allow-list policy', 'marker policy'];

/** Requests of a page that the site's service worker answers, with what the user gave in them. */
const LEAKS: Readonly<Record<string, Leak>> = {
  // Not a GET: the service worker leaves it to the browser.
  body: { reports: PROXY, send: ({ address, marker }) => fetch(address, { method: 'POST', body: marker }).then(() => undefined, () => undefined) },
  // A GET of a file that no kept release has: the service worker asks the site for it itself.
  path: { reports: PROXY, send: ({ address, marker }) => fetch(`${address}${marker}`).then(() => undefined, () => undefined) },
  header: { reports: PROXY, send: ({ address, marker }) => fetch(address, { headers: { 'X-Note': marker } }).then(() => undefined, () => undefined) },
  // Stopped by the policy of the page, which the service worker answers from the kept release when it can.
  'stopped-fetch': { reports: POLICY, send: ({ address, marker }) => fetch(`https://example.org${address}?${marker}`).then(() => undefined, () => undefined) },
  // Each check alone. The site's list of its newest release is always asked of the site.
  unmarked: { reports: ['allow-list proxy'], send: ({ address }) => fetch(address, { method: 'POST' }).then(() => undefined, () => undefined) },
  language: {
    reports: ['marker proxy'],
    names: /in the header accept-language/i,
    send: ({ marker }) => fetch('/release.json', { headers: { 'Accept-Language': marker } }).then(() => undefined, () => undefined),
  },
};

/** The reports of one kind of leak among `problems`, each `<check> <source>`. */
const reported = (problems: readonly Problem[], address: string, names?: RegExp): string[] =>
  problems.filter(({ what }) => (names === undefined ? what.includes(address) : names.test(what))).map(({ check, seenBy }) => `${check} ${seenBy}`);

/** The reports of `leaks` that have not come within 30 s, each `<kind>: <report>`, and those that came, about anything. */
async function missing(net: { take(): Problem[] }, leaks: Readonly<Record<string, Leak>>, prefix: string): Promise<Problem[]> {
  const problems: Problem[] = [];
  await expect
    .poll(
      () => {
        problems.push(...net.take());
        return Object.entries(leaks).flatMap(([kind, { reports, names }]) =>
          reports
            .filter((report) => !reported(problems, `/leak/${prefix}-${kind}/`, names).some((text) => text.startsWith(report)))
            .map((report) => `${prefix}-${kind}: ${report}`),
        );
      },
      { message: 'the reports that did not come', timeout: 30_000 },
    )
    .toEqual([]);
  return problems;
}

/** Sends each of LEAKS from `page`, each given the address `/leak/<prefix>-<kind>/` once the one before has its answer, and waits for their reports. */
async function sendAll(page: Page, net: { take(): Problem[] }, prefix: string): Promise<void> {
  for (const [kind, { send }] of Object.entries(LEAKS)) await page.evaluate(send, { address: `/leak/${prefix}-${kind}/`, marker: MARKER.word });
  const problems = await missing(net, LEAKS, prefix);
  expect(reported(problems, `/leak/${prefix}-unmarked/`).filter((report) => report.startsWith('marker'))).toEqual([]);
}

test("control: each check reports a leak of the new service worker, and of a page that the site's service worker answers, with the site up or down", async ({
  page,
  context,
  site,
  leaky,
  net,
}) => {
  await keep(page);
  expect(net.take()).toEqual([]);
  await sendAll(page, net, 'up');

  site.dist = leaky;
  await openAgain(page);
  await offered(page);
  expect(await workers(page, true)).toEqual({ active: true, waiting: true });
  const problems: Problem[] = [];
  await expect
    .poll(
      () => {
        problems.push(...net.take());
        return PROXY.filter((report) => !reported(problems, INSTALLED).some((text) => text.startsWith(report)));
      },
      { message: 'the reports of the new service worker that did not come', timeout: 30_000 },
    )
    .toEqual([]);
  // The update itself made no other.
  expect(problems.filter(({ what }) => !what.includes(INSTALLED))).toEqual([]);

  await site.stop();
  await openAgain(page);
  await sendAll(page, net, 'down');

  // What a second source still says of these requests is not a problem that the test left unread.
  await context.close();
  net.take();
});

// The body swallows its own failures: the only one that `test.fail` can meet is that of the end of `net`, after the context
// on disk has closed.
test.fail('control: a test that ends with an unread leak of the new service worker fails', async ({ page, site, leaky }) => {
  const route = async (): Promise<void> => {
    await keep(page);
    site.dist = leaky;
    await openAgain(page);
    await offered(page);
    expect(await workers(page, true)).toEqual({ active: true, waiting: true });
  };
  await route().catch((error: unknown) => console.warn(error));
});
