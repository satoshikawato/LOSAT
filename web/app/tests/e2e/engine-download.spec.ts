// The download of the engine's files while it is slow, stands still, breaks, gets no answer or is refused (line WPUB, WPUB-DLSTALL).
// Before, a file that stopped coming left the form at "Loading the engine…" and a run at "Preparing" without end, and nothing
// said how much of the 18.5 MB had come. The site is the test's own server (support/site.ts): Playwright's `route` gives an
// answer whole, so it cannot stop one in the middle. What the server does next is decided by its requests or by the test
// (`release`), so that a slow page sees what a fast one does.
import { readdirSync, readFileSync } from 'node:fs';
import { join } from 'node:path';
import { expect, type Page } from '@playwright/test';
import { DOWNLOAD_STALL_MS, RETRY_MS } from '../../../packages/losat/src/infra/reactor/download';
import { ENTRY_FOLDER } from '../../src/domain/release';
import { DATA_START_LIMIT_MS } from '../../src/infra/data-worker/gateway';
import { formatBytes } from '../../src/ui/format';
import { ENGINE, NO_ENGINE_REASON } from './support/engine';
import { described, openToolTab, paste, runMessage, submit, waitStatus, type DescribedPanel, type ToolTabName } from './support/search';
import { DeployedSite, DIST, releaseIn } from './support/site';
import { test as base } from './support/test';

const QUERY = '>q1\nACGTACGTACGTAGCTAGCTAGCATCGATCGACTAGCTAGCATCGACTAGC\n';
const SUBJECT = '>s1\nACGTACGTACGTAGCTAGCTAGCATCGATCGACTAGCTAGCATCGACTAGC\n';

/** The limit of the tests that wait for its end (`shortLimit`), and the longest pause before a request in them. */
const LIMIT_MS = 4000;
const PAUSE_MS = 500;
/**
 * In the workers that download, the timer of the limit is LIMIT_MS and a pause (what is left of one of RETRY_MS since the
 * request before it began) at most PAUSE_MS, by a line that the server puts before their scripts: the page's clock
 * (`page.clock`) does not reach a worker. No other timer of theirs is longer than a second. If the line had no effect, the
 * error would come after 90 s, and the tests would end at their time limit.
 */
const SHORT_LIMIT = `{ const set = self.setTimeout; self.setTimeout = (work, ms, ...rest) => set(work, ms === ${DOWNLOAD_STALL_MS} ? ${LIMIT_MS} : ms > 1000 && ms <= ${Math.max(...RETRY_MS)} ? ${PAUSE_MS} : ms, ...rest); }\n`;
const shortLimit = (site: DeployedSite) => {
  site.before = (path) => (/^\/assets\/(?:data|module-loader)-worker-[^/]*\.js$/.test(path) ? SHORT_LIMIT : undefined);
};

const test = base.extend<{ site: DeployedSite }>({
  site: async ({}, use) => {
    const site = new DeployedSite(DIST);
    await site.start();
    await use(site);
    await site.stop();
  },
});
test.skip(ENGINE === undefined, NO_ENGINE_REASON);
test.setTimeout(90_000);

const engineFile = (module: 'serial' | 'threads') => {
  const path = `/${ENGINE![module].path}`;
  return { path, size: readFileSync(join(DIST, path)).length };
};
const form = (page: Page) => page.getByTestId('engine-loading');
const words = (came: string) => `Downloading the engine: ${came}`;
/** The words of a download of `size` bytes whose first half came. */
const half = (size: number) => words(`${formatBytes(Math.floor(size / 2))} of ${formatBytes(size)}`);
/** `text`, whether or not the rest was asked again by the time that the test looks. */
const orAskedAgain = (text: string) => new RegExp(`^${text.replaceAll('.', String.raw`\.`)}(?:, asked again)?$`);
const failed = (path: string) => `LOSAT could not download its engine file ${path} (no data for ${DOWNLOAD_STALL_MS / 1000} seconds). Reload the page.`;
const requests = (site: DeployedSite, path: string) => site.asked.filter((asked) => asked === path).length;

test('the form and a run say how much of the engine came; a download that stops is asked again and ends', async ({ page, site }) => {
  shortLimit(site);
  const serial = engineFile('serial');
  const threads = engineFile('threads');
  site.stalledOnce.add(serial.path);
  // Its download starts before the run. Each request brings half of what is missing, so none of them ends it.
  site.stalled.add(threads.path);
  await page.goto(`${site.origin}/`);
  await expect(form(page)).toHaveText(orAskedAgain(half(serial.size)), { timeout: 20_000 });
  // The next requests are not answered, and the page says that it asked.
  await expect(form(page)).toHaveText(`${half(serial.size)}, asked again`, { timeout: 20_000 });
  site.release(serial.path);
  await described(page, 'search-panel', 'ready');
  await expect(form(page)).toHaveCount(0);
  // Only the rest, from the last byte that came.
  expect(site.ranges).toContainEqual({ path: serial.path, range: `bytes=${Math.floor(serial.size / 2) - 1}-` });

  await paste(page, 'query', QUERY);
  await paste(page, 'subject', SUBJECT);
  await page.getByTestId('threads').selectOption('2');
  await submit(page);
  await expect(page.getByTestId('run-status-download')).toHaveText(new RegExp(`^${words(String.raw`[\d.]+\sMB of [\d.]+\sMB`)}(?:, asked again)?$`), { timeout: 20_000 });
  // On a narrow screen the words stand under Cancel, which stays on the row of the phase.
  const wide = page.viewportSize()!;
  await page.setViewportSize({ width: 390, height: 844 });
  const box = async (id: string) => (await page.getByTestId(id).boundingBox())!;
  await expect(async () => {
    const [phase, cancel, came] = [await box('run-status-phase'), await box('run-status-cancel'), await box('run-status-download')];
    expect(cancel.y).toBeLessThan(phase.y + phase.height);
    expect(came.y).toBeGreaterThanOrEqual(cancel.y + cancel.height);
  }).toPass({ timeout: 20_000 });
  await page.setViewportSize(wide);
  site.release(threads.path);
  await waitStatus(page, 1, 'completed');
});

test('an engine file that never comes ends with its name and the remedy, and the next press says what comes then', async ({ page, site }) => {
  shortLimit(site);
  const serial = engineFile('serial');
  site.silent.add(serial.path);
  await page.goto(`${site.origin}/`);
  await expect(form(page)).toHaveText(orAskedAgain(words('no data yet')), { timeout: 20_000 });
  // Read while the page still waits: what the form asks for them waits for the same download.
  await page.getByTestId('query-input').fill(QUERY);
  await page.getByTestId('subject-input').fill(SUBJECT);
  await expect(form(page)).toHaveText(words('no data yet, asked again'), { timeout: 20_000 });
  await expect(page.getByTestId('losat-unavailable')).toHaveText(failed(serial.path), { timeout: 30_000 });
  await expect(form(page)).toHaveCount(0);
  expect(requests(site, serial.path)).toBe(3);

  site.silent.delete(serial.path);
  site.stalledOnce.add(serial.path);
  await page.getByTestId('run-losat').click();
  await expect(form(page)).toHaveText(orAskedAgain(half(serial.size)), { timeout: 20_000 });
  site.release(serial.path);
  await waitStatus(page, 1, 'completed');
  await expect(page.getByTestId('losat-unavailable')).toHaveCount(0);
});

test('an engine file that was missing for a moment is asked again at the next press, past the browser cache', async ({ page, site }) => {
  // The site gives a 404 under /engine/ with the `immutable` of public/_headers, as losat.app does: the browser keeps it.
  const serial = engineFile('serial');
  site.instead.set(serial.path, undefined);
  await page.goto(`${site.origin}/`);
  await expect(page.getByTestId('losat-unavailable')).toHaveText(`LOSAT could not download its engine file ${serial.path} (HTTP 404). Reload the page.`, { timeout: 20_000 });
  // Until the reads of the texts have ended, refused too: the press would share the failure of one that still runs.
  await paste(page, 'query', QUERY);
  await paste(page, 'subject', SUBJECT);
  site.instead.delete(serial.path);
  await page.getByTestId('run-losat').click();
  await waitStatus(page, 1, 'completed');
  await expect(page.getByTestId('losat-unavailable')).toHaveCount(0);
});

// Before, a browser kept the "not found" of these two as it keeps the files themselves (public/_headers), and the page stayed
// empty or without its styles at every later visit (Chromium): no code of LOSAT runs then that could ask past it.
for (const [name, extension] of [['script', '.js'], ['style sheet', '.css']] as const) {
  test(`a page whose ${name} was missing for a moment is whole at the next visit`, async ({ page, site }) => {
    const [path, ...others] = releaseIn(DIST).files.map((file) => file.path).filter((path) => path.startsWith(ENTRY_FOLDER) && path.endsWith(extension));
    expect(others).toEqual([]);
    const whole = (on: Page) =>
      on.evaluate(() => ({ app: document.querySelector('#app')!.childElementCount > 0, styles: getComputedStyle(document.body).fontFamily.includes('Inter') }));
    site.instead.set(path!, undefined);
    await page.goto(`${site.origin}/`);
    expect(await whole(page)).toEqual({ app: extension !== '.js', styles: extension !== '.css' });
    site.instead.delete(path!);
    const other = await page.context().newPage();
    await other.goto(`${site.origin}/`);
    await page.reload();
    for (const on of [other, page]) {
      await expect(on.getByTestId('run-losat')).toBeVisible();
      expect(await whole(on)).toEqual({ app: true, styles: true });
    }
  });
}

// What loads later is kept for good, and so is its "not found" in Chromium: "Reload the page" did not help before
// (src/infra/browser/lost-parts.ts). Here the file is still missing when the page asks for it again.
for (const [name, sentence] of [
  ['ResultsPanel', 'The Results tab could not be loaded. Reload the page.'],
  ['data-worker', 'LOSAT could not start the part that keeps the results. Reload the page.'],
] as const) {
  test(`after a reload the page has the part that was missing for a moment (${name})`, async ({ page, site, browserName }) => {
    const path = `/assets/${readdirSync(join(DIST, 'assets')).find((file) => file.startsWith(`${name}-`) && file.endsWith('.js'))!}`;
    site.instead.set(path, undefined);
    await page.goto(`${site.origin}/`);
    await expect(page.getByTestId('losat-unavailable')).toHaveText(sentence);
    // Firefox and WebKit keep no "not found", and WebKit does not tell the page of a script that did not load: a reload is enough.
    if (browserName === 'chromium') await expect.poll(() => page.evaluate(() => window.name)).toContain(path);
    const before = site.asked.filter((asked) => asked === path).length;
    // The load itself and the one question after it; Chromium answers a second load of the file from its cache.
    if (browserName === 'chromium') expect(before).toBe(2);
    site.instead.delete(path);
    await page.reload();
    await paste(page, 'query', QUERY);
    await paste(page, 'subject', SUBJECT);
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await page.getByTestId('tab-results').click();
    await expect(page.getByTestId('losat-unavailable')).toHaveCount(0);
    expect(await page.evaluate(() => window.name)).toBe('');
    if (browserName === 'chromium') expect(site.asked.filter((asked) => asked === path)).toHaveLength(before + 1);
  });
}

test('where all parts load, the page asks for each once', async ({ page, site }) => {
  await page.goto(`${site.origin}/`);
  await paste(page, 'query', QUERY);
  await paste(page, 'subject', SUBJECT);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await page.getByTestId('tab-results').click();
  const parts = site.asked.filter((path) => path.startsWith('/assets/'));
  expect(parts.length).toBeGreaterThan(5);
  expect(parts.filter((path, i) => parts.indexOf(path) !== i)).toEqual([]);
});

test('a search whose module loader gets no script fails at the limit', async ({ page, site }) => {
  // The page itself starts this worker.
  await page.addInitScript(SHORT_LIMIT);
  const script = `/assets/${readdirSync(join(DIST, 'assets')).find((file) => /^module-loader-worker-.*\.js$/.test(file))!}`;
  site.silent.add(script);
  await page.goto(`${site.origin}/`);
  await described(page, 'search-panel', 'ready');
  await paste(page, 'query', QUERY);
  await paste(page, 'subject', SUBJECT);
  await submit(page);
  await waitStatus(page, 1, 'failed');
  expect(requests(site, script)).toBe(1);
});

test('a search whose Engine worker gets no script fails at the limit; in WebKit the next one is seen to run once the script comes', async ({ page, site, browserName }) => {
  await page.addInitScript(SHORT_LIMIT);
  const script = `/assets/${readdirSync(join(DIST, 'assets')).find((file) => /^engine-worker-.*\.js$/.test(file))!}`;
  site.silent.add(script);
  await page.goto(`${site.origin}/`);
  await described(page, 'search-panel', 'ready');
  await paste(page, 'query', QUERY);
  await paste(page, 'subject', SUBJECT);
  await submit(page);
  await waitStatus(page, 1, 'failed');
  expect(await runMessage(page, 1)).toBe('Run 1 failed: LOSAT could not start the part that runs searches. Reload the page. It keeps no outputs.');
  // Chromium and Firefox hold the next request for the script back for 20 s, longer than the limit here (worker-start.ts).
  if (browserName !== 'webkit') return;
  site.release(script);
  await page.getByTestId('tab-search').click();
  await submit(page);
  await waitStatus(page, 2, 'completed');
});

test('the page says that the part that keeps the results could not start when its script does not come', async ({ page, site }) => {
  await page.addInitScript(SHORT_LIMIT.replace(`${DOWNLOAD_STALL_MS}`, `${DATA_START_LIMIT_MS}`));
  site.silent.add(`/assets/${readdirSync(join(DIST, 'assets')).find((file) => /^data-worker-.*\.js$/.test(file))!}`);
  // Firefox gives no `load` while the request for the script is open.
  await page.goto(`${site.origin}/`, { waitUntil: 'commit' });
  await expect(page.getByTestId('losat-unavailable')).toHaveText('LOSAT could not start the part that keeps the results. Reload the page.', { timeout: 20_000 });
});

const TOOLS: ReadonlyArray<readonly [ToolTabName, DescribedPanel]> = [
  ['windowmasker', 'wm-panel'],
  ['masking', 'ms-panel'],
  ['makeblastdb', 'mk-panel'],
  ['blast-formatter', 'bf-panel'],
];

test('each tool tab says how much of the engine came', async ({ page, site }) => {
  // The limit as it is: the page shows one half for two minutes, and the server sends the rest when all tabs were read.
  const serial = engineFile('serial');
  site.stalledOnce.add(serial.path);
  await page.goto(`${site.origin}/`);
  for (const [tab, panel] of TOOLS) {
    await openToolTab(page, tab);
    await expect(page.getByTestId(panel).getByTestId('engine-loading'), tab).toHaveText(orAskedAgain(half(serial.size)), { timeout: 20_000 });
    // The other panels stay in the page, hidden, and say nothing.
    await expect(form(page)).toHaveCount(1);
  }
  site.release(serial.path);
  for (const [tab, panel] of TOOLS) {
    await openToolTab(page, tab);
    await described(page, panel, 'ready');
    await expect(form(page)).toHaveCount(0);
  }
});

test('Run LOSAT on the makeblastdb tab waits for one download that fails, and says so', async ({ page, site }) => {
  shortLimit(site);
  const serial = engineFile('serial');
  site.silent.add(serial.path);
  await page.goto(`${site.origin}/`);
  await openToolTab(page, 'makeblastdb');
  const line = page.getByTestId('mk-panel').getByTestId('engine-loading');
  await expect(line).toHaveText(words('no data yet, asked again'), { timeout: 20_000 });
  await expect(page.getByTestId('losat-unavailable')).toHaveText(failed(serial.path), { timeout: 30_000 });
  await expect(line).toHaveCount(0);
  // One failed download is three requests, whichever worker asks.
  expect(requests(site, serial.path)).toBe(3);
  await page.getByTestId('mk-run-losat').click();
  await expect(line).toHaveText(orAskedAgain(words('no data yet')), { timeout: 20_000 });
  await expect(page.getByTestId('mk-message')).toHaveText(failed(serial.path), { timeout: 40_000 });
  await expect(line).toHaveCount(0);
  expect(requests(site, serial.path)).toBe(6);
});

test('a server that is gone for three seconds in the middle of the engine file does not end the download', async ({ page, site }) => {
  // The limit and the pauses as they are: the requests that find no server are 2 and 8 seconds apart.
  const serial = engineFile('serial');
  site.stalled.add(serial.path);
  await page.goto(`${site.origin}/`);
  // The half has come before the connection breaks: a browser drops what it had not handed on by then. The page has its own
  // files by now.
  await expect(form(page)).toHaveText(half(serial.size), { timeout: 20_000 });
  // The server that is back holds the rest until the words have been read: they go with the first byte of it.
  site.silent.add(serial.path);
  await site.goneFor(3000);
  await expect(form(page)).toHaveText(`${half(serial.size)}, asked again`, { timeout: 20_000 });
  site.release(serial.path);
  await described(page, 'search-panel', 'ready');
  await expect(page.getByTestId('losat-unavailable')).toHaveCount(0);
  expect(site.ranges).toContainEqual({ path: serial.path, range: `bytes=${Math.floor(serial.size / 2) - 1}-` });
});
