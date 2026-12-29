// REQ-19: "Test this browser" in the footer, the self-test's screen (ui/SelfTestPanel.vue), and "Getting started" in the
// header, the shortest tutorial (ui/GettingStarted.vue). What the self-test runs and compares: tests/unit/self-test.test.ts
// and self-test-engine.test.ts; here a whole one runs in each browser, on the engine that the site serves.
import { readFileSync } from 'node:fs';
import { expect, type Locator, type Page } from '@playwright/test';
import { adviceSentence, problemSentence } from '../../src/application/self-test-words';
import { FAKE_ENGINE } from '../../src/application/self-test-run';
import { TUTORIAL_STEPS, TUTORIAL_TITLE, stepParts } from '../../src/application/tutorial-words';
import { programById, PROGRAMS } from '../../src/domain/programs';
import type { Release } from '../../src/domain/release';
import { NCBI_BLAST_VERSION, SMALL_EXAMPLE_DIGESTS } from '../../src/domain/small-example-digests';
import { axeViolations } from './support/axe';
import { BUILD_HAS_ENGINE } from './support/browser';
import { fakeEngineOnly } from './support/fake-engine';
import { focused, forget, listen, told } from './support/live';
import { E2E_ORIGIN } from './support/origin';
import { reportProcessors } from './support/processors';
import { chooseRun, openFiles, openSearch, program, fasta, paste, settled, submit, waitStatus } from './support/search';
import { test as base } from './support/test';

const test = base.extend<{ processors: number }>({
  /** The processors that the page reports. On 4 a large search uses 2 threads, so the self-test runs every mode on 2 and on 1: 12 searches. */
  processors: [4, { option: true }],
  page: async ({ page, processors }, use) => {
    await reportProcessors(page, processors);
    await use(page);
  },
});

const NCBI = `NCBI BLAST+ ${NCBI_BLAST_VERSION}`;
const ALL_SAME = `All 12 searches gave the outputs of ${NCBI}.`;
const IN_USE = problemSentence('in-use', { resultsHeld: false, candidatesHeld: false });
/** A whole self-test, on a CI machine whose other browser searches too. */
const WHOLE = 120_000;

const panel = (page: Page): Locator => page.getByTestId('self-test-panel');
const rows = (page: Page): Locator => page.getByTestId('self-test-cases').locator('tbody tr');
/** The threads of every search, in the order of the rows. */
const threads = (page: Page): Promise<string[]> => rows(page).locator('td:nth-of-type(1)').allTextContents();
const sameRows = (page: Page): Locator => page.getByTestId('self-test-cases').locator('tr[data-outcome="same"]');
const ended = (page: Page) => expect(panel(page)).toHaveAttribute('data-status', 'finished', { timeout: WHOLE });
async function openSelfTest(page: Page): Promise<void> {
  await page.getByTestId('self-test').click();
  await expect(panel(page).getByRole('heading')).toBeFocused();
  // It opens at the end of the page, and all of it comes into view, from the heading to Start.
  await expect(panel(page).getByRole('heading')).toBeInViewport({ ratio: 1 });
  await expect(page.getByTestId('self-test-start')).toBeInViewport({ ratio: 1 });
}

/** A phone's window: Start stands at its lower edge when the self-test opens. */
const PHONE = { width: 390, height: 844 };

/** Lets the self-test compare the outputs of its first `cases` searches, and holds the next until `letGo`. */
async function holdAfter(page: Page, cases: number): Promise<void> {
  await page.addInitScript((digests) => {
    const digest = SubtleCrypto.prototype.digest;
    let left = digests;
    const held = new Promise<void>((resolve) => Object.assign(window, { letGo: resolve }));
    SubtleCrypto.prototype.digest = async function (...args) {
      if (--left < 0) await held;
      return digest.apply(this, args);
    };
  }, 3 * cases);
}
const letGo = (page: Page): Promise<void> => page.evaluate(() => (window as unknown as { letGo: () => void }).letGo());

/** A search of the page's own, whose results a reload loses. */
async function searchOnce(page: Page): Promise<void> {
  for (const role of ['query', 'subject'] as const) await paste(page, role, '>s\nATGCGTACCTGATTCGAACGGTCATTGCCAAGTTCGGATCACGTTAGCTA\n');
  await submit(page);
  await waitStatus(page, 1, 'completed');
}

/** The first lines of the text for a report: the version and the release that the footer shows, and the browser. */
async function reportHead(page: Page): Promise<string> {
  const { version, id } = (await (await page.request.get('/release.json')).json()) as Release;
  await expect(page.getByTestId('release')).toContainText(`LOSAT ${version} (${id.slice(0, 8)})`);
  return `LOSAT ${version}, release ${id}\n${await page.evaluate(() => navigator.userAgent)}\n`;
}

/** axe's violations on the page and what is wider than it. */
async function expectClean(page: Page): Promise<void> {
  expect(await axeViolations(page, ['body'], ['[data-testid="fake-engine-banner"]'])).toEqual([]);
  expect(await page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth)).toBeLessThanOrEqual(0);
}

test.describe('the self-test on the engine', () => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine searches nothing: the engine build runs these tests');
  test.setTimeout(240_000);

  test('opens and runs from the keyboard, gives the outputs of NCBI BLAST+ in every mode, sends nothing and leaves no run', async ({ page }) => {
    const away: string[] = [];
    page.on('request', (request) => {
      if (/^https?:/.test(request.url()) && !request.url().startsWith(E2E_ORIGIN)) away.push(request.url());
    });
    await listen(page);
    await openSearch(page);
    const button = page.getByRole('contentinfo').getByRole('button', { name: 'Test this browser' });
    await button.focus();
    await page.keyboard.press('Enter');
    await expect(page.getByRole('region', { name: 'Test this browser' }).getByRole('heading')).toBeFocused();
    await expect(button).toHaveAttribute('aria-expanded', 'true');
    // What it does is said before it starts.
    await expect(panel(page)).toContainText(`compares outfmt 0, 6 and 7 with the outputs of ${NCBI}. It takes some seconds and sends nothing.`);
    await expect(panel(page)).toContainText('LOSAT states its own version');
    await expect(rows(page)).toHaveCount(0);
    await forget(page);
    await page.getByTestId('self-test-start').focus();
    await page.keyboard.press('Enter');
    await expect(rows(page)).toHaveCount(12);
    expect(await threads(page)).toEqual(PROGRAMS.flatMap(() => ['2', '1']));
    await ended(page);
    await expect(page.getByTestId('self-test-summary')).toHaveText(ALL_SAME);
    await expect(sameRows(page)).toHaveCount(12);
    const modes = await rows(page).getByRole('rowheader').allTextContents();
    // Every mode twice, on many threads and on one; the modes come in the order of the examples' sets.
    expect(modes.toSorted()).toEqual(PROGRAMS.flatMap(({ id }) => [programById(id).label, programById(id).label]).toSorted());
    await expect(page.getByTestId('self-test-advice')).toHaveCount(0);
    // Told once each: the start and the end.
    await expect.poll(() => told(page)).toEqual(['The self-test started: 12 searches.', ALL_SAME]);
    await expect(page.getByTestId('self-test-start')).toBeFocused();
    expect(away).toEqual([]);
    await page.getByTestId('self-test-close').press('Enter');
    await expect(panel(page)).toBeHidden();
    await expect(button).toBeFocused();
    await expect(button).toHaveAttribute('aria-expanded', 'false');
    await page.getByTestId('tab-results').click();
    await expect(page.getByTestId('run-1-option')).toHaveCount(0);
  });

  test('Cancel ends it and gives the focus back to Start; it can be started again', async ({ page }) => {
    await holdAfter(page, 2);
    await listen(page);
    await openSearch(page);
    await openSelfTest(page);
    await page.getByTestId('self-test-start').click();
    await expect(sameRows(page)).toHaveCount(2, { timeout: WHOLE });
    await expect(page.getByTestId('self-test-summary')).toHaveText('2 of 12 searches done.');
    await forget(page);
    await page.getByTestId('self-test-cancel').focus();
    await page.keyboard.press('Enter');
    await ended(page);
    const summary = `The self-test was cancelled after 2 of 12 searches. All 2 searches gave the outputs of ${NCBI}.`;
    await expect(page.getByTestId('self-test-summary')).toHaveText(summary);
    await expect(page.getByTestId('self-test-cases').locator('tr[data-outcome="cancelled"]')).toHaveCount(10);
    await expect(page.getByTestId('self-test-start')).toBeFocused();
    await expect.poll(() => told(page)).toEqual([summary]);
    // Started again and closed, it does not hold the engine unseen.
    await page.getByTestId('self-test-start').click();
    await expect(page.getByTestId('self-test-cases').locator('tr[data-outcome="running"]')).toHaveCount(1);
    await page.getByTestId('self-test-close').click();
    await expect(panel(page)).toHaveAttribute('data-status', 'finished');
    await expect(page.getByTestId('self-test')).toBeFocused();
    await letGo(page);
    await openSelfTest(page);
    await expect(page.getByTestId('self-test-summary')).toHaveText('The self-test was cancelled after 0 of 12 searches.');
    await page.getByTestId('self-test-start').click();
    await ended(page);
    await expect(page.getByTestId('self-test-summary')).toHaveText(ALL_SAME);
  });

  test.describe('on a device with three processors', () => {
    test.use({ processors: 3 });

    test('it runs every mode once, on the one thread that a large search uses there too', async ({ page }) => {
      await listen(page);
      await openSearch(page);
      await openSelfTest(page);
      await forget(page);
      await page.getByTestId('self-test-start').click();
      await expect(rows(page)).toHaveCount(6);
      expect(await threads(page)).toEqual(PROGRAMS.map(() => '1'));
      await ended(page);
      await expect(sameRows(page)).toHaveCount(6);
      const modes = await rows(page).getByRole('rowheader').allTextContents();
      expect(modes.toSorted()).toEqual(PROGRAMS.map(({ id }) => programById(id).label).toSorted());
      const summary = `All 6 searches gave the outputs of ${NCBI}.`;
      await expect(page.getByTestId('self-test-summary')).toHaveText(summary);
      await expect.poll(() => told(page)).toEqual(['The self-test started: 6 searches.', summary]);
    });
  });

  test('while it runs, Cancel and how far it is are in the window of a phone', async ({ page }) => {
    await holdAfter(page, 0);
    await page.setViewportSize(PHONE);
    await openSearch(page);
    await openSelfTest(page);
    await page.getByTestId('self-test-start').click();
    await expect(page.getByTestId('self-test-summary')).toHaveText('0 of 12 searches done.');
    for (const id of ['self-test-start', 'self-test-cancel', 'self-test-summary']) await expect(page.getByTestId(id)).toBeInViewport({ ratio: 1 });
  });

  test('a search asked for meanwhile says what it waits for, and runs when the self-test has ended', async ({ page }) => {
    await holdAfter(page, 0);
    await openSearch(page);
    await paste(page, 'query', '>q1\nACGTTGCAAGGCTTACGATCGATTGCA\n');
    await paste(page, 'subject', '>s1\nACGTTGCAAGGCTTACGATCGATTGCA\n');
    await openSelfTest(page);
    await page.getByTestId('self-test-start').click();
    await expect(page.getByTestId('self-test-cases').locator('tr[data-outcome="running"]')).toHaveCount(1);
    await submit(page);
    await expect(page.getByTestId('run-status-phase')).toHaveText('Waiting for the self-test');
    await letGo(page);
    await ended(page);
    await expect(page.getByTestId('self-test-summary')).toHaveText(ALL_SAME);
    await waitStatus(page, 1, 'completed');
  });

  test('an output of a run asked for meanwhile says what it waits for, and is made when the self-test has ended', async ({ page }) => {
    await holdAfter(page, 0);
    await openSearch(page);
    await searchOnce(page);
    await openSelfTest(page);
    await page.getByTestId('self-test-start').click();
    await expect(page.getByTestId('self-test-cases').locator('tr[data-outcome="running"]')).toHaveCount(1);
    await chooseRun(page, 1);
    await page.getByTestId('results-view-outputs').click();
    // The run did not write this one: Download makes it from the search's archive.
    await page.getByTestId('output-format').selectOption('5');
    const download = page.waitForEvent('download', { timeout: WHOLE });
    await page.getByTestId('export-output').click();
    await expect(page.getByTestId('format-progress-phase')).toHaveText('Waiting for the self-test');
    await page.getByTestId('self-test-cancel').click();
    expect(readFileSync(await (await download).path(), 'utf8')).toMatch(/^<\?xml version="1\.0"[^]*<BlastOutput>/);
    await expect(page.getByTestId('format-progress')).toHaveCount(0);
  });

  test('Make database pressed meanwhile says that it waits for the self-test, and makes the database when the self-test has ended', async ({ page }) => {
    await holdAfter(page, 0);
    await openSearch(page);
    await paste(page, 'subject', '>s1\nACGTTGCAAGGCTTACGATCGATTGCA\n');
    await openSelfTest(page);
    await page.getByTestId('self-test-start').click();
    await expect(page.getByTestId('self-test-cases').locator('tr[data-outcome="running"]')).toHaveCount(1);
    await page.getByTestId('subject-source-0-make-db-button').click();
    await expect(page.getByTestId('subject-source-0-make-db-status')).toHaveText('Waiting for the self-test…');
    await page.getByTestId('self-test-cancel').click();
    await expect(page.getByTestId('subject-source-database')).toBeChecked({ timeout: WHOLE });
    await expect(page.getByTestId('subject-db-selected')).toContainText('run1/');
  });

  test('does not start while a search runs, says why, and keeps what it showed', async ({ page }) => {
    await holdAfter(page, 1);
    await listen(page);
    await openSearch(page);
    await openSelfTest(page);
    await page.getByTestId('self-test-start').click();
    await expect(sameRows(page)).toHaveCount(1, { timeout: WHOLE });
    await page.getByTestId('self-test-cancel').click();
    await ended(page);
    await letGo(page);
    await program(page, 'blastp');
    for (const role of ['query', 'subject'] as const) await openFiles(page, role, [{ name: 'NZ_CP006932.faa', text: fasta('NZ_CP006932.faa') }]);
    await submit(page);
    await expect(page.getByTestId('run-1-option')).toHaveAttribute('data-status', 'running', { timeout: 60_000 });
    await forget(page);
    await page.getByTestId('self-test-start').click();
    await expect(page.getByTestId('self-test-problem')).toHaveText(IN_USE);
    await expect.poll(() => told(page, 'alert')).toEqual([IN_USE]);
    await expect(sameRows(page)).toHaveCount(1);
    // Pressed again, it says it again.
    await page.getByTestId('self-test-start').click();
    await expect.poll(() => told(page, 'alert')).toEqual([IN_USE, IN_USE]);
    await page.getByTestId('run-status-cancel').click();
    await waitStatus(page, 1, 'cancelled');
    await page.getByTestId('self-test-start').click();
    await expect(page.getByTestId('self-test-problem')).toHaveCount(0);
    await ended(page);
    await expect(page.getByTestId('self-test-summary')).toHaveText(ALL_SAME);
  });

  for (const width of [1280, 390]) {
    test(`an output that differs is named, with what to do and the text of a report, at ${width} px`, async ({ page }) => {
      // The site's table of digests with another SHA-256 for one output.
      const expected = SMALL_EXAMPLE_DIGESTS.tblastn.sha256[6];
      const other = 'f'.repeat(64);
      await page.route('**/assets/small-example-digests-*.js', async (route) => {
        const response = await route.fetch();
        const table = await response.text();
        expect(table).toContain(expected);
        await route.fulfill({ response, body: table.replace(expected, other) });
      });
      await page.setViewportSize({ width, height: 900 });
      await openSearch(page);
      await searchOnce(page);
      await openSelfTest(page);
      await page.getByTestId('self-test-start').click();
      await ended(page);
      await expect(page.getByTestId('self-test-summary')).toHaveText(`10 of 12 searches gave the outputs of ${NCBI}; 2 gave other outputs.`);
      const different = page.getByTestId('self-test-cases').locator('tr[data-outcome="different"]');
      await expect(different.getByRole('rowheader')).toHaveText(['TBLASTN', 'TBLASTN']);
      await expect(different.getByRole('cell').last()).toHaveText('Differs from NCBI BLAST+ in outfmt 6');
      const advice = page.getByTestId('self-test-advice');
      await expect(advice).toContainText(`${adviceSentence(true, { resultsHeld: true, candidatesHeld: false })} If it ends the same way, use another browser`);
      await expect(advice.getByRole('link')).toHaveAttribute('href', 'https://github.com/satoshikawato/LOSAT/issues');
      const report = page.getByTestId('self-test-report');
      expect((await report.textContent())?.startsWith(await reportHead(page))).toBe(true);
      await expect(report).toContainText('TBLASTN, threads: 1, ');
      await expect(report).toContainText(`outfmt 6: SHA-256 ${expected} expected: ${other}`);
      await expectClean(page);
    });
  }

  test('searches that fail are counted, and the text of a report names the release', async ({ page }) => {
    await page.context().route('**/assets/engine-worker-*.js', (route) => route.abort());
    await openSearch(page);
    await openSelfTest(page);
    await page.getByTestId('self-test-start').click();
    await ended(page);
    await expect(page.getByTestId('self-test-summary')).toHaveText(`0 of 12 searches gave the outputs of ${NCBI}; 12 failed.`);
    await expect(page.getByTestId('self-test-advice')).toContainText(`${adviceSentence(false, { resultsHeld: false, candidatesHeld: false })} If it ends the same way, use another browser`);
    const report = (await page.getByTestId('self-test-report').textContent()) ?? '';
    const head = await reportHead(page);
    expect(report.slice(0, head.length)).toBe(head);
    expect(report.slice(head.length).split('\n')).toHaveLength(12);
  });
});

test('a build without the engine says that the self-test cannot run', fakeEngineOnly('only a build without the engine says so'), async ({ page }) => {
  await listen(page);
  await openSearch(page);
  await openSelfTest(page);
  await forget(page);
  await page.getByTestId('self-test-start').click();
  await expect(page.getByTestId('self-test-summary')).toHaveText(FAKE_ENGINE);
  await expect(page.getByTestId('self-test-cases')).toHaveCount(0);
  await expect.poll(() => told(page)).toEqual([FAKE_ENGINE]);
  await expectClean(page);
});

test('a self-test that could not start says why in the window of a phone', async ({ page }) => {
  await page.route('**/assets/self-test-run-*.js', (route) => route.abort());
  await page.setViewportSize(PHONE);
  await listen(page);
  await openSearch(page);
  await openSelfTest(page);
  await page.getByTestId('self-test-start').click();
  const words = 'The self-test could not be loaded. Press Start again. If that does not help, reload the page.';
  await expect(page.getByTestId('self-test-problem')).toHaveText(words);
  await expect(page.getByTestId('self-test-problem')).toBeInViewport({ ratio: 1 });
  await expect.poll(() => told(page, 'alert')).toEqual([words]);
});

test('after a break in the network Start again is enough, and the words say what a reload would lose', async ({ page }) => {
  let network = false;
  await page.route('**/assets/self-test-run-*.js', (route) => (network ? route.continue() : route.abort()));
  await openSearch(page);
  await searchOnce(page);
  await openSelfTest(page);
  await page.getByTestId('self-test-start').click();
  await expect(page.getByTestId('self-test-problem')).toHaveText(
    'The self-test could not be loaded. Press Start again. If that does not help, reload the page; the results of this session are then lost.',
  );
  network = true;
  await page.getByTestId('self-test-start').click();
  if (BUILD_HAS_ENGINE) await expect(rows(page)).toHaveCount(12);
  else await expect(page.getByTestId('self-test-summary')).toHaveText(FAKE_ENGINE);
  await expect(page.getByTestId('self-test-problem')).toHaveCount(0);
});

test('Cancel ends a self-test whose code does not come, and Start runs it when it has come', async ({ page }) => {
  let come!: () => void;
  const network = new Promise<void>((resolve) => (come = resolve));
  await page.route('**/assets/self-test-run-*.js', async (route) => {
    await network;
    await route.continue();
  });
  await listen(page);
  await openSearch(page);
  await openSelfTest(page);
  await forget(page);
  await page.getByTestId('self-test-start').click();
  await expect(panel(page)).toHaveAttribute('data-status', 'loading');
  await page.getByTestId('self-test-cancel').focus();
  await page.keyboard.press('Enter');
  await expect(panel(page)).toHaveAttribute('data-status', 'finished');
  const summary = 'The self-test was cancelled before its first search.';
  await expect(page.getByTestId('self-test-summary')).toHaveText(summary);
  await expect(page.getByTestId('self-test-start')).toBeFocused();
  await expect.poll(() => told(page)).toEqual([summary]);
  come();
  await page.getByTestId('self-test-start').click();
  if (BUILD_HAS_ENGINE) await expect(rows(page)).toHaveCount(12);
  else await expect(page.getByTestId('self-test-summary')).toHaveText(FAKE_ENGINE);
});

test('a self-test whose code could not be loaded says so in its place', async ({ page }) => {
  await page.route('**/assets/SelfTestPanel-*.js', (route) => route.abort());
  await listen(page);
  await openSearch(page);
  await page.getByTestId('self-test').click();
  const words = 'The self-test could not be loaded. Reload the page.';
  await expect(page.getByTestId('part-missing')).toHaveText(words);
  await expect.poll(() => told(page, 'alert')).toEqual([words]);
  await expect(page.getByTestId('losat-unavailable')).toHaveCount(0);
});

for (const width of [1280, 390]) {
  test(`"Getting started" and "Test this browser" are closed at a visit, open in their places and fit ${width} px`, async ({ page }) => {
    await page.setViewportSize({ width, height: 900 });
    await openSearch(page);
    const button = page.getByRole('banner').getByRole('button', { name: TUTORIAL_TITLE });
    await expect(button).toHaveAttribute('aria-expanded', 'false');
    await expect(page.getByTestId('getting-started-panel')).toHaveCount(0);
    await expect(panel(page)).toHaveCount(0);
    await expectClean(page);
    // The line about working offline comes some time after the page, and does not move the footer's button under a press.
    const offline = page.getByTestId('offline-state');
    await expect(offline).toBeVisible();
    const place = await page.getByTestId('self-test').boundingBox();
    await offline.evaluate((line) => line.style.setProperty('display', 'none'));
    expect(await page.getByTestId('self-test').boundingBox()).toEqual(place);
    await offline.evaluate((line) => line.style.removeProperty('display'));
    await button.focus();
    await page.keyboard.press('Enter');
    const tutorial = page.getByRole('region', { name: TUTORIAL_TITLE });
    await expect(tutorial.getByRole('heading')).toBeFocused();
    await expect(tutorial).toBeInViewport({ ratio: 1 });
    await openSelfTest(page);
    await expectClean(page);
    await page.getByTestId('getting-started-close').click();
    await expect(tutorial).toBeHidden();
    await expect(button).toBeFocused();
  });
}

// The heading of "Getting started" and of "Test this browser" takes the focus as its panel opens, and can take it only
// while it holds it (WA2-AX-04): once the focus moves on, it is text again, so Tab from the control before it goes past it,
// a mouse click on it focuses nothing, as on any text, and Shift+Tab after the click goes to the control before it
// (Firefox went to the page's body from a heading that a click focused). Each check is soft, so that every case is seen.
test('the headings of "Getting started" and "Test this browser" hold the focus as they open; a click on one focuses nothing (WA2-AX-04)', async ({
  page,
}) => {
  await openSearch(page);
  const places = [
    {
      name: TUTORIAL_TITLE,
      open: page.getByRole('banner').getByRole('button', { name: TUTORIAL_TITLE }),
      heading: page.getByRole('region', { name: TUTORIAL_TITLE }).getByRole('heading'),
      next: 'getting-started-close',
    },
    { name: 'Test this browser', open: page.getByTestId('self-test'), heading: panel(page).getByRole('heading'), next: 'self-test-close' },
  ];
  for (const { name, open, heading, next } of places) {
    await open.focus();
    await page.keyboard.press('Enter');
    await expect(heading).toBeFocused();
    await page.keyboard.press('Shift+Tab');
    const before = await focused(page);
    expect.soft(before, `${name}: Shift+Tab from the heading`).not.toBe('BODY');
    await expect.soft(heading, `${name}: the heading once the focus moved on`).not.toHaveAttribute('tabindex');
    await page.keyboard.press('Tab');
    expect.soft(await focused(page), `${name}: Tab from the control before the heading`).toBe(next);
    await heading.scrollIntoViewIfNeeded();
    const box = (await heading.boundingBox())!;
    await page.mouse.click(box.x + 10, box.y + box.height / 2);
    expect.soft(await focused(page), `${name}: the heading clicked`).toBe('BODY');
    await page.keyboard.press('Shift+Tab');
    expect.soft(await focused(page), `${name}: Shift+Tab after the heading clicked`).toBe(before);
  }
});

// Review FOCUSDEV finding 4 (line WPUB-COLTITLE, 2026-12-24): opened from the keyboard with the page scrolled far down,
// "Getting started" comes into view with the page's header above it, where the heading's focus() brought Chromium and
// Firefox before it held the focus (holdFocus, which does not scroll); WebKit did not scroll to it then.
test('"Getting started" opened from the keyboard far down the page shows it with the header above it', async ({ page }) => {
  await page.setViewportSize({ width: 1280, height: 600 });
  await openSearch(page);
  const banner = page.getByRole('banner');
  await banner.getByRole('button', { name: TUTORIAL_TITLE }).focus();
  await page.evaluate(() => window.scrollTo(0, document.documentElement.scrollHeight));
  await expect(banner).not.toBeInViewport();
  await page.keyboard.press('Enter');
  const heading = page.getByRole('region', { name: TUTORIAL_TITLE }).getByRole('heading');
  await expect(heading).toBeFocused();
  await expect(banner).toBeInViewport({ ratio: 1 });
  await expect(heading).toBeInViewport({ ratio: 1 });
});

test('the steps of "Getting started" name what the page shows, in the order of a first search', async ({ page }) => {
  await openSearch(page);
  await page.getByTestId('getting-started').click();
  await expect(page.getByTestId('getting-started-step')).toHaveText(TUTORIAL_STEPS.map((step) => step.replace(/[[\]]/g, '')));
  /** Everything that a step may name, and what the user does with it. */
  const search = page.getByTestId('search-panel');
  const results = page.getByTestId('results-panel');
  const named: Readonly<Record<string, readonly [Locator, (() => Promise<unknown>)?]>> = {
    BLASTN: [page.getByTestId('program-tabs').getByRole('radio', { name: 'BLASTN', exact: true }), () => program(page, 'blastn')],
    'Small example': [
      search.getByRole('button', { name: 'Small example', exact: true }),
      async () => {
        await search.getByRole('button', { name: 'Small example', exact: true }).click();
        await settled(page, 'subject');
      },
    ],
    'Run LOSAT': [
      search.getByRole('button', { name: 'Run LOSAT', exact: true }).first(),
      async () => {
        await submit(page);
        await waitStatus(page, 1, 'completed');
      },
    ],
    'Graphic Summary': [results.getByRole('heading', { name: 'Graphic Summary', exact: true })],
    Descriptions: [results.getByRole('heading', { name: 'Descriptions', exact: true })],
    Alignments: [results.getByRole('heading', { name: 'Alignments', exact: true })],
    'Dot Plot': [results.getByRole('heading', { name: 'Dot Plot', exact: true })],
    'Download All': [
      results.getByRole('button', { name: 'Download All', exact: true }),
      async () => {
        await results.getByRole('button', { name: 'Download All', exact: true }).click();
        await Promise.all([page.waitForEvent('download'), results.getByRole('button', { name: '0 — Pairwise', exact: true }).click()]);
      },
    ],
  };
  const names = TUTORIAL_STEPS.flatMap(stepParts).filter((part) => part.named);
  for (const { text } of names) {
    const entry = named[text];
    if (entry === undefined) throw new Error(`"${text}" is not in this test's list of what the page shows`);
    await expect(entry[0], text).toBeAttached();
    await entry[1]?.();
  }
  // It stays open beside the tabs until it is closed.
  await expect(page.getByTestId('getting-started-panel')).toBeVisible();
});
