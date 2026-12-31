// WA2-AX-12 (W7): the tabs that look like tabs are tabs in ARIA's pattern: Search / Results / Tools, the
// results' views (Hits, Dot Plot, Run details, Outputs) and the Outputs' formats. A tablist of
// tabs, the chosen one aria-selected and the only Tab stop of its list, each controlling a
// tabpanel that the chosen tab labels; Left and Right (around the ends), Home and End choose (the
// output formats: move the focus, and Enter or Space chooses).
import { expect, type Page } from '@playwright/test';
import { tabBack, tabForward } from './support/keyboard';
import { test } from './support/test';
import { focused } from './support/live';
import { BUILD_HAS_ENGINE } from './support/browser';
import { fakeEngineOnly } from './support/fake-engine';
import { chooseRun, openSearch, openToolTab, paste, program, submit, waitStatus } from './support/search';

test.setTimeout(180_000);

/** Checks a tablist: its tabs (by test ID) in order, the chosen one, and the chosen one's panel. */
async function expectTabs(page: Page, name: string, testids: readonly string[], chosen: string): Promise<void> {
  const list = page.getByRole('tablist', { name });
  await expect(list.getByRole('tab')).toHaveCount(testids.length);
  for (const [i, testid] of testids.entries()) {
    const tab = list.getByRole('tab').nth(i);
    await expect(tab).toHaveAttribute('data-testid', testid);
    await expect(tab).toHaveAttribute('aria-selected', String(testid === chosen));
    await expect(tab).toHaveAttribute('tabindex', testid === chosen ? '0' : '-1');
  }
  const tab = page.getByTestId(chosen);
  const [id, panel] = [await tab.getAttribute('id'), await tab.getAttribute('aria-controls')];
  expect(id).toBeTruthy();
  const shown = page.locator(`[id="${panel}"]`);
  await expect(shown).toHaveAttribute('role', 'tabpanel');
  await expect(shown).toHaveAttribute('aria-labelledby', id!);
  await expect(shown).toBeVisible();
}

/** Presses a key on the focused tab; the tab chosen then has the focus. */
async function press(page: Page, key: string, chosen: string): Promise<void> {
  await page.keyboard.press(key);
  await expect(page.getByTestId(chosen)).toHaveAttribute('aria-selected', 'true');
  expect(await focused(page)).toBe(chosen);
}

const MAIN = ['tab-search', 'tab-results', 'tab-tools'];
const TOOLS = ['tab-windowmasker', 'tab-masking', 'tab-makeblastdb', 'tab-blast-formatter'];
const VIEWS = ['results-view-hits', 'results-view-outputs', 'results-view-details'];
const PROTEIN = 'MKLVVLAAGGHHKLMKLVVLAAGGHHKLMSTNPKPQRKTKRNTNRRPQDVKFPGG';

test('Search, Results, Tools and its sub-tabs, and the results views are tabs that the arrow keys reach; the output format is a select', async ({ page }) => {
  await openSearch(page);
  await expectTabs(page, 'Main', MAIN, 'tab-search');
  await page.getByTestId('tab-search').focus();
  await press(page, 'ArrowRight', 'tab-results');
  await expectTabs(page, 'Main', MAIN, 'tab-results');
  await expect(page.getByTestId('results-panel')).toBeVisible();
  await press(page, 'ArrowRight', 'tab-tools');
  await expectTabs(page, 'Main', MAIN, 'tab-tools');
  await expectTabs(page, 'Tools', TOOLS, 'tab-windowmasker');
  await expect(page.getByTestId('wm-panel')).toBeVisible();
  await page.getByTestId('tab-windowmasker').focus();
  await press(page, 'ArrowRight', 'tab-masking');
  await expectTabs(page, 'Tools', TOOLS, 'tab-masking');
  await expect(page.getByTestId('ms-panel')).toBeVisible();
  await press(page, 'ArrowRight', 'tab-makeblastdb');
  await expectTabs(page, 'Tools', TOOLS, 'tab-makeblastdb');
  await expect(page.getByTestId('mk-panel')).toBeVisible();
  await press(page, 'ArrowRight', 'tab-blast-formatter');
  await expectTabs(page, 'Tools', TOOLS, 'tab-blast-formatter');
  await expect(page.getByTestId('bf-panel')).toBeVisible();
  await press(page, 'ArrowRight', 'tab-windowmasker');
  await press(page, 'End', 'tab-blast-formatter');
  await press(page, 'Home', 'tab-windowmasker');
  await page.getByTestId('tab-tools').focus();
  await press(page, 'ArrowRight', 'tab-search');
  await press(page, 'End', 'tab-tools');
  await press(page, 'Home', 'tab-search');
  await expect(page.getByTestId('search-panel')).toBeVisible();

  await program(page, 'blastp');
  await paste(page, 'query', `>q1\n${PROTEIN}\n`);
  await paste(page, 'subject', `>s1\n${PROTEIN}\n`);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await expectTabs(page, 'Main', MAIN, 'tab-results');
  await expectTabs(page, 'Results view', VIEWS, 'results-view-hits');
  await expect(page.getByTestId('results-dotplot')).toBeVisible();
  await page.getByTestId('results-view-hits').focus();
  await press(page, 'ArrowRight', 'results-view-outputs');
  await expectTabs(page, 'Results view', VIEWS, 'results-view-outputs');
  await press(page, 'End', 'results-view-details');
  await expectTabs(page, 'Results view', VIEWS, 'results-view-details');
  await press(page, 'ArrowRight', 'results-view-hits');
  await expect(page.getByTestId('results-hits')).toBeVisible();
  await press(page, 'ArrowLeft', 'results-view-details');
  await press(page, 'ArrowLeft', 'results-view-outputs');
  await expectTabs(page, 'Results view', VIEWS, 'results-view-outputs');
  await press(page, 'Home', 'results-view-hits');
  // One Tab stop: Tab leaves the list from the chosen tab, and Shift+Tab comes back to it.
  await tabForward(page);
  expect(VIEWS).not.toContain(await focused(page));
  await tabBack(page);
  expect(await focused(page)).toBe('results-view-hits');

  await page.getByTestId('results-view-outputs').click();
  // The output format is one select, not tabs (WUX-3 design §5.4): the run's own value (0) is chosen first, and each choice
  // is read from storage.
  const format = page.getByTestId('output-format');
  await expect(format).toHaveAccessibleName('Output format');
  await expect(format).toHaveValue('0');
  await expect(page.getByRole('tablist', { name: 'Output format' })).toHaveCount(0);
  const output = page.getByTestId('result-output');
  await expect(output).toHaveAttribute('data-shown', '1:0');
  await format.selectOption('6');
  await expect(output).toHaveAttribute('data-shown', '1:6');
  await format.selectOption('7');
  await expect(output).toHaveAttribute('data-shown', '1:7');
});

// Line WQA, W-2 (2026-11-20): in the random walk at 320 px, WebKit's press on the Search tab came
// as the run on the Results tab ended, and the tab stayed unchosen. The page became shorter than
// where it was scrolled to ("Reading the results…" for a moment in place of the run's status), the
// browser moved it up by as much (106 px there), and the release came on what had been under the
// tab: a click goes where the press and the release both were. A cancelled or failed run, whose
// message is shorter than its status, and another run chosen did the same, in every browser. The
// page now keeps its height from a press until its click (ui/press-hold.ts).

/** Opens a page of 320 px for a run held in progress (the FakeEngine's phases wait on the page's timers). */
async function heldRun(page: Page): Promise<void> {
  await page.setViewportSize({ width: 320, height: 480 });
  await page.clock.install();
  await openSearch(page);
  await program(page, 'blastp');
  await paste(page, 'query', `>q1\n${PROTEIN}\n`);
  await paste(page, 'subject', `>s1\n${PROTEIN}\n>s2\n${PROTEIN}\n`);
  await page.clock.pauseAt((await page.evaluate(() => Date.now())) + 1000);
}

/**
 * Presses the Search tab while `change` makes the page shorter, then releases: the page has not
 * moved under the press, and the press was a click. The page is scrolled `scrollY`, or to its end;
 * it is laid out after each change, as a browser may do between any two of them, so a state that
 * lasts only until the next change moves the page all the same.
 */
async function pressSearchDuring(page: Page, change: () => Promise<void>, scrollY?: number): Promise<void> {
  if (scrollY === undefined) {
    // A window in which the page, scrolled to its end, still shows the tabs: scrolled half as far
    // as the tabs are from the top.
    const now = await page.evaluate(() => ({
      height: document.documentElement.scrollHeight,
      tab: document.querySelector('[data-testid="tab-search"]')!.getBoundingClientRect().top + window.scrollY,
    }));
    await page.setViewportSize({ width: 320, height: now.height - Math.round(now.tab / 2) });
  }
  const scrolled = await page.evaluate((y) => {
    window.scrollTo(0, y ?? document.documentElement.scrollHeight);
    const seen = new Set<number>();
    const observer = new MutationObserver(() => {
      void document.documentElement.scrollHeight;
      seen.add(window.scrollY);
    });
    Object.assign(window, { seenScroll: seen, endSeenScroll: () => observer.disconnect() });
    observer.observe(document.body, { subtree: true, childList: true, attributes: true, characterData: true });
    return window.scrollY;
  }, scrollY);
  expect(scrolled).toBeGreaterThan(0);
  const tab = page.getByTestId('tab-search');
  const box = (await tab.boundingBox())!;
  await page.mouse.move(box.x + box.width / 2, box.y + box.height / 2);
  await page.mouse.down();
  await change();
  expect(await page.evaluate(() => [...(window as unknown as { seenScroll: Set<number> }).seenScroll])).toEqual([scrolled]);
  // The click brings the Search form, so the page is long again before anything but the page itself lays it out: the tab
  // stays where it was pressed (ui/press-hold.ts laid the short page out before the click's own handler, 2026-12-31).
  await page.evaluate(() => (window as unknown as { endSeenScroll: () => void }).endSeenScroll());
  await page.mouse.up();
  await expect(tab).toHaveAttribute('aria-selected', 'true');
  await page.evaluate(() => new Promise((done) => requestAnimationFrame(() => requestAnimationFrame(done))));
  expect(await page.evaluate(() => window.scrollY)).toBe(scrolled);
}

test('a press on the Search tab while a run’s results are read is a click: the page does not move', fakeEngineOnly("the FakeEngine's runs wait on the page's timers, which the test holds"), async ({ page }) => {
  await heldRun(page);
  await submit(page);
  await expect(page.getByTestId('run-status')).toBeVisible();
  await pressSearchDuring(page, async () => {
    await page.clock.resume();
    await waitStatus(page, 1, 'completed');
    await expect(page.getByTestId('results-view-hits')).toBeVisible();
  });
});

test('a press on the Search tab while the run is cancelled is a click: its shorter message does not move the page', fakeEngineOnly("the FakeEngine's runs wait on the page's timers, which the test holds"), async ({ page }) => {
  await heldRun(page);
  await submit(page);
  await expect(page.getByTestId('run-status')).toBeVisible();
  await pressSearchDuring(page, async () => {
    await page.getByTestId('run-status-cancel').focus();
    await page.keyboard.press('Enter');
    await page.clock.resume();
    await waitStatus(page, 1, 'cancelled');
    await expect(page.getByTestId('results-status')).toHaveAttribute('data-run-status', 'cancelled');
  });
});

test('a press on the Search tab while another run is shown is a click: the shorter page does not move', fakeEngineOnly("the FakeEngine's runs wait on the page's timers, which the test holds"), async ({ page }) => {
  await heldRun(page);
  await submit(page);
  await page.getByTestId('run-status-cancel').click();
  await page.getByTestId('tab-search').click();
  await submit(page);
  await page.clock.resume();
  await waitStatus(page, 1, 'cancelled');
  await waitStatus(page, 2, 'completed');
  await expect(page.getByTestId('results-view-hits')).toBeVisible();
  // The results of run 2 are taller than the window; run 1 shows one line in their place.
  await page.setViewportSize({ width: 320, height: 1000 });
  const tab = await page.getByTestId('tab-search').evaluate((element) => element.getBoundingClientRect().top + window.scrollY);
  const run1 = await page.getByTestId('run-1-option').getAttribute('value');
  await pressSearchDuring(
    page,
    async () => {
      await page.getByTestId('results-run').selectOption(run1!);
      await expect(page.getByTestId('results-status')).toHaveAttribute('data-run-status', 'cancelled');
    },
    Math.round(tab / 2),
  );
});

// Review r2 of W-2, M1 (2026-11-21): a press whose release the page never saw (a right press, whose release a context
// menu takes) held until the next press: the Results tab, chosen with the keyboard after it, kept the taller Search
// form's height below it. Only a press of the main button holds now, and a lost release ends it at the next move.
test('a right press whose release never comes leaves the page its height', async ({ page }) => {
  await openSearch(page);
  const main = page.locator('main');
  const height = async () => (await main.boundingBox())!.height;
  await page.getByTestId('tab-results').click();
  const results = await height();
  await page.getByTestId('tab-search').click();
  expect(await height(), 'the Search form is taller than the Results tab with no run').toBeGreaterThan(results + 100);
  const form = (await page.getByTestId('search-panel').boundingBox())!;
  await page.mouse.move(form.x + form.width / 2, form.y + form.height / 2);
  await page.mouse.down({ button: 'right' });
  // The release does not come; the keyboard goes on.
  await page.getByTestId('tab-search').focus();
  await press(page, 'ArrowRight', 'tab-results');
  await expect.poll(height).toBeCloseTo(results, 0);
});

// The code of the Results tab and of the tool tabs loads apart from the page's first code, after the first paint.
test('the tool panels are in the page, hidden, before a tool tab is first opened', async ({ page }) => {
  await openSearch(page);
  for (const testid of TOOLS) {
    const panel = page.locator(`[id="${await page.getByTestId(testid).getAttribute('aria-controls')}"]`);
    await expect(panel).toBeAttached();
    await expect(panel).toBeHidden();
  }
});

test('a tab whose code could not be loaded is said above the tabs, with the remedy, and the other tabs work', async ({ page }) => {
  await page.route('**/assets/MakeblastdbPanel-*.js', (route) => route.abort());
  // The Format Archive tab's code is held until its loading line is in the page: the tabs' 0.4 s have then passed.
  let release!: () => void;
  const held = new Promise<void>((resolve) => (release = resolve));
  await page.route('**/assets/FormatArchivePanel-*.js', async (route) => {
    await held;
    await route.continue();
  });
  // WebKit holds the page's load until the held code comes.
  await openSearch(page, 'domcontentloaded');
  const notices = page.getByRole('region', { name: 'System notices' });
  await expect(notices.getByTestId('losat-unavailable')).toHaveText('The makeblastdb tab could not be loaded. Reload the page.');
  // The makeblastdb tab's place shows no loading line: the notice is the one message.
  await expect(page.getByTestId('part-loading')).toHaveText(['Loading the Format Archive tab…']);
  release();
  await expect(page.getByTestId('part-loading')).toHaveCount(0);
  await openToolTab(page, 'masking');
  await expectTabs(page, 'Tools', TOOLS, 'tab-masking');
});

test('a tab opened while its code still loads says so in its place, then shows its form', async ({ page }) => {
  let release!: () => void;
  const held = new Promise<void>((resolve) => (release = resolve));
  await page.route('**/assets/WindowMaskerPanel-*.js', async (route) => {
    await held;
    await route.continue();
  });
  // WebKit holds the page's load until the held code comes.
  await openSearch(page, 'domcontentloaded');
  await page.getByTestId('tab-tools').click();
  const panel = page.locator(`[id="${await page.getByTestId('tab-windowmasker').getAttribute('aria-controls')}"]`);
  await expect(panel.getByTestId('part-loading')).toHaveText('Loading the WindowMasker tab…');
  release();
  await expect(panel.getByTestId('part-loading')).toHaveCount(0);
  await expect(panel.getByRole('button').first()).toBeVisible();
});

test('a tab whose code fails once its loading line shows keeps only the notice above the tabs', async ({ page }) => {
  let fail!: () => void;
  const held = new Promise<void>((resolve) => (fail = resolve));
  await page.route('**/assets/WindowMaskerPanel-*.js', async (route) => {
    await held;
    await route.abort();
  });
  await openSearch(page, 'domcontentloaded');
  await page.getByTestId('tab-tools').click();
  const tab = page.getByTestId('tab-windowmasker');
  const place = page.locator(`[id="${await tab.getAttribute('aria-controls')}"]`);
  await expect(place.getByTestId('part-loading')).toHaveText('Loading the WindowMasker tab…');
  fail();
  const notices = page.getByRole('region', { name: 'System notices' });
  await expect(notices.getByTestId('losat-unavailable')).toHaveText('The WindowMasker tab could not be loaded. Reload the page.');
  await expect(page.getByTestId('part-loading')).toHaveCount(0);
  // The tab still points to its panel's place.
  await expect(place).toHaveAttribute('role', 'tabpanel');
  await expect(place).toHaveAttribute('aria-labelledby', (await tab.getAttribute('id'))!);
});

test('the notices above the tabs are a region of their own', async ({ page }) => {
  await openSearch(page);
  const notices = page.getByRole('region', { name: 'System notices' });
  if (BUILD_HAS_ENGINE) await expect(notices).toHaveCount(0);
  else await expect(notices.getByTestId('fake-engine-banner')).toBeVisible();
});
