// Back and Forward between the Search and Results tabs (line WQA's sweep, D6, 2026-11-19). NCBI
// BLAST's flow, which "Run LOSAT" follows, returns from the results to the form on Back. Before,
// the tabs made no history entry: Back on the results left LOSAT ("Leave site?"; leaving lost
// every run and input) and Forward opened an empty LOSAT. The Results tab now has one entry
// above the Search tab's, at the same URL (ui/tab-history.ts).
import { expect, type Dialog, type Page } from '@playwright/test';
import { test } from './support/test';
import { navigate, reload } from './support/navigate';
import { described, openFiles, openSearch, paste, program, submit, waitStatus } from './support/search';

test.setTimeout(120_000);

const PROTEIN = 'MKLVVLAAGGHHKLMKLVVLAAGGHHKLMSTNPKPQRKTKRNTNRRPQDVKFPGG';
const QUERY = `>q1\n${PROTEIN}\n`;
const TITLE = 'Back and Forward';

/** The dialogs that the page asked for (the leave guard's `beforeunload`), each accepted. */
function dialogs(page: Page): string[] {
  const seen: string[] = [];
  page.on('dialog', (dialog: Dialog) => {
    seen.push(dialog.type());
    void dialog.accept();
  });
  return seen;
}

async function expectTab(
  page: Page,
  tab: 'search' | 'results' | 'candidates' | 'windowmasker' | 'masking' | 'makeblastdb' | 'blast-formatter',
): Promise<void> {
  const panels = { candidates: 'candidates', windowmasker: 'wm-panel', masking: 'ms-panel', makeblastdb: 'mk-panel', 'blast-formatter': 'bf-panel' } as const;
  if (tab in panels && tab !== 'candidates') await expect(page.getByTestId('tab-tools')).toHaveAttribute('aria-selected', 'true');
  await expect(page.getByTestId(`tab-${tab}`)).toHaveAttribute('aria-selected', 'true');
  const panel = tab in panels ? panels[tab as keyof typeof panels] : `${tab}-panel`;
  await expect(page.getByTestId(panel)).toBeVisible();
}

/** A page of the site before LOSAT, so that Back from LOSAT has somewhere to go. */
async function openAfterAnotherPage(page: Page): Promise<void> {
  await navigate(page, '/favicon.svg');
  await openSearch(page);
}

const scrollY = (page: Page) => page.evaluate(() => Math.round(window.scrollY));

/** Runs one search; returns how far the form was scrolled when "Run LOSAT" was pressed. */
async function runOnce(page: Page): Promise<number> {
  await program(page, 'blastp');
  await page.getByTestId('job-title').fill(TITLE);
  await paste(page, 'query', QUERY);
  await paste(page, 'subject', QUERY);
  await page.getByTestId('run-losat').scrollIntoViewIfNeeded();
  const formScroll = await scrollY(page);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await expectTab(page, 'results');
  await expect(page.getByTestId('results-hits')).toHaveAttribute('data-run', '1');
  return formScroll;
}

test('Back on the results returns to the form as it was, Forward shows the results again', async ({ page }) => {
  const asked = dialogs(page);
  await openAfterAnotherPage(page);
  const url = page.url();
  const formScroll = await runOnce(page);
  expect(formScroll).toBeGreaterThan(0);
  expect(page.url()).toBe(url);
  // Far down the results: Forward shows them from their heading again (their views read their content
  // after they mount, so a position far down could not be met).
  await page.evaluate(() => window.scrollTo(0, document.documentElement.scrollHeight));

  // The form as it was: its fields, where it was scrolled, and the focus in it or on its tab (never lost).
  await page.goBack();
  await expectTab(page, 'search');
  await expect(page.getByTestId('query-input')).toHaveValue(QUERY);
  await expect(page.getByTestId('job-title')).toHaveValue(TITLE);
  await expect(page.getByTestId('program-blastp')).toBeChecked();
  await expect.poll(() => scrollY(page)).toBe(formScroll);
  expect(
    await page.evaluate(() => {
      const active = document.activeElement;
      return active?.closest('[data-testid=search-panel]') !== null || active?.getAttribute('data-testid') === 'tab-search';
    }),
  ).toBe(true);
  expect(page.url()).toBe(url);
  expect(asked).toEqual([]);

  await page.goForward();
  await expectTab(page, 'results');
  await expect(page.getByTestId('results-hits')).toHaveAttribute('data-run', '1');
  await expect(page.getByTestId('results-heading')).toBeFocused();
  await expect(page.getByTestId('results-heading')).toBeInViewport();
  expect(asked).toEqual([]);

  // From the Search tab, Back leaves LOSAT, and the page asks first (the leave guard), as before.
  await page.goBack();
  await expectTab(page, 'search');
  await page.goBack();
  await expect.poll(() => asked).toEqual(['beforeunload']);
  await expect(page).toHaveURL(/\/favicon\.svg$/);
});

test('Back on the results that "Show in results" of a candidate opened returns to the candidates, Forward shows the results again', async ({ page }) => {
  const asked = dialogs(page);
  await openAfterAnotherPage(page);
  await runOnce(page);
  await page.getByTestId('alignments-add-subject').click();
  await expect(page.getByTestId('tab-candidates')).toHaveText(/^Candidates \([1-9]\d*\)$/);
  const length = await page.evaluate(() => history.length);
  await page.getByTestId('tab-candidates').click();
  await expectTab(page, 'candidates');
  await page.getByTestId('candidate-note-1').fill('kept');
  await page.getByTestId('candidate-reveal-1').click();
  await expectTab(page, 'results');
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-hsp', '0:0');
  await page.goBack();
  await expectTab(page, 'candidates');
  await expect(page.getByTestId('candidate-note-1')).toHaveValue('kept');
  await page.goForward();
  await expectTab(page, 'results');
  expect(await page.evaluate(() => history.length)).toBe(length);
  expect(asked).toEqual([]);
});

test('Back and Forward give the focus back to the place that held it: an input\'s card, the Results heading (WA2-AX-04)', async ({
  page,
}) => {
  await openSearch(page);
  await program(page, 'blastn');
  // A Results entry above the Search entry.
  await page.getByTestId('tab-results').click();
  await expectTab(page, 'results');
  await page.goBack();
  await expectTab(page, 'search');
  // "Add the line" by Enter: its button goes, and the card holds the focus (holdFocus: it can take it only while it holds it).
  await paste(page, 'query', 'AB000001.1 MH011443.1 ACGT-1\n');
  await expect(page.getByTestId('query-source-0-check')).toContainText("doesn't look like plausible data");
  await page.getByTestId('query-source-0-add-defline').focus();
  await page.keyboard.press('Enter');
  await expect(page.getByTestId('query-input')).toHaveValue('>pasted_query\nAB000001.1 MH011443.1 ACGT-1\n');
  const card = page.getByTestId('query-source-0');
  await expect(card).toBeFocused();

  // Forward: the Results heading holds the focus. Back: the card has it again, not the page's body (the card had lost
  // the tabindex that let it take the focus as the heading took it).
  await page.goForward();
  await expectTab(page, 'results');
  await expect(page.getByTestId('results-heading')).toBeFocused();
  await page.goBack();
  await expectTab(page, 'search');
  await expect(card).toBeFocused();
  // Forward from the card, after the heading had held the focus: the heading has it again; Back: the card again.
  await page.goForward();
  await expectTab(page, 'results');
  await expect(page.getByTestId('results-heading')).toBeFocused();
  await page.goBack();
  await expectTab(page, 'search');
  await expect(card).toBeFocused();
  // It still takes the focus only while it holds it: Shift+Tab goes on to the control before it.
  await page.keyboard.press('Shift+Tab');
  await expect(page.getByTestId('job-title')).toBeFocused();
  await expect(card).not.toHaveAttribute('tabindex');
});

test('Back gives the focus back to a text box of an input\'s card that scrolls, and the box stays a Tab stop (WA2-AX-04, WA2-AX-08)', async ({
  page,
}) => {
  // 480 px wide: a card's "First lines" box with a 6,000-letter line scrolls sideways (scroll-focus: tabindex 0).
  await page.setViewportSize({ width: 480, height: 800 });
  await openSearch(page);
  await program(page, 'blastn');
  await page.getByTestId('tab-results').click();
  await expectTab(page, 'results');
  await page.goBack();
  await expectTab(page, 'search');
  const line = 'ACGT'.repeat(1500);
  await openFiles(page, 'query', [{ name: 'long.fa', text: `>long one line\n${line}\n>second\n${line}\n` }]);
  const card = page.getByTestId('query-source-0');
  const firstLines = card.locator('summary', { hasText: 'First lines' });
  await firstLines.click();
  const box = page.getByTestId('query-source-0-head');
  await expect(box).toHaveAttribute('tabindex', '0');
  await firstLines.focus();
  await page.keyboard.press('Tab');
  await expect(box).toBeFocused();

  // Forward hides the box (it scrolls no more and is no stop); Back gives it the focus again (in WebKit by holdFocus,
  // as the box is a stop again only after the next layout).
  await page.goForward();
  await expectTab(page, 'results');
  await expect(page.getByTestId('results-heading')).toBeFocused();
  await page.goBack();
  await expectTab(page, 'search');
  await expect(box).toBeFocused();
  await expect(box).toHaveAttribute('tabindex', '0');
  // The focus moves on, and the box keeps the stop that it has as it scrolls: Tab from "First lines" reaches it again.
  await page.keyboard.press('Tab');
  await expect(box).not.toBeFocused();
  await expect(box).toHaveAttribute('tabindex', '0');
  await expect(box).not.toHaveAttribute('data-held-focus');
  await firstLines.focus();
  await page.keyboard.press('Tab');
  await expect(box).toBeFocused();
});

test('the tab buttons and the arrow keys keep one Results entry, and a reload opens the Search tab', async ({ page }) => {
  const asked = dialogs(page);
  await openAfterAnotherPage(page);
  await runOnce(page);
  const length = await page.evaluate(() => history.length);

  // The buttons and the arrow keys switch the tabs as before, without piling up entries, and the
  // Search tab's button, which goes back to the form's entry, does not scroll the page.
  await page.getByTestId('tab-search').scrollIntoViewIfNeeded();
  const before = await scrollY(page);
  await page.getByTestId('tab-search').click();
  await expectTab(page, 'search');
  await expect.poll(() => page.evaluate(() => history.state)).toBeNull();
  expect(await scrollY(page)).toBe(before);
  await page.getByTestId('tab-results').click();
  await expectTab(page, 'results');
  await page.getByTestId('tab-results').focus();
  await page.keyboard.press('ArrowLeft');
  await expectTab(page, 'search');
  await expect(page.getByTestId('tab-search')).toBeFocused();
  await page.keyboard.press('ArrowRight');
  await expectTab(page, 'results');
  await expect(page.getByTestId('tab-results')).toBeFocused();
  await page.keyboard.press('ArrowRight');
  await expectTab(page, 'candidates');
  await expect(page.getByTestId('tab-candidates')).toBeFocused();
  await page.keyboard.press('ArrowRight');
  await expectTab(page, 'windowmasker');
  await expect(page.getByTestId('tab-tools')).toBeFocused();
  await page.getByTestId('tab-windowmasker').focus();
  await page.keyboard.press('ArrowRight');
  await expectTab(page, 'masking');
  await expect(page.getByTestId('tab-masking')).toBeFocused();
  await page.keyboard.press('ArrowRight');
  await expectTab(page, 'makeblastdb');
  await expect(page.getByTestId('tab-makeblastdb')).toBeFocused();
  await page.keyboard.press('ArrowRight');
  await expectTab(page, 'blast-formatter');
  await expect(page.getByTestId('tab-blast-formatter')).toBeFocused();
  await page.getByTestId('tab-tools').focus();
  await page.keyboard.press('ArrowRight');
  await expectTab(page, 'search');
  await expect.poll(() => page.evaluate(() => history.length)).toBe(length);
  // The Search tab chosen by its button: Forward shows the results, Back the form.
  await page.goForward();
  await expectTab(page, 'results');
  await page.goBack();
  await expectTab(page, 'search');
  await expect(page.getByTestId('query-input')).toHaveValue(QUERY);
  expect(asked).toEqual([]);

  // A reload on the Results tab opens the page as a first visit does: the Search tab, nothing kept (REQ-20).
  await page.goForward();
  await expectTab(page, 'results');
  const url = page.url();
  await reload(page);
  await described(page);
  expect(page.url()).toBe(url);
  expect(asked).toEqual(['beforeunload']);
  await expectTab(page, 'search');
  await expect(page.getByTestId('query-input')).toHaveValue('');
  await page.getByTestId('tab-results').click();
  await expectTab(page, 'results');
  // "Run a search" of the empty Results tab goes to the form, and Forward comes back.
  await page.getByTestId('results-run-a-search').click();
  await expectTab(page, 'search');
  await page.goForward();
  await expectTab(page, 'results');
  await expect(page.getByTestId('results-run-a-search')).toBeVisible();
  expect(asked).toEqual(['beforeunload']);
});

// Review of 6fff89265: a reload kept the Results entry as a second Search entry, so the first Back
// after it did nothing, and Forward after Back and a reload showed an empty Results tab.
test('after a reload, Back leaves at once and Forward never opens the results that the reload took', async ({ page }) => {
  const asked = dialogs(page);
  await openAfterAnotherPage(page);
  await runOnce(page);
  await reload(page);
  await described(page);
  expect(asked).toEqual(['beforeunload']);
  await expectTab(page, 'search');
  await expect.poll(() => page.evaluate(() => history.state)).toBeNull();
  await page.goBack();
  await expect(page).toHaveURL(/\/favicon\.svg$/);
  expect(asked).toEqual(['beforeunload']);

  await openSearch(page);
  await runOnce(page);
  await page.goBack();
  await expectTab(page, 'search');
  await reload(page);
  await described(page);
  await page.goForward();
  await expect.poll(() => page.evaluate(() => history.state)).toBeNull();
  await expectTab(page, 'search');
  await expect(page.getByTestId('results-run-a-search')).toHaveCount(0);
  await page.goBack();
  await expect(page).toHaveURL(/\/favicon\.svg$/);
});
