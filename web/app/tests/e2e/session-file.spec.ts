// "Save session" and "Open session…" (line WPUB, S15E; docs/web/session_file.md) through the real application: a session saved,
// the page loaded again and the file opened gives the same results, downloads and "Edit Search"; a cut file and Cancel change
// nothing. The tests run with the FakeEngine build and with the engine build (LOSAT_WEB_REACTORS).
import { readFileSync } from 'node:fs';
import { expect, type Page } from '@playwright/test';
import { axeViolations } from './support/axe';
import { openParameters, openSearch, paste, pickRun, settled, storedOutputs, submit, waitStatus } from './support/search';
import { test } from './support/test';

const QUERY = '>q1 first\nTTGACCGATCAAGGCATTCGGATCCATGCAAGTTCGACCTGAAGTCCATTGACGGTACCA\n>q2 second\nGGCATTCGGATCCATGCAAGTTCGACCTGAAG\n';
const SUBJECT = '>s1\nACGTTTGACCGATCAAGGCATTCGGATCCATGCAAGTTCGACCTGAAGTCCATTGACGGTACCATTGG\n';

test.setTimeout(300_000);
const SESSION_TIMEOUT = 60_000;
// As in settings.spec.ts: a listener that stays, so that Firefox opens no dialog of its own.
test.beforeEach(({ context }) => {
  context.on('page', (page) => page.on('filechooser', () => undefined));
});

const message = (page: Page) => page.getByTestId('session-message');

async function searchTwice(page: Page): Promise<void> {
  await openSearch(page);
  for (const [run, query, wordSize] of [[1, QUERY, '16'], [2, QUERY.slice(0, QUERY.indexOf('>q2')), '20']] as const) {
    await page.getByTestId('tab-search').click();
    await paste(page, 'query', query);
    // A subject for each run: the form keeps an input that it already has.
    await paste(page, 'subject', SUBJECT.replaceAll('s1', `s${run}`));
    await openParameters(page);
    await page.getByTestId('param-word_size').selectOption(wordSize);
    await submit(page);
    await waitStatus(page, run, 'completed');
  }
}

async function save(page: Page): Promise<{ name: string; bytes: Buffer }> {
  await page.getByTestId('tab-results').click();
  const [download] = await Promise.all([page.waitForEvent('download'), page.getByTestId('session-save').click()]);
  return { name: download.suggestedFilename(), bytes: readFileSync((await download.path())!) };
}

async function open(page: Page, name: string, bytes: Buffer): Promise<void> {
  await page.getByTestId('tab-results').click();
  const [chooser] = await Promise.all([page.waitForEvent('filechooser'), page.getByTestId('session-open').click()]);
  await chooser.setFiles({ name, mimeType: 'application/gzip', buffer: bytes });
}

/** Waits until the page says what came of a saving or an opening: Firefox took over 5 s for one on a busy machine. */
async function said(page: Page, text: string | RegExp): Promise<void> {
  await expect(page.getByTestId('session-progress')).toBeHidden({ timeout: SESSION_TIMEOUT });
  await expect(message(page)).toContainText(text);
}

/** An input as the form has it: its name and records. */
const source = (page: Page, role: 'query' | 'subject') => page.getByTestId(`${role}-source-0`).innerText();

/** What the page shows of a run, its stored outputs, and what "Edit Search" puts into the form: the inputs and the options. */
async function shown(page: Page, run: number) {
  await pickRun(page, run);
  await expect(page.getByTestId('results-hits')).toHaveAttribute('data-run', String(run));
  const summary = await page.getByTestId('results-summary').innerText();
  const hits = await page.getByTestId('results-hits').innerText();
  const stored = await storedOutputs(page, run);
  await editSearch(page, run);
  return { summary, hits, stored, query: await source(page, 'query'), subject: await source(page, 'subject'), wordSize: await page.getByTestId('param-word_size').inputValue() };
}

/** Puts the search of a run into the form, whose inputs are then those of the run; they were named by Run `first`. */
async function editSearch(page: Page, run: number, first = run): Promise<void> {
  await pickRun(page, run);
  await page.getByTestId('results-edit-search').click();
  for (const role of ['query', 'subject'] as const) {
    await expect(page.getByTestId(`${role}-source-0`)).toContainText(`losat-run${first}-`, { timeout: SESSION_TIMEOUT });
    await settled(page, role);
  }
  await openParameters(page);
}

test('a saved session opens after a reload with the same results, downloads and Edit Search', async ({ page }) => {
  await searchTwice(page);
  const before = [await shown(page, 1), await shown(page, 2)];
  // The comparison below is of something: each run has its own query and word size.
  expect(before[0]!.query).toContain('2 records');
  expect(before[1]!.query).toContain('1 record');
  expect(before.map(({ wordSize }) => wordSize)).toEqual(['16', '20']);
  const file = await save(page);
  expect(file.name).toMatch(/^losat-session-\d{8}-\d{6}\.losat-session\.gz$/);
  await said(page, 'with Runs 1 and 2.');
  expect(await axeViolations(page, ['[data-testid="results-panel"]'])).toEqual([]);
  // The page asks before it is left, as it holds results.
  page.on('dialog', (dialog) => void dialog.accept());
  await openSearch(page);
  await open(page, file.name, file.bytes);
  await said(page, `Opened Runs 1 and 2 from ${file.name}.`);
  await expect(page.getByTestId('results-run').locator('option:checked')).toHaveAttribute('data-testid', 'run-2-option');
  expect([await shown(page, 1), await shown(page, 2)]).toEqual(before);
  // Beside the runs of the page, under free numbers, and the next search after them.
  await open(page, file.name, file.bytes);
  await said(page, `Opened Runs 3 and 4 from ${file.name}. Runs 1 and 2 of the file are Runs 3 and 4 here.`);
  // The message is closed by the user, or goes with the next search.
  await page.getByTestId('session-message-close').click();
  await expect(message(page)).toBeHidden();
  await expect(page.getByTestId('session-open')).toBeFocused();
  await save(page);
  await said(page, 'with Runs 1 to 4.');
  // Also after another tab: the focus goes to the button that started it.
  await page.getByTestId('tab-search').click();
  await page.getByTestId('tab-results').click();
  await page.getByTestId('session-message-close').focus();
  await page.keyboard.press('Enter');
  await expect(page.getByTestId('session-save')).toBeFocused();
  await editSearch(page, 3, 1);
  await submit(page);
  await waitStatus(page, 5, 'completed');
  await expect(message(page)).toBeHidden();
  // The search of the opened run, made again, writes what the first one wrote.
  const { outputs } = await storedOutputs(page, 5);
  expect(outputs[6]).toEqual(before[0]!.stored.outputs[6]);
});

test('a cut session file and Cancel leave the page as it is', async ({ page }) => {
  await searchTwice(page);
  const file = await save(page);
  await open(page, 'cut.gz', file.bytes.subarray(0, file.bytes.length - 20));
  await said(page, 'cut.gz was not opened. This is not a LOSAT Web session file, or it is damaged or incomplete');
  await expect(message(page)).toHaveAttribute('data-kind', 'error');
  // The file never ends, so that Cancel comes while it is read.
  await page.evaluate(() => {
    File.prototype.stream = () => new ReadableStream();
  });
  await open(page, file.name, file.bytes);
  await expect(page.getByTestId('session-progress')).toContainText(`Opening ${file.name}…`);
  await page.getByTestId('session-cancel').click();
  await expect(page.getByTestId('session-progress')).toBeHidden();
  await expect(page.getByTestId('session-open')).toBeFocused();
  await expect(page.getByTestId('results-run').locator('option:not([disabled])')).toHaveCount(2);
});
