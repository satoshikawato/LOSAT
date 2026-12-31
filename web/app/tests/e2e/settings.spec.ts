// "Save settings", "Load settings…" and "Edit Search" (line WPUB, S15B; REQ-15) through the real application: the search
// conditions of the form as a file, those of a file back in a new tab, a file that is not one, and a run's search back in the
// form with its inputs, after a question where the form holds an input that was not searched. The tests run with the FakeEngine build and with the engine build (LOSAT_WEB_REACTORS).
import { mkdirSync, readFileSync, utimesSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { expect, type Page, type TestInfo } from '@playwright/test';
import { axeViolations } from './support/axe';
import { BUILD_HAS_ENGINE, storageStarted } from './support/browser';
import { COUNTS, stubCountsSite } from './support/counts-site';
import { REPOSITORY } from './support/harness-server';
import { tabBack } from './support/keyboard';
import { described, openFiles, openParameters, openSearch, paste, pickRun, program, result, settled, submit, task, waitStatus } from './support/search';
import { test } from './support/test';

/** A folder for the pictures of the screens; none are taken without it. */
const SCREENS = process.env['LOSAT_WEB_SCREENS'];

const QUERY = '>q1 first\nTTGACCGATCAAGGCATTCGGATCCATGCAAGTTCGACCTGAAGTCCATTGACGGTACCA\n>q2 second\nGGCATTCGGATCCATGCAAGTTCGACCTGAAG\n';
const SUBJECT = '>s1\nACGTTTGACCGATCAAGGCATTCGGATCCATGCAAGTTCGACCTGAAGTCCATTGACGGTACCATTGG\n';
const PROTEIN_QUERY = '>p1\nTMAGRVELVTGPMFAGKSTYLKNIYQQENGGNKHCLFVKHSLETRYGCGTGTIVTHAGEV\n';
const OTHER_PROTEIN = '>p2\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVK\n';
const DATABASE = 'cpXg';
const DATABASE_FILES = ['phr', 'pin', 'psq', 'pdb', 'pog', 'pos', 'pot', 'ptf', 'pto'].map((extension) => ({
  name: `${DATABASE}.${extension}`,
  mimeType: 'application/octet-stream',
  buffer: readFileSync(join(REPOSITORY, 'LOSAT/tests/db_search/multidb', `${DATABASE}.${extension}`)),
}));

/**
 * blastp's database with taxonomy IDs (LOSAT/tests/db_search/taxfilter), and lists of one of them. Without the taxonomy file
 * BLAST+ warns that the database cannot be filtered by a list, and searches all of it.
 */
const TAXA = join(REPOSITORY, 'LOSAT/tests/db_search/taxfilter');
const TAXA_DATABASE = ['phr', 'pin', 'psq', 'pdb', 'pog', 'pos', 'pot', 'ptf', 'pto']
  .map((extension) => `tfp.${extension}`)
  .concat('taxonomy4blast.sqlite3')
  .map((name) => ({ name, mimeType: 'application/octet-stream', buffer: readFileSync(join(TAXA, name)) }));
const taxidList = (taxid: number) => ({ name: 'taxa.txt', mimeType: 'text/plain', buffer: Buffer.from(`${taxid}\n`) });
const TAXID_LIST = taxidList(9606);
/** What blastp finds of `q.faa` in the sequences of each list's taxon. */
const TAXON_HITS = { 9606: ['P69905.2', 'P09105.2', 'P02008.2'], 9598: ['P01935.1'] } as const;

/** WindowMasker counts with other thresholds than those of taxonomy ID 562: as many bytes, and the search below finds more. */
const OTHER_COUNTS = Buffer.from(COUNTS);
const THRESHOLDS = 4151;
for (let i = 0; i < 4; i++) OTHER_COUNTS.writeUInt32LE(5000 + i, THRESHOLDS + 4 * i);

test.setTimeout(300_000);

const message = (page: Page) => page.getByTestId('settings-message');

async function saveSettings(page: Page): Promise<{ name: string; bytes: Buffer }> {
  const [download] = await Promise.all([page.waitForEvent('download'), page.getByTestId('settings-save').click()]);
  return { name: download.suggestedFilename(), bytes: readFileSync((await download.path())!) };
}

// A listener that stays from the page's opening: Playwright keeps the browser's own file dialog away only while the page has
// one. With the waiter of each load alone, Firefox gave no chooser in 1 of about 15 loads, and none for that input afterwards,
// as for one whose own dialog is open (the button's click and input.click() ran, with a user's activation).
test.beforeEach(({ context }) => {
  context.on('page', (page) => page.on('filechooser', () => undefined));
});

async function loadSettings(page: Page, name: string, content: string | Buffer): Promise<void> {
  const [chooser] = await Promise.all([page.waitForEvent('filechooser'), page.getByTestId('settings-load').click()]);
  await chooser.setFiles({ name, mimeType: 'application/json', buffer: Buffer.from(content) });
}

/** A settings file with these fields in place of a saved one's. */
const settingsText = (fields: Record<string, unknown>): string =>
  JSON.stringify({ format: 'LOSAT Web search settings', schema: 1, program: 'blastn', options: [], threads: 'auto', ...fields });

/** The run's options as the results page shows them. */
async function runOptions(page: Page, run: number): Promise<string> {
  await pickRun(page, run);
  return ((await page.getByTestId('results-run-options').textContent()) ?? '').replace(/\s+/g, ' ').trim();
}

/** "Edit Search" of a run: the form comes into view at once, without the question. */
async function editSearch(page: Page, run: number): Promise<void> {
  await pickRun(page, run);
  await page.getByTestId('results-edit-search').click();
  await searchShown(page);
}

/** The form of `q.faa` against the database, with the box of the lists open. */
async function openTaxaSearch(page: Page): Promise<void> {
  await openSearch(page);
  await program(page, 'blastp');
  await paste(page, 'query', readFileSync(join(TAXA, 'q.faa'), 'utf8'));
  await page.getByTestId('subject-source-database').check();
  await page.getByTestId('subject-db-files-input').setInputFiles(TAXA_DATABASE);
  await expect(page.getByTestId('subject-db-selected')).toContainText('tfp');
  await page.getByTestId('subject-db-filters-toggle').click();
}

/** The form of a blastn search that the counts change, with the box of "Species-specific repeats filter for:" checked. */
async function openCountsSearch(page: Page): Promise<void> {
  const input = (name: string) => ({ name, text: readFileSync(join(REPOSITORY, 'LOSAT/tests/fixtures/blastn_regression/inputs', name)) });
  await openSearch(page);
  await openFiles(page, 'query', [input('wm_query.fa')]);
  await openFiles(page, 'subject', [input('s60k.fa')]);
  await task(page, 'blastn');
  await openParameters(page);
  await page.getByTestId('param-window_masker_db').check();
}

/** Runs the search of the form under this title, as Run `run`: its hits. */
async function hitsOf(page: Page, run: number, title: string): Promise<string> {
  await page.getByTestId('job-title').fill(title);
  await submit(page);
  await waitStatus(page, run, 'completed');
  return (await result(page, run, 6)).output;
}

/** The run has the hits of the list's taxon; the test engine has no hits of its own. */
async function hasHitsOf(page: Page, run: number, taxid: keyof typeof TAXON_HITS): Promise<void> {
  if (!BUILD_HAS_ENGINE) return;
  const lines = (await result(page, run, 6)).output.split('\n').filter((line) => line !== '');
  expect(lines.map((line) => line.split('\t')[1]), `the hits of Run ${run}`).toEqual(TAXON_HITS[taxid]);
}

/** A folder of files that the browser reads from the disk, unlike those of `openFiles`: writes one, or writes it anew. */
function filesOnDisk(info: TestInfo): (name: string, content: string | Buffer) => string {
  const folder = info.outputPath('files');
  mkdirSync(folder, { recursive: true });
  let written = 0;
  return (name, content) => {
    const path = join(folder, name);
    writeFileSync(path, content);
    // WebKit tells a changed file by the second of its time.
    const time = Date.now() / 1000 - 1000 + 10 * written++;
    utimesSync(path, time, time);
    return path;
  };
}

async function searchShown(page: Page): Promise<void> {
  await expect(page.getByTestId('tab-search')).toHaveAttribute('aria-selected', 'true');
  await expect(page.getByTestId('tab-search')).toBeFocused();
  await expect(replaceDialog(page)).toBeHidden();
}

const replaceDialog = (page: Page) => page.getByTestId('replace-input-dialog');

/** The question of "Edit Search", with the focus on the choice that keeps the form. */
async function asks(page: Page, title: string, text: string): Promise<void> {
  await expect(replaceDialog(page)).toBeVisible();
  await expect(replaceDialog(page).getByRole('heading')).toHaveText(title);
  await expect(page.getByTestId('replace-input-message')).toHaveText(text);
  await expect(page.getByTestId('replace-input-cancel')).toBeFocused();
}

/** The page at 1280 and 390 px: no wider than the window, nothing for axe; a picture where LOSAT_WEB_SCREENS names a folder. */
async function look(page: Page, name: string, target: string, part = 'main'): Promise<void> {
  for (const width of [1280, 390]) {
    await page.setViewportSize({ width, height: 900 });
    expect(await page.evaluate(() => document.documentElement.scrollWidth - window.innerWidth), `${name} at ${width} px`).toBeLessThanOrEqual(0);
    expect(await axeViolations(page, [part]), `axe: ${name} at ${width} px`).toEqual([]);
    if (SCREENS !== undefined) {
      await page.getByTestId(target).scrollIntoViewIfNeeded();
      await page.screenshot({ path: join(SCREENS, `${name}-${width}.png`) });
    }
  }
  await page.setViewportSize({ width: 1280, height: 900 });
}

test('Save settings writes a file without the inputs; Load settings gives the same search in a new tab', async ({ page, context }) => {
  await openSearch(page);
  await paste(page, 'query', QUERY);
  await paste(page, 'subject', SUBJECT);
  await task(page, 'blastn');
  await page.getByTestId('threads').selectOption('1');
  await openParameters(page);
  await page.getByTestId('param-evalue').fill('1e-3');
  await page.getByTestId('param-word_size').selectOption('7');
  await look(page, 'form', 'settings-save');
  const { name, bytes } = await saveSettings(page);
  expect(name).toBe('losat-settings-blastn.json');
  const saved = JSON.parse(bytes.toString('utf8')) as Record<string, unknown>;
  expect(saved).toMatchObject({ format: 'LOSAT Web search settings', schema: 1, program: 'blastn', threads: 1 });
  expect(saved.options).toEqual(expect.arrayContaining(['-task', 'blastn', '-evalue', '1e-3', '-word_size', '7']));
  expect(bytes.toString('utf8')).not.toMatch(/TTGACCGATC|q1|-query|-subject/);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  const options = await runOptions(page, 1);

  const other = await context.newPage();
  await openSearch(other);
  await program(other, 'blastp');
  await openParameters(other);
  await loadSettings(other, name, bytes);
  await expect(message(other)).toHaveText(`Loaded ${name}.`);
  await expect(message(other)).toHaveAttribute('data-kind', 'info');
  await expect(other.getByTestId('announce-status')).toHaveText(`Loaded ${name}.`);
  await expect(other.getByTestId('program-blastn')).toBeChecked();
  await expect(other.getByTestId('param-task-blastn')).toBeChecked();
  await expect(other.getByTestId('param-evalue')).toHaveValue('1e-3');
  await expect(other.getByTestId('threads')).toHaveValue('1');
  await paste(other, 'query', QUERY);
  await paste(other, 'subject', SUBJECT);
  await submit(other);
  await waitStatus(other, 1, 'completed');
  expect(await runOptions(other, 1)).toBe(options);
  // A search that was started ends what was said of the file.
  await other.getByTestId('tab-search').click();
  await expect(message(other)).toHaveCount(0);
});

test('Load settings names each option that the form did not take, and refuses a file that is not one without a change', async ({ page }) => {
  await openSearch(page);
  await paste(page, 'query', QUERY);
  await openParameters(page);
  await loadSettings(page, 'other.json', settingsText({ options: ['-evalue', '0.5', '-query_loc', '5-900', '-no_such_option', 'x'] }));
  await expect(message(page)).toHaveAttribute('data-kind', 'partial');
  await expect(message(page)).toContainText('Loaded other.json.');
  await expect(message(page)).toContainText('Not applied:');
  await expect(page.getByTestId('settings-not-applied')).toContainText('-query_loc 5-900 (');
  await expect(page.getByTestId('param-evalue')).toHaveValue('0.5');
  await expect(page.getByTestId('query-source-0')).toBeVisible();
  await look(page, 'not-applied', 'settings-message');

  for (const [name, content, why] of [
    ['notes.txt', 'my notes', 'It is not a LOSAT Web settings file: it is not JSON.'],
    ['newer.json', settingsText({ schema: 2 }), 'A newer LOSAT Web saved it: its "schema" is 2, and this one reads 1.'],
    ['blastz.json', settingsText({ program: 'blastz' }), '"program" must be one of '],
  ] as const) {
    await loadSettings(page, name, content);
    await expect(message(page)).toHaveAttribute('data-kind', 'error');
    await expect(message(page)).toContainText(`${name} was not loaded. ${why}`);
    await expect(page.getByTestId('announce-alert')).toContainText(`${name} was not loaded. ${why}`);
    await expect(page.getByTestId('param-evalue')).toHaveValue('0.5');
  }
  await look(page, 'refused', 'settings-message');
  await page.getByTestId('restore-defaults').click();
  await expect(page.getByTestId('param-evalue')).toHaveValue('10');
  await expect(message(page)).toHaveCount(0);
});

test('Load settings shows a value of a list in another spelling that BLAST+ reads, and searches with it', async ({ page }) => {
  await openSearch(page);
  await openParameters(page);
  await loadSettings(page, 'mine.json', settingsText({ program: 'blastp', options: ['-comp_based_stats', 'T'] }));
  await expect(message(page)).toHaveText('Loaded mine.json.');
  const statistics = page.getByTestId('param-comp_based_stats');
  await expect(statistics).toHaveValue('T');
  await expect(statistics.locator('option:checked')).toHaveText('T');
  await paste(page, 'query', PROTEIN_QUERY);
  await paste(page, 'subject', PROTEIN_QUERY);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  expect(await runOptions(page, 1)).toContain('-comp_based_stats T');
  await page.getByTestId('tab-search').click();
  await statistics.selectOption('1');
  await expect(statistics.locator('option[value="T"]')).toHaveCount(0);
});

test('Edit Search asks before it replaces a query or a subject that was not searched; Cancel leaves the form as it was', async ({ page }) => {
  await openSearch(page);
  await paste(page, 'query', QUERY);
  await paste(page, 'subject', SUBJECT);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  // The form holds what the run read: there is nothing to ask.
  await editSearch(page, 1);

  // A search that is not started yet.
  await page.getByTestId('subject-input').fill('');
  await program(page, 'blastp');
  await paste(page, 'query', PROTEIN_QUERY);
  await openFiles(page, 'subject', [{ name: 'my proteins.faa', text: OTHER_PROTEIN }]);
  await page.getByTestId('job-title').fill('Not started');
  await openParameters(page);
  await page.getByTestId('param-evalue').fill('0.5');
  const { bytes } = await saveSettings(page);
  const edit = page.getByTestId('results-edit-search');
  const question = [
    'Replace the query and the subject with those of Run 1?',
    'The query (1 pasted sequence) and the subject (my proteins.faa) in the form have not been searched. This cannot be undone.',
  ] as const;
  await pickRun(page, 1);
  // By the keyboard, so that the button has the focus to get back: WebKit on macOS gives it to no button that is clicked.
  await edit.focus();
  await page.keyboard.press('Enter');
  await asks(page, ...question);
  await look(page, 'question', 'replace-input-dialog', '[data-testid="replace-input-dialog"]');
  await page.getByTestId('replace-input-cancel').click();
  await expect(replaceDialog(page)).toBeHidden();
  await expect(edit).toBeFocused();
  // The keyboard alone: Escape, and Enter on Cancel.
  for (const key of ['Escape', 'Enter']) {
    await page.keyboard.press('Enter');
    await asks(page, ...question);
    await page.keyboard.press(key);
    await expect(replaceDialog(page)).toBeHidden();
    await expect(edit).toBeFocused();
    await expect(page.getByTestId('tab-results')).toHaveAttribute('aria-selected', 'true');
  }
  await page.getByTestId('tab-search').click();
  await expect(page.getByTestId('program-blastp')).toBeChecked();
  await expect(page.getByTestId('query-input')).toHaveValue(PROTEIN_QUERY);
  await expect(page.getByTestId('subject-source-0')).toContainText('my proteins.faa');
  await expect(page.getByTestId('job-title')).toHaveValue('Not started');
  await expect(message(page)).toHaveCount(0);
  expect((await saveSettings(page)).bytes.equals(bytes)).toBe(true);

  // Once it was searched there is nothing to ask.
  await submit(page);
  await waitStatus(page, 2, 'completed');
  await editSearch(page, 1);
  await expect(page.getByTestId('program-blastn')).toBeChecked();
  await settled(page, 'subject');
  await expect(page.getByTestId('query-source-0')).toContainText('2 records');
  await editSearch(page, 2);
  await expect(page.getByTestId('program-blastp')).toBeChecked();
  await expect(page.getByTestId('job-title')).toHaveValue('Not started');
  await expect(page.getByTestId('subject-source-0')).toContainText('my proteins.faa');
});

test('Edit Search gives a FASTA run back to the form, with the inputs that the form no longer has', async ({ page }) => {
  await openSearch(page);
  await openFiles(page, 'query', [{ name: 'reads.fna', text: QUERY }]);
  await openFiles(page, 'subject', [{ name: 'genome.fna', text: SUBJECT }]);
  await page.getByTestId('job-title').fill('First look');
  await task(page, 'dc-megablast');
  await openParameters(page);
  await page.getByTestId('param-evalue').fill('0.01');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  const options = await runOptions(page, 1);
  await look(page, 'results', 'results-edit-search');

  // Another search in the form: other inputs, another mode.
  await page.getByTestId('tab-search').click();
  for (const role of ['query', 'subject']) await page.getByTestId(`${role}-source-0-remove`).click();
  await program(page, 'blastp');
  await paste(page, 'query', PROTEIN_QUERY);
  await page.getByTestId('job-title').fill('Other');

  await pickRun(page, 1);
  await page.getByTestId('results-edit-search').click();
  await asks(page, 'Replace the query with that of Run 1?', 'The query (1 pasted sequence) in the form has not been searched. This cannot be undone.');
  // "Replace" is before "Cancel".
  await tabBack(page);
  await expect(page.getByTestId('replace-input-confirm')).toBeFocused();
  await page.keyboard.press('Enter');
  await searchShown(page);
  await expect(page.getByTestId('program-blastn')).toBeChecked();
  await described(page);
  await expect(page.getByTestId('job-title')).toHaveValue('First look');
  await expect(page.getByTestId('param-task-dc-megablast')).toBeChecked();
  await expect(page.getByTestId('param-evalue')).toHaveValue('0.01');
  await settled(page, 'query');
  await settled(page, 'subject');
  await expect(page.getByTestId('query-source-0')).toContainText('reads.fna');
  await expect(page.getByTestId('subject-source-0')).toContainText('genome.fna');
  await expect(page.getByTestId('query-source-1')).toHaveCount(0);
  await expect(message(page)).toHaveCount(0);
  await look(page, 'edited', 'program-tabs');

  await submit(page);
  await waitStatus(page, 2, 'completed');
  expect(await runOptions(page, 2)).toBe(options);
});

test('Edit Search of a -db run asks for the database that the form no longer has', async ({ page }) => {
  await openSearch(page);
  await program(page, 'blastp');
  await paste(page, 'query', PROTEIN_QUERY);
  await page.getByTestId('subject-source-database').check();
  await page.getByTestId('subject-db-files-input').setInputFiles(DATABASE_FILES);
  await expect(page.getByTestId('subject-db-selected')).toContainText(DATABASE);
  await submit(page);
  await waitStatus(page, 1, 'completed');

  // The form still has it: nothing to say.
  await editSearch(page, 1);
  await expect(page.getByTestId('subject-db-selected')).toContainText(DATABASE);
  await expect(message(page)).toHaveCount(0);

  await page.getByTestId('subject-db-clear').click();
  await editSearch(page, 1);
  await expect(message(page)).toHaveText(`Loaded Run 1. Choose the database ${DATABASE} again.`);
  await expect(message(page)).toHaveAttribute('data-from', 'run');
  await expect(message(page)).toBeInViewport();
  await expect(page.getByTestId('subject-db-reload')).toContainText(`Previous database: ${DATABASE}.`);
  await look(page, 'database-again', 'settings-message');
  await page.getByTestId('run-losat').click();
  await expect(page.getByTestId('search-message')).toBeVisible();
  await expect(message(page)).toBeVisible();
  await page.getByTestId('subject-db-files-input').setInputFiles(DATABASE_FILES);
  await expect(page.getByTestId('subject-db-selected')).toContainText(DATABASE);
  await expect(message(page)).toHaveCount(0);
  await submit(page);
  await waitStatus(page, 2, 'completed');
});

test('Edit Search gives each run its own query where the file in the form was changed on the disk after it was opened', async ({ page }, testInfo) => {
  // Texts with the same name, IDs and size, so that the page has to read the file to tell them apart: two with the record
  // lengths of the query too, and one with the sequences of its records exchanged, which the test engine also answers otherwise.
  const edited = QUERY.replace('TTGACCGATCAAGGCA', 'ACACGTGTACACGTGT');
  const notSearched = QUERY.replaceAll('TTGACC', 'CCAGTT').replaceAll('GGCATT', 'TTACGG');
  const [first, second] = QUERY.split('>').slice(1).map((record) => record.split('\n')) as [string[], string[]];
  const exchanged = `>${first[0]}\n${second[1]}\n>${second[0]}\n${first[1]}\n`;
  expect([edited, notSearched, exchanged].map((text) => text.length)).toEqual([QUERY.length, QUERY.length, QUERY.length]);
  const write = filesOnDisk(testInfo);
  const open = async (name: string, text: string) => {
    await page.getByTestId('tab-search').click();
    if ((await page.getByTestId('query-source-0').count()) > 0) await page.getByTestId('query-source-0-remove').click();
    await page.getByTestId('query-files').setInputFiles(write(name, text));
    await settled(page, 'query');
  };
  const changeOnDisk = (name: string) => write(name, '>other\nACGT\n');

  await openSearch(page);
  await openFiles(page, 'subject', [{ name: 'genome.fna', text: SUBJECT }]);
  let runs = 0;
  const run = async (): Promise<string> => {
    await submit(page);
    await waitStatus(page, ++runs, 'completed');
    return (await result(page, runs, 7)).output;
  };
  const search = async (text: string): Promise<string> => {
    await open('q.fasta', text);
    await page.getByTestId('job-title').fill(`Search ${runs + 1}`);
    return run();
  };
  const givesBack = async (number: number, output: string) => {
    await editSearch(page, number);
    await expect(message(page)).toHaveCount(0);
    await expect(page.getByTestId('job-title')).toHaveValue(`Search ${number}`);
    await settled(page, 'query');
    await expect(page.getByTestId('query-source-0')).toContainText('q.fasta');
    await expect(page.getByTestId('query-source-0')).toContainText('2 records');
    expect(await run(), `Run ${number} again`).toBe(output);
  };
  const output = await search(QUERY);
  await search(edited);
  // The form has the file that Run 2 read. It was searched, so there is nothing to ask.
  changeOnDisk('q.fasta');
  await givesBack(1, output);
  // The edit is undone. Firefox does not refuse to read a file that changed: it gives the text of now, here that of Run 1.
  const other = await search(exchanged);
  expect(other).not.toBe(output);
  write('q.fasta', QUERY);
  await givesBack(1, output);
  // The file that the run itself read.
  expect(await search(exchanged)).toBe(other);
  changeOnDisk('q.fasta');
  await givesBack(6, other);

  // One that no run has searched is asked about by its name.
  await open('other.fasta', notSearched);
  changeOnDisk('other.fasta');
  await pickRun(page, 1);
  await page.getByTestId('results-edit-search').click();
  await asks(page, 'Replace the query with that of Run 1?', 'The query (other.fasta) in the form has not been searched. This cannot be undone.');
  await page.getByTestId('replace-input-confirm').click();
  await searchShown(page);
  await expect(page.getByTestId('query-source-0')).toContainText('q.fasta');
  await expect(message(page)).toHaveCount(0);
});

test('Edit Search gives a run its own query where its options read the file again, and the file was changed on the disk', async ({ page }, testInfo) => {
  const write = filesOnDisk(testInfo);
  const edited = QUERY.replace('TTGACCGATCAAGGCA', 'ACACGTGTACACGTGT');
  expect(edited).toHaveLength(QUERY.length);
  const title = page.getByTestId('job-title');
  await openSearch(page);
  await openFiles(page, 'subject', [{ name: 'genome.fna', text: SUBJECT }]);
  await page.getByTestId('query-files').setInputFiles(write('q.fasta', edited));
  await settled(page, 'query');
  await title.fill('plain');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  const { output } = await result(page, 1, 6);

  // -parse_deflines has the file read with other IDs, and Run 1 reads it without the option again.
  await openParameters(page);
  await page.getByTestId('param-extra').fill('-parse_deflines');
  await settled(page, 'query');
  await title.fill('parsed');
  await submit(page);
  await waitStatus(page, 2, 'completed');
  write('q.fasta', QUERY);
  await editSearch(page, 1);
  await expect(message(page)).toHaveCount(0);
  await expect(title).toHaveValue('plain');
  await settled(page, 'query');
  await submit(page);
  await waitStatus(page, 3, 'completed');
  expect((await result(page, 3, 6)).output).toBe(output);

  // The text that the disk has now gives another output.
  await page.getByTestId('query-source-0-remove').click();
  await page.getByTestId('query-files').setInputFiles(join(testInfo.outputPath('files'), 'q.fasta'));
  await settled(page, 'query');
  await submit(page);
  await waitStatus(page, 4, 'completed');
  if (BUILD_HAS_ENGINE) expect((await result(page, 4, 6)).output).not.toBe(output);
});

test('Edit Search gives a run of several separate searches its own subject alone, and asks about a file that was added', async ({ page }) => {
  await openSearch(page);
  await paste(page, 'query', QUERY);
  await openFiles(page, 'subject', [{ name: 's.fna', text: SUBJECT }, { name: 't.fna', text: SUBJECT.replace('>s1', '>t1') }]);
  await page.getByTestId('subject-mode-separate').check();
  const button = page.getByTestId('run-losat');
  await expect(button).toHaveText('Run LOSAT (2 runs)');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await waitStatus(page, 2, 'completed');
  const { output } = await result(page, 2, 7);

  // Both files were searched: there is nothing to ask, and Run 2 is a search of one of them.
  const ofRun2 = async () => {
    await expect(page.getByTestId('subject-source-0')).toContainText('t.fna');
    await expect(page.getByTestId('subject-source-1')).toHaveCount(0);
    await expect(message(page)).toHaveCount(0);
    await settled(page, 'subject');
    await expect(button).toHaveText('Run LOSAT');
  };
  await editSearch(page, 2);
  await ofRun2();

  await openFiles(page, 'subject', [{ name: 'new.fna', text: SUBJECT.replace('>s1', '>n1 not searched') }]);
  await page.getByTestId('subject-mode-separate').check();
  await expect(button).toHaveText('Run LOSAT (2 runs)');
  await pickRun(page, 2);
  await page.getByTestId('results-edit-search').click();
  await asks(page, 'Replace the subject with that of Run 2?', 'The subject (new.fna) in the form has not been searched. This cannot be undone.');
  await page.getByTestId('replace-input-confirm').click();
  await searchShown(page);
  await ofRun2();
  await submit(page);
  await waitStatus(page, 3, 'completed');
  await expect(page.getByTestId('run-4-option')).toHaveCount(0);
  expect((await result(page, 3, 7)).output).toBe(output);
});

test('Edit Search asks for the list file of a -db run, and Save settings names it as not saved until it is chosen', async ({ page }) => {
  const asked = page.getByTestId('db-filter-taxidlist-asked');
  const list = page.getByTestId('db-filter-taxidlist-input');
  const left = page.getByTestId('settings-not-applied').getByRole('listitem');
  await openTaxaSearch(page);
  await list.setInputFiles(TAXID_LIST);
  await expect(page.getByTestId('db-filter-taxidlist-name')).toContainText('taxa.txt (');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  const options = await runOptions(page, 1);
  expect(options).toContain('-taxidlist taxa.txt');
  await hasHitsOf(page, 1, 9606);

  // The form still has the file: nothing to say, and all of it is saved but its text.
  await editSearch(page, 1);
  await expect(asked).toHaveCount(0);
  await expect(message(page)).toHaveCount(0);

  await page.getByTestId('db-filter-taxidlist-remove').click();
  await editSearch(page, 1);
  await expect(asked).toHaveText('Choose taxa.txt again.');
  await expect(asked).toBeVisible();
  await expect(message(page)).toHaveAttribute('data-kind', 'partial');
  await expect(message(page)).toContainText('Loaded Run 1.');
  await expect(message(page)).toContainText('Not applied:');
  await expect(left).toHaveText(['-taxidlist taxa.txt (choose the file)']);
  await look(page, 'list-again', 'db-filter-taxidlist-asked');
  await page.getByTestId('run-losat').click();
  await expect(page.getByTestId('search-message')).toHaveText('Choose the file taxa.txt again (-taxidlist).');
  await expect(page.getByTestId('run-2-option')).toHaveCount(0);

  await openParameters(page);
  const { bytes } = await saveSettings(page);
  expect(bytes.toString('utf8')).not.toContain('taxidlist');
  await expect(message(page)).toHaveAttribute('data-kind', 'partial');
  await expect(message(page)).toContainText('Saved losat-settings-blastp.json.');
  await expect(message(page)).toContainText('Not saved:');
  await expect(message(page)).not.toContainText('Not applied:');
  await expect(left).toHaveText(['-taxidlist taxa.txt (no file chosen)']);
  await expect(page.getByTestId('announce-status')).toContainText('Not saved: -taxidlist taxa.txt (no file chosen)');
  await look(page, 'not-saved', 'settings-message');

  await list.setInputFiles(TAXID_LIST);
  await expect(asked).toHaveCount(0);
  await expect(page.getByTestId('db-filter-taxidlist-name')).toContainText('taxa.txt (');
  const whole = JSON.parse((await saveSettings(page)).bytes.toString('utf8')) as { options: string[] };
  expect(whole.options).toEqual(expect.arrayContaining(['-db', 'tfp', '-taxidlist', 'taxa.txt']));
  await expect(message(page)).toHaveCount(0);
  await submit(page);
  await waitStatus(page, 2, 'completed');
  expect(await runOptions(page, 2)).toBe(options);
  await hasHitsOf(page, 2, 9606);
});

test('Edit Search asks for the list file of the run where the form has another one of the same name and size', async ({ page }) => {
  const list = page.getByTestId('db-filter-taxidlist-input');
  const title = page.getByTestId('job-title');
  await openTaxaSearch(page);
  await list.setInputFiles(taxidList(9606));
  await title.fill('human');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await hasHitsOf(page, 1, 9606);

  await page.getByTestId('tab-search').click();
  await list.setInputFiles(taxidList(9598));
  await title.fill('chimpanzee');
  await submit(page);
  await waitStatus(page, 2, 'completed');
  await hasHitsOf(page, 2, 9598);

  await editSearch(page, 1);
  await expect(title).toHaveValue('human');
  await expect(message(page)).toContainText('Loaded Run 1.');
  await expect(page.getByTestId('settings-not-applied').getByRole('listitem')).toHaveText(['-taxidlist taxa.txt (choose the file)']);
  await expect(page.getByTestId('db-filter-taxidlist-asked')).toHaveText('Choose taxa.txt again.');
  await list.setInputFiles(taxidList(9606));
  await expect(message(page)).toHaveCount(0);
  await submit(page);
  await waitStatus(page, 3, 'completed');
  await hasHitsOf(page, 3, 9606);
});

test('Edit Search asks for the WindowMasker counts file of the run where it was changed on the disk', async ({ page }, testInfo) => {
  const write = filesOnDisk(testInfo);
  const counts = page.getByTestId('param-window_masker_db-file');
  const missing = 'Choose the WindowMasker counts file.';
  await openCountsSearch(page);
  await page.getByTestId('param-window_masker_db-by').selectOption('file');
  await counts.setInputFiles(write('c.ob', COUNTS));
  const output = await hitsOf(page, 1, 'masked');

  // The file is as it was: nothing to say.
  await editSearch(page, 1);
  await expect(page.getByTestId('param-window_masker_db-name')).toContainText('c.ob');
  await expect(message(page)).toHaveCount(0);

  write('c.ob', OTHER_COUNTS);
  await editSearch(page, 1);
  await expect(page.getByTestId('job-title')).toHaveValue('masked');
  await expect(message(page)).toContainText('Loaded Run 1.');
  await expect(page.getByTestId('settings-not-applied').getByRole('listitem')).toHaveText(['-window_masker_db c.ob (choose the file)']);
  await expect(page.getByTestId('param-window_masker_db')).toBeChecked();
  await expect(page.getByTestId('param-window_masker_db-missing')).toHaveText(missing);
  await look(page, 'counts-again', 'settings-message');
  await page.getByTestId('run-losat').click();
  await expect(page.getByTestId('search-message')).toHaveText(missing);
  await expect(page.getByTestId('run-2-option')).toHaveCount(0);

  await counts.setInputFiles(write('c.ob', COUNTS));
  await expect(message(page)).toHaveCount(0);
  expect(await hitsOf(page, 2, 'masked again')).toBe(output);
  // What the other counts give, which nothing said was another search.
  await counts.setInputFiles(write('c.ob', OTHER_COUNTS));
  const other = await hitsOf(page, 3, 'other counts');
  if (BUILD_HAS_ENGINE) expect(other).not.toBe(output);
});

test('Edit Search says that the WindowMasker counts of the run are no longer kept where those of its taxonomy ID were downloaded anew', async ({ page }) => {
  const site = await stubCountsSite(page);
  const taxid = page.getByTestId('param-window_masker_db-taxid');
  const download = async () => {
    await page.getByTestId('counts-download').click();
    await expect(page.getByTestId('counts-delete')).toBeVisible();
  };
  await openCountsSearch(page);
  await taxid.fill('562');
  await download();
  const output = await hitsOf(page, 1, 'October');

  // The browser keeps the counts of the run: nothing to say.
  await taxid.fill('');
  await editSearch(page, 1);
  await expect(taxid).toHaveValue('562');
  await expect(message(page)).toHaveCount(0);

  await page.getByTestId('counts-delete').click();
  site.file = OTHER_COUNTS;
  site.lastModified = 'Fri, 11 Dec 2026 08:00:00 GMT';
  await download();
  const other = await hitsOf(page, 2, 'December');
  if (BUILD_HAS_ENGINE) expect(other).not.toBe(output);

  await editSearch(page, 1);
  await expect(page.getByTestId('job-title')).toHaveValue('October');
  await expect(message(page)).toContainText('Loaded Run 1.');
  await expect(page.getByTestId('settings-not-applied').getByRole('listitem')).toHaveText(['-window_masker_taxid 562 (this browser does not have the counts of Run 1)']);
  await expect(page.getByTestId('param-window_masker_db')).toBeChecked();
  await expect(taxid).toHaveValue('');
  await look(page, 'counts-gone', 'settings-message');
  await page.getByTestId('run-losat').click();
  await expect(page.getByTestId('search-message')).toHaveText('Enter a taxonomy ID.');
  await expect(page.getByTestId('run-3-option')).toHaveCount(0);

  // The ID typed again is a choice of the counts of now.
  await taxid.fill('562');
  await expect(message(page)).toHaveCount(0);
  await expect(page.getByTestId('counts-delete')).toBeVisible();
  expect(await hitsOf(page, 3, 'December again')).toBe(other);
});

test("Edit Search leaves a download of the counts of the run's taxonomy ID running", async ({ page }) => {
  const site = await stubCountsSite(page);
  const taxid = page.getByTestId('param-window_masker_db-taxid');
  const remove = page.getByTestId('counts-delete');
  const cancel = page.getByTestId('counts-cancel');
  await openCountsSearch(page);
  await taxid.fill('562');
  await page.getByTestId('counts-download').click();
  await expect(remove).toBeVisible();
  const output = await hitsOf(page, 1, 'first');

  await page.getByTestId('tab-search').click();
  await remove.click();
  const open = site.hold();
  await page.getByTestId('counts-download').click();
  await expect(cancel).toBeVisible();
  await expect.poll(() => site.ranges.length).toBe(2);
  await editSearch(page, 1);
  await expect(page.getByTestId('job-title')).toHaveValue('first');
  await expect(message(page)).toHaveAttribute('data-kind', 'partial');
  await expect(message(page)).not.toContainText('stopped');
  await expect(taxid).toHaveValue('562');
  await expect(cancel).toBeVisible();
  open();
  await expect(remove).toBeVisible();
  // Asked once more, from its first byte: the download of before "Edit Search" is the one that ended.
  expect(site.ranges).toEqual([undefined, undefined]);
  expect(await hitsOf(page, 2, 'second')).toBe(output);
});

test('Edit Search says that it stopped the download of the counts of another taxonomy ID, and Continue asks for the rest', async ({ page }) => {
  const site = await stubCountsSite(page, [562, 9606]);
  const taxid = page.getByTestId('param-window_masker_db-taxid');
  const download = page.getByTestId('counts-download');
  const rest = page.getByTestId('counts-continue');
  await openCountsSearch(page);
  // Where the browser keeps nothing across sessions, a download that stopped leaves no part to continue.
  const keeps = (await storageStarted(page)) === 'opfs';
  await taxid.fill('562');
  await download.click();
  await expect(page.getByTestId('counts-delete')).toBeVisible();
  await hitsOf(page, 1, 'first');

  await page.getByTestId('tab-search').click();
  await taxid.fill('9606');
  site.cutAt = 200_000;
  await download.click();
  await expect(page.getByTestId('counts-error')).toContainText('ftp.ncbi.nlm.nih.gov could not be reached');
  const again = keeps ? rest : download;
  const open = site.hold();
  await again.click();
  await expect(page.getByTestId('counts-cancel')).toBeVisible();
  await expect.poll(() => site.ranges.length).toBe(3);
  await editSearch(page, 1);
  open();
  await expect(taxid).toHaveValue('562');
  await expect(message(page)).toHaveAttribute('data-kind', 'info');
  await expect(message(page)).toHaveText(`Loaded Run 1. The download of the counts for 9606 was stopped.${keeps ? ' What was saved stays for Continue.' : ''}`);
  await look(page, 'counts-stopped', 'settings-message');

  await taxid.fill('9606');
  await again.click();
  await expect(page.getByTestId('counts-note')).toHaveText(/ \(2026-10-01, 568\.6\u00a0kB\)$/);
  expect(site.ranges).toHaveLength(4);
  if (keeps) expect(site.ranges[3]).toMatch(/^bytes=[1-9]\d*-$/);
  else expect(site.ranges[3]).toBeUndefined();
});

test('Edit Search of a PSI-BLAST run from an alignment asks for the alignment that the form no longer has', async ({ page }) => {
  const alignment = { name: 'seed.aln', mimeType: 'text/plain', buffer: readFileSync(join(REPOSITORY, 'LOSAT/tests/fixtures/msa/ps6_b_db_0.aln')) };
  await openSearch(page);
  await program(page, 'psiblast');
  await page.getByTestId('query-source-msa').check();
  await page.getByTestId('query-file-input').setInputFiles(alignment);
  await paste(page, 'subject', PROTEIN_QUERY);
  await openParameters(page);
  await page.getByTestId('param-num_iterations').fill('2');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  const options = await runOptions(page, 1);

  await page.getByTestId('tab-search').click();
  await page.getByTestId('query-file-remove').click();
  await program(page, 'blastn');
  await editSearch(page, 1);
  await expect(message(page)).toHaveText('Loaded Run 1. Choose the query file seed.aln again.');
  await expect(page.getByTestId('param-task-psiblast')).toBeChecked();
  await expect(page.getByTestId('query-source-msa')).toBeChecked();
  await expect(page.getByTestId('param-num_iterations')).toHaveValue('2');
  await settled(page, 'subject');
  await look(page, 'alignment-again', 'settings-message');
  await page.getByTestId('query-file-input').setInputFiles(alignment);
  await expect(message(page)).toHaveCount(0);
  await submit(page);
  await waitStatus(page, 2, 'completed');
  expect(await runOptions(page, 2)).toBe(options);
});
