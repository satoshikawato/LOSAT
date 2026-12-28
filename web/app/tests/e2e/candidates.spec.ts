// The candidates and the FASTA files of the results (S14; docs/web/ncbi_ui_mapping.md) through the real application: HSPs
// added from the Descriptions' marks, the Alignments and the Dot Plot's popup, of two runs; notes, orders, moves, removal
// and "Show in results"; the files, read back as the browser saved them; and what the page says while one is written, waits
// for the engine, is cancelled, or cannot be made.
//
// The FakeEngine build checks the files letter by letter: the FakeEngine's HSPs lie at known coordinates of the inputs
// below, so the expected FASTA is written here from the input's letters. The engine build checks real searches (a BLASTN
// hit on the minus strand of one of two records with the same ID, a TBLASTN run): the saved letters are the input file's at
// the intervals of outfmt 6, read by the Data worker; and a BLASTP run on a database, whose letters blastdbcmd reads.
import { readFile } from 'node:fs/promises';
import { expect, type Locator, type Page } from '@playwright/test';
import { axeViolations } from './support/axe';
import { BUILD_HAS_ENGINE, storageStarted } from './support/browser';
import { fakeEngineOnly } from './support/fake-engine';
import { forget, listen, told } from './support/live';
import { holdReads, reads } from './support/read-gate';
import { chooseRun, fasta, openFiles, openParameters, openSearch, paste, program, showDotPlot, showOutput, submit, waitStatus } from './support/search';
import { hideWhenARunStarts, removeStored, showPage, storedRuns } from './support/stored-results';
import { test } from './support/test';

test.setTimeout(180_000);

// --- inputs and files ----------------------------------------------------------------------------

/** Pseudo-random nucleotides (a linear congruential generator): the same letters in every run. */
function dna(seed: number, length: number): string {
  let state = seed;
  let out = '';
  for (let i = 0; i < length; i++) {
    state = (Math.imul(state, 1103515245) + 12345) >>> 0;
    out += 'ACGT'[(state >>> 16) % 4];
  }
  return out;
}

/** Letters `from` to `to` (1-based, both included) of a sequence. */
const slice = (letters: string, from: number, to: number) => letters.slice(from - 1, to);

/** A FASTA record with its letters in lines of `width`. */
const record = (title: string, letters: string, width = 30) => `>${title}\n${letters.match(new RegExp(`.{1,${width}}`, 'g'))!.join('\n')}\n`;

/** Subject letters as the file has them, with lower-case stretches. */
const S_FILE = {
  s1: dna(31, 10) + dna(32, 10).toLowerCase() + dna(33, 30),
  s2: dna(34, 37),
  s3: dna(35, 50) + dna(36, 30).toLowerCase(),
};
/** Subject letters as LOSAT reads them, which the saved files have: upper case. */
const S = { s1: S_FILE.s1.toUpperCase(), s2: S_FILE.s2, s3: S_FILE.s3.toUpperCase() };
const Q = { q1: dna(41, 40), q2: dna(42, 30), q3: dna(43, 24) };
const SUBJECTS = record('s1 first subject', S_FILE.s1) + record('s2', S_FILE.s2) + record('s3 third subject', S_FILE.s3);
const QUERIES = record('q1 first query', Q.q1) + record('q2', Q.q2) + record('q3', Q.q3);
const PROTEIN = 'MKVLAAGIVGLLLAHHKKEEDDPPWWRRSS';

interface FastaRecord {
  readonly header: string;
  readonly letters: string;
  readonly lines: readonly string[];
}

/** The records of a FASTA text: the header line without `>`, the letters, and the letter lines. */
function parseFasta(text: string): FastaRecord[] {
  return text
    .split('>')
    .slice(1)
    .map((block) => {
      const [header = '', ...lines] = block.split('\n');
      const letterLines = lines.filter((line) => line !== '');
      return { header, letters: letterLines.join(''), lines: letterLines };
    });
}

/** The records of a FASTA file of the repository, by position: ID and letters, in upper case as LOSAT reads them. */
function fileRecords(text: string): { id: string; letters: string }[] {
  return parseFasta(text).map(({ header, lines }) => ({ id: header.trim().split(/\s+/)[0]!, letters: lines.join('').replace(/\s/g, '').toUpperCase() }));
}

/** The text of the file that clicking a button saves (the browser's download). */
async function saved(page: Page, testid: string): Promise<{ name: string; text: string }> {
  const download = page.waitForEvent('download');
  await page.getByTestId(testid).click();
  const file = await download;
  return { name: file.suggestedFilename(), text: await readFile((await file.path())!, 'utf8') };
}

/** The FakeEngine's aligned row of an HSP (src/infra/fake/fake-engine.ts `fakeAlignedRows`). */
const fakeRow = (length: number, width: number) => 'FAKE'.repeat(Math.ceil(length / 4)).slice(0, length) + '-'.repeat(width - length);

/** The letters of the FakeEngine's nucleotide database (`FAKE_DATABASE`, `fakeDatabaseLetters` there, which Node cannot import): sequence `oid` of `length` nt. */
const databaseLetters = (oid: number, length: number) => Array.from({ length }, (_, at) => 'ACGT'[(oid + at) % 4]).join('');

/** The rows of an outfmt 6 text, split into their fields (the FakeEngine writes a comment line first). */
function outfmt6Rows(text: string): string[][] {
  return text
    .split('\n')
    .filter((line) => line !== '' && !line.startsWith('#'))
    .map((line) => line.split('\t'));
}

const reverseComplement = (letters: string) =>
  [...letters]
    .reverse()
    .map((letter) => ({ A: 'T', C: 'G', G: 'C', T: 'A' })[letter] ?? letter)
    .join('');

// --- the application -----------------------------------------------------------------------------

async function search(page: Page, number: number, title = ''): Promise<void> {
  await page.getByTestId('job-title').fill(title);
  await submit(page);
  await waitStatus(page, number, 'completed');
}

/** Run 1: BLASTN of the three queries against the three subjects, shown in the results. */
async function blastnRun(page: Page, title = ''): Promise<void> {
  await program(page, 'blastn');
  await paste(page, 'query', QUERIES);
  await paste(page, 'subject', SUBJECTS);
  await search(page, 1, title);
  await chooseRun(page, 1);
}

/** Run 2: TBLASTN of a protein query against the same subjects, shown in the results. */
async function tblastnRun(page: Page, title = ''): Promise<void> {
  await page.getByTestId('tab-search').click();
  await program(page, 'tblastn');
  await paste(page, 'query', record('p1', PROTEIN));
  await search(page, 2, title);
  await chooseRun(page, 2);
}

const tab = (page: Page) => page.getByTestId('tab-candidates');
const rows = (page: Page) => page.getByTestId('candidate-list').locator('[data-key]');
const row = (page: Page, n: number) => page.getByTestId(`candidate-${n}`);
const field = (locator: Locator, name: string) => locator.locator(`[data-field="${name}"]`);

/** Marks every subject of the query shown in the Descriptions and adds their HSPs; the tab then counts `total`. */
async function addAllOfQuery(page: Page, total: number): Promise<void> {
  await page.getByTestId('subject-mark-all').check();
  await page.getByTestId('subject-add').click();
  await expect(page.getByTestId('subject-add')).toHaveText('In candidates');
  await expect(tab(page)).toHaveText(`Candidates (${total})`);
}

/** Shows the Candidates tab, with `count` candidates. */
async function openCandidates(page: Page, count: number): Promise<void> {
  await tab(page).click();
  await expect(page.getByTestId('candidate-list')).toHaveAttribute('data-count', String(count));
}

/** The run and the HSP of each candidate, in order: "1/1.3". */
async function order(page: Page): Promise<string[]> {
  return rows(page).evaluateAll((elements) =>
    elements.map((element) => {
      const text = (name: string) => element.querySelector(`[data-field="${name}"]`)?.textContent ?? '';
      return `${/Run (\d+)/.exec(text('run'))?.[1]}/${/HSP (\S+),/.exec(text('query'))?.[1]}`;
    }),
  );
}

/**
 * What of the candidates' rows is not whole at the page's width: a value that its cell cuts, a button or a note's box outside
 * its row. With `longest`, a copy of a row has the longest values: BLAST's E value and bit score of 9 characters (they come
 * together with none), a range on a chromosome of 9 digits, and the number of the last of thousands of candidates.
 */
const notWhole = (page: Page, longest: boolean) =>
  rows(page).evaluateAll((elements, long) => {
    const out: string[] = [];
    const look = (line: Element) => {
      const { right, bottom } = line.getBoundingClientRect();
      for (const cell of line.querySelectorAll<HTMLElement>('[data-field="n"], [data-field="range"], [data-field="strand"], [data-field="bitscore"], [data-field="evalue"]')) {
        if (cell.scrollWidth > cell.clientWidth) out.push(`${cell.dataset['field']} "${cell.textContent}" ${cell.scrollWidth} > ${cell.clientWidth}`);
      }
      for (const control of line.querySelectorAll('button, input')) {
        const box = control.getBoundingClientRect();
        if (box.right > right + 0.5 || box.bottom > bottom + 0.5) out.push(`${control.getAttribute('aria-label')} is outside the row`);
      }
    };
    elements.forEach(look);
    if (long && elements[0] !== undefined) {
      for (const [bitscore, evalue] of [['1.234e+05', '0.0'], ['88888', '8.88e-180'], ['482', '4.43e-134']] as const) {
        const copy = elements[0].cloneNode(true) as HTMLElement;
        const set = (name: string, text: string) => [...copy.querySelector(`[data-field="${name}"]`)!.childNodes].findLast((node) => node.nodeType === Node.TEXT_NODE)!.nodeValue = text;
        copy.style.setProperty('--n-digits', '4');
        set('n', '8888');
        set('range', '888888888 to 999999999');
        set('strand', 'minus');
        set('bitscore', bitscore);
        set('evalue', evalue);
        elements[0].after(copy);
        look(copy);
        copy.remove();
      }
    }
    return out;
  }, longest);

const noSideScroll = (page: Page) => page.evaluate(() => document.documentElement.scrollWidth <= document.documentElement.clientWidth);

/** The titles of the records of SUBJECTS and QUERIES that have one. */
const TITLES: Readonly<Record<string, string>> = { s1: 'first subject', s3: 'third subject', q1: 'first query' };
/** The header of a sequence of run 1 (src/domain/extraction.ts), without its `>`. */
const header = (id: string, from: number, to: number, role: string, k: number, length: number, hsps: string, strand: string, requested = '') =>
  [`${id}:${from}-${to} run=1 ${role}_record=${k} length=${length} unit=nt hsps=${hsps} hit_strand=${strand}`, requested === '' ? '' : `requested=${requested}`, TITLES[id] ?? '']
    .filter((part) => part !== '')
    .join(' ');

function expectRecords(text: string, expected: readonly { readonly header: string; readonly letters: string }[], width = 60): void {
  const records = parseFasta(text);
  expect(records.map((r) => r.header)).toEqual(expected.map((e) => e.header));
  records.forEach((r, i) => {
    expect(r.letters, r.header).toBe(expected[i]!.letters);
    // `width` letters in a line: 60 in the Candidates tab's files, 80 in NCBI's (the Descriptions' Download).
    expect(r.lines.every((line, j) => line.length === width || (j === r.lines.length - 1 && line.length <= width)), r.header).toBe(true);
  });
}

/** The hit ranges of query q1's HSPs on the subjects. */
const Q1_HITS = [
  { header: header('s1', 1, 25, 'subject', 1, 50, '1.1', 'plus'), letters: slice(S.s1, 1, 25) },
  { header: header('s2', 1, 18, 'subject', 2, 37, '1.2', 'plus'), letters: slice(S.s2, 1, 18) },
  { header: header('s2', 2, 19, 'subject', 2, 37, '1.3', 'minus'), letters: slice(S.s2, 2, 19) },
  { header: header('s3', 1, 40, 'subject', 3, 80, '1.4', 'plus'), letters: slice(S.s3, 1, 40) },
];

test("the tab's code loads with the page, not on the first visit: a failure is said before the tab is opened", async ({ page }) => {
  await page.route('**/assets/CandidatesPanel-*.js', (route) => route.abort());
  await openSearch(page);
  await expect(page.getByTestId('losat-unavailable')).toHaveText('The Candidates tab could not be loaded. Reload the page.');
});

// --- FakeEngine build ----------------------------------------------------------------------------

test.describe('FakeEngine build', fakeEngineOnly("the expected files follow the FakeEngine's HSPs"), () => {
  test('candidates are added from the Descriptions, the Alignments and the Dot Plot, of two runs, which the tab names', async ({ page }) => {
    await listen(page);
    await openSearch(page);
    await expect(tab(page)).toHaveText('Candidates (0)');
    await tab(page).click();
    await expect(page.getByTestId('candidates-empty')).toHaveText('No candidates');
    await expect(page.getByTestId('candidate-list')).toHaveCount(0);
    await page.getByTestId('tab-search').click();
    await blastnRun(page, 'First run');

    // The Descriptions of q1: s1 (1 HSP), s2 (2 HSPs), s3 (1 HSP).
    const add = page.getByTestId('subject-add');
    const marked = page.getByTestId('subject-marked');
    await expect(marked).toHaveText('0 sequences selected');
    await expect(add).toBeDisabled();
    await expect(page.getByTestId('subject-download')).toBeDisabled();
    await page.getByTestId('subject-mark-0').check();
    await expect(marked).toHaveText('1 sequence selected');
    await page.getByTestId('subject-mark-1').check();
    await expect(marked).toHaveText('2 sequences selected');
    await expect(page.getByTestId('subject-mark-all')).toHaveJSProperty('indeterminate', true);
    // A mark does not choose the row: the subject shown is still the first.
    await expect(page.getByTestId('subject-row-0')).toHaveAttribute('aria-selected', 'true');
    await forget(page);
    await add.click();
    await expect(add).toHaveText('In candidates');
    await expect(add).toBeDisabled();
    await expect(add).toBeFocused();
    await expect(tab(page)).toHaveText('Candidates (3)');
    await expect.poll(() => told(page)).toContain('3 HSPs added to the candidates');
    // With s3, which the candidates do not have, the button adds again; what they have is not added twice.
    await page.getByTestId('subject-mark-all').check();
    await expect(marked).toHaveText('3 sequences selected');
    await expect(add).toHaveText('Add to candidates');
    await page.getByTestId('subject-mark-all').uncheck();
    await expect(marked).toHaveText('0 sequences selected');

    // The Alignments of s3: its Range's button, then both of its buttons say so.
    await page.getByTestId('subject-row-2').click();
    await expect(page.getByTestId('alignments-subject')).toHaveAttribute('data-subject', '2');
    const range = page.getByTestId('range-add-0-3');
    const subject = page.getByTestId('alignments-add-subject');
    await expect(range).toHaveText('Add to candidates');
    await expect(range).toHaveAccessibleName('Add to candidates: s3, Range 1');
    await expect(subject).toHaveText('Add all matches to candidates');
    await expect(subject).toHaveAccessibleName('Add all matches to candidates: s3');
    await forget(page);
    await range.click();
    await expect(range).toHaveText('In candidates');
    await expect(range).toHaveAccessibleName('In candidates: s3, Range 1');
    await expect(range).toBeDisabled();
    await expect(range).toBeFocused();
    await expect(subject).toHaveText('All matches in candidates');
    await expect(subject).toBeDisabled();
    await expect(tab(page)).toHaveText('Candidates (4)');
    await expect.poll(() => told(page)).toContain('1 HSP added to the candidates');
    // A press of a button that says so adds nothing.
    await page.keyboard.press('Enter');
    await expect(tab(page)).toHaveText('Candidates (4)');
    // s2, added from the Descriptions: both Ranges say so.
    await page.getByTestId('alignments-prev-subject').click();
    await expect(page.getByTestId('alignments-subject')).toHaveAttribute('data-subject', '1');
    await expect(page.getByTestId('range-add-0-1')).toHaveText('In candidates');
    await expect(page.getByTestId('range-add-0-2')).toHaveText('In candidates');
    // q3's HSP of one letter on s1, with all matches of the subject.
    await page.getByTestId('query-row-2').click();
    await expect(page.getByTestId('alignments-subject')).toHaveAttribute('data-subject', '0');
    await subject.click();
    await expect(subject).toHaveText('All matches in candidates');
    await expect(tab(page)).toHaveText('Candidates (5)');

    // The Dot Plot of q2 and s1 (2 HSPs): the popup adds the selected HSP, then the next one.
    await page.getByTestId('query-row-1').click();
    await showDotPlot(page);
    const canvas = page.getByTestId('dotplot-canvas');
    await expect(canvas).toHaveAttribute('data-segments', '2');
    await canvas.focus();
    await page.keyboard.press('Enter');
    const popup = page.getByTestId('dotplot-popup');
    const popupAdd = page.getByTestId('dotplot-popup-add');
    await expect(popup).toHaveAttribute('data-hsp', '1:0');
    await expect(popupAdd).toHaveText('Add to candidates');
    await popupAdd.click();
    await expect(popupAdd).toHaveText('In candidates');
    await expect(popupAdd).toBeFocused();
    await page.keyboard.press('n');
    await expect(popup).toHaveAttribute('data-hsp', '1:1');
    await expect(popupAdd).toHaveText('Add to candidates');
    await popupAdd.click();
    await expect(tab(page)).toHaveText('Candidates (7)');
    await page.keyboard.press('Escape');

    await tblastnRun(page, 'Second run');
    await addAllOfQuery(page, 11);

    // The tab, in the order of addition.
    await openCandidates(page, 11);
    expect(await order(page)).toEqual(['1/1.1', '1/1.2', '1/1.3', '1/1.4', '1/3.1', '1/2.1', '1/2.2', '2/1.1', '2/1.2', '2/1.3', '2/1.4']);
    const expected = [
      { n: 1, run: 'Run 1 BLASTN', query: 'HSP 1.1, query q1', subject: 's1', range: '1 to 25', strand: 'plus' },
      { n: 3, run: 'Run 1 BLASTN', query: 'HSP 1.3, query q1', subject: 's2', range: '2 to 19', strand: 'minus' },
      { n: 5, run: 'Run 1 BLASTN', query: 'HSP 3.1, query q3', subject: 's1', range: '1 to 1', strand: 'unknown' },
      { n: 8, run: 'Run 2 TBLASTN', query: 'HSP 1.1, query p1', subject: 's1', range: '1 to 25', strand: 'plus' },
      { n: 10, run: 'Run 2 TBLASTN', query: 'HSP 1.3, query p1', subject: 's2', range: '2 to 19', strand: 'minus' },
    ];
    for (const item of expected) {
      const line = row(page, item.n);
      await line.scrollIntoViewIfNeeded();
      await expect(field(line, 'n')).toHaveText(String(item.n));
      await expect(field(line, 'run')).toHaveText(item.run);
      await expect(field(line, 'query')).toHaveText(item.query);
      await expect(line.locator('.candidate-id')).toHaveText(item.subject);
      await expect(field(line, 'range')).toHaveText(item.range);
      await expect(field(line, 'strand')).toHaveText(item.strand);
      // The values of outfmt 6 as written: the FakeEngine writes FAKE.
      await expect(field(line, 'evalue')).toHaveText('FAKE');
      await expect(field(line, 'bitscore')).toHaveText('FAKE');
    }
    await expect(page.getByTestId('candidates-selected')).toHaveText('11 of 11 candidates selected');

    const runs = page.getByTestId('candidate-origins');
    await expect(runs.locator('h4')).toHaveText(['Run 1: First run 7 candidates', 'Run 2: Second run 4 candidates']);
    await expect(page.getByTestId('candidate-origin-1')).toContainText('BLASTN');
    await expect(page.getByTestId('candidate-origin-1')).toContainText('fake-engine');
    await expect(page.getByTestId('candidate-origin-2')).toContainText('TBLASTN');
  });

  test('notes, orders, moves and removal; "Show in results" brings the HSP into view and names the filters it cleared', async ({ page }) => {
    await openSearch(page);
    await blastnRun(page);
    await addAllOfQuery(page, 4);
    await tblastnRun(page);
    await addAllOfQuery(page, 8);
    await openCandidates(page, 8);

    // A note stays with its candidate, also when the tab is shown again and the list sorted.
    await page.getByTestId('candidate-note-2').fill('check the second exon');
    await page.getByTestId('tab-search').click();
    await tab(page).click();
    await expect(page.getByTestId('candidate-note-2')).toHaveValue('check the second exon');
    // By subject: the record's name, then the place on it, then the run.
    await page.getByTestId('candidates-sort').selectOption('subject');
    expect(await order(page)).toEqual(['1/1.1', '2/1.1', '1/1.2', '2/1.2', '1/1.3', '2/1.3', '1/1.4', '2/1.4']);
    await expect(page.getByTestId('candidate-note-3')).toHaveValue('check the second exon');
    await page.getByTestId('candidates-sort').selectOption('run');
    expect(await order(page)).toEqual(['1/1.1', '1/1.2', '1/1.3', '1/1.4', '2/1.1', '2/1.2', '2/1.3', '2/1.4']);

    // Up and Down move one place, and the focus goes with the candidate on the same button.
    await expect(page.getByTestId('candidate-up-1')).toBeDisabled();
    await expect(page.getByTestId('candidate-down-8')).toBeDisabled();
    await page.getByTestId('candidate-down-1').click();
    await expect(page.getByTestId('candidate-down-2')).toBeFocused();
    expect((await order(page)).slice(0, 2)).toEqual(['1/1.2', '1/1.1']);
    await expect(page.getByTestId('candidates-sort')).toHaveValue('moved');
    await page.keyboard.press('Enter');
    await expect(page.getByTestId('candidate-down-3')).toBeFocused();
    expect((await order(page)).slice(0, 3)).toEqual(['1/1.2', '1/1.3', '1/1.1']);
    await page.getByTestId('candidate-up-3').click();
    await expect(page.getByTestId('candidate-up-2')).toBeFocused();
    expect((await order(page)).slice(0, 3)).toEqual(['1/1.2', '1/1.1', '1/1.3']);

    // One is removed, then the selected ones.
    await page.getByTestId('candidate-remove-3').click();
    await expect(tab(page)).toHaveText('Candidates (7)');
    await expect(page.getByTestId('candidate-remove-3')).toBeFocused();
    expect(await order(page)).not.toContain('1/1.3');
    await page.getByTestId('candidates-select-all').uncheck();
    await expect(page.getByTestId('candidates-selected')).toHaveText('0 of 7 candidates selected');
    for (const testid of ['extract-download', 'extract-aligned', 'candidates-remove-selected']) await expect(page.getByTestId(testid)).toBeDisabled();
    await page.getByTestId('candidate-mark-1').check();
    await page.getByTestId('candidate-mark-2').check();
    await page.getByTestId('candidates-remove-selected').click();
    await expect(page.getByTestId('remove-candidates-message')).toHaveText('1 note will be lost.');
    await page.getByTestId('remove-candidates-confirm').click();
    await expect(tab(page)).toHaveText('Candidates (5)');
    await expect(page.getByTestId('candidates-remove-selected')).toBeFocused();
    expect(await order(page)).toEqual(['1/1.4', '2/1.1', '2/1.2', '2/1.3', '2/1.4']);

    // "Show in results" of a candidate of run 2 that a view filter hides.
    await page.getByTestId('tab-results').click();
    await expect(page.getByTestId('results-hits')).toHaveAttribute('data-run', '2');
    await page.getByTestId('filter-subject').fill('s3');
    await page.getByTestId('filter-apply').click();
    await expect(page.getByTestId('subject-list')).toHaveAttribute('data-count', '1');
    await openCandidates(page, 5);
    await page.getByTestId('candidate-reveal-3').click();
    await expect(page.getByTestId('tab-results')).toHaveAttribute('aria-selected', 'true');
    await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-hsp', '0:1');
    await expect(page.getByTestId('alignments-subject')).toHaveAttribute('data-subject', '1');
    const cleared = page.getByTestId('results-filters-cleared');
    await expect(cleared).toHaveText('The view filters hid HSP 1.2 of run 2, so these were cleared: Subject ID contains “s3”.');
    await expect(page.getByTestId('range-0-1').getByTestId('range-label')).toBeFocused();
    await expect(page.getByTestId('range-0-1')).toBeInViewport();
    await expect(page.getByTestId('filter-subject')).toHaveValue('');
    // Another HSP is chosen: the message leaves.
    await page.getByTestId('range-0-1').getByTestId('range-next').click();
    await expect(cleared).toHaveCount(0);

    // "Find by ID" of the queries hides a query too: run 1, whose list shows q3 alone.
    await chooseRun(page, 1);
    await page.getByTestId('query-filter').fill('q3');
    await expect(page.getByTestId('query-row-0')).toHaveCount(0);
    await openCandidates(page, 5);
    await page.getByTestId('candidate-reveal-1').click();
    await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-hsp', '0:3');
    await expect(cleared).toContainText('The view filters hid HSP 1.4 of run 1, so these were cleared: ');
    await expect(cleared).toContainText('q3');
    await expect(page.getByTestId('query-row-0')).toHaveAttribute('aria-pressed', 'true');

    // From one run to the other, where no filter hides it.
    await openCandidates(page, 5);
    await page.getByTestId('candidate-reveal-2').click();
    await expect(page.getByTestId('results-hits')).toHaveAttribute('data-run', '2');
    await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-hsp', '0:0');
    await expect(cleared).toHaveCount(0);
    await expect(page.getByTestId('range-0-0').getByTestId('range-label')).toBeFocused();
  });

  test('a candidate with a note is removed only after a question, which names the notes; Cancel, Escape and the browser\'s Forward keep it', async ({ page }) => {
    await openSearch(page);
    await blastnRun(page);
    await addAllOfQuery(page, 4);
    await openCandidates(page, 4);
    await page.getByTestId('candidate-note-2').fill('check the second exon');
    await page.getByTestId('candidate-note-3').fill('and this one');
    const dialog = page.getByTestId('remove-candidates-dialog');
    const question = page.getByTestId('remove-candidates-message');
    const cancel = page.getByTestId('remove-candidates-cancel');

    // Of one row.
    await page.getByTestId('candidate-remove-2').click();
    await expect(dialog.getByRole('heading')).toHaveText('Remove 1 candidate?');
    await expect(question).toHaveText('1 note will be lost.');
    await expect(cancel).toBeFocused();
    await cancel.click();
    await expect(dialog).toBeHidden();
    await expect(page.getByTestId('candidate-remove-2')).toBeFocused();
    // Of the selected ones.
    const removeSelected = page.getByTestId('candidates-remove-selected');
    await removeSelected.click();
    await expect(dialog.getByRole('heading')).toHaveText('Remove 4 candidates?');
    await expect(question).toHaveText('2 notes will be lost.');
    await page.keyboard.press('Escape');
    await expect(dialog).toBeHidden();
    await expect(removeSelected).toBeFocused();
    // Forward shows the results: the question goes, and the page can be used.
    await removeSelected.click();
    await expect(dialog).toBeVisible();
    await page.goForward();
    await expect(page.getByTestId('tab-results')).toHaveAttribute('aria-selected', 'true');
    await expect(dialog).toBeHidden();
    await openCandidates(page, 4);
    await expect(dialog).toBeHidden();
    await expect(page.getByTestId('candidate-note-2')).toHaveValue('check the second exon');

    // One without a note goes at once; then the others, after the question.
    await page.getByTestId('candidate-remove-1').click();
    await expect(dialog).toBeHidden();
    await expect(tab(page)).toHaveText('Candidates (3)');
    await removeSelected.click();
    await page.getByTestId('remove-candidates-confirm').click();
    await expect(tab(page)).toHaveText('Candidates (0)');
    await expect(dialog).toBeHidden();
  });

  test("a flank that is no number, or too long, is marked and its message is the box's description; an empty one is 0", async ({ page }) => {
    await openSearch(page);
    await blastnRun(page);
    await addAllOfQuery(page, 4);
    await openCandidates(page, 4);
    const [left, right] = [page.getByTestId('extract-flank-left'), page.getByTestId('extract-flank-right')];
    for (const [text, message] of [['1.5', 'A flank is a whole number, 0 or more.'], ['9999999999999999', 'A flank is at most 1,000,000,000,000,000.']] as const) {
      await right.fill(text);
      await expect(page.getByTestId('extract-flank-error')).toHaveText(message);
      await expect(right).toHaveAttribute('aria-invalid', 'true');
      await expect(right).toHaveAccessibleDescription(message);
      await expect(left).not.toHaveAttribute('aria-invalid');
      await expect(page.getByTestId('extract-download')).toBeDisabled();
    }
    await right.fill('');
    await expect(page.getByTestId('extract-flank-error')).toHaveCount(0);
    await expect(right).not.toHaveAttribute('aria-invalid');
    expectRecords((await saved(page, 'extract-download')).text, Q1_HITS);
  });

  test("the form's radio buttons are three groups: the arrow keys stay in one, and each is one Tab stop", async ({ page }) => {
    await openSearch(page);
    await blastnRun(page);
    await addAllOfQuery(page, 4);
    await openCandidates(page, 4);
    const radio = (name: string) => page.getByTestId(`extract-${name}`);
    await radio('region-whole').check();
    await radio('role-query').check();
    // Up from a group's last button to the one before it: WebKit does not go round a group.
    await radio('role-query').press('ArrowUp');
    await expect(radio('role-subject')).toBeFocused();
    await expect(radio('role-subject')).toBeChecked();
    await expect(radio('region-whole')).toBeChecked();
    await page.keyboard.press('Tab');
    await expect(radio('region-whole')).toBeFocused();
    await page.keyboard.press('ArrowUp');
    await expect(radio('region-hit')).toBeChecked();
    await expect(radio('role-subject')).toBeChecked();
    await expect(radio('join-separate')).toBeChecked();
  });

  test("the Descriptions' Download saves the marked subjects' complete and aligned sequences, and says what it saved", async ({ page }) => {
    await listen(page);
    await openSearch(page);
    await blastnRun(page);
    await page.getByTestId('subject-mark-0').check();
    await page.getByTestId('subject-mark-1').check();
    const button = page.getByTestId('subject-download');
    // The list opens and closes from the keyboard, and the focus stays on its button.
    await button.click();
    await expect(button).toHaveAttribute('aria-expanded', 'true');
    await expect(page.getByTestId('subject-download-menu').getByRole('button')).toHaveText(['FASTA (complete sequence)', 'FASTA (aligned sequences)']);
    await page.keyboard.press('Escape');
    await expect(page.getByTestId('subject-download-menu')).toHaveCount(0);
    await expect(button).toBeFocused();

    await button.click();
    let file = await saved(page, 'subject-download-complete');
    expect(file.name).toMatch(/^losat-run1-blastn-\S+\.sequences\.fa$/);
    // NCBI's form: `>{id} {title}`, a record without a title keeps the space, 80 letters a line.
    expectRecords(file.text, [
      { header: `s1 ${TITLES.s1}`, letters: S.s1 },
      { header: 's2 ', letters: S.s2 },
    ], 80);
    const band = page.getByTestId('section-descriptions');
    await expect(band.getByTestId('fasta-saved')).toHaveText(`Saved ${file.name}: 2 sequences, ${file.text.length} bytes`);
    await expect(button).toBeFocused();
    await expect.poll(() => told(page)).toContain(`Saved ${file.name}: 2 sequences, ${file.text.length} bytes`);

    await button.click();
    file = await saved(page, 'subject-download-aligned');
    expect(file.name).toMatch(/^losat-run1-blastn-\S+\.aligned\.fa$/);
    // The hits of the marked subjects s1 and s2 only, as NCBI's file has the checked rows only; the hit on the minus strand
    // is in the direction of its record, as in NCBI's file of a minus-strand hit.
    expectRecords(file.text, [
      { header: `s1:1-25 ${TITLES.s1}`, letters: slice(S.s1, 1, 25) },
      { header: 's2:1-18 ', letters: slice(S.s2, 1, 18) },
      { header: 's2:2-19 ', letters: slice(S.s2, 2, 19) },
    ], 80);
    // The result is of this list of subjects: the Candidates tab does not show it, and it is here again on return.
    await addAllOfQuery(page, 4);
    await openCandidates(page, 4);
    await expect(page.getByTestId('fasta-saved')).toHaveCount(0);
    await page.getByTestId('tab-results').click();
    await expect(band.getByTestId('fasta-saved')).toContainText(file.name);
    await page.getByTestId('query-row-1').click();
    await expect(page.getByTestId('fasta-saved')).toHaveCount(0);
  });

  test("the candidates' files: hit ranges, flanks cut at the ends, one region, complete sequences, queries, gapped alignments", async ({ page }) => {
    await openSearch(page);
    await blastnRun(page);
    await addAllOfQuery(page, 4);
    // q3's HSP of one letter on s1.
    await page.getByTestId('query-row-2').click();
    await page.getByTestId('subject-mark-0').check();
    await page.getByTestId('subject-add').click();
    await openCandidates(page, 5);

    // The hit ranges on the subjects (the default).
    const one = { header: header('s1', 1, 1, 'subject', 1, 50, '3.1', 'unknown'), letters: slice(S.s1, 1, 1) };
    let file = await saved(page, 'extract-download');
    expect(file.name).toBe('losat-candidates.fa');
    expectRecords(file.text, [...Q1_HITS, one]);
    const summary = page.getByTestId('fasta-summary');
    await expect(summary).toHaveAttribute('data-output', 'sequences');
    await expect(page.getByTestId('fasta-saved')).toHaveText(`Saved losat-candidates.fa: 5 sequences, ${file.text.length} bytes`);
    await expect(page.getByTestId('fasta-clipped')).toHaveCount(0);
    await expect(page.getByTestId('fasta-note')).toHaveCount(1);
    await expect(page.getByTestId('fasta-note')).toContainText('HSP 3.1 of run 1 covers one letter of subject record 1');

    // With flanks: the records' ends cut them; the header and the page keep what was asked.
    await page.getByTestId('extract-flank-left').fill('x');
    await expect(page.getByTestId('extract-flank-error')).toHaveText('A flank is a whole number, 0 or more.');
    await expect(page.getByTestId('extract-download')).toBeDisabled();
    await page.getByTestId('extract-flank-left').fill('5');
    await page.getByTestId('extract-flank-right').fill('30');
    await expect(page.getByTestId('extract-flank-error')).toHaveCount(0);
    file = await saved(page, 'extract-download');
    expectRecords(file.text, [
      { header: header('s1', 1, 50, 'subject', 1, 50, '1.1', 'plus', '-4-55'), letters: S.s1 },
      { header: header('s2', 1, 37, 'subject', 2, 37, '1.2', 'plus', '-4-48'), letters: S.s2 },
      { header: header('s2', 1, 37, 'subject', 2, 37, '1.3', 'minus', '-3-49'), letters: S.s2 },
      { header: header('s3', 1, 70, 'subject', 3, 80, '1.4', 'plus', '-4-70'), letters: slice(S.s3, 1, 70) },
      { header: header('s1', 1, 31, 'subject', 1, 50, '3.1', 'unknown', '-4-31'), letters: slice(S.s1, 1, 31) },
    ]);
    await expect(page.getByTestId('fasta-clipped')).toHaveCount(5);
    await expect(page.getByTestId('fasta-clipped').first()).toHaveText('s1 (Run 1, HSP 1.1): 1 to 50 of 50 nt, asked -4 to 55');

    // One region over the HSPs of each record, in the order of the records' first HSPs.
    await page.getByTestId('extract-flank-left').fill('0');
    await page.getByTestId('extract-flank-right').fill('0');
    await page.getByTestId('extract-join-spanning').check();
    file = await saved(page, 'extract-download');
    expectRecords(file.text, [
      { header: header('s1', 1, 25, 'subject', 1, 50, '1.1,3.1', 'mixed'), letters: slice(S.s1, 1, 25) },
      { header: header('s2', 1, 19, 'subject', 2, 37, '1.2,1.3', 'mixed'), letters: slice(S.s2, 1, 19) },
      { header: header('s3', 1, 40, 'subject', 3, 80, '1.4', 'plus'), letters: slice(S.s3, 1, 40) },
    ]);

    // The complete sequences, once for each record.
    await page.getByTestId('extract-region-whole').check();
    await expect(page.getByTestId('extract-join-spanning')).toBeDisabled();
    await expect(page.getByTestId('extract-flank-left')).toBeDisabled();
    file = await saved(page, 'extract-download');
    expectRecords(file.text, [
      { header: header('s1', 1, 50, 'subject', 1, 50, '1.1,3.1', 'mixed'), letters: S.s1 },
      { header: header('s2', 1, 37, 'subject', 2, 37, '1.2,1.3', 'mixed'), letters: S.s2 },
      { header: header('s3', 1, 80, 'subject', 3, 80, '1.4', 'plus'), letters: S.s3 },
    ]);

    // The queries' hit ranges.
    await page.getByTestId('extract-region-hit').check();
    await page.getByTestId('extract-join-separate').check();
    await page.getByTestId('extract-role-query').check();
    file = await saved(page, 'extract-download');
    expectRecords(file.text, [
      { header: header('q1', 1, 20, 'query', 1, 40, '1.1', 'plus'), letters: slice(Q.q1, 1, 20) },
      { header: header('q1', 1, 20, 'query', 1, 40, '1.2', 'plus'), letters: slice(Q.q1, 1, 20) },
      { header: header('q1', 2, 21, 'query', 1, 40, '1.3', 'plus'), letters: slice(Q.q1, 2, 21) },
      { header: header('q1', 1, 20, 'query', 1, 40, '1.4', 'plus'), letters: slice(Q.q1, 1, 20) },
      { header: header('q3', 1, 1, 'query', 3, 24, '3.1', 'unknown'), letters: slice(Q.q3, 1, 1) },
    ]);

    // The gapped alignments: the aligned rows of the HSP records as written; that of HSP 1.3 has none.
    file = await saved(page, 'extract-aligned');
    expect(file.name).toBe('losat-candidates-aligned.fa');
    const aligned = (q: [number, number], s: [number, number], hsp: string, qid: string, k: number, sid: string, sk: number) => {
      const width = Math.max(q[1] - q[0] + 1, s[1] - s[0] + 1);
      return [
        { header: `${qid}:${q[0]}-${q[1]} run=1 query_record=${k} hsp=${hsp} aligned`, letters: fakeRow(q[1] - q[0] + 1, width) },
        { header: `${sid}:${s[0]}-${s[1]} run=1 subject_record=${sk} hsp=${hsp} aligned`, letters: fakeRow(s[1] - s[0] + 1, width) },
      ];
    };
    expectRecords(file.text, [
      ...aligned([1, 20], [1, 25], '1.1', 'q1', 1, 's1', 1),
      ...aligned([1, 20], [1, 18], '1.2', 'q1', 1, 's2', 2),
      ...aligned([1, 20], [1, 40], '1.4', 'q1', 1, 's3', 3),
      ...aligned([1, 1], [1, 1], '3.1', 'q3', 3, 's1', 1),
    ]);
    await expect(summary).toHaveAttribute('data-output', 'alignments');
    await expect(page.getByTestId('fasta-saved')).toHaveText(`Saved losat-candidates-aligned.fa: 4 alignments, ${file.text.length} bytes`);
    await expect(page.getByTestId('fasta-not-written')).toHaveText(['Run 1, HSP 1.3: The HSP record has no aligned sequences.']);
  });

  test('while a file is written the page says how far it is; Cancel ends it, saves nothing, and another can be asked', async ({ page }) => {
    await holdReads(page);
    await listen(page);
    await openSearch(page);
    await blastnRun(page);
    await addAllOfQuery(page, 4);
    await openCandidates(page, 4);
    const names: string[] = [];
    page.on('download', (download) => names.push(download.suggestedFilename()));

    const button = page.getByTestId('extract-download');
    await reads(page, 'hold');
    await forget(page);
    await button.click();
    await expect(page.getByTestId('fasta-progress-phase')).toHaveText('Reading the sequences…');
    await expect(page.getByTestId('fasta-progress-far')).toHaveText('0 of 3 records');
    await expect(button).toBeDisabled();
    await expect(button).toBeFocused();
    await expect(page.getByTestId('extract-aligned')).toBeDisabled();
    // The Descriptions say so too, as their file would wait for this one.
    await page.getByTestId('tab-results').click();
    await expect(page.getByTestId('section-descriptions').getByTestId('fasta-progress-phase')).toHaveText('Reading the sequences…');
    await expect(page.getByTestId('subject-download')).toBeDisabled();
    await openCandidates(page, 4);

    await page.getByTestId('fasta-progress-cancel').focus();
    await page.keyboard.press('Enter');
    await reads(page, 'release');
    await expect(page.getByTestId('fasta-progress')).toHaveCount(0);
    await expect(button).toBeFocused();
    await expect(button).toBeEnabled();
    await expect(page.getByTestId('fasta-problem')).toHaveCount(0);
    await expect(page.getByTestId('fasta-summary')).toHaveCount(0);
    await expect.poll(() => told(page)).toEqual(['Reading the sequences…', 'Cancelled']);
    expect(names).toEqual([]);

    expectRecords((await saved(page, 'extract-download')).text, Q1_HITS);
    expect(names).toEqual(['losat-candidates.fa']);
  });

  test("a database's sequences are read by the engine: their file waits for the run that has it, and can be cancelled there", async ({ page }) => {
    await listen(page);
    await openSearch(page);
    await program(page, 'blastn');
    await paste(page, 'query', record('q1 first query', Q.q1));
    await page.getByTestId('subject-source-database').check();
    await page
      .getByTestId('subject-db-files-input')
      .setInputFiles(['nhr', 'nin', 'nsq'].map((end) => ({ name: `a.${end}`, mimeType: 'application/octet-stream', buffer: Buffer.from(end) })));
    await search(page, 1);
    await chooseRun(page, 1);
    await addAllOfQuery(page, 3);
    await openCandidates(page, 3);
    await expect(row(page, 1).locator('.candidate-id')).toHaveText('db_seq_1');
    const letters = [databaseLetters(0, 500), databaseLetters(1, 320)] as const;
    const oid = (n: number, from: number, to: number, hsp: string, strand: string) => ({
      header: `db_seq_${n + 1}:${from}-${to} run=1 subject_oid=${n} length=${letters[n]!.length} unit=nt hsps=${hsp} hit_strand=${strand} sequence ${n + 1} of the FAKE database`,
      letters: slice(letters[n]!, from, to),
    });
    const expected = [oid(0, 1, 250, '1.1', 'plus'), oid(1, 1, 160, '1.2', 'plus'), oid(1, 2, 161, '1.3', 'minus')];
    expectRecords((await saved(page, 'extract-download')).text, expected);

    // Asked while another run has the engine. A FakeEngine run is short: the page itself presses each button as soon as it is there.
    const askDuringRun = async (run: number, then: 'cancel' | 'wait') => {
      await page.getByTestId('tab-search').click();
      await expect(page.getByTestId('argv-validation')).not.toHaveAttribute('data-state', 'checking');
      await forget(page);
      await page.evaluate(
        async (steps) => {
          for (const { selector, press } of steps) {
            const element = await new Promise<HTMLElement>((resolve, reject) => {
              const look = () => {
                const found = document.querySelector<HTMLElement>(selector);
                if (found === null) return;
                observer.disconnect();
                clearTimeout(late);
                resolve(found);
              };
              const observer = new MutationObserver(look);
              const late = setTimeout(() => {
                observer.disconnect();
                reject(new Error(`no ${selector}`));
              }, 10_000);
              observer.observe(document.body, { subtree: true, childList: true, attributes: true });
              look();
            });
            if (press) element.click();
          }
        },
        [
          { selector: '[data-testid="run-losat"]', press: true },
          { selector: `[data-testid="run-status"][data-run="${run}"][data-status="running"]`, press: false },
          { selector: '[data-testid="tab-candidates"]', press: true },
          { selector: '[data-testid="extract-download"]', press: true },
          ...(then === 'cancel' ? [{ selector: '[data-testid="fasta-progress-cancel"]', press: true }] : []),
        ],
      );
    };
    const file = page.waitForEvent('download');
    await askDuringRun(2, 'wait');
    expectRecords(await readFile((await (await file).path())!, 'utf8'), expected);
    await expect(page.getByTestId('fasta-saved')).toContainText('Saved losat-candidates.fa: 3 sequences');
    const words = await told(page);
    expect(words.filter((text) => text.startsWith('Waiting for') || text.startsWith('Reading the seq'))).toEqual(['Waiting for run 2', 'Reading the sequences…']);
    // The runs are listed in the results.
    await page.getByTestId('tab-results').click();
    await waitStatus(page, 2, 'completed');

    const names: string[] = [];
    page.on('download', (download) => names.push(download.suggestedFilename()));
    await askDuringRun(3, 'cancel');
    await expect(page.getByTestId('fasta-progress')).toHaveCount(0);
    await expect.poll(() => told(page)).toContain('Cancelled');
    await page.getByTestId('tab-results').click();
    await waitStatus(page, 3, 'completed');
    await openCandidates(page, 3);
    await expect(page.getByTestId('fasta-summary')).toHaveCount(0);
    expect(names).toEqual([]);
  });

  test('a run whose results the browser removed: its candidates say so and keep their sequences, not their alignments', async ({ page }) => {
    await openSearch(page);
    test.skip((await storageStarted(page)) !== 'opfs', 'this browser keeps results in memory');
    await blastnRun(page);
    await addAllOfQuery(page, 4);
    await openCandidates(page, 4);
    await page.getByTestId('candidate-note-1').fill('kept');
    const [first] = await storedRuns(page);
    await page.getByTestId('tab-search').click();
    await hideWhenARunStarts(page);
    await search(page, 2);
    await removeStored(page, [first!]);
    await showPage(page);
    await expect(page.getByTestId('resume-data')).toContainText('The browser removed the stored results of run 1.');
    await chooseRun(page, 2);
    await addAllOfQuery(page, 8);

    await openCandidates(page, 8);
    const line = row(page, 1);
    await expect(field(line, 'run')).toHaveText('Run 1 results removed');
    await expect(field(line, 'run')).toHaveAttribute('title', 'The browser removed the results of the run.');
    await expect(page.getByTestId('candidate-note-1')).toHaveValue('kept');
    await expect(page.getByTestId('candidate-reveal-1')).toBeDisabled();
    await expect(field(row(page, 5), 'run')).toHaveText('Run 2 BLASTN');
    await expect(page.getByTestId('candidate-reveal-5')).toBeEnabled();
    const second = Q1_HITS.map((hit) => ({ ...hit, header: hit.header.replace('run=1', 'run=2') }));
    expectRecords((await saved(page, 'extract-download')).text, [...Q1_HITS, ...second]);
    // The gapped alignments are in the results: those of run 2 are written, and the page says why run 1's are not.
    const file = await saved(page, 'extract-aligned');
    expect(new Set(parseFasta(file.text).map((r) => /run=\d+/.exec(r.header)![0]))).toEqual(new Set(['run=2']));
    const missing = page.getByTestId('fasta-not-written');
    await expect(missing).toHaveCount(2);
    await expect(missing.first()).toContainText('Run 1, HSPs 1.1, 1.2, 1.3, 1.4: ');
    await expect(missing.first()).toContainText('removed');
  });

  test("a query that is a file of -in_msa has no letters to save: the page says so before the file is asked", async ({ page }) => {
    await openSearch(page);
    await program(page, 'psiblast');
    await page.getByTestId('query-source-msa').check();
    await page
      .getByTestId('query-file-input')
      .setInputFiles({ name: 'seed.aln', mimeType: 'text/plain', buffer: fasta('../fixtures/msa/ps6_b_db_0.aln') });
    await paste(page, 'subject', record('p1', PROTEIN));
    await search(page, 1);
    await chooseRun(page, 1);
    await addAllOfQuery(page, 1);
    await openCandidates(page, 1);
    await expect(page.getByTestId('extract-not-written')).toHaveCount(0);
    await page.getByTestId('extract-role-query').check();
    await expect(page.getByTestId('extract-not-written')).toHaveText('Run 1, 1 candidate: The query of the run is the file of -in_msa, not a FASTA sequence.');
    await expect(page.getByTestId('extract-download')).toBeDisabled();
    await page.getByTestId('extract-role-subject').check();
    await expect(page.getByTestId('extract-download')).toBeEnabled();
    expect(parseFasta((await saved(page, 'extract-download')).text)[0]!.letters).toBe(slice(PROTEIN, 1, 15));
  });

  test('a phone: nothing is wider than the window, and a candidate is a card with its note and buttons', async ({ page }) => {
    await page.setViewportSize({ width: 390, height: 844 });
    await openSearch(page);
    await blastnRun(page);
    await page.getByTestId('subject-mark-1').check();
    await page.getByTestId('subject-download').click();
    expect(await noSideScroll(page)).toBe(true);
    await page.keyboard.press('Escape');
    await page.getByTestId('subject-add').click();
    await openCandidates(page, 2);
    expect(await noSideScroll(page)).toBe(true);
    const line = row(page, 2);
    await line.scrollIntoViewIfNeeded();
    const inside = [field(line, 'n'), line.locator('.candidate-id'), field(line, 'range'), field(line, 'bitscore'), page.getByTestId('candidate-note-2')];
    const buttons = ['up', 'down', 'reveal', 'remove'].map((name) => page.getByTestId(`candidate-${name}-2`));
    for (const part of [...inside, ...buttons]) {
      const box = (await part.boundingBox())!;
      expect(box.x).toBeGreaterThanOrEqual(0);
      expect(box.x + box.width).toBeLessThanOrEqual(390);
    }
    // A target of a finger has 24 px or more (WCAG 2.5.8).
    for (const target of [page.getByTestId('candidate-mark-2').locator('..'), ...buttons]) {
      const box = (await target.boundingBox())!;
      expect(Math.min(box.width, box.height)).toBeGreaterThanOrEqual(24);
    }
    await expect(field(line, 'bitscore')).toHaveText('Bit score FAKE');
  });

  test('axe finds nothing in the Descriptions with their open list, in the Alignments, and in the candidates', async ({ page }) => {
    await openSearch(page);
    await blastnRun(page);
    await addAllOfQuery(page, 4);
    for (const width of [1280, 390]) {
      await page.setViewportSize({ width, height: 844 });
      await page.getByTestId('tab-results').click();
      await page.getByTestId('subject-download').click();
      expect(await axeViolations(page, ['[data-testid="section-descriptions"]', '[data-testid="section-alignments"]']), `${width} px`).toEqual([]);
      await page.keyboard.press('Escape');
      await openCandidates(page, 4);
      expect(await axeViolations(page, ['[data-testid="candidates"]']), `${width} px`).toEqual([]);
    }
  });
});

// --- engine build --------------------------------------------------------------------------------

test.describe('engine build', () => {
  test.skip(!BUILD_HAS_ENGINE, 'real searches need the engine (LOSAT_WEB_REACTORS)');

  /** The HSPs of a run's outfmt 6 (Outputs view): subject ID and interval, strand, and query interval. */
  async function outfmt6(page: Page, run: number): Promise<string[][]> {
    await showOutput(page, run, 6, false);
    const rows = outfmt6Rows((await page.getByTestId('result-output').textContent()) ?? '');
    await page.getByTestId('results-view-hits').click();
    return rows;
  }
  const span = (start: string, end: string) => [Math.min(Number(start), Number(end)), Math.max(Number(start), Number(end))] as const;
  /** `id:from-to run=N role_record=K ... hit_strand=S` of a sequence header. */
  function parseHeader(header: string) {
    const match = /^(\S+):(\d+)-(\d+) run=(\d+) (query|subject)_record=(\d+) length=(\d+) unit=(nt|aa) hsps=(\S+) hit_strand=(\w+)/.exec(header);
    expect(match, header).not.toBeNull();
    const [, id, from, to, run, role, k, length, unit, hsps, strand] = match!;
    return { id: id!, from: Number(from), to: Number(to), run: Number(run), role: role!, k: Number(k), length: Number(length), unit: unit!, hsps: hsps!, strand: strand! };
  }

  test("a candidate's number, range, bit score and E value are whole, and its buttons inside its row, from a phone's width to a desktop's", async ({ page }) => {
    // Matches of several lengths, so E values of every form.
    const query = dna(61, 700);
    const matches = [700, 262, 150, 40, 25, 18, 14];
    await openSearch(page);
    await program(page, 'blastn');
    await openParameters(page);
    await page.getByTestId('param-task-blastn').check();
    await paste(page, 'query', record('q1', query, 70));
    await paste(page, 'subject', matches.map((length, i) => record(`s${i + 1}`, dna(70 + i, 300) + query.slice(5, 5 + length) + dna(90 + i, 200), 70)).join(''));
    await search(page, 1);
    await chooseRun(page, 1);
    const hits = await outfmt6(page, 1);
    await addAllOfQuery(page, hits.length);
    await openCandidates(page, hits.length);
    const evalues = await rows(page).locator('[data-field="evalue"]').allTextContents();
    expect(evalues).toContain('0.0');
    expect(evalues.some((text) => /^\d\.\d\de-1\d\d$/.test(text)), evalues.join(' ')).toBe(true);
    // The widths where the row changes its form, and those of the review.
    for (const width of [1280, 1200, 1199, 1024, 801, 800, 390]) {
      await page.setViewportSize({ width, height: 844 });
      await expect.poll(() => notWhole(page, true), `${width} px`).toEqual([]);
      expect(await noSideScroll(page), `${width} px`).toBe(true);
    }
  });

  test('BLASTN: a hit on the minus strand of one of two subject records with the same ID; the saved residues are the file\'s letters at the outfmt 6 intervals', async ({
    page,
  }) => {
    // The query lies forward in the first "dup" record and reverse-complemented in the second;
    // the third record is unrelated. The flanks are lower case in the file, and upper case in what is saved.
    const query = dna(51, 150);
    const records = [
      { title: 'dup first copy', letters: dna(52, 90) + dna(53, 10).toLowerCase() + query + dna(54, 10).toLowerCase() + dna(55, 90) },
      { title: 'dup second copy', letters: dna(56, 70) + reverseComplement(query) + dna(57, 130) },
      { title: 'other', letters: dna(58, 300) },
    ];
    const saves = (piece: { k: number; from: number; to: number }) => slice(records[piece.k - 1]!.letters, piece.from, piece.to).toUpperCase();
    await openSearch(page);
    await program(page, 'blastn');
    await openFiles(page, 'query', [{ name: 'query.fa', text: record('q1', query, 70) }]);
    await openFiles(page, 'subject', [{ name: 'dups.fa', text: records.map((r) => record(r.title, r.letters, 70)).join('') }]);
    await search(page, 1);
    await chooseRun(page, 1);
    const hits = await outfmt6(page, 1);
    expect(hits.length).toBeGreaterThanOrEqual(2);
    await addAllOfQuery(page, hits.length);
    await page.getByTestId('tab-candidates').click();

    // Hit regions: one sequence per HSP, at the outfmt 6 subject interval, of the right record.
    let file = await saved(page, 'extract-download');
    let pieces = parseFasta(file.text).map((piece) => ({ ...parseHeader(piece.header), letters: piece.letters }));
    expect(pieces.map((p) => [p.id, p.from, p.to].join(' ')).sort()).toEqual(hits.map((h) => [h[1], ...span(h[8]!, h[9]!)].join(' ')).sort());
    for (const piece of pieces) {
      expect(piece.letters, `${piece.id} record ${piece.k}`).toBe(saves(piece));
    }
    const forward = pieces.find((p) => p.k === 1)!;
    const reverse = pieces.find((p) => p.k === 2)!;
    expect(forward.strand).toBe('plus');
    expect(reverse.strand).toBe('minus');
    // The right record of the two with the ID "dup": the query's letters, forward and reverse-complemented.
    expect(query).toContain(forward.letters);
    expect(query).toContain(reverseComplement(reverse.letters));

    // With flanks of 10: the letters beside the hits, those of the first record lower case in the file.
    await page.getByTestId('extract-flank-left').fill('10');
    await page.getByTestId('extract-flank-right').fill('10');
    file = await saved(page, 'extract-download');
    pieces = parseFasta(file.text).map((piece) => ({ ...parseHeader(piece.header), letters: piece.letters }));
    for (const piece of pieces) expect(piece.letters).toBe(saves(piece));
    const flanked = pieces.find((p) => p.k === 1)!;
    expect([flanked.from, flanked.to]).toEqual([forward.from - 10, forward.to + 10]);

    // The aligned rows: the HSP records' rows, as the outfmt 0 section shows them (Query and Sbjct lines).
    file = await saved(page, 'extract-aligned');
    const alignedRecords = parseFasta(file.text);
    expect(alignedRecords).toHaveLength(2 * hits.length);
    for (let i = 0; i < alignedRecords.length; i += 2) {
      const queryRow = alignedRecords[i]!.letters;
      const subjectRow = alignedRecords[i + 1]!.letters;
      expect(queryRow.length).toBe(subjectRow.length);
      expect(alignedRecords[i + 1]!.header).toMatch(/^dup:\d+-\d+ run=1 subject_record=[12] hsp=1\.\d+ aligned$/);
    }
  });

  test('TBLASTN: the saved subject residues (nt) and query residues (aa) are the files\' letters at the outfmt 6 intervals', async ({ page }) => {
    const queryFile = fasta('outfmt0/e2e_protein_query.faa');
    const subjectFile = fasta('outfmt0/e2e_amb_subject.fna');
    await openSearch(page);
    await program(page, 'tblastn');
    await openFiles(page, 'query', [{ name: 'e2e_protein_query.faa', text: queryFile }]);
    await openFiles(page, 'subject', [{ name: 'e2e_amb_subject.fna', text: subjectFile }]);
    await search(page, 1);
    await chooseRun(page, 1);
    const queries = fileRecords(queryFile.toString('utf8'));
    const subjects = fileRecords(subjectFile.toString('utf8'));
    const hits = await outfmt6(page, 1);
    // The query that the results screen selects first: its rows.
    const qid = (await page.getByTestId('query-list').locator('[aria-pressed="true"]').getAttribute('data-testid'))!;
    const qIdx = Number(qid.replace('query-row-', ''));
    const ofQuery = hits.filter((h) => h[0] === queries[qIdx]!.id);
    expect(ofQuery.length).toBeGreaterThan(0);
    await addAllOfQuery(page, ofQuery.length);
    await page.getByTestId('tab-candidates').click();

    let file = await saved(page, 'extract-download');
    let pieces = parseFasta(file.text).map((piece) => ({ ...parseHeader(piece.header), letters: piece.letters }));
    expect(pieces.map((p) => [p.id, p.from, p.to].join(' ')).sort()).toEqual(ofQuery.map((h) => [h[1], ...span(h[8]!, h[9]!)].join(' ')).sort());
    for (const piece of pieces) {
      expect(piece.unit).toBe('nt');
      expect(piece.letters).toBe(slice(subjects[piece.k - 1]!.letters, piece.from, piece.to));
    }

    await page.getByTestId('extract-role-query').check();
    file = await saved(page, 'extract-download');
    pieces = parseFasta(file.text).map((piece) => ({ ...parseHeader(piece.header), letters: piece.letters }));
    expect(pieces.map((p) => [p.from, p.to].join(' ')).sort()).toEqual(ofQuery.map((h) => span(h[6]!, h[7]!).join(' ')).sort());
    for (const piece of pieces) {
      expect(piece.unit).toBe('aa');
      expect(piece.k).toBe(qIdx + 1);
      expect(piece.letters).toBe(slice(queries[qIdx]!.letters, piece.from, piece.to));
    }
  });

  test("BLASTP on a database made from the subjects: a sequence's letters are its file's, with its stops and gaps", async ({ page }) => {
    const query = 'MKVLAAGIVGLLWHERCSSQMSTNPKPQRKTKRNTNRRPQDVKFPGGGQIVGGVYLLPRR';
    const subjects = [`MSTAR*-WHKLE${query}QRSA-*DE*`, `GHAWWC-${query.slice(5, 50)}*KLMN`];
    await openSearch(page);
    await program(page, 'blastp');
    await openFiles(page, 'subject', [{ name: 'stops.faa', text: subjects.map((letters, i) => record(`p${i + 1}`, letters)).join('') }]);
    await page.getByTestId('subject-source-0-make-db-button').click();
    await expect(page.getByTestId('subject-db-selected')).toContainText('run1/stops.faa', { timeout: 60_000 });
    await paste(page, 'query', record('q1', query));
    await search(page, 2);
    await chooseRun(page, 2);
    await addAllOfQuery(page, 2);
    await page.getByTestId('tab-candidates').click();
    await page.getByTestId('extract-region-whole').check();
    const file = await saved(page, 'extract-download');
    expect(parseFasta(file.text).map(({ header, letters }) => [header.match(/ subject_oid=\d+ length=\d+ /)?.[0], letters])).toEqual(
      subjects.map((letters, oid) => [` subject_oid=${oid} length=${letters.length} `, letters]),
    );
  });
});
