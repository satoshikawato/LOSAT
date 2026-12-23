// NCBI's "Download" of hit sequences as FASTA (docs/web/ncbi_ui_mapping.md, design §11.4): "FASTA (complete sequence)"
// and "FASTA (aligned sequences)" above the Descriptions, for the subjects whose boxes are checked, and in the band of
// the shown subject in the Alignments, for that subject. The files have NCBI's form (`>{id} {title}` and
// `>{id}:{from}-{to} {title}`, 80 letters a line, each sequence in the direction of its record, also for a hit on the
// minus strand) and the names `<run>.sequences.fa` and `<run>.aligned.fa`. Their letters are those that the engine's
// reader stores for the run's own FASTA input, so these tests run real searches; a run of a database (-db) offers no
// Download of its subjects.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { gunzipSync, gzipSync } from 'node:zlib';
import { expect, type Page } from '@playwright/test';
import { exampleById, exampleQuery } from '../../src/domain/examples';
import { formatBytes } from '../../src/ui/format';
import { axeViolations } from './support/axe';
import { BUILD_HAS_ENGINE } from './support/browser';
import { REPOSITORY } from './support/harness-server';
import { focused, listen, told } from './support/live';
import { chooseRun, fasta, openFiles, openSearch, paste, program, settled, showOutput, submit, waitStatus } from './support/search';
import { test } from './support/test';

test.setTimeout(180_000);

// --- inputs ---------------------------------------------------------------------------------------------------------

const SIXTEEN_S = exampleById('refseq-16s-bacteria');
/**
 * Three records of the 16S set's file as NCBI serves it (bacteria.16SrRNA.fna of 2026-12-22, 26,888 records: its lines
 * 388,967 to 389,026), with its definition lines and its 80 letters a line.
 */
const SET_PART = readFileSync(new URL('./data/bacteria.16SrRNA.part.fna', import.meta.url), 'utf8');

/** The text of the record `id` in a FASTA file: its definition line and its letter lines. */
function recordText(file: string, id: string): string {
  const start = file.indexOf(`>${id} `);
  expect(start, id).toBeGreaterThanOrEqual(0);
  const end = file.indexOf('\n>', start);
  return file.slice(start, end === -1 ? undefined : end + 1);
}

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
const record = (title: string, letters: string, width = 70) => `>${title}\n${letters.match(new RegExp(`.{1,${width}}`, 'g'))!.join('\n')}\n`;

const reverseComplement = (letters: string) =>
  [...letters]
    .reverse()
    .map((letter) => ({ A: 'T', C: 'G', G: 'C', T: 'A' })[letter] ?? letter)
    .join('');

/** The records of a FASTA file of the repository: ID, title and letters, in upper case as LOSAT reads them. */
function fileRecords(text: string): { id: string; title: string; letters: string }[] {
  return text
    .split('>')
    .slice(1)
    .map((block) => {
      const [line = '', ...lines] = block.split('\n');
      const [, id = '', title = ''] = /^(\S+) ?(.*)$/.exec(line.trim())!;
      return { id, title, letters: lines.join('').replace(/\s/g, '').toUpperCase() };
    });
}

// --- the files ------------------------------------------------------------------------------------------------------

interface Sequence {
  /** The header line without `>`. */
  readonly header: string;
  readonly letters: string;
}

/** The sequences of a saved file, which has NCBI's lines: each header, then its letters, 80 a line, the last one shorter. */
function sequences(text: string): Sequence[] {
  expect(text.startsWith('>'), text.slice(0, 80)).toBe(true);
  expect(text.endsWith('\n')).toBe(true);
  return text
    .slice(1, -1)
    .split('\n>')
    .map((block) => {
      const [header = '', ...lines] = block.split('\n');
      expect(lines.length, header).toBeGreaterThan(0);
      for (const line of lines.slice(0, -1)) expect(line.length, header).toBe(80);
      expect(lines.at(-1)!.length, header).toBeGreaterThan(0);
      expect(lines.at(-1)!.length, header).toBeLessThanOrEqual(80);
      return { header, letters: lines.join('') };
    });
}

/** `{id}:{from}-{to} {title}`, the header of an aligned sequence. */
function interval(header: string): { id: string; from: number; to: number; title: string } {
  const match = /^(\S+):(\d+)-(\d+) (.*)$/.exec(header);
  expect(match, header).not.toBeNull();
  const [, id, from, to, title] = match!;
  expect(Number(from), header).toBeLessThanOrEqual(Number(to));
  return { id: id!, from: Number(from), to: Number(to), title: title! };
}

/** The download that a press of `testid` starts: its name and text. */
async function saved(page: Page, testid: string): Promise<{ name: string; text: string }> {
  const download = page.waitForEvent('download');
  await page.getByTestId(testid).click();
  const file = await download;
  return { name: file.suggestedFilename(), text: readFileSync((await file.path())!, 'utf8') };
}

/** The file of an item of the Download at `place` ("subject-download" above the Descriptions, "alignments-download" in the band). */
async function downloaded(page: Page, place: 'subject-download' | 'alignments-download', item: 'complete' | 'aligned') {
  await page.getByTestId(place).click();
  await expect(page.getByTestId(`${place}-menu`).getByRole('button')).toHaveText(['FASTA (complete sequence)', 'FASTA (aligned sequences)']);
  const file = await saved(page, `${place}-${item}`);
  await expect(page.getByTestId(`${place}-menu`)).toHaveCount(0);
  return file;
}

// --- the application ------------------------------------------------------------------------------------------------

/** The 16S set's download answered with the three records of its file (SET_PART), gzip as NCBI serves it. */
async function stubSet(page: Page): Promise<void> {
  const body = gzipSync(SET_PART);
  await page.route(SIXTEEN_S.url, (route) =>
    route.fulfill({
      status: 200,
      contentType: 'application/x-gzip',
      headers: { 'Access-Control-Allow-Origin': '*', 'Content-Length': String(body.length), 'Last-Modified': 'Tue, 22 Dec 2026 04:25:00 GMT' },
      body,
    }),
  );
}

/** Run 1: the 16S Example (its query, NR_102783.2, against its set), shown in the results. */
async function sixteenSRun(page: Page): Promise<void> {
  await stubSet(page);
  await openSearch(page);
  await program(page, 'blastn');
  await page.getByTestId('example-refseq-16s-bacteria').click();
  await expect(page.getByTestId('query-input')).toHaveValue(exampleQuery(SIXTEEN_S, 'blastn'));
  await expect(page.getByTestId('subject-source-0')).toContainText(SIXTEEN_S.fileName);
  await settled(page, 'subject');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
}

/** A run's outfmt 6 rows of the query shown (Outputs view), split into their fields; the Hits view is shown after. */
async function outfmt6(page: Page, run: number, qseqid?: string): Promise<string[][]> {
  await showOutput(page, run, 6, false);
  const rows = ((await page.getByTestId('result-output').textContent()) ?? '')
    .split('\n')
    .filter((line) => line !== '' && !line.startsWith('#'))
    .map((line) => line.split('\t'));
  await page.getByTestId('results-view-hits').click();
  return qseqid === undefined ? rows : rows.filter((row) => row[0] === qseqid);
}

/** `{sseqid}:{from}-{to}` of an outfmt 6 row: its subject interval, from <= to. */
const rowInterval = (row: readonly string[]) => {
  const [start, end] = [Number(row[8]), Number(row[9])];
  return `${row[1]}:${Math.min(start, end)}-${Math.max(start, end)}`;
};

/** The Descriptions' row of the subject `id` (its index, `data-testid="subject-row-<sIdx>"`). */
async function subjectIndex(page: Page, id: string): Promise<number> {
  const row = page.getByTestId('subject-list').locator('[data-testid^="subject-row-"]', { has: page.getByLabel(`Select ${id}`, { exact: true }) });
  await expect(row).toHaveCount(1);
  return Number((await row.getAttribute('data-testid'))!.replace('subject-row-', ''));
}

/** Shows subject `sIdx` in the Alignments (a press of its row in the Descriptions). */
async function showSubject(page: Page, sIdx: number): Promise<void> {
  await page.getByTestId(`subject-row-${sIdx}`).click();
  await expect(page.getByTestId('alignments-subject')).toHaveAttribute('data-subject', String(sIdx));
}

test.describe('engine build', () => {
  test.skip(!BUILD_HAS_ENGINE, 'the letters of a record come from the engine (LOSAT_WEB_REACTORS)');

  test("the 16S Example: NR_112725.1's complete and aligned sequences, from the Descriptions and from its band in the Alignments, are its record in the set's file and its interval 1-1475", async ({
    page,
  }) => {
    await listen(page);
    await sixteenSRun(page);
    const hits = await outfmt6(page, 1);
    expect(hits.filter((row) => row[1] === 'NR_112725.1').map(rowInterval)).toEqual(['NR_112725.1:1-1475']);
    const complete = recordText(SET_PART, 'NR_112725.1');
    const [definition = '', ...letterLines] = complete.slice(1, -1).split('\n');
    const title = definition.slice('NR_112725.1 '.length);
    expect(title).toBe('Bacillus mojavensis strain NBRC 15718 16S ribosomal RNA, partial sequence');
    // NCBI's aligned file of a hit of the whole record: the same lines under the header of the interval.
    const aligned = `>NR_112725.1:1-1475 ${title}\n${letterLines.join('\n')}\n`;
    expect(letterLines.join('').length).toBe(1475);

    // The run's own prefix, as its outputs have it.
    await page.getByTestId('results-download-all').click();
    const outputs = await saved(page, 'results-download-6');
    const prefix = outputs.name.replace(/\.outfmt6\.txt$/, '');
    expect(prefix).toMatch(/^losat-run1-blastn-/);

    const sIdx = await subjectIndex(page, 'NR_112725.1');
    await page.getByTestId(`subject-mark-${sIdx}`).check();
    await expect(page.getByTestId('subject-marked')).toHaveText('1 sequence selected');
    const descriptions = page.getByTestId('section-descriptions');
    let file = await downloaded(page, 'subject-download', 'complete');
    expect(file.name).toBe(`${prefix}.sequences.fa`);
    expect(file.text).toBe(complete);
    await expect(descriptions.getByTestId('fasta-saved')).toHaveText(`Saved ${file.name}: 1\u00a0sequence, ${formatBytes(file.text.length)}`);
    await expect.poll(() => told(page)).toContainEqual(expect.stringContaining(`Saved ${file.name}`));
    file = await downloaded(page, 'subject-download', 'aligned');
    expect(file.name).toBe(`${prefix}.aligned.fa`);
    expect(file.text).toBe(aligned);

    // The band of the subject in the Alignments: the same files, of that subject alone.
    await page.getByTestId(`subject-mark-${sIdx}`).uncheck();
    await showSubject(page, sIdx);
    file = await downloaded(page, 'alignments-download', 'complete');
    expect(file.name).toBe(`${prefix}.sequences.fa`);
    expect(file.text).toBe(complete);
    await expect(page.getByTestId('section-alignments').getByTestId('fasta-saved')).toContainText(`Saved ${file.name}: 1\u00a0sequence`);
    file = await downloaded(page, 'alignments-download', 'aligned');
    expect(file.name).toBe(`${prefix}.aligned.fa`);
    expect(file.text).toBe(aligned);
    expectSequences(file.text, [{ header: `NR_112725.1:1-1475 ${title}`, letters: letterLines.join('') }]);

    // "select all": every subject of the query, in the Descriptions' order, each its record in the file.
    await page.getByTestId('subject-mark-all').check();
    await expect(page.getByTestId('subject-marked')).toHaveText('3 sequences selected');
    file = await downloaded(page, 'subject-download', 'complete');
    const order = await page
      .getByTestId('subject-list')
      .locator('[data-testid^="subject-row-"] [data-field="mark"] input')
      .evaluateAll((boxes) => boxes.map((box) => box.getAttribute('aria-label')!.replace('Select ', '')));
    expect(file.text).toBe(order.map((id) => recordText(SET_PART, id)).join(''));
  });

  test("BLASTN: a hit on the minus strand of one of two subject records with one ID; each sequence is its own record's letters at the outfmt 6 interval, in the record's direction", async ({
    page,
  }) => {
    // The query lies forward in the first "dup" record and reverse-complemented in the second; the third record is
    // unrelated. The flanks are lower case in the file, and upper case in the files saved, as the engine reads them.
    const query = dna(51, 150);
    const records = [
      { id: 'dup', title: 'first copy', letters: dna(52, 90) + dna(53, 10).toLowerCase() + query + dna(54, 10).toLowerCase() + dna(55, 90) },
      { id: 'dup', title: 'second copy', letters: dna(56, 70) + reverseComplement(query) + dna(57, 130) },
      { id: 'other', title: '', letters: dna(58, 300) },
    ];
    await openSearch(page);
    await program(page, 'blastn');
    await openFiles(page, 'query', [{ name: 'query.fa', text: record('q1', query) }]);
    await openFiles(page, 'subject', [{ name: 'dups.fa', text: records.map((r) => record(`${r.id} ${r.title}`.trim(), r.letters)).join('') }]);
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await chooseRun(page, 1);
    const hits = await outfmt6(page, 1);
    const minus = hits.filter((row) => Number(row[8]) > Number(row[9]));
    expect(minus.length, 'a hit on the minus strand').toBeGreaterThan(0);
    expect(hits.length - minus.length, 'a hit on the plus strand').toBeGreaterThan(0);
    await expect(page.getByTestId('subject-list').locator('[data-testid^="subject-row-"]')).toHaveCount(2);

    await page.getByTestId('subject-mark-all').check();
    const aligned = await downloaded(page, 'subject-download', 'aligned');
    const pieces = sequences(aligned.text).map((piece) => ({ ...interval(piece.header), letters: piece.letters }));
    expect(pieces.map(({ id, from, to }) => `${id}:${from}-${to}`).sort()).toEqual(hits.map(rowInterval).sort());
    for (const piece of pieces) {
      // The title names the record of the two with the ID "dup": its letters at the interval.
      const of = records.find((r) => r.id === piece.id && r.title === piece.title);
      expect(of, piece.title).toBeDefined();
      expect(piece.letters, `${piece.id} ${piece.title}`).toBe(slice(of!.letters, piece.from, piece.to).toUpperCase());
    }
    const forward = pieces.find((piece) => piece.title === 'first copy')!;
    const reverse = pieces.find((piece) => piece.title === 'second copy')!;
    expect(query).toContain(forward.letters);
    expect(query).toContain(reverseComplement(reverse.letters));

    // Both records of the ID whole, each under its own title.
    let file = await downloaded(page, 'subject-download', 'complete');
    const whole = sequences(file.text);
    expect(whole.map((piece) => piece.header).sort()).toEqual(['dup first copy', 'dup second copy']);
    for (const piece of whole) expect(piece.letters).toBe(records.find((r) => `${r.id} ${r.title}` === piece.header)!.letters.toUpperCase());

    // The band of the record on the minus strand: its hit alone, as the Descriptions' file has it.
    const second = (
      await page
        .getByTestId('subject-list')
        .locator('[data-testid^="subject-row-"]')
        .evaluateAll((rows) => rows.map((row) => ({ sIdx: Number(row.getAttribute('data-testid')!.replace('subject-row-', '')), text: row.textContent ?? '' })))
    ).find((row) => row.text.includes('second copy'))!;
    await showSubject(page, second.sIdx);
    file = await downloaded(page, 'alignments-download', 'aligned');
    expect(sequences(file.text)).toEqual(sequences(aligned.text).filter((piece) => piece.header.endsWith(' second copy')));
    expect(minus.map(rowInterval)).toContain(`${reverse.id}:${reverse.from}-${reverse.to}`);
  });

  test('TBLASTN: the aligned sequences are the subject records\' letters (nt) at the outfmt 6 intervals of every frame, and the complete ones the records', async ({ page }) => {
    const queryFile = fasta('outfmt0/e2e_protein_query.faa').toString('utf8');
    const subjectFile = fasta('outfmt0/e2e_amb_subject.fna').toString('utf8');
    await openSearch(page);
    await program(page, 'tblastn');
    await openFiles(page, 'query', [{ name: 'e2e_protein_query.faa', text: queryFile }]);
    await openFiles(page, 'subject', [{ name: 'e2e_amb_subject.fna', text: subjectFile }]);
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await chooseRun(page, 1);
    const queries = fileRecords(queryFile);
    const subjects = fileRecords(subjectFile);
    // The query that the results screen shows first: its rows.
    const shown = (await page.getByTestId('query-list').locator('[aria-pressed="true"]').getAttribute('data-testid'))!;
    const query = queries[Number(shown.replace('query-row-', ''))]!;
    const hits = await outfmt6(page, 1, query.id);
    expect(hits.length).toBeGreaterThan(0);

    await page.getByTestId('subject-mark-all').check();
    let file = await downloaded(page, 'subject-download', 'aligned');
    const pieces = sequences(file.text).map((piece) => ({ ...interval(piece.header), letters: piece.letters }));
    expect(pieces.map(({ id, from, to }) => `${id}:${from}-${to}`).sort()).toEqual(hits.map(rowInterval).sort());
    for (const piece of pieces) {
      const subject = subjects.find((s) => s.id === piece.id)!;
      expect(piece.title).toBe(subject.title);
      expect(piece.letters, `${piece.id}:${piece.from}-${piece.to}`).toBe(slice(subject.letters, piece.from, piece.to));
    }

    file = await downloaded(page, 'subject-download', 'complete');
    const hitIds = [...new Set(hits.map((row) => row[1]!))].sort();
    const whole = sequences(file.text);
    expect(whole.map((piece) => piece.header.split(' ')[0]).sort()).toEqual(hitIds);
    for (const piece of whole) {
      const subject = subjects.find((s) => `${s.id} ${s.title}` === piece.header)!;
      expect(subject, piece.header).toBeDefined();
      expect(piece.letters).toBe(subject.letters);
    }
  });

  test("subjects 251 to 260, shown from the run's archive past the stored outfmt 0, offer the Download as any other: each complete sequence is its record, each aligned one its outfmt 6 interval", async ({
    page,
  }) => {
    // 260 subjects with hits (results.spec.ts's data of subjects 251 to 260): the run's outfmt 0 holds the first 250
    // (-num_alignments), and the screen shows the others from blast_formatter's text of the run's archive (line WPUB's
    // DECISIONS 66, Owner 2026-12-22). Their letters are the run's subject file's all the same.
    const data = (name: string) => readFileSync(join(REPOSITORY, 'web/app/tests/e2e/data/past-alignments', name));
    const subjects = gunzipSync(data('subjects.fa.gz')).toString('utf8');
    await openSearch(page);
    await program(page, 'blastn');
    await openFiles(page, 'query', [{ name: 'query.fa', text: data('query.fa') }]);
    await openFiles(page, 'subject', [{ name: 'subjects.fa.gz', text: data('subjects.fa.gz') }]);
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await chooseRun(page, 1);
    const hits = await outfmt6(page, 1);
    await expect(page.getByTestId('subject-list')).toHaveAttribute('data-count', '260');

    // The "#" column the other way round: subjects 260 to 251 head the list, and their text is made as they come into view.
    await page.getByTestId('subject-sort-order').click();
    const rows = page.getByTestId('subject-list').locator('[data-testid^="subject-row-"]');
    await expect(rows.first()).toHaveAttribute('data-order', '260');
    const past = await rows.evaluateAll((elements) =>
      elements.slice(0, 10).map((row) => ({
        order: Number(row.getAttribute('data-order')),
        sIdx: Number(row.getAttribute('data-testid')!.replace('subject-row-', '')),
        id: row.querySelector('[data-field="sseqid"]')!.textContent!,
      })),
    );
    expect(past.map((row) => row.order)).toEqual([260, 259, 258, 257, 256, 255, 254, 253, 252, 251]);
    await expect(page.locator('[data-testid="results-notice"][data-kind="outfmt0-partial"]')).toContainText(
      "Subjects 251 to 260 are shown from the run's archive, formatted by blast_formatter.",
      { timeout: 60_000 },
    );

    for (const row of past) await page.getByTestId(`subject-mark-${row.sIdx}`).check();
    await expect(page.getByTestId('subject-marked')).toHaveText('10 sequences selected');
    let file = await downloaded(page, 'subject-download', 'complete');
    expect(file.text).toBe(past.map((row) => recordText(subjects, row.id)).join(''));
    const aligned = await downloaded(page, 'subject-download', 'aligned');
    const ids = new Set(past.map((row) => row.id));
    const pieces = sequences(aligned.text).map((piece) => ({ ...interval(piece.header), letters: piece.letters }));
    expect(pieces.map(({ id, from, to }) => `${id}:${from}-${to}`).sort()).toEqual(hits.filter((row) => ids.has(row[1]!)).map(rowInterval).sort());
    const records = fileRecords(subjects);
    for (const piece of pieces) expect(piece.letters, piece.id).toBe(slice(records.find((r) => r.id === piece.id)!.letters, piece.from, piece.to));

    // The band of subject 260 in the Alignments, under its heading made from the run's archive: the same files, of it alone.
    const last = past[0]!;
    await showSubject(page, last.sIdx);
    await expect(page.getByTestId('detail-heading')).toContainText(last.id);
    file = await downloaded(page, 'alignments-download', 'complete');
    expect(file.text).toBe(recordText(subjects, last.id));
    file = await downloaded(page, 'alignments-download', 'aligned');
    expect(sequences(file.text)).toEqual(sequences(aligned.text).filter((piece) => piece.header.startsWith(`${last.id}:`)));
  });

  test('a search of a database (-db) shows no Download of its subjects, in the Descriptions or the Alignments; a search of FASTA subjects on the same page does', async ({
    page,
  }) => {
    const dbSearch = join(REPOSITORY, 'LOSAT/tests/db_search');
    const query = readFileSync(join(dbSearch, 'nslice_q.fna'), 'utf8');
    await openSearch(page);
    await program(page, 'blastn');
    await paste(page, 'query', query);
    await page.getByTestId('subject-source-database').check();
    await page.getByTestId('subject-db-files-input').setInputFiles(['nhr', 'nin', 'nsq'].map((ext) => join(dbSearch, `nslice.${ext}`)));
    await expect(page.getByTestId('subject-db-selected')).toContainText('nslice');
    await submit(page);
    await waitStatus(page, 1, 'completed');

    await page.getByTestId('tab-search').click();
    await page.getByTestId('subject-source-fasta').check();
    await openFiles(page, 'subject', [{ name: 'nslice.fna', text: readFileSync(join(dbSearch, 'nslice.fna'), 'utf8') }]);
    await submit(page);
    await waitStatus(page, 2, 'completed');

    const absent = async () => {
      await expect(page.getByTestId('subject-list').locator('[data-testid^="subject-row-"]').first()).toBeVisible();
      await expect(page.getByTestId('subject-download')).toHaveCount(0);
      await expect(page.getByTestId('subject-mark-all')).toHaveCount(0);
      await expect(page.getByTestId('subject-list').locator('[data-field="mark"]')).toHaveCount(0);
      await expect(page.getByTestId('alignments-subject')).toBeVisible();
      await expect(page.getByTestId('alignments-download')).toHaveCount(0);
    };
    await chooseRun(page, 1);
    await absent();
    await chooseRun(page, 2);
    await expect(page.getByTestId('subject-download')).toBeVisible();
    await expect(page.getByTestId('alignments-download')).toBeVisible();
    await chooseRun(page, 1);
    await absent();
  });

  test('from the keyboard the list of each Download opens, its items are reached in turn, Escape closes it and the focus stays on its button; axe finds nothing with it open', async ({
    page,
  }) => {
    await sixteenSRun(page);
    const sIdx = await subjectIndex(page, 'NR_112725.1');
    // No subject checked: the Descriptions' button opens nothing.
    await expect(page.getByTestId('subject-download')).toHaveAttribute('aria-disabled', 'true');
    await page.getByTestId('subject-download').focus();
    await page.keyboard.press('Enter');
    await expect(page.getByTestId('subject-download')).toHaveAttribute('aria-expanded', 'false');
    await expect(page.getByTestId('subject-download-menu')).toHaveCount(0);
    await page.getByTestId(`subject-mark-${sIdx}`).check();
    await showSubject(page, sIdx);
    for (const place of ['subject-download', 'alignments-download'] as const) {
      const button = page.getByTestId(place);
      const menu = page.getByTestId(`${place}-menu`);
      await expect(button).not.toHaveAttribute('aria-disabled');
      await button.focus();
      await page.keyboard.press('Enter');
      await expect(button).toHaveAttribute('aria-expanded', 'true');
      await expect(menu).toBeVisible();
      await expect(button).toHaveAttribute('aria-controls', (await menu.getAttribute('id'))!);
      await page.keyboard.press('Tab');
      expect(await focused(page), place).toBe(`${place}-complete`);
      await page.keyboard.press('Tab');
      expect(await focused(page), place).toBe(`${place}-aligned`);
      await page.keyboard.press('Shift+Tab');
      expect(await focused(page), place).toBe(`${place}-complete`);
      await page.keyboard.press('Escape');
      await expect(menu).toHaveCount(0);
      await expect(button).toHaveAttribute('aria-expanded', 'false');
      expect(await focused(page), place).toBe(place);
      // Space opens it too, and Enter on an item saves its file; the focus is on the button again.
      await page.keyboard.press(' ');
      await expect(menu).toBeVisible();
      await page.keyboard.press('Tab');
      const download = page.waitForEvent('download');
      await page.keyboard.press('Enter');
      expect((await download).suggestedFilename()).toMatch(/\.sequences\.fa$/);
      await expect(menu).toHaveCount(0);
      expect(await focused(page), place).toBe(place);
      // A press outside closes it.
      await button.click();
      await expect(menu).toBeVisible();
      await page.getByTestId('subject-count').click();
      await expect(menu).toHaveCount(0);
    }
    // The words of each band stay on their line, beside or above the button, when its list opens under the button.
    const bandWords = {
      'subject-download': page.getByTestId('subject-marked'),
      'alignments-download': page.getByTestId('alignments-subject').getByText(/^Subject [\d,]+ of [\d,]+$/),
    };
    const wordsAbove = async (place: keyof typeof bandWords) =>
      (await page.getByTestId(place).boundingBox())!.y - (await bandWords[place].boundingBox())!.y;
    for (const width of [1280, 390]) {
      await page.setViewportSize({ width, height: 844 });
      for (const place of ['subject-download', 'alignments-download'] as const) {
        const closed = await wordsAbove(place);
        await page.getByTestId(place).click();
        await expect(page.getByTestId(`${place}-menu`)).toBeVisible();
        expect(await wordsAbove(place), `${place} at ${width} px`).toBeCloseTo(closed, 0);
        expect(await axeViolations(page, ['[data-testid="section-descriptions"]', '[data-testid="section-alignments"]']), `${place} at ${width} px`).toEqual([]);
        await page.keyboard.press('Escape');
      }
    }
  });

  test("the band's Previous, Next and Download stay where they are when its list opens and while an item is pressed; a press of each item saves its file; the items are whole, on one line", async ({
    page,
  }) => {
    await sixteenSRun(page);
    await showSubject(page, await subjectIndex(page, 'NR_112725.1'));
    const band = page.getByTestId('alignments-subject');
    const menu = page.getByTestId('alignments-download-menu');
    const buttons = ['alignments-prev-subject', 'alignments-next-subject', 'alignments-download'] as const;
    // Where the buttons are in the band (the page may scroll under a press: press-hold.ts keeps the pressed item in place).
    const places = async () => {
      const origin = (await band.boundingBox())!;
      return Promise.all(
        buttons.map(async (id) => {
          const box = (await page.getByTestId(id).boundingBox())!;
          return { id, x: box.x - origin.x, y: box.y - origin.y };
        }),
      );
    };
    const expectAt = async (closed: Awaited<ReturnType<typeof places>>, when: string) => {
      for (const [i, now] of (await places()).entries()) {
        expect(Math.abs(now.x - closed[i]!.x), `${now.id} x ${when}`).toBeLessThanOrEqual(1);
        expect(Math.abs(now.y - closed[i]!.y), `${now.id} y ${when}`).toBeLessThanOrEqual(1);
      }
    };
    // 1280 px: the row beside "Subject N of M" has room to spare; 440 px: it is nearest to going under the words (at
    // 420 px it does, closed); 390 px: the buttons are under the words.
    for (const width of [1280, 440, 390]) {
      await page.setViewportSize({ width, height: 844 });
      await page.getByTestId('alignments-download').scrollIntoViewIfNeeded();
      const closed = await places();
      for (const [item, name] of [
        ['complete', /\.sequences\.fa$/],
        ['aligned', /\.aligned\.fa$/],
      ] as const) {
        await page.getByTestId('alignments-download').click();
        await expect(menu).toBeVisible();
        await expectAt(closed, `with the list open at ${width} px`);
        // Each item's words whole and on one line (its text's line boxes), none past its box.
        const items = await menu.getByRole('button').evaluateAll((list) =>
          list.map((el) => {
            const text = document.createRange();
            text.selectNodeContents(el);
            return { label: el.textContent, lines: text.getClientRects().length, inside: el.scrollWidth <= el.clientWidth };
          }),
        );
        expect(items, `the items at ${width} px`).toEqual([
          { label: 'FASTA (complete sequence)', lines: 1, inside: true },
          { label: 'FASTA (aligned sequences)', lines: 1, inside: true },
        ]);
        await page.getByTestId(`alignments-download-${item}`).scrollIntoViewIfNeeded();
        const target = (await page.getByTestId(`alignments-download-${item}`).boundingBox())!;
        const download = page.waitForEvent('download');
        await page.mouse.move(target.x + target.width / 2, target.y + target.height / 2);
        await page.mouse.down();
        await expectAt(closed, `while ${item} is pressed at ${width} px`);
        await page.mouse.up();
        expect((await download).suggestedFilename(), `${item} at ${width} px`).toMatch(name);
        await expect(menu).toHaveCount(0);
        await expectAt(closed, `after ${item} at ${width} px`);
      }
    }
  });
});

/** The sequences of a file, in its order: their headers and letters. */
function expectSequences(text: string, expected: readonly Sequence[]): void {
  expect(sequences(text)).toEqual(expected);
}
