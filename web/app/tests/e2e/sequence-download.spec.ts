// NCBI's "Download" of hit sequences as FASTA (docs/web/ncbi_ui_mapping.md, design §11.4): "FASTA (complete sequence)"
// and "FASTA (aligned sequences)" above the Descriptions, for the subjects whose boxes are checked, and in the band of
// the shown subject in the Alignments, for that subject; under them, "FASTA (aligned and flanking sequences)": each hit
// with as many letters on its left (toward position 1 of the record) and right as its two boxes say, or as the record
// has. Above the Descriptions its last item is NCBI's "Descriptions Table (CSV)": the marked rows of the table, as its cells
// show them. The FASTA files have NCBI's form (`>{id} {title}` and `>{id}:{from}-{to} {title}`, 80 letters a line, each sequence in
// the direction of its record, also for a hit on the minus strand) and the names `<run>.sequences.fa`, `<run>.aligned.fa`
// and `<run>.flanking.fa`. Their letters are those that the engine's reader stores for the run's own FASTA input, or, of
// the subjects of a search of a database (-db), those that blastdbcmd in the engine reads from its files (NCBI BLAST+
// 2.17.0's bytes: data/db-search.*), so these tests run real searches. What the page says while a file is written, or
// waits for the engine, is held still with the FakeEngine.
import { readdirSync, readFileSync } from 'node:fs';
import { join } from 'node:path';
import { gunzipSync, gzipSync } from 'node:zlib';
import { expect, type Page } from '@playwright/test';
import { exampleById, exampleQuery } from '../../src/domain/examples';
import { formatBytes } from '../../src/ui/format';
import { axeViolations } from './support/axe';
import { BUILD_HAS_ENGINE } from './support/browser';
import { fakeEngineOnly } from './support/fake-engine';
import { REPOSITORY } from './support/harness-server';
import { tabBack, tabForward } from './support/keyboard';
import { focused, forget, listen, madeTextTold, told } from './support/live';
import { holdReads, reads } from './support/read-gate';
import {
  checked,
  chooseRun,
  described,
  fasta,
  openFiles,
  openParameters,
  openSearch,
  openToolTab,
  paste,
  program,
  result,
  RUN_TIME,
  settled,
  showOutput,
  submit,
  waitStatus,
} from './support/search';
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

/** The Download above the Descriptions, and the one in the band of the Alignments. */
const PLACES = ['subject-download', 'alignments-download'] as const;
type Place = (typeof PLACES)[number];
/** The items of an open Download: the FASTA files, and above the Descriptions the table itself. */
const FASTA_ITEMS = ['FASTA (complete sequence)', 'FASTA (aligned sequences)', 'FASTA (aligned and flanking sequences)'];
const ITEMS: Readonly<Record<Place, readonly string[]>> = {
  'subject-download': [...FASTA_ITEMS, 'Descriptions Table (CSV)'],
  'alignments-download': FASTA_ITEMS,
};

/** The boxes of an open Download's flanks. */
const flankBoxes = (page: Page, place: Place) => ({
  left: page.getByTestId(`${place}-flank-left`),
  right: page.getByTestId(`${place}-flank-right`),
});

/** The file of an item of the Download at `place`; `flanks`: what is typed in the boxes first. */
async function downloaded(page: Page, place: Place, item: 'complete' | 'aligned' | 'flanking' | 'descriptions', flanks?: { left: string; right: string }) {
  await page.getByTestId(place).click();
  await expect(page.getByTestId(`${place}-menu`).getByRole('button')).toHaveText([...ITEMS[place]]);
  if (flanks !== undefined) {
    const boxes = flankBoxes(page, place);
    await boxes.left.fill(flanks.left);
    await boxes.right.fill(flanks.right);
  }
  const file = await saved(page, `${place}-${item}`);
  await expect(page.getByTestId(`${place}-menu`)).toHaveCount(0);
  return file;
}

/** The records of a CSV file as RFC 4180 writes them, each of which ends with CR LF. */
function csvRecords(text: string): string[][] {
  expect(text.endsWith('\r\n')).toBe(true);
  const records: string[][] = [[]];
  let end = 0;
  for (const match of text.matchAll(/("(?:[^"]|"")*"|[^",\r\n]*)(,|\r\n)/g)) {
    expect(match.index, text.slice(end, end + 80)).toBe(end);
    end += match[0].length;
    records.at(-1)!.push(match[1]!.startsWith('"') ? match[1]!.slice(1, -1).replaceAll('""', '"') : match[1]!);
    if (match[2] === '\r\n') records.push([]);
  }
  expect(end).toBe(text.length);
  return records.slice(0, -1);
}

const CSV_HEADER = ['Description', 'Max Score', 'Total Score', 'Query Cover', 'E value', 'Per. Ident', 'Length', 'Subject ID'];

/**
 * The marked rows of the Descriptions that are in the page, from the top, as the CSV file has them: their cells' texts, the
 * description as the eye reads it (its line ends are spaces), and the length without its commas.
 */
const markedCells = (page: Page): Promise<string[][]> =>
  page
    .getByTestId('subject-list')
    .locator('[data-testid^="subject-row-"]')
    .evaluateAll((rows) =>
      rows
        .filter((row) => row.querySelector<HTMLInputElement>('[data-field="mark"] input')!.checked)
        .map((row) =>
          ['description', 'maxscore', 'totalscore', 'querycover', 'evalue', 'pident', 'length', 'sseqid'].map((field) => {
            const text = row.querySelector(`[data-field="${field}"]`)!.textContent!;
            return field === 'description' ? text.replace(/\s+/g, ' ').trim() : field === 'length' ? text.replaceAll(',', '') : text;
          }),
        ),
    );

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

// --- a database's subjects ------------------------------------------------------------------------------------------

/** A file of tests/e2e/data whose bytes the unit test of a database's files (extraction-database.test.ts) compares too. */
const dbData = (name: string) => readFileSync(new URL(`./data/${name}`, import.meta.url), 'latin1');

/**
 * The files of a folder of NCBI BLAST+ 2.17.0 (data/db-search.registry, made as the head of db-search.blastdbcmd-2.17.0.txt
 * says): the alias file db.nal (`DBLIST vol`) and, in vols, the volume `vol` of db-search.subjects.fna.
 */
const REGISTRY_DATA = new URL('./data/db-search.registry/', import.meta.url);
const REGISTRY_FOLDER = ['db.nal', ...readdirSync(new URL('vols/', REGISTRY_DATA)).sort().map((name) => `vols/${name}`)];

/** The standard output of each command of a file of NCBI BLAST+ 2.17.0's outputs (each command after "$ "), by the command. */
const commandOutputs = (text: string) =>
  new Map(
    text
      .split(/^\$ /m)
      .slice(1)
      .map((block) => [block.slice(0, block.indexOf('\n')), block.slice(block.indexOf('\n') + 1)] as const),
  );

/** NCBI BLAST+ 2.17.0's standard output of a command of db-search.blastdbcmd-2.17.0.txt, or of `outputs`. */
function ncbi(command: string, outputs = commandOutputs(dbData('db-search.blastdbcmd-2.17.0.txt'))): string {
  expect(outputs.has(command), command).toBe(true);
  return outputs.get(command)!;
}

/**
 * The records of a blastdbcmd output by the ID that the results show: the first word of the line after the spaces before it
 * (`>s3`, `> s1 first subject`), also after a range (`>:39-120 s3`); a record without a word is that of `none`, the ID that
 * the results show for an empty line (`BL_ORD_ID:1`, `unnamed`).
 */
const byId = (output: string, none?: string) =>
  new Map(output.split(/^(?=>)/m).map((text) => [/^>(?::\S+ )?[ \t]*(\S*)/.exec(text)![1]! || none, text]));

/**
 * The aligned sequence of a database made without -parse_seqids, of the record of blastdbcmd's `-range` (`>:{from}-{to} {line}`):
 * `>{id}:{from}-{to} {title}` (DECISIONS 69) with the ID that the results show, and as the title the line after the spaces it
 * begins with, without that ID and the one space after it where it begins with the ID (`>s4:31-100  two spaces`), whole
 * where it does not; no space after the range where the title is empty (`>BL_ORD_ID:1:71-190`).
 */
const npAligned = (record: string, id: string, range: string) => {
  const header = record.slice(0, record.indexOf('\n'));
  const line = header.slice(`>:${range} `.length).replace(/^[ \t]+/, '');
  const title = /^\S*/.exec(line)![0] === id ? line.slice(id.length + 1) : line;
  return `>${id}:${range}${title === '' ? '' : ` ${title}`}${record.slice(header.length)}`;
};

/**
 * The rows and the Download's files of a search of a database made with -parse_seqids (`ps`) or without (`np`, of
 * db-search.subjects unless `db` names another: `nucl_titles`) are NCBI's: the complete sequences those of
 * `blastdbcmd -entry`, the aligned ones those of `-range` of each hit in the direction of its record (not of
 * `-strand minus`), from the Descriptions with "select all" and from the band of the second subject. blastdbcmd finds no
 * sequence of an `np` database by an ID: its records are those of `-entry all`, each `>` and the definition line as the
 * database keeps it, and -range writes the range before that line (`>:39-120 s3`), where NCBI's Download has it after
 * the ID that the results show (`npAligned`); `none` is that ID of an empty line. The file with flanks has the aligned
 * sequences' headers with the longer range, and the letters of that range in blastdbcmd's whole sequence.
 */
async function expectDatabaseFiles(
  page: Page,
  {
    run,
    blast,
    dbtype,
    end,
    made,
    db = `${dbtype}_${made}`,
    none,
  }: { run: number; blast: 'blastn' | 'blastp'; dbtype: 'nucl' | 'prot'; end: 'fna' | 'faa'; made: 'ps' | 'np'; db?: string; none?: string },
): Promise<void> {
  const rows = await outfmt6(page, run);
  expect(rows.map((row) => `${row.join('\t')}\n`).join('')).toBe(ncbi(`${blast} -query db-search.query.${end} -db ${db} -outfmt 6`));
  const hits = rows.map((row) => ({ id: row[1]!, range: rowInterval(row).slice(row[1]!.length + 1), minus: Number(row[8]) > Number(row[9]) }));
  const entries = ncbi(made === 'ps' ? `blastdbcmd -db ${db} -entry ${hits.map(({ id }) => id).join(',')}` : `blastdbcmd -db ${db} -entry all`);
  const complete = (id: string) => byId(entries, none).get(id)!;
  const aligned = ({ id, range }: { id: string; range: string }) =>
    made === 'ps'
      ? ncbi(`blastdbcmd -db ${db} -entry ${id} -range ${range}`)
      : npAligned(byId(ncbi(`blastdbcmd -db ${db} -entry all -range ${range}`), none).get(id)!, id, range);
  const flanks = { left: 30, right: 40 };
  const flanking = hits.map((hit) => {
    const [from, to] = hit.range.split('-').map(Number) as [number, number];
    const letters = complete(hit.id).split('\n').slice(1).join('');
    const range = [Math.max(1, from - flanks.left), Math.min(letters.length, to + flanks.right)] as const;
    const header = aligned(hit).split('\n', 1)[0]!.replace(`${hit.id}:${hit.range}`, `${hit.id}:${range.join('-')}`);
    return { text: record(header.slice(1), slice(letters, ...range), 80), cut: range[1] - range[0] < to - from + flanks.left + flanks.right };
  });
  const cut = flanking.filter((piece) => piece.cut).length;
  const prefix = String.raw`^losat-run${run}-${blast}(?:-[a-z0-9-]+)?-${RUN_TIME}`;

  await page.getByTestId('subject-mark-all').check();
  await expect(page.getByTestId('subject-marked')).toHaveText(`${hits.length} sequences selected`);
  let file = await downloaded(page, 'subject-download', 'complete');
  expect(file.name).toMatch(new RegExp(String.raw`${prefix}\.sequences\.fa$`));
  expect(file.text, `${db} complete`).toBe(made === 'ps' ? entries : hits.map(({ id }) => complete(id)).join(''));
  await expect(page.getByTestId('section-descriptions').getByTestId('fasta-saved')).toHaveText(
    `Saved ${file.name}: ${hits.length}\u00a0sequences, ${formatBytes(file.text.length)}`,
  );
  file = await downloaded(page, 'subject-download', 'aligned');
  expect(file.name).toMatch(new RegExp(String.raw`${prefix}\.aligned\.fa$`));
  expect(file.text, `${db} aligned`).toBe(hits.map(aligned).join(''));
  file = await downloaded(page, 'subject-download', 'flanking', { left: String(flanks.left), right: String(flanks.right) });
  expect(file.name).toMatch(new RegExp(String.raw`${prefix}\.flanking\.fa$`));
  expect(file.text, `${db} flanking`).toBe(flanking.map((piece) => piece.text).join(''));
  // Each database but nucl_titles has a hit so near an end of its sequence that the end cuts a flank.
  expect(cut > 0, `${db}: ${cut} hits near an end of their sequence`).toBe(db !== 'nucl_titles');
  await expect(page.getByTestId('fasta-shorter').locator('summary')).toHaveText(
    cut > 0 ? [`${cut} of ${hits.length} sequences shorter than asked, as the subject ends there`] : [],
  );

  // The band of the second subject (of BLASTN, its hit on the minus strand): its record and its interval alone.
  const second = hits[1]!;
  expect(second.minus, `${second.id} on the minus strand`).toBe(dbtype === 'nucl');
  await showSubject(page, await subjectIndex(page, second.id));
  file = await downloaded(page, 'alignments-download', 'complete');
  expect(file.text, `${db} ${second.id} complete`).toBe(complete(second.id));
  file = await downloaded(page, 'alignments-download', 'aligned');
  expect(file.text, `${db} ${second.id} aligned`).toBe(aligned(second));
  await expect(page.getByTestId('section-alignments').getByTestId('fasta-saved')).toContainText(`Saved ${file.name}: 1\u00a0sequence`);
  file = await downloaded(page, 'alignments-download', 'flanking');
  expect(file.text, `${db} ${second.id} flanking`).toBe(flanking[1]!.text);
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

  test("Descriptions Table (CSV): the marked rows in the table's order, with the texts of their cells and their whole titles, a comma and quotes in them too", async ({
    page,
  }) => {
    const long = 'a definition line that NCBI wraps in the report after 60 of its letters, "quoted" part, and the word that ends it';
    const [first, second, third] = [dna(51, 1400), dna(52, 900), dna(53, 700)];
    await openSearch(page);
    await program(page, 'blastn');
    await paste(page, 'query', record('q1', slice(first, 1, 500) + slice(second, 1, 400) + slice(third, 1, 300)));
    // The title of =s2 ends in an ASCII letter: NCBI drops a last byte that is not one (create_defline.cpp:302-311).
    await paste(page, 'subject', record(`s1 ${long}`, first) + record('=s2 kinase, タンパク質 2', second) + record('s3', third));
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await chooseRun(page, 1);
    const [s1, s2] = [await subjectIndex(page, 's1'), await subjectIndex(page, '=s2')];
    await page.getByTestId(`subject-mark-${s1}`).check();
    await page.getByTestId(`subject-mark-${s2}`).check();
    // Lengths from the shortest: =s2 before s1, against the order of the marks and of the scores.
    await page.getByTestId('subject-sort-length').click();
    if ((await markedCells(page))[0]![7] !== '=s2') await page.getByTestId('subject-sort-length').click();
    await expect.poll(async () => (await markedCells(page)).map((cells) => cells[0])).toEqual([expect.stringContaining('kinase, タンパク質 2'), expect.stringContaining(long)]);
    const file = await downloaded(page, 'subject-download', 'descriptions');
    expect(file.name).toMatch(/^losat-run1-blastn-.*\.descriptions\.csv$/);
    const records = csvRecords(file.text);
    expect(records).toEqual([CSV_HEADER, ...(await markedCells(page))]);
    expect(records.slice(1).map((fields) => [fields[0], fields[6], fields[7]])).toEqual([
      ['=s2 kinase, タンパク質 2', '900', '=s2'],
      [`s1 ${long}`, '1400', 's1'],
    ]);
    expect(file.text).toContain(`"s1 ${long.replaceAll('"', '""')}",`);
    await expect(page.getByTestId('section-descriptions').getByTestId('fasta-saved')).toHaveText(
      `Saved ${file.name}: 2\u00a0sequences, ${formatBytes(Buffer.byteLength(file.text))}`,
    );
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

    // With flanks, which the boxes begin with 100 and 100 of. Left is toward position 1 of the record on both strands. The
    // start of the second record cuts the left one: the header has the range that the file has, the page what was asked.
    await page.getByTestId('subject-download').click();
    const boxes = flankBoxes(page, 'subject-download');
    await expect(boxes.left).toHaveValue('100');
    await expect(boxes.right).toHaveValue('100');
    await expect(page.getByTestId('subject-download-menu')).toContainText('nt');
    await page.keyboard.press('Escape');
    const [left, right] = [80, 10];
    expect(forward.from, 'the first record has the whole left flank').toBeGreaterThan(left);
    expect(reverse.from, 'the second does not').toBeLessThan(left);
    const flanked = (piece: typeof forward) => {
      const [from, to] = [Math.max(1, piece.from - left), piece.to + right];
      const { letters } = records.find((r) => r.title === piece.title)!;
      expect(to).toBeLessThan(letters.length);
      return { header: `dup:${from}-${to} ${piece.title}`, letters: slice(letters, from, to).toUpperCase() };
    };
    file = await downloaded(page, 'subject-download', 'flanking', { left: String(left), right: String(right) });
    expect(file.name).toMatch(/^losat-run1-blastn-\S+\.flanking\.fa$/);
    expectSequences(file.text, pieces.map(flanked));
    const cutPiece = `1 to ${reverse.to + right} of ${records[1]!.letters.length}\u00a0nt, asked ${reverse.from - left} to ${reverse.to + right}`;
    const expectShorter = async (section: string, count: string) => {
      const shorter = page.getByTestId(section).getByTestId('fasta-shorter');
      await expect(shorter.locator('summary')).toHaveText(`1 of ${count} shorter than asked, as the subject ends there`);
      // Closed at first.
      await expect(shorter.getByTestId('fasta-clipped')).toBeHidden();
      await shorter.locator('summary').click();
      await expect(shorter.getByTestId('fasta-clipped')).toHaveCount(1);
      await expect(shorter.getByTestId('fasta-clipped')).toBeVisible();
      await expect(shorter.getByTestId('fasta-clipped')).toHaveText(new RegExp(String.raw`^\s*dup \(Run 1, HSP 1\.\d\): ${cutPiece}\s*$`));
    };
    await expectShorter('section-descriptions', `${pieces.length} sequences`);

    // The band of the second record has the same lengths; an empty box is 0.
    await page.getByTestId('alignments-download').click();
    await expect(flankBoxes(page, 'alignments-download').left).toHaveValue(String(left));
    await expect(flankBoxes(page, 'alignments-download').right).toHaveValue(String(right));
    file = await saved(page, 'alignments-download-flanking');
    expectSequences(file.text, [flanked(reverse)]);
    await expectShorter('section-alignments', '1 sequence');
    file = await downloaded(page, 'alignments-download', 'flanking', { left: '', right: '' });
    expect(sequences(file.text)).toEqual(sequences(aligned.text).filter((piece) => piece.header.endsWith(' second copy')));
    await expect(page.getByTestId('fasta-saved')).toBeVisible();
    await expect(page.getByTestId('fasta-shorter')).toHaveCount(0);
  });

  test("a flank that is no number, or too long, is marked, its message is told and is the box's description, and no file is saved until it is corrected", async ({
    page,
  }) => {
    const names: string[] = [];
    page.on('download', (download) => names.push(download.suggestedFilename()));
    await listen(page);
    await sixteenSRun(page);
    await page.getByTestId('subject-mark-all').check();
    for (const place of PLACES) {
      await page.getByTestId(place).click();
      const { left, right } = flankBoxes(page, place);
      const item = page.getByTestId(`${place}-flanking`);
      const error = page.getByTestId(`${place}-flank-error`);
      for (const [text, message] of [
        ['1.5', 'A flank is a whole number, 0 or more.'],
        ['9999999999999999', 'A flank is at most 1,000,000,000,000,000.'],
        ['-5', 'A flank is a whole number, 0 or more.'],
      ] as const) {
        await forget(page);
        await right.fill(text);
        await expect(error).toHaveText(message);
        await expect(right).toHaveAttribute('aria-invalid', 'true');
        await expect(right).toHaveAccessibleDescription(`nt ${message}`);
        await expect(item).toHaveAccessibleDescription(message);
        await expect(left).not.toHaveAttribute('aria-invalid');
        await expect(item).toHaveAttribute('aria-disabled', 'true');
        await expect.poll(() => told(page, 'alert')).toContain(message);
        // Neither Enter nor a press of the item (which the test tool takes for disabled) asks for a file: the list stays.
        await right.press('Enter');
        await item.click({ force: true });
        await expect(error).toBeVisible();
        await expect(page.getByTestId('fasta-progress')).toHaveCount(0);
      }
      await right.fill('0');
      await expect(error).toHaveCount(0);
      await expect(right).not.toHaveAttribute('aria-invalid');
      await expect(item).not.toHaveAttribute('aria-disabled');
      const file = await saved(page, `${place}-flanking`);
      expect(file.name).toMatch(/\.flanking\.fa$/);
      expect(names.splice(0)).toEqual([file.name]);
    }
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

    // The table of all 260 subjects, most of them never in view: each has its record's whole definition line.
    await page.getByTestId('subject-mark-all').check();
    await expect(page.getByTestId('subject-marked')).toHaveText('260 sequences selected');
    const table = csvRecords((await downloaded(page, 'subject-download', 'descriptions')).text).slice(1);
    const lines = new Map(records.map((r) => [r.id, `${r.id} ${r.title}`.trim()]));
    expect(table.map((fields) => fields[0]!.trim())).toEqual(table.map((fields) => lines.get(fields[7]!)));
    expect([table.length, new Set(table.map((fields) => fields[7])).size]).toEqual([260, 260]);
    expect(table.slice(0, 10).map((fields) => fields[7])).toEqual(past.map((row) => row.id));

    // The band of subject 260 in the Alignments, under its heading made from the run's archive: the same files, of it alone.
    const last = past[0]!;
    await showSubject(page, last.sIdx);
    await expect(page.getByTestId('detail-heading')).toContainText(last.id);
    file = await downloaded(page, 'alignments-download', 'complete');
    expect(file.text).toBe(recordText(subjects, last.id));
    file = await downloaded(page, 'alignments-download', 'aligned');
    expect(sequences(file.text)).toEqual(sequences(aligned.text).filter((piece) => piece.header.startsWith(`${last.id}:`)));
  });

  for (const [dbtype, blast, end] of [
    ['nucl', 'blastn', 'fna'],
    ['prot', 'blastp', 'faa'],
  ] as const) {
    test(`${blast.toUpperCase()} of a database (-db) made with -parse_seqids and without it ("Make database"): the complete file is blastdbcmd 2.17.0's -entry, the aligned one its -range -target_only with -parse_seqids and >{ID}:{from}-{to} {title} without it, in the direction of the record${dbtype === 'nucl' ? ', also for a hit on the minus strand' : ''}`, async ({
      page,
    }) => {
      const subjects = { name: `db-search.subjects.${end}`, text: dbData(`db-search.subjects.${end}`) };
      await openSearch(page);
      await program(page, blast);
      // With -parse_seqids: the makeblastdb tab, then "Use as database".
      await openToolTab(page, 'makeblastdb');
      await described(page, 'mk-panel', 'ready');
      await page
        .getByTestId('mk-input-files')
        .setInputFiles({ name: subjects.name, mimeType: 'text/plain', buffer: Buffer.from(subjects.text, 'latin1') });
      await page.getByTestId(`mk-param-dbtype-${dbtype}`).check();
      await page.getByTestId('mk-param-out').fill(`${dbtype}_ps`);
      const options = page.getByTestId('mk-options-toggle');
      if ((await options.getAttribute('aria-expanded')) !== 'true') await options.click();
      await page.getByTestId('mk-param-parse_seqids').check();
      await expect(page.getByTestId('mk-command')).toHaveText(
        `losat makeblastdb -in ${subjects.name} -dbtype ${dbtype} -parse_seqids -out ${dbtype}_ps`,
      );
      await checked(page, 'mk-panel', 'ok');
      await page.getByTestId('mk-run-losat').click();
      await waitStatus(page, 1, 'completed');
      await expect(page.getByTestId('tool-run-view')).toHaveAttribute('data-run', '1');
      await page.getByTestId('tool-use-as-database').click();
      await expect(page.getByTestId('subject-db-selected')).toContainText(`run1/${dbtype}_ps`);
      await paste(page, 'query', dbData(`db-search.query.${end}`));
      await submit(page);
      await waitStatus(page, 2, 'completed');
      await chooseRun(page, 2);
      await expectDatabaseFiles(page, { run: 2, blast, dbtype, end, made: 'ps' });

      // Without -parse_seqids, as the subject card's "Make database" makes it: the same files, the range after the ID.
      await page.getByTestId('tab-search').click();
      await page.getByTestId('subject-source-fasta').check();
      await openFiles(page, 'subject', [subjects]);
      await page.getByTestId('subject-source-0-make-db-button').click();
      await expect(page.getByTestId('subject-db-selected')).toContainText(`run3/${subjects.name}`, { timeout: 60_000 });
      await submit(page);
      await waitStatus(page, 4, 'completed');
      await chooseRun(page, 4);
      await expectDatabaseFiles(page, { run: 4, blast, dbtype, end, made: 'np' });

      // Of a definition line that begins with a space (`> s1 first subject`, shown as `s1`) and an empty one (`>`, shown as
      // `BL_ORD_ID:1` by BLASTN and `unnamed` by BLASTP): the complete file is blastdbcmd -entry's bytes, the aligned one
      // the ID that the results show, the range and the line after the ID.
      const titles = { name: `db-search.titles.${end}`, text: dbData(`db-search.titles.${end}`) };
      await page.getByTestId('tab-search').click();
      await page.getByTestId('subject-source-fasta').check();
      await page.getByTestId('subject-source-0-remove').click();
      await openFiles(page, 'subject', [titles]);
      await page.getByTestId('subject-source-0-make-db-button').click();
      await expect(page.getByTestId('subject-db-selected')).toContainText(`run5/${titles.name}`, { timeout: 60_000 });
      await submit(page);
      await waitStatus(page, 6, 'completed');
      await chooseRun(page, 6);
      await expectDatabaseFiles(page, { run: 6, blast, dbtype, end, made: 'np', db: `${dbtype}_titles`, none: dbtype === 'prot' ? 'unnamed' : 'BL_ORD_ID:1' });
    });
  }

  // Step DB7B (2026-12-23), the -db counterpart of "subjects 251 to 260 ...": a row of a database's subject takes its ID from
  // the run's outfmt 6 (sseqid) and its OID from the engine's subject index, past the stored outfmt 0 as before it
  // (application/results.ts `hitSources`).
  test("BLASTN of a database (-db) of 260 subjects made with -parse_seqids: subjects 251 to 260, shown from the run's archive, and the 250th offer the Download as any other: the files are blastdbcmd 2.17.0's, of -entry and of -range", async ({
    page,
  }) => {
    const data = (name: string) => readFileSync(join(REPOSITORY, 'web/app/tests/e2e/data/past-alignments', name));
    const outputs = commandOutputs(gunzipSync(data('ncbi-blastdbcmd-2.17.0.txt.gz')).toString('latin1'));
    await openSearch(page);
    await program(page, 'blastn');
    await openToolTab(page, 'makeblastdb');
    await described(page, 'mk-panel', 'ready');
    await page.getByTestId('mk-input-files').setInputFiles({ name: 'subjects.fa', mimeType: 'text/plain', buffer: gunzipSync(data('subjects.fa.gz')) });
    await page.getByTestId('mk-param-dbtype-nucl').check();
    await page.getByTestId('mk-param-out').fill('past_ps');
    const options = page.getByTestId('mk-options-toggle');
    if ((await options.getAttribute('aria-expanded')) !== 'true') await options.click();
    await page.getByTestId('mk-param-parse_seqids').check();
    await expect(page.getByTestId('mk-command')).toHaveText('losat makeblastdb -in subjects.fa -dbtype nucl -parse_seqids -out past_ps');
    await checked(page, 'mk-panel', 'ok');
    await page.getByTestId('mk-run-losat').click();
    await waitStatus(page, 1, 'completed');
    await expect(page.getByTestId('tool-run-view')).toHaveAttribute('data-run', '1');
    await page.getByTestId('tool-use-as-database').click();
    await expect(page.getByTestId('subject-db-selected')).toContainText('run1/past_ps');
    await openFiles(page, 'query', [{ name: 'query.fa', text: data('query.fa') }]);
    await submit(page);
    await waitStatus(page, 2, 'completed');
    await chooseRun(page, 2);
    const hits = await outfmt6(page, 2);
    await expect(page.getByTestId('subject-list')).toHaveAttribute('data-count', '260');

    // The "#" column the other way round: subjects 260 to 251, from the run's archive, then the 250th, the last of the outfmt 0.
    await page.getByTestId('subject-sort-order').click();
    const rows = page.getByTestId('subject-list').locator('[data-testid^="subject-row-"]');
    await expect(rows.first()).toHaveAttribute('data-order', '260');
    const shown = await rows.evaluateAll((elements) =>
      elements.slice(0, 11).map((row) => ({
        order: Number(row.getAttribute('data-order')),
        sIdx: Number(row.getAttribute('data-testid')!.replace('subject-row-', '')),
        id: row.querySelector('[data-field="sseqid"]')!.textContent!,
      })),
    );
    expect(shown.map((row) => row.order)).toEqual([260, 259, 258, 257, 256, 255, 254, 253, 252, 251, 250]);
    await expect(page.locator('[data-testid="results-notice"][data-kind="outfmt0-partial"]')).toContainText(
      "Subjects 251 to 260 are shown from the run's archive, formatted by blast_formatter.",
      { timeout: 60_000 },
    );

    // The complete sequences are blastdbcmd -entry's of their IDs in the order shown, the aligned ones -range's of each HSP.
    const entries = ncbi(`blastdbcmd -db past_ps -entry ${shown.map(({ id }) => id).join(',')}`, outputs);
    const aligned = (id: string) =>
      hits
        .filter((row) => row[1] === id)
        .map((row) => ncbi(`blastdbcmd -db past_ps -entry ${id} -range ${rowInterval(row).slice(id.length + 1)}`, outputs))
        .join('');
    for (const row of shown) await page.getByTestId(`subject-mark-${row.sIdx}`).check();
    await expect(page.getByTestId('subject-marked')).toHaveText('11 sequences selected');
    let file = await downloaded(page, 'subject-download', 'complete');
    expect(file.text, 'complete').toBe(entries);
    file = await downloaded(page, 'subject-download', 'aligned');
    expect(file.text, 'aligned').toBe(shown.map(({ id }) => aligned(id)).join(''));

    // The band of subject 260 in the Alignments, under its heading made from the run's archive: its record and its interval.
    const last = shown[0]!;
    await showSubject(page, last.sIdx);
    await expect(page.getByTestId('detail-heading')).toContainText(last.id);
    file = await downloaded(page, 'alignments-download', 'complete');
    expect(file.text, `${last.id} complete`).toBe(byId(entries).get(last.id));
    file = await downloaded(page, 'alignments-download', 'aligned');
    expect(file.text, `${last.id} aligned`).toBe(aligned(last.id));
  });

  // Step DB5 (2026-12-23): the alias file reg/db.nal of a chosen folder lists the volume `vol`, which is in reg/vols, the
  // folder that the [BLAST] BLASTDB of the registry of -conffile names. The Download's blastdbcmd reads the database with
  // the files, the registry and the BLASTDB of the search (`archiveReads`, as blast_formatter): NCBI BLAST+ 2.17.0 writes
  // for reg/db with the registry the bytes of nucl_ps, a database of the same records made with -parse_seqids, and refuses
  // it without the registry (the probe in the head of db-search.blastdbcmd-2.17.0.txt).
  test("BLASTN of an alias (-db) whose volume is in the folder that the registry of -conffile names ([BLAST] BLASTDB): the Download's files are blastdbcmd 2.17.0's, read with that registry", async ({
    page,
  }) => {
    await openSearch(page);
    await program(page, 'blastn');
    await paste(page, 'query', dbData('db-search.query.fna'));
    await page.getByTestId('subject-source-database').check();
    // The folder reg as a folder pick gives it, in each browser: its files with their path in it (webkitRelativePath).
    // `files` keeps each File referenced while the change event is handled (blast-formatter-tool.spec.ts: WebKit drops
    // a File that nothing references, and input.files then gives one without the path).
    const picked = await page.evaluate(
      (items) => {
        const input = document.querySelector<HTMLInputElement>('[data-testid="subject-db-folder-input"]')!;
        const files = items.map((item) => {
          const file = new File([new Uint8Array(item.bytes)], item.path.split('/').at(-1)!);
          Object.defineProperty(file, 'webkitRelativePath', { value: item.path });
          return file;
        });
        const dt = new DataTransfer();
        for (const file of files) dt.items.add(file);
        input.files = dt.files;
        input.dispatchEvent(new Event('change', { bubbles: true }));
        return files.map((file) => file.webkitRelativePath);
      },
      REGISTRY_FOLDER.map((path) => ({ path: `reg/${path}`, bytes: [...readFileSync(new URL(path, REGISTRY_DATA))] })),
    );
    expect(picked).toEqual(REGISTRY_FOLDER.map((path) => `reg/${path}`));
    await page.getByTestId('subject-db-select').selectOption('reg/db');
    await expect(page.getByTestId('subject-db-select')).toHaveValue('reg/db');
    await openParameters(page);
    await page.getByTestId('param-extra').fill('-conffile settings.ini');
    await page
      .getByTestId('param-conffile-file')
      .setInputFiles({ name: 'settings.ini', mimeType: 'text/plain', buffer: Buffer.from('[BLAST]\nBLASTDB=reg/vols\n') });
    await submit(page);
    await waitStatus(page, 1, 'completed');
    const { command } = await result(page, 1, 6);
    expect(command).toContain(' -db reg/db ');
    expect(command).toContain(' -conffile settings.ini');
    await chooseRun(page, 1);
    await expectDatabaseFiles(page, { run: 1, blast: 'blastn', dbtype: 'nucl', end: 'fna', made: 'ps' });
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
    for (const place of PLACES) {
      const button = page.getByTestId(place);
      const menu = page.getByTestId(`${place}-menu`);
      await expect(button).not.toHaveAttribute('aria-disabled');
      await button.focus();
      await page.keyboard.press('Enter');
      await expect(button).toHaveAttribute('aria-expanded', 'true');
      await expect(menu).toBeVisible();
      await expect(button).toHaveAttribute('aria-controls', (await menu.getAttribute('id'))!);
      await tabForward(page);
      expect(await focused(page), place).toBe(`${place}-complete`);
      await tabForward(page);
      expect(await focused(page), place).toBe(`${place}-aligned`);
      await tabBack(page);
      expect(await focused(page), place).toBe(`${place}-complete`);
      for (const next of ['aligned', 'flanking', 'flank-left', 'flank-right', ...(place === 'subject-download' ? ['descriptions'] : [])]) {
        await tabForward(page);
        expect(await focused(page), place).toBe(`${place}-${next}`);
      }
      await page.keyboard.press('Escape');
      await expect(menu).toHaveCount(0);
      await expect(button).toHaveAttribute('aria-expanded', 'false');
      expect(await focused(page), place).toBe(place);
      // Space opens it too, and Enter on an item saves its file; the focus is on the button again.
      await page.keyboard.press(' ');
      await expect(menu).toBeVisible();
      await tabForward(page);
      expect(await focused(page), place).toBe(`${place}-complete`);
      let download = page.waitForEvent('download');
      await page.keyboard.press('Enter');
      expect((await download).suggestedFilename()).toMatch(/\.sequences\.fa$/);
      await expect(menu).toHaveCount(0);
      expect(await focused(page), place).toBe(place);
      // Enter in a box of the flanks saves the file with the lengths typed there.
      await expect(button).not.toHaveAttribute('aria-disabled');
      await page.keyboard.press('Enter');
      await expect(menu).toBeVisible();
      for (let tab = 0; tab < 4; tab++) await tabForward(page);
      expect(await focused(page), place).toBe(`${place}-flank-left`);
      await page.keyboard.press('ControlOrMeta+a');
      await page.keyboard.type('7');
      await expect(flankBoxes(page, place).left).toHaveValue('7');
      download = page.waitForEvent('download');
      await page.keyboard.press('Enter');
      expect((await download).suggestedFilename()).toMatch(/\.flanking\.fa$/);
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
    const wordsAbove = async (place: Place) =>
      (await page.getByTestId(place).boundingBox())!.y - (await bandWords[place].boundingBox())!.y;
    const sections = ['[data-testid="section-descriptions"]', '[data-testid="section-alignments"]'];
    const sideScroll = () => page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth);
    for (const width of [1280, 390, 320]) {
      await page.setViewportSize({ width, height: 844 });
      for (const place of PLACES) {
        const closed = await wordsAbove(place);
        await page.getByTestId(place).click();
        await expect(page.getByTestId(`${place}-menu`)).toBeVisible();
        expect(await wordsAbove(place), `${place} at ${width} px`).toBeCloseTo(closed, 0);
        expect(await axeViolations(page, sections), `${place} at ${width} px`).toEqual([]);
        const { left } = flankBoxes(page, place);
        await left.fill('x');
        await expect(page.getByTestId(`${place}-flank-error`)).toBeVisible();
        expect(await axeViolations(page, sections), `${place} with a wrong flank at ${width} px`).toEqual([]);
        expect(await sideScroll(), `${place} at ${width} px: the page scrolls sideways`).toBeLessThanOrEqual(0);
        await left.fill('5000');
        await saved(page, `${place}-flanking`);
        await page.getByTestId('fasta-shorter').locator('summary').click();
        await expect(page.getByTestId('fasta-clipped').first()).toBeVisible();
        expect(await axeViolations(page, sections), `the file of ${place} at ${width} px`).toEqual([]);
        expect(await sideScroll(), `the file of ${place} at ${width} px: the page scrolls sideways`).toBeLessThanOrEqual(0);
      }
    }
  });

  test("the band's Previous, Next and Download stay where they are when its list opens and while an item is pressed; a press of each item saves its file; the items are whole, each on one line where the window is wide enough", async ({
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
    // Download on the row of Previous and Next (their tops within 1 px).
    const expectWithNext = async (when: string) => {
      const [next, download] = await Promise.all(
        ['alignments-next-subject', 'alignments-download'].map(async (id) => (await page.getByTestId(id).boundingBox())!),
      );
      expect(Math.abs(download!.y - next!.y), `Download on the row of Next ${when}`).toBeLessThanOrEqual(1);
    };
    // 1280 px: the row beside "Subject N of M" has room to spare; 440 px: it has little; 390 px: the buttons are under
    // the words, and the last item, which is wider than the list there, takes two lines.
    for (const width of [1280, 440, 390]) {
      await page.setViewportSize({ width, height: 844 });
      await page.getByTestId('alignments-download').scrollIntoViewIfNeeded();
      const closed = await places();
      await expectWithNext(`with the list closed at ${width} px`);
      for (const [item, name] of [
        ['complete', /\.sequences\.fa$/],
        ['aligned', /\.aligned\.fa$/],
        ['flanking', /\.flanking\.fa$/],
      ] as const) {
        await page.getByTestId('alignments-download').click();
        await expect(menu).toBeVisible();
        await expectAt(closed, `with the list open at ${width} px`);
        await expectWithNext(`with the list open at ${width} px`);
        // The lines of each item's words (their boxes' tops), none past its box.
        const items = await menu.getByRole('button').evaluateAll((list) =>
          list.map((el) => {
            const text = document.createRange();
            text.selectNodeContents(el);
            return { label: el.textContent, lines: new Set([...text.getClientRects()].map((box) => Math.round(box.top))).size, inside: el.scrollWidth <= el.clientWidth };
          }),
        );
        expect(items.map(({ label, ...rest }) => ({ label: label?.trim(), ...rest })), `the items at ${width} px`).toEqual(
          FASTA_ITEMS.map((label, i) => ({ label, lines: width === 390 && i === 2 ? 2 : 1, inside: true })),
        );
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

  // The line of the file's progress in the Descriptions moves the band under the pointer, which was over the item of the
  // list, and the focus is on Download: the band is not the place that the page keeps (keep-in-place.ts pointedPlace).
  test('the page is where it was after each file chosen in the list of the band by the pointer', async ({ page }) => {
    await sixteenSRun(page);
    await showSubject(page, await subjectIndex(page, 'NR_112725.1'));
    const band = page.getByTestId('alignments-subject');
    const top = () => band.evaluate((element) => element.getBoundingClientRect().top);
    await band.evaluate((element) => window.scrollTo({ top: Math.round(window.scrollY + element.getBoundingClientRect().top - 400), behavior: 'instant' }));
    const tops = [await top()];
    for (let file = 1; file <= 3; file++) {
      await downloaded(page, 'alignments-download', 'complete');
      await expect(band.getByTestId('fasta-saved')).toBeVisible();
      await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
      tops.push(await top());
    }
    for (const now of tops) expect(Math.abs(now - tops[0]!), `the band's top before and after each file: ${tops.join(', ')} px`).toBeLessThanOrEqual(1);
  });
});

test.describe('FakeEngine build', fakeEngineOnly("the FakeEngine's hits lie at known places, and the test holds its runs"), () => {
  const S = { s1: dna(31, 50), s2: dna(34, 37), s3: dna(35, 80) };
  const Q = { q1: dna(41, 40), q2: dna(42, 30) };

  test('while a file is written both places say how far it is; Cancel ends it, saves nothing, and another can be asked; its result stays with its list of subjects', async ({
    page,
  }) => {
    await holdReads(page);
    await listen(page);
    await openSearch(page);
    await program(page, 'blastn');
    await paste(page, 'query', record('q1 first query', Q.q1) + record('q2', Q.q2));
    await paste(page, 'subject', record('s1 first subject', S.s1) + record('s2', S.s2) + record('s3 third subject', S.s3));
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await chooseRun(page, 1);
    await page.getByTestId('subject-mark-all').check();
    const names: string[] = [];
    page.on('download', (download) => names.push(download.suggestedFilename()));

    const descriptions = page.getByTestId('section-descriptions');
    const button = page.getByTestId('subject-download');
    // The third subject's text, made from the run's archive, is told before the download starts, not in its midst.
    await madeTextTold(page);
    await reads(page, 'hold');
    await forget(page);
    await button.click();
    await page.getByTestId('subject-download-aligned').click();
    for (const section of ['section-descriptions', 'section-alignments']) {
      await expect(page.getByTestId(section).getByTestId('fasta-progress-phase')).toHaveText('Reading the sequences…');
      await expect(page.getByTestId(section).getByTestId('fasta-progress-far')).toHaveText('0 of 3 records');
    }
    for (const place of PLACES) await expect(page.getByTestId(place)).toHaveAttribute('aria-disabled', 'true');
    await expect(button).toBeFocused();

    await descriptions.getByTestId('fasta-progress-cancel').focus();
    await page.keyboard.press('Enter');
    await reads(page, 'release');
    await expect(page.getByTestId('fasta-progress')).toHaveCount(0);
    await expect(button).toBeFocused();
    for (const place of PLACES) await expect(page.getByTestId(place)).not.toHaveAttribute('aria-disabled');
    await expect(page.getByTestId('fasta-problem')).toHaveCount(0);
    await expect(page.getByTestId('fasta-summary')).toHaveCount(0);
    await expect.poll(() => told(page)).toEqual(['Reading the sequences…', 'Cancelled']);
    expect(names).toEqual([]);

    const file = await downloaded(page, 'subject-download', 'aligned');
    expectSequences(file.text, [
      { header: 's1:1-25 first subject', letters: slice(S.s1, 1, 25) },
      { header: 's2:1-18 ', letters: slice(S.s2, 1, 18) },
      { header: 's2:2-19 ', letters: slice(S.s2, 2, 19) },
      { header: 's3:1-40 third subject', letters: slice(S.s3, 1, 40) },
    ]);
    expect(names).toEqual([file.name]);
    // The result is still there after another tab, and not under the subjects of another query.
    await page.getByTestId('tab-search').click();
    await page.getByTestId('tab-results').click();
    await expect(descriptions.getByTestId('fasta-saved')).toContainText(file.name);
    await page.getByTestId('query-row-1').click();
    await expect(page.getByTestId('fasta-saved')).toHaveCount(0);
  });

  test("the CSV file of the Descriptions has the marked rows in the table's order; a description that is not shown is empty there too, and the result where the file was asked says why", async ({ page }) => {
    await openSearch(page);
    await program(page, 'blastn');
    await paste(page, 'query', record('q1 first query', Q.q1));
    await paste(page, 'subject', record('s1', S.s1) + record('s2', S.s2) + record('s3', S.s3));
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await chooseRun(page, 1);
    await page.getByTestId('subject-mark-0').check();
    await page.getByTestId('subject-mark-2').check();
    const ids = async () => (await markedCells(page)).map((cells) => cells[7]);
    const before = await ids();
    expect([...before].sort()).toEqual(['s1', 's3']);
    // The "#" column the other way round.
    await page.getByTestId('subject-sort-order').click();
    await expect.poll(ids).toEqual([...before].reverse());
    const file = await downloaded(page, 'subject-download', 'descriptions');
    // The FakeEngine shows s3 in no outfmt 0 and makes no text of it.
    await madeTextTold(page);
    const cells = await markedCells(page);
    expect(cells.map((row) => row[0])).toEqual(['', 's1']);
    expect(csvRecords(file.text)).toEqual([CSV_HEADER, ...cells]);
    const why = await page.getByTestId('subject-row-2').locator('[data-field="description"]').getAttribute('title');
    expect(why).toMatch(/^The description and alignments of this subject are not shown: /);
    await expect(page.getByTestId('section-descriptions').getByTestId('fasta-not-written')).toHaveText(`Description of s3: ${why}`);
    await expect(page.getByTestId('section-descriptions').getByTestId('fasta-saved')).toContainText(`Saved ${file.name}: 2\u00a0sequences`);
    await expect(page.getByTestId('section-alignments').getByTestId('fasta-saved')).toHaveCount(0);
    await expect(page.getByTestId('subject-download')).toBeFocused();
  });

  test("a database's sequences are read by the engine: their file waits for the run that has it, and says so", async ({ page }) => {
    await listen(page);
    await page.clock.install();
    await openSearch(page);
    await program(page, 'blastn');
    await paste(page, 'query', record('q1', Q.q1));
    await page.getByTestId('subject-source-database').check();
    await page
      .getByTestId('subject-db-files-input')
      .setInputFiles(['nhr', 'nin', 'nsq'].map((end) => ({ name: `a.${end}`, mimeType: 'application/octet-stream', buffer: Buffer.from(end) })));
    await submit(page);
    await waitStatus(page, 1, 'completed');

    // Run 2 has the engine until the clock goes on.
    await page.getByTestId('tab-search').click();
    await page.clock.pauseAt((await page.evaluate(() => Date.now())) + 1000);
    await submit(page);
    await expect(page.getByTestId('run-status')).toHaveAttribute('data-run', '2');
    await chooseRun(page, 1);
    await forget(page);
    await page.getByTestId('alignments-download').click();
    const file = page.waitForEvent('download');
    await page.getByTestId('alignments-download-flanking').click();
    const band = page.getByTestId('section-alignments');
    await expect(band.getByTestId('fasta-progress-phase')).toHaveText('Waiting for run 2');
    await page.clock.resume();
    // The letters of the FakeEngine's database (fake-engine.ts `fakeDatabaseLetters`, which Node cannot import): its first sequence.
    const letters = 'ACGT'.repeat(125);
    expectSequences(readFileSync((await (await file).path())!, 'utf8'), [
      { header: 'db_seq_1:1-350 sequence 1 of the FAKE database', letters: slice(letters, 1, 350) },
    ]);
    await expect(band.getByTestId('fasta-shorter').locator('summary')).toHaveText('1 of 1 sequence shorter than asked, as the subject ends there');
    await waitStatus(page, 2, 'completed');
    // Texts of one moment are told as one ("Run 2 completed. Reading the sequences…").
    const words = (await told(page)).join(' ');
    expect(words.match(/Waiting for run \d+|Reading the sequences…/g)).toEqual(['Waiting for run 2', 'Reading the sequences…']);
  });
});

/** The sequences of a file, in its order: their headers and letters. */
function expectSequences(text: string, expected: readonly Sequence[]): void {
  expect(sequences(text)).toEqual(expected);
}
