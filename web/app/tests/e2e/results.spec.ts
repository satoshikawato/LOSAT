// The results screen (S13, W4; plan §5.7, design §11): Run -> Query -> Subject -> HSP through
// the real application, in NCBI BLAST's order and words since W4b (docs/web/ncbi_ui_mapping.md
// §2): the header block, "Results for", and the tabs Hits (Graphic Summary, Descriptions, Alignments),
// Dot Plot, Run details and Outputs. The tests can run with the FakeEngine build and with the engine
// build (LOSAT_WEB_REACTORS); what only the engine can show (outfmt 0's frames, a run that the
// engine refuses, the bins of real bit scores) is checked in the engine build. The lists, the Alignments, the Graphic Summary and the dot plot are compared
// with the stored outputs as the Outputs view shows them (the outfmt 6 rows and the outfmt 0
// text), never with values computed here.
//
// Every program that LOSAT Web runs is covered: BLASTN, BLASTP, BLASTX, TBLASTN and TBLASTX.
import { spawnSync } from 'node:child_process';
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { basename, join } from 'node:path';
import { gunzipSync } from 'node:zlib';
import { expect, type Download, type Locator, type Page } from '@playwright/test';
import type { OutputFormat } from 'losat/domain';
import { reachByKeys, tabBack, tabForward } from './support/keyboard';
import { test } from './support/test';
import { RESULTS_REMOVED_MESSAGE } from '../../src/infra/data/block-store';
import { formatLabel } from '../../src/domain/output-format';
import { TMP_DIRECTORY } from '../../src/infra/data/session';
import { WIDE_QUERY } from '../../src/infra/fake/fake-wide';
import { BUILD_HAS_ENGINE, sessionDirectories, sessionFiles, storageStarted } from './support/browser';
import { REPOSITORY } from './support/harness-server';
import { workEnded } from './support/download-line';
import { focused, focusedOnceRendered, ringed } from './support/live';
import { E2E_ORIGIN } from './support/origin';
import { expectNoMarkWords, expectRunMarks } from './support/marks';
import { NATIVE, NO_NATIVE_REASON } from './support/native';
import { chooseRun, commandPattern, fasta, inputNames, madeName, openFiles, openParameters, openSearch, paste, pickRun, program, showDotPlot, showOutput, submit, task, waitStatus } from './support/search';
import { repeats } from './support/synthetic';
import { resultsFiles, storedZipEntries } from './support/zip';
import { parseShellWords } from './walk/model';
import { axeViolations } from './support/axe';
import { fakeEngineOnly } from './support/fake-engine';

type ProgramId = 'blastn' | 'blastp' | 'blastx' | 'tblastn' | 'tblastx';
type Unit = 'nt' | 'aa';
type Orientation = 'forward' | 'reverse' | 'unknown';
type Tab = 'hits' | 'dotplot' | 'details' | 'outputs';

const FORMATS = [0, 6, 7] as const satisfies readonly OutputFormat[];
/**
 * The formats that a search of program `id` without its own -outfmt offers in the Outputs and "Download All"
 * (`formatChoices`): every format of the program (the engine's *describe* of it, `outfmts`, the describe snapshot
 * `DESCRIBE`), those not stored made from the run's archive, which every search writes (WUX-3 design §5.4, step W1).
 */
const offeredFormats = (id: string): readonly number[] => DESCRIBE[id]!.outfmts;
const LABELS: Readonly<Record<ProgramId, string>> = { blastn: 'BLASTN', blastp: 'BLASTP', blastx: 'BLASTX', tblastn: 'TBLASTN', tblastx: 'TBLASTX' };
/** The tabs' test IDs (the Hits view with its four sections including Dot Plot, Outputs, Run details). */
const TABS: Readonly<Record<Exclude<Tab, 'dotplot'>, string>> = {
  hits: 'results-view-hits',
  details: 'results-view-details',
  outputs: 'results-view-outputs',
};

// Engine searches are slower in Firefox and WebKit than in Chromium (W1 README).
test.setTimeout(180_000);

test.beforeEach(async ({ page }) => {
  await openSearch(page);
});

// --- inputs ----------------------------------------------------------------------------------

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

const A = dna(11, 60);
const S1 = `${A}${dna(12, 60)}${A}${dna(13, 60)}`;
/**
 * BLASTN subjects for the selection, filter and many-query tests: s1 holds the 60 letters A
 * twice, s2 once, s3 not at all.
 */
const PANEL_SUBJECTS = `>s1 first subject\n${S1}\n>s2 second subject\n${dna(14, 60)}${A}${dna(15, 60)}\n>s3 third subject\n${dna(16, 120)}\n`;
/**
 * 150 queries. Every fourth (#4, #8, ...; as the FakeEngine leaves every fourth query
 * without hits) is unrelated to the subjects and has no hits; the others are 60 letters of s1.
 * The first is A, so it has two HSPs on s1 and one on s2.
 */
const PANEL_QUERIES = Array.from({ length: 150 }, (_, i) => {
  const offset = (i * 7) % (S1.length - 59);
  return `>rec${i + 1}\n${i % 4 === 3 ? dna(1000 + i, 60) : S1.slice(offset, offset + 60)}\n`;
}).join('');

/**
 * Searches of the outfmt 0 fixtures of LOSAT/tests/outfmt0_manifest.tsv with the program's
 * default options: multi.megablast (both strands, a subject with an HSP on each, a query
 * without hits), method.blastp, the inputs of pd.blastx.0 (two queries, query frames of both
 * signs), e2e.tblastn.amb (minus frames; inputs large enough for Auto to choose the threaded
 * runtime) and tblastx.ambig.0 (frames of opposite signs).
 */
const PROGRAM_CASES: readonly {
  readonly id: ProgramId;
  readonly query: string;
  readonly subject: string;
  readonly units: { readonly query: Unit; readonly subject: Unit };
  /** The outfmt 0 text of the frames that the HSP list shows as `q/s` (translated programs). */
  readonly frameLine?: (query: string, subject: string) => string;
}[] = [
  { id: 'blastn', query: 'outfmt0/multi_query.fasta', subject: 'outfmt0/multi_subject.fasta', units: { query: 'nt', subject: 'nt' } },
  { id: 'blastp', query: 'outfmt0/e2e_protein_query.faa', subject: 'outfmt0/e2e_protein_subject.faa', units: { query: 'aa', subject: 'aa' } },
  {
    id: 'blastx',
    query: 'outfmt0/pd_sub_q.fna',
    subject: 'outfmt0/pd_sub_p.faa',
    units: { query: 'nt', subject: 'aa' },
    frameLine: (query) => ` Frame = ${query}\n`,
  },
  {
    id: 'tblastn',
    query: 'outfmt0/e2e_protein_query.faa',
    subject: 'outfmt0/e2e_amb_subject.fna',
    units: { query: 'aa', subject: 'nt' },
    frameLine: (_query, subject) => ` Frame = ${subject}\n`,
  },
  {
    id: 'tblastx',
    query: 'outfmt0/tblastx_ambig_query.fasta',
    subject: 'outfmt0/tblastx_ambig_subject.fasta',
    units: { query: 'nt', subject: 'nt' },
    frameLine: (query, subject) => ` Frame = ${query}/${subject}\n`,
  },
];

// --- helpers ---------------------------------------------------------------------------------

const count = (n: number) => n.toLocaleString('en-US');
const plural = (n: number, one: string) => `${count(n)} ${n === 1 ? one : `${one}s`}`;

/** The rows of an outfmt 6 text, split into their fields (the FakeEngine writes a comment line first). */
function outfmt6Rows(text: string): string[][] {
  return text
    .split('\n')
    .filter((line) => line !== '' && !line.startsWith('#'))
    .map((line) => line.split('\t'));
}

/**
 * NCBI's table of each query of an outfmt 0 text ("Sequences producing significant alignments"):
 * by the query's first word (after `Query= `), the rows by their first word (the Subject ID), each
 * row's Max Score, Total Score, Query Cover and E value as the table writes them (the columns from
 * the position of the `(Bits)` header on).
 */
function descriptionTables(text: string): Map<string, Map<string, string[]>> {
  const tables = new Map<string, Map<string, string[]>>();
  const lines = text.split('\n');
  let query = '';
  for (let i = 0; i < lines.length; i++) {
    const line = lines[i]!;
    if (line.startsWith('Query= ')) query = line.slice('Query= '.length).trim().split(/\s+/)[0]!;
    if (!line.startsWith('Sequences producing significant alignments:')) continue;
    const at = line.indexOf('(Bits)');
    const rows = new Map<string, string[]>();
    // A blank line, then the rows up to the next blank line.
    for (i += 2; i < lines.length && lines[i]!.trim() !== ''; i++) {
      const row = lines[i]!;
      const id = row.split(/\s+/)[0]!;
      expect(rows.has(id), `one row for ${id} in the table of ${query}`).toBe(false);
      rows.set(id, row.slice(at).trim().split(/\s+/).slice(0, 4));
    }
    tables.set(query, rows);
  }
  return tables;
}

/** The native CLI's outfmt 0 (`-sorthits 0`, one thread) of a search, as NCBI's tables (`descriptionTables`). */
function nativeTables(cli: string, args: readonly string[], cwd?: string): Map<string, Map<string, string[]>> {
  const run = spawnSync(cli, [...args, '-outfmt', '0', '-sorthits', '0', '-num_threads', '1'], { cwd, maxBuffer: 1 << 28 });
  expect(run.status, String(run.stderr)).toBe(0);
  return descriptionTables(String(run.stdout));
}

/** The cells of the Descriptions in the order of the columns of `descriptionTables`. */
const TABLE_CELLS = ['maxscore', 'totalscore', 'querycover', 'evalue'] as const;
/** A bit score as NCBI's table writes it (`%4.1lf` up to 99.9, the whole number cut off up to 99999, `%5.3le` above), trimmed. */
const TABLE_BITS = /^(\d+(\.\d)?|\d\.\d{3}e\+\d{2,3})$/;
/** An E value as NCBI's table writes it (`0.0`; below 0.0009 `de-XX`; else 3, 2, 1 or no decimals), trimmed. */
const TABLE_EVALUE = /^(\d+(\.\d{1,3})?|\de-\d{2,3})$/;

/** The records of a FASTA file: the ID (the title's first word) and the number of residues. */
function fastaRecords(bytes: Buffer): { id: string; length: number }[] {
  return bytes
    .toString('utf8')
    .split('>')
    .slice(1)
    .map((block) => {
      const [title = '', ...lines] = block.split('\n');
      return { id: title.trim().split(/\s+/)[0]!, length: lines.join('').replace(/\s/g, '').length };
    });
}

/** NCBI's "Alignment Scores" bin of a bit score as outfmt 6 writes it: < 40, 40 - 50, 50 - 80, 80 - 200, >= 200. */
function ncbiBin(bitscore: string): number {
  const bits = Number(bitscore);
  return bits < 40 ? 0 : bits < 50 ? 1 : bits < 80 ? 2 : bits < 200 ? 3 : 4;
}

/**
 * Whether a bit score as outfmt 6 writes it lies within half a unit of its last digit of a bin
 * edge (0.05 for one decimal, 0.5 for a whole number): the record's value that the Graphic
 * Summary bins may then lie on the other side of the edge (39.96 is written 40.0). The tests
 * have no hook to the record's value, so such HSPs are left out of the bin check.
 */
function nearBinEdge(bitscore: string): boolean {
  const decimals = /\.(\d+)$/.exec(bitscore)?.[1]?.length ?? 0;
  const half = 0.5 * 10 ** -decimals;
  return [40, 50, 80, 200].some((edge) => Math.abs(Number(bitscore) - edge) <= half);
}

/** NCBI's "Range n: a to b" of an HSP: its position among the subject's HSPs, and its outfmt 6 subject coordinates in ascending order. */
function rangeLabel(n: number, fields: readonly string[]): string {
  const [start, end] = [Number(fields[8]), Number(fields[9])];
  return `Range ${n}: ${Math.min(start, end)} to ${Math.max(start, end)}`;
}

async function text(locator: Locator): Promise<string> {
  return (await locator.textContent()) ?? '';
}

/** A text matched as it is in a regular expression. */
const literal = (value: string) => value.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');

/** Shows a tab of the results screen (or scrolls Hits to the Dot Plot section). */
async function show(page: Page, tab: Tab): Promise<void> {
  if (tab === 'dotplot') {
    await show(page, 'hits');
    await showDotPlot(page);
    return;
  }
  const button = page.getByTestId(TABS[tab]);
  await button.click();
  await expect(button).toHaveAttribute('aria-selected', 'true');
}

/**
 * Starts the search set in the form and waits until it, run `number`, completes; "Run LOSAT"
 * went to the run's results, and the page goes back to the search form (it keeps its edits).
 */
async function run(page: Page, number: number): Promise<void> {
  await submit(page);
  await waitStatus(page, number, 'completed');
  await page.getByTestId('tab-search').click();
}

/** Opens a completed run's results in the run picker and waits until they are read. */
async function openRun(page: Page, number: number): Promise<void> {
  await chooseRun(page, number);
  await expect(page.getByTestId('tab-results')).toHaveAttribute('aria-selected', 'true');
}

/** The commands and stored outputs of the run on the results screen, read in its Outputs view; the Descriptions are shown after. */
async function readOutputs(page: Page, number: number): Promise<{ command: Record<OutputFormat, string>; text: Record<OutputFormat, string> }> {
  const command = {} as Record<OutputFormat, string>;
  const output = {} as Record<OutputFormat, string>;
  for (const format of FORMATS) {
    await showOutput(page, number, format, false);
    command[format] = await text(page.getByTestId('result-command'));
    output[format] = await text(page.getByTestId('result-output'));
  }
  await show(page, 'hits');
  return { command, text: output };
}

const alignmentsSection = (page: Page) => page.getByTestId('section-alignments');
const tableLocator = (page: Page, table: 'subject-table' | 'hsp-table') =>
  table === 'hsp-table' ? alignmentsSection(page).getByTestId('hsp-table') : page.getByTestId(table);
const subjectRows = (page: Page) => page.getByTestId('subject-list').locator('[data-testid^="subject-row-"]');
const hspRows = (page: Page) => alignmentsSection(page).getByTestId('hsp-list').locator('[data-testid^="hsp-row-"]');
const rangeBlocks = (page: Page) => page.getByTestId('alignments').locator('section.range-block');

/**
 * Watches the reads of outfmt 0 byte ranges that the page asks of the Data worker (its requests
 * `readOutputRange` of format 0, counted as they are sent and as they are answered), and can make
 * the next ones fail (the worker answers that it has no such method), as a read of storage may.
 */
async function watchReads(page: Page): Promise<{ asked: () => Promise<number>; failNext: (n: number) => Promise<void> }> {
  await page.evaluate(() => {
    const w = window as unknown as { __reads?: number; __answered?: number; __fail?: number };
    if (w.__reads !== undefined) return;
    w.__reads = 0;
    w.__answered = 0;
    w.__fail = 0;
    // The reads not answered yet, by worker (the IDs of requests are a worker's own).
    const unanswered = new WeakMap<Worker, Set<unknown>>();
    const post = Worker.prototype.postMessage as (this: Worker, message: unknown, transfer: Transferable[]) => void;
    Worker.prototype.postMessage = function (this: Worker, message: unknown, transfer: Transferable[]) {
      const request = message as { id?: unknown; method?: unknown; args?: unknown[] } | null;
      if (typeof request === 'object' && request !== null && request.method === 'readOutputRange' && request.args?.[1] === 0) {
        w.__reads!++;
        let ids = unanswered.get(this);
        if (ids === undefined) {
          const waiting = new Set<unknown>();
          ids = waiting;
          unanswered.set(this, waiting);
          // After the page's own listener: an answer counted here has been handed to the Alignments.
          this.addEventListener('message', (event) => {
            if (waiting.delete((event as MessageEvent<{ id?: unknown } | null>).data?.id)) w.__answered!++;
          });
        }
        ids.add(request.id);
        if (w.__fail! > 0) {
          w.__fail!--;
          message = { ...request, method: 'readOutputRange (made to fail by the test)' };
        }
      }
      post.call(this, message, transfer);
    } as typeof Worker.prototype.postMessage;
  });
  return {
    asked: () => page.evaluate(() => (window as unknown as { __reads: number }).__reads),
    failNext: async (n) => {
      await page.evaluate((count) => ((window as unknown as { __fail: number }).__fail = count), n);
    },
  };
}

/**
 * Holds back the reads of outfmt 0 byte ranges that the page asks of the Data worker (the requests
 * that watchReads counts: a Range's section, the selected HSP's alignment, a subject's heading):
 * from `hold()` they are not sent; `release()` sends them in the order asked and gives their
 * number. What they bring then comes at a time the test chose.
 */
async function holdReads(page: Page): Promise<{ hold: () => Promise<void>; release: () => Promise<number> }> {
  await page.evaluate(() => {
    const w = window as unknown as { __held?: [Worker, unknown, Transferable[]][] | null };
    if (w.__held !== undefined) return;
    w.__held = null;
    const post = Worker.prototype.postMessage as (this: Worker, message: unknown, transfer: Transferable[]) => void;
    Worker.prototype.postMessage = function (this: Worker, message: unknown, transfer: Transferable[]) {
      const request = message as { method?: unknown; args?: unknown[] } | null;
      const held = w.__held;
      if (held != null && typeof request === 'object' && request !== null && request.method === 'readOutputRange' && request.args?.[1] === 0) {
        held.push([this, message, transfer]);
        return;
      }
      post.call(this, message, transfer);
    } as typeof Worker.prototype.postMessage;
  });
  return {
    hold: async () => {
      await page.evaluate(() => {
        (window as unknown as { __held: unknown[] | null }).__held ??= [];
      });
    },
    release: () =>
      page.evaluate(() => {
        const w = window as unknown as { __held: [Worker, unknown, Transferable[]][] | null };
        const held = w.__held ?? [];
        w.__held = null;
        for (const [worker, message, transfer] of held) worker.postMessage(message, transfer);
        return held.length;
      }),
  };
}

/**
 * Waits until the Alignments ask for no more sections and every section asked for has arrived:
 * every read asked for is answered, the sections answered are shown, and neither changes for
 * 700 ms. (Unchanged counts alone were read as settled in CI while nine reads were unanswered.)
 * It does not know whether the browser has yet to report blocks that came into view: wait for
 * the section of such a block first.
 */
async function settledSections(page: Page): Promise<void> {
  let last = '';
  const state = () =>
    page.evaluate(async () => {
      const w = window as unknown as { __reads: number; __answered: number };
      const [asked, answered] = [w.__reads, w.__answered];
      // The sections answered by then are shown at the next frame (AlignmentsView's arrive()).
      await new Promise((resolve) => requestAnimationFrame(resolve));
      const shown = document.querySelectorAll('[data-testid="alignments"] [data-testid="range-section"]:not([data-state="pending"])').length;
      return asked === answered ? `${asked}/${shown}` : 'reading';
    });
  await expect
    .poll(
      async () => {
        const now = await state();
        const same = now === last && now !== 'reading';
        last = now;
        return same;
      },
      { intervals: [700], timeout: 30_000 },
    )
    .toBe(true);
}
const subjectIndex = async (row: Locator) => Number((await row.getAttribute('data-testid'))!.replace('subject-row-', ''));

/** The kinds of the notices shown, without the outfmt 0 notice (which the FakeEngine's third subject adds). */
async function noticeKinds(page: Page): Promise<string[]> {
  const kinds = await page.getByTestId('results-notice').evaluateAll((elements) => elements.map((e) => (e as HTMLElement).dataset['kind'] ?? ''));
  return kinds.filter((kind) => kind !== 'outfmt0-partial');
}

/** The HSP id ("<query index>:<rank>") of an HSP row. */
async function hspId(row: Locator): Promise<string> {
  const [, qIdx, rank] = /^hsp-row-(\d+)-(\d+)$/.exec((await row.getAttribute('data-testid')) ?? '')!;
  return `${qIdx}:${rank}`;
}

/**
 * Checks that the HSP `id` of subject `sIdx` is the one selection of every tab: the Alignments'
 * subject, its HSP table and detail, and the Descriptions' row. The Descriptions are shown after.
 */
async function expectSelected(page: Page, id: string, sIdx: number): Promise<void> {
  await expect(page.getByTestId('alignments-subject')).toHaveAttribute('data-subject', String(sIdx));
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-hsp', id);
  await expect(page.getByTestId(`range-${id.replace(':', '-')}`).getByTestId('hsp-detail')).toHaveCount(1);
  await expect(alignmentsSection(page).getByTestId(`hsp-row-${id.replace(':', '-')}`)).toHaveAttribute('aria-selected', 'true');
  await expect(alignmentsSection(page).getByTestId('hsp-list').locator('[aria-selected="true"]')).toHaveCount(1);
  await expect(page.getByTestId(`subject-row-${sIdx}`)).toHaveAttribute('aria-selected', 'true');
  await expect(page.getByTestId('subject-list').locator('[aria-selected="true"]')).toHaveCount(1);
}

/**
 * At the desktop size a table fits its pane (S13 screen review H1, M1): it does not scroll
 * sideways or say that it does, a value that its column cuts has its full text in its title, the
 * coordinates, frames and orientation of the HSPs and the numbers of the Descriptions are not cut,
 * and the header of a column of right-aligned values ends where its values end. The table is in
 * the tab shown.
 */
async function expectTableFits(page: Page, table: 'subject-table' | 'hsp-table'): Promise<void> {
  const scroll = tableLocator(page, table).locator('.table-scroll');
  await expect(scroll).toBeVisible();
  const [scrollWidth, clientWidth] = await scroll.evaluate((element) => [element.scrollWidth, element.clientWidth]);
  expect(scrollWidth, `${table} scrolls sideways`).toBeLessThanOrEqual(clientWidth);
  // The cells that are never cut, whatever their title: the HSPs' numbers, ranges, frames and
  // orientation; the Descriptions' numbers.
  const whole = table === 'hsp-table' ? [...HSP_NUMBER_COLUMNS, 'orientation'] : SUBJECT_NUMBER_COLUMNS;
  const report = await scroll.evaluate((element, whole) => {
    const cells = [...element.querySelectorAll<HTMLElement>('.table-row [data-field]')];
    if (cells.length === 0) return { untitled: ['no rows drawn'], cut: [] };
    const untitled = cells
      .filter((cell) => cell.scrollWidth > cell.clientWidth && cell.title.replace(/\s/g, '') !== (cell.textContent ?? '').replace(/\s/g, ''))
      .map((cell) => `${cell.dataset['field']}: ${cell.textContent}`);
    const cut = cells
      .filter((cell) => whole.includes(cell.dataset['field']!) && cell.scrollWidth > cell.clientWidth)
      .map((cell) => `${cell.dataset['field']}: ${cell.textContent}`);
    return { untitled, cut };
  }, whole);
  expect(report, table).toEqual({ untitled: [], cut: [] });
  expect(await misalignedHeaders(page, table)).toEqual([]);
}

/**
 * The headers of right-aligned values that do not end where the first row's value ends (S13
 * screen review M1), also when the rows have a scroll bar. Header and row cells are in the
 * same order.
 */
function misalignedHeaders(page: Page, table: 'subject-table' | 'hsp-table'): Promise<string[]> {
  return tableLocator(page, table)
    .locator('.table-scroll')
    .evaluate((element) => {
      const textRight = (node: Element) => {
        const range = document.createRange();
        range.selectNodeContents(node);
        return range.getBoundingClientRect().right;
      };
      const head = [...element.querySelector('.table-head')!.children];
      const row = [...element.querySelector('.table-row')!.children];
      return row.flatMap((cell, i) => {
        if (!cell.classList.contains('num') || head[i] === undefined) return [];
        const [headRight, cellRight] = [textRight(head[i]!), textRight(cell)];
        return Math.abs(headRight - cellRight) > 2 ? [`${head[i]!.textContent?.trim()}: header ends at ${headRight}, values at ${cellRight}`] : [];
      });
    });
}

/**
 * Checks the Range blocks of the selected subject in the Alignments (W4b): the window of the first
 * Ranges (the selected HSP is the subject's first), each label NCBI's "Range n: a to b" of the HSP's
 * outfmt 6 row, in the engine's order; and the sections of the first `sections` other blocks,
 * read as they come into view, are outfmt 0's text.
 */
async function expectRanges(page: Page, queryRows: readonly string[][], pairRanks: readonly number[], out0: string, sections: number): Promise<void> {
  const blocks = rangeBlocks(page);
  await expect(blocks).toHaveCount(Math.min(pairRanks.length, 26));
  let checked = 0;
  for (const [position, block] of (await blocks.all()).entries()) {
    const rank = Number((await block.getAttribute('data-testid'))!.split('-')[2]);
    expect(rank).toBe(pairRanks[position]);
    await expect(block.getByTestId('range-label')).toHaveText(rangeLabel(position + 1, queryRows[rank]!));
    const section = block.getByTestId('range-section');
    if (checked >= sections || (await section.count()) === 0) continue;
    // The block comes into view, not the section: the section's "Reading the alignment…" is
    // replaced by its text when it arrives, and the scroll of an element replaced meanwhile fails
    // ("Element is not attached to the DOM", 10 CI jobs from 2026-10-27 to 11-03).
    await block.scrollIntoViewIfNeeded();
    await expect(section).toHaveAttribute('data-state', 'ready');
    // An HSP's section of outfmt 0 starts with its Score line (an empty text would pass toContain).
    const body = await text(section);
    expect(body).toMatch(/^ Score = /);
    expect(out0).toContain(body);
    checked++;
  }
}

/**
 * The Graphic Summary of the selected query `qIdx` (W4b): one row per subject drawn, each drawn
 * HSP's bin NCBI's bin of its outfmt 6 bit score (the engine's values only), the popover of a
 * hovered HSP the outfmt 6 strings; a click selects the HSP and shows its Range in the Alignments.
 */
async function expectGraphicSummary(page: Page, queryRows: readonly string[][], qIdx: number, subjects: number): Promise<void> {
  await show(page, 'hits');
  const canvas = page.getByTestId('graphic-canvas');
  const rows = Math.min(subjects, 100);
  await expect(canvas).toHaveAttribute('data-rows', String(rows));
  const drawn = Number(await canvas.getAttribute('data-hsps'));
  await expect(page.getByTestId('graphic-title')).toHaveText(`Distribution of ${count(drawn)} HSPs on ${count(rows)} subject sequences`);
  await expect(page.getByTestId('graphic-legend').locator('[data-bin]')).toHaveText(['< 40', '40 - 50', '50 - 80', '80 - 200', '>= 200']);
  const targets = JSON.parse((await canvas.getAttribute('data-targets'))!) as { hsp: string; x: number; y: number; bin: number }[];
  expect(targets.length).toBeGreaterThan(0);
  const rowOf = new Map<string, number>();
  for (const target of targets) {
    const [q, rank] = target.hsp.split(':').map(Number);
    expect(q).toBe(qIdx);
    const fields = queryRows[rank!]!;
    if (BUILD_HAS_ENGINE && !nearBinEdge(fields[11]!)) expect(target.bin, `${target.hsp}: bit score ${fields[11]}`).toBe(ncbiBin(fields[11]!));
    else expect([0, 1, 2, 3, 4]).toContain(target.bin);
    // One row per subject: the HSPs of a subject share a row, and no other subject's are on it.
    expect(rowOf.get(fields[1]!) ?? target.y, `the row of ${fields[1]}`).toBe(target.y);
    rowOf.set(fields[1]!, target.y);
  }
  expect(new Set(rowOf.values()).size).toBe(rowOf.size);

  // The last HSP drawn: the popover of the hovered bar, then a click.
  const target = targets.at(-1)!;
  const rank = Number(target.hsp.split(':')[1]);
  const fields = queryRows[rank]!;
  await canvas.hover({ position: { x: target.x, y: target.y } });
  const popover = page.getByTestId('graphic-popover');
  await expect(popover).toHaveAttribute('data-hsp', target.hsp);
  await expect(popover.locator('.graphic-popover-title')).toHaveText(fields[1]!);
  await expect(popover).toContainText(`HSP ${rank + 1} · Bit score ${fields[11]} · E value ${fields[10]}`);
  await canvas.click({ position: { x: target.x, y: target.y } });
  await expect(page.getByTestId('results-view-hits')).toHaveAttribute('aria-selected', 'true');
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-hsp', target.hsp);
  const block = page.getByTestId(`range-${target.hsp.replace(':', '-')}`);
  await expect(block).toBeInViewport();
  await expect(block.getByTestId('range-label')).toBeFocused();
}

/** Checks that the page is no wider than the window; the message names the elements that reach beyond it. */
async function expectNoSideScroll(page: Page, state: string): Promise<void> {
  const { scrollWidth, innerWidth, beyond } = await page.evaluate(() => {
    const edge = window.innerWidth + 0.5;
    const beyond = [...document.body.querySelectorAll<HTMLElement>('*')]
      .filter((element) => element.getBoundingClientRect().right > edge && (element.parentElement?.getBoundingClientRect().right ?? 0) <= edge)
      .slice(0, 10)
      .map((e) => `${e.tagName.toLowerCase()}.${[...e.classList].join('.')}[${e.dataset['testid'] ?? ''}] to ${Math.round(e.getBoundingClientRect().right)}`);
    return { scrollWidth: document.documentElement.scrollWidth, innerWidth: window.innerWidth, beyond };
  });
  expect(scrollWidth, `${state}: the page is wider than the window (${beyond.join(', ')})`).toBeLessThanOrEqual(innerWidth);
}

/** The columns of a table whose headers are inside the table's box, from left to right. */
function columnsInView(page: Page, table: 'subject-table' | 'hsp-table'): Promise<string[]> {
  return tableLocator(page, table)
    .locator('.table-scroll')
    .evaluate((scroll) => {
      const box = scroll.getBoundingClientRect();
      return [...scroll.querySelectorAll<HTMLElement>('.table-head > *')]
        .map((cell) => ({ col: cell.dataset['col'] ?? cell.textContent?.trim() ?? '', rect: cell.getBoundingClientRect() }))
        .filter(({ rect }) => rect.left >= box.left - 0.5 && rect.right <= box.right + 0.5)
        .sort((a, b) => a.rect.left - b.rect.left)
        .map(({ col }) => col);
    });
}

/**
 * The Descriptions' columns of numbers, and the HSP table's (with the frames, when shown), each as
 * wide as the widest of the values listed (the chosen query and round, after the filters; the HSPs of
 * the chosen subject) and of its header's words (useColumnWidths): no value is cut, at any width.
 */
const SUBJECT_NUMBER_COLUMNS = ['order', 'maxscore', 'totalscore', 'querycover', 'evalue', 'pident', 'length'];
const HSP_NUMBER_COLUMNS = ['rank', 'bitscore', 'evalue', 'pident', 'length', 'mismatch', 'gapopen', 'query', 'subject', 'frames'];
const numberColumns = (table: 'subject-table' | 'hsp-table') => (table === 'hsp-table' ? HSP_NUMBER_COLUMNS : SUBJECT_NUMBER_COLUMNS);

/** The values of a table's columns of numbers that their column cuts, in the rows drawn (none drawn is reported). */
function cutValues(page: Page, table: 'subject-table' | 'hsp-table'): Promise<string[]> {
  return tableLocator(page, table)
    .locator('.table-scroll')
    .evaluate((element, fields) => {
      const rows = [...element.querySelectorAll<HTMLElement>('.table-row')];
      if (rows.length === 0) return ['no rows drawn'];
      return rows.flatMap((row) =>
        fields.flatMap((field) => {
          // The HSP table has a Frames column only for frames.
          const cell = row.querySelector<HTMLElement>(`[data-field="${field}"]`);
          if (cell === null) return field === 'frames' ? [] : [`${field}: no cell in row ${row.getAttribute('aria-rowindex')}`];
          return cell.scrollWidth > cell.clientWidth ? [`${field}: row ${row.getAttribute('aria-rowindex')}'s "${cell.textContent}" is cut`] : [];
        }),
      );
    }, numberColumns(table));
}

/**
 * What of a table is not whole with the table at rest (scrolled to its start): of its `key` columns,
 * a header or a cell of the rows drawn that reaches past the table's box; of these and the columns of
 * numbers, a word of a header that breaks or reaches past its header, a sort mark that is not on the
 * line of its header's last word, and a value that its column cuts. The Descriptions' key columns are
 * #, Subject ID, Max Score, E value and Per. Ident, after the check box that every run's rows have; on a
 * phone the Subject ID column holds 12ch where the mark, #, Max Score and E value leave it room and at
 * least 8ch otherwise (the callers check it), and a longer ID ends in an ellipsis.
 */
const keyColumnsCut = (page: Page) => columnsCut(page, 'subject-table', ['order', 'sseqid', 'maxscore', 'evalue', 'pident']);
async function columnsCut(page: Page, table: 'subject-table' | 'hsp-table', key: readonly string[]): Promise<string[]> {
  const scroll = tableLocator(page, table).locator('.table-scroll');
  await expect(scroll).toBeVisible();
  await scroll.evaluate((element) => (element.scrollLeft = 0));
  const cut = await scroll.evaluate((element, [key, numbers]) => {
    const left = element.getBoundingClientRect().left + element.clientLeft;
    const right = left + element.clientWidth;
    const outside = (box: DOMRect) => box.left < left - 0.5 || box.right > right + 0.5;
    const px = (value: number) => value.toFixed(1);
    const rows = [...element.querySelectorAll<HTMLElement>('.table-row')];
    const range = document.createRange();
    const cut: string[] = [];
    for (const col of new Set([...key, ...numbers])) {
      const inView = key.includes(col);
      const head = element.querySelector<HTMLElement>(`.table-head [data-col="${col}"]`);
      if (head === null) {
        if (col !== 'frames') cut.push(`${col}: no header`);
        continue;
      }
      const headBox = head.getBoundingClientRect();
      if (inView && outside(headBox)) cut.push(`${col}: the header ends at ${px(headBox.right)}, the box at ${px(right)}`);
      // The header's words, in order, each with its place on the page. The sort mark may come from another font than the
      // words, whose letters are higher or lower (Firefox on Windows): it is on the line of a word whose height holds its middle.
      const lines: { word: string; top: number; bottom: number }[] = [];
      const walker = document.createTreeWalker(head, NodeFilter.SHOW_TEXT);
      for (let node = walker.nextNode(); node !== null; node = walker.nextNode()) {
        for (const word of (node.textContent ?? '').matchAll(/\S+/g)) {
          range.setStart(node, word.index);
          range.setEnd(node, word.index + word[0].length);
          const rects = [...range.getClientRects()].filter((rect) => rect.width > 0);
          const tops = new Set(rects.map((rect) => Math.round(rect.top)));
          const end = inView ? Math.min(headBox.right, right) : headBox.right;
          if (tops.size !== 1 || rects.some((rect) => rect.left < headBox.left - 0.5 || rect.right > end + 0.5)) cut.push(`${col}: the header's "${word[0]}" is not whole`);
          lines.push({ word: word[0], top: rects[0]?.top ?? NaN, bottom: rects[0]?.bottom ?? NaN });
        }
      }
      const mark = lines.findIndex(({ word }) => word === '▲' || word === '▼');
      if (mark > 0) {
        const middle = (lines[mark]!.top + lines[mark]!.bottom) / 2;
        const { word, top, bottom } = lines[mark - 1]!;
        if (!(middle > top && middle < bottom)) cut.push(`${col}: the sort mark (middle ${px(middle)}) is not on the line of "${word}" (${px(top)} to ${px(bottom)})`);
      }
      if (!inView) continue;
      for (const row of rows) {
        const cellBox = row.querySelector<HTMLElement>(`[data-field="${col}"]`)!.getBoundingClientRect();
        if (outside(cellBox)) cut.push(`${col}: row ${row.getAttribute('aria-rowindex')} ends at ${px(cellBox.right)}, the box at ${px(right)}`);
      }
    }
    return cut;
  }, [key, numberColumns(table)] as const);
  return [...cut, ...(await cutValues(page, table))];
}

/** The orientation that an HSP's outfmt 6 coordinates give (ABI v2 §8), or undefined when only its frames could. */
function orientationOf(fields: readonly string[], units: { readonly query: Unit; readonly subject: Unit }, translated: boolean): Orientation | undefined {
  const direction = (start: number, end: number, unit: Unit): number | undefined => {
    if (start !== end) return start < end ? 1 : -1;
    if (unit === 'aa') return 1;
    return translated ? undefined : 0;
  };
  const q = direction(Number(fields[6]), Number(fields[7]), units.query);
  const s = direction(Number(fields[8]), Number(fields[9]), units.subject);
  if (q === undefined || s === undefined) return undefined;
  if (q === 0 || s === 0) return 'unknown';
  return q === s ? 'forward' : 'reverse';
}

/** The engine's description of each program (the snapshot of the FakeEngine build). */
const DESCRIBE = JSON.parse(readFileSync(join(REPOSITORY, 'web/app/src/infra/fake/describe.json'), 'utf8')) as Record<
  string,
  { outfmts: number[]; parameters: { flag: string; takes_value: boolean; default?: string }[] }
>;

// --- every program -----------------------------------------------------------------------------

for (const c of PROGRAM_CASES) {
  test(`${LABELS[c.id]}: the header block is the run's; the Descriptions are the outfmt 6 subjects with the values of NCBI's table, the Graphic Summary and HSP table the outfmt 6 rows, the Alignments outfmt 0's text; units, frames and run details`, async ({
    page,
  }, testInfo) => {
    const translated = c.frameLine !== undefined;
    // The desktop size of the screen review (S13): the tables fit their pane.
    await page.setViewportSize({ width: 1280, height: 900 });
    await program(page, c.id);
    const [queryFile, subjectFile] = [fasta(c.query), fasta(c.subject)];
    await openFiles(page, 'query', [{ name: basename(c.query), text: queryFile }]);
    await openFiles(page, 'subject', [{ name: basename(c.subject), text: subjectFile }]);
    // A Job Title for one program (W4b): the header block shows it; the others have none.
    const title = c.id === 'blastn' ? 'Fixtures of outfmt 0, BLASTN' : '';
    if (title !== '') await page.getByTestId('job-title').fill(title);
    await run(page, 1);
    await openRun(page, 1);
    const expectedRunLabel =
      title !== ''
        ? `Run 1 · ${title} · ${LABELS[c.id]} · ${basename(c.query)} vs ${basename(c.subject)}`
        : `Run 1 · ${LABELS[c.id]} · ${basename(c.query)} vs ${basename(c.subject)}`;
    await expect(page.getByTestId('results-run').locator('option:checked')).toHaveText(expectedRunLabel);
    const outputs = await readOutputs(page, 1);
    const rows = outfmt6Rows(outputs.text[6]);
    const out0 = outputs.text[0];
    // The values of the Descriptions: NCBI's table of the native CLI's outfmt 0 for the same search (the
    // cells hold that table's text, stream 15). Without the CLI, only their form is checked.
    const tables =
      BUILD_HAS_ENGINE && NATIVE !== undefined
        ? nativeTables(NATIVE, [c.id, '-query', join(REPOSITORY, 'LOSAT/tests/fasta', c.query), '-subject', join(REPOSITORY, 'LOSAT/tests/fasta', c.subject)])
        : undefined;
    if (BUILD_HAS_ENGINE && NATIVE === undefined)
      testInfo.annotations.push({ type: 'skip', description: `The Descriptions' values not compared: LOSAT_WEB_NATIVE not set (${NO_NATIVE_REASON})` });

    // The header block (NCBI's Job Title, RID, Program, Query ID ...) holds the run's snapshot.
    const [queries, subjects] = [fastaRecords(queryFile), fastaRecords(subjectFile)];
    if (title === '') await expect(page.getByTestId('results-job-title')).toHaveCount(0);
    else await expect(page.getByTestId('results-job-title')).toHaveText(title);
    const defaultTask = DESCRIBE[c.id]!.parameters.find((p) => p.flag === '-task')?.default;
    await expect(page.getByTestId('results-program')).toHaveText(defaultTask === undefined ? LABELS[c.id] : `${LABELS[c.id]} (task ${defaultTask})`);
    await expect(page.getByTestId('results-run-options')).toHaveText('defaults');
    if (!BUILD_HAS_ENGINE) await expect(page.getByTestId('results-summary').getByTestId('development-build')).toBeVisible();
    if (queries.length === 1) {
      await expect(page.getByTestId('results-query-id')).toHaveText(queries[0]!.id);
      await expect(page.getByTestId('results-query-length')).toHaveText(`${count(queries[0]!.length)} ${c.units.query}`);
      // "Results for" is for runs of several queries.
      await expect(page.getByTestId('query-list')).toHaveCount(0);
    } else {
      await expect(page.getByTestId('results-query-id')).toHaveCount(0);
      await expect(page.locator('.query-picker h3')).toHaveText('Results for');
      await expect(page.getByTestId('query-list')).toHaveAttribute('data-count', String(queries.length));
    }
    if (subjects.length === 1) {
      await expect(page.getByTestId('results-subject-id')).toHaveText(subjects[0]!.id);
      await expect(page.getByTestId('results-subject-length')).toHaveText(`${count(subjects[0]!.length)} ${c.units.subject}`);
    } else {
      await expect(page.getByTestId('results-subject-id')).toHaveCount(0);
      await expect(page.getByTestId('results-subjects')).toHaveText(`${basename(c.subject)}, ${plural(subjects.length, 'record')}`);
    }
    // "Download All" lists the run's outputs, as NCBI's lists its formats, and saves the one chosen as
    // one file: the bytes that the Outputs view shows, named with the run, the task and the time (WA-RS-05).
    const task = /\(task (.+)\)$/.exec(await text(page.getByTestId('results-program')))?.[1];
    for (const format of FORMATS) {
      await page.getByTestId('results-download-all').click();
      const menu = page.getByTestId('results-download-menu');
      // The formats offered (`offeredFormats`): the stored ones as written, any other made from the run's archive.
      await expect(menu.getByRole('button').filter({ hasText: /^\s*\d+ — / })).toHaveText(offeredFormats(c.id).map((number) => formatLabel(String(number))));
      await expect(menu.getByTestId('results-download-0')).toHaveText('0 — Pairwise');
      await expect(menu.getByTestId('results-download-6')).toHaveText('6 — Tabular');
      await expect(menu.getByTestId('results-download-7')).toHaveText('7 — Tabular with comment lines');
      const [download] = await Promise.all([page.waitForEvent('download'), menu.getByTestId(`results-download-${format}`).click()]);
      expect(download.suggestedFilename()).toMatch(new RegExp(`^losat-run1-${c.id}${task === undefined ? '' : `-${literal(task)}`}-\\d{8}T\\d{6}Z\\.outfmt${format}\\.txt$`));
      expect(readFileSync((await download.path())!, 'utf8'), `outfmt ${format} saved`).toBe(outputs.text[format]);
      await expect(menu).toHaveCount(0);
      await expect(page.getByTestId('results-download-all')).toBeFocused();
      await expect(page.getByTestId(TABS.hits)).toHaveAttribute('aria-selected', 'true');
    }
    // Escape closes the list, and the focus is on the button again.
    await page.getByTestId('results-download-all').click();
    await expect(page.getByTestId('results-download-all')).toHaveAttribute('aria-expanded', 'true');
    await page.getByTestId('results-download-0').focus();
    await page.keyboard.press('Escape');
    await expect(page.getByTestId('results-download-menu')).toHaveCount(0);
    await expect(page.getByTestId('results-download-all')).toBeFocused();
    await expect(page.getByTestId('results-download-all')).toHaveAttribute('aria-expanded', 'false');
    // Other changes of the results (a view filter applied from the keyboard) leave the list open.
    await page.getByTestId('results-download-all').click();
    await page.getByTestId('filter-subject').fill('no-such-subject');
    await page.getByTestId('filter-subject').press('Enter');
    await expect(page.locator('[data-testid="results-notice"][data-kind="filtered-out"]')).toHaveCount(1);
    await page.getByTestId('filter-subject').fill('');
    await page.getByTestId('filter-subject').press('Enter');
    await expect(page.locator('[data-testid="results-notice"][data-kind="filtered-out"]')).toHaveCount(0);
    await expect(page.getByTestId('results-download-menu')).toBeVisible();
    await page.keyboard.press('Escape');
    await expect(page.getByTestId('results-download-menu')).toHaveCount(0);

    // The Descriptions: NCBI's heading and order of columns, the check box first and the Subject ID last.
    await expect(page.getByTestId('subject-table').locator('.tool-band h3')).toContainText('Sequences producing significant alignments');
    expect(await page.getByTestId('subject-table').locator('.table-head > *').evaluateAll((cells) => cells.map((cell) => (cell as HTMLElement).dataset['col']))).toEqual([
      'mark',
      'order',
      'description',
      'maxscore',
      'totalscore',
      'querycover',
      'evalue',
      'pident',
      'length',
      'sseqid',
    ]);
    // Units of the lists.
    await expect(page.getByTestId('subject-sort-length')).toHaveText(`Length (${c.units.subject})`);
    await show(page, 'hits');
    await expect(alignmentsSection(page).getByTestId('hsp-sort-qStart')).toHaveText(`Query (${c.units.query})`);
    await expect(alignmentsSection(page).getByTestId('hsp-sort-sStart')).toHaveText(`Subject (${c.units.subject})`);

    // The first query with hits is selected when the run opens; the first three are checked.
    const detail = page.getByTestId('hsp-detail');
    await expect(detail).toHaveAttribute('data-state', 'ready');
    const selectedQuery = Number((await detail.getAttribute('data-hsp'))!.split(':')[0]);
    const withHits: number[] = [];
    if (queries.length === 1) withHits.push(0);
    else {
      await expect(page.getByTestId(`query-row-${selectedQuery}`)).toHaveAttribute('aria-pressed', 'true');
      for (const row of await page.getByTestId('query-list').locator('[data-testid^="query-row-"]').all()) {
        if (!(await text(row)).includes('no hits')) withHits.push(Number((await row.getAttribute('data-testid'))!.replace('query-row-', '')));
      }
    }
    expect(withHits[0]).toBe(selectedQuery);
    const seen = { queries: 0, subjects: 0, hsps: 0, orientations: new Set<string>(), frames: new Set<string>() };
    let last = { qIdx: selectedQuery, rows: [] as string[][], subjects: 0 };
    for (const qIdx of withHits.slice(0, 3)) {
      const queryRow = page.getByTestId(`query-row-${qIdx}`);
      if (queries.length > 1) {
        await queryRow.click();
        await expect(queryRow).toHaveAttribute('aria-pressed', 'true');
      }
      await show(page, 'hits');
      await expect(detail).toHaveAttribute('data-hsp', new RegExp(`^${qIdx}:`));
      await expect(detail).toHaveAttribute('data-state', 'ready');
      // The query's HSPs are its outfmt 6 rows, by rank.
      const qseqid = (await text(page.getByTestId('detail-row'))).split('\t')[0]!;
      const queryRows = rows.filter((fields) => fields[0] === qseqid);
      const sseqids = [...new Set(queryRows.map((fields) => fields[1]!))];
      expect(queryRows.length).toBeGreaterThan(0);
      if (queries.length > 1) await expect(queryRow).toContainText(`${c.units.query} · ${plural(sseqids.length, 'subject')}, ${plural(queryRows.length, 'HSP')}`);
      last = { qIdx, rows: queryRows, subjects: sseqids.length };

      // The Descriptions, in the engine's order: the values of the subject's row of NCBI's table.
      await show(page, 'hits');
      await expect(page.getByTestId('subject-list')).toHaveAttribute('data-count', String(sseqids.length));
      const drawnSubjects = await subjectRows(page).count();
      expect(drawnSubjects).toBe(Math.min(sseqids.length, 22));
      for (let i = 0; i < drawnSubjects; i++) {
        const row = subjectRows(page).nth(i);
        const order = Number(await row.getAttribute('data-order'));
        expect(order).toBe(i + 1);
        const pair = queryRows.filter((fields) => fields[1] === sseqids[order - 1]);
        expect(await text(row.locator('[data-field="sseqid"]'))).toBe(sseqids[order - 1]);
        const cells = await Promise.all(TABLE_CELLS.map(async (field) => (await text(row.locator(`[data-field="${field}"]`))).trim()));
        if (tables !== undefined) {
          // Per. Ident is left out: the CLI's table writes it as a whole number.
          const tableRow = tables.get(qseqid)?.get(sseqids[order - 1]!);
          expect(tableRow, `the row of ${sseqids[order - 1]} in NCBI's table of ${qseqid}`).toBeDefined();
          expect(cells, `the values of ${sseqids[order - 1]}`).toEqual(tableRow);
        }
        const [max, total, cover, evalue] = cells as [string, string, string, string];
        // One HSP: its bit score is the Max Score and the Total Score.
        if (pair.length === 1) expect(total).toBe(max);
        expect(max).toMatch(BUILD_HAS_ENGINE ? TABLE_BITS : /^FAKE$/);
        expect(total).toMatch(BUILD_HAS_ENGINE ? TABLE_BITS : /^FAKE$/);
        expect(cover).toMatch(BUILD_HAS_ENGINE ? /^\d{1,3}%$/ : /^FAKE$/);
        expect(evalue).toMatch(BUILD_HAS_ENGINE ? TABLE_EVALUE : /^FAKE$/);
        expect(await text(row.locator('[data-field="pident"]'))).toMatch(BUILD_HAS_ENGINE ? /^\d{1,3}\.\d\d%$/ : /^FAKE$/);
      }

      // The first subjects in the Alignments: the HSP table holds every field of the HSPs' outfmt 6
      // rows, the Ranges their subject coordinates, the sections and the heading outfmt 0's text.
      for (let i = 0; i < Math.min(drawnSubjects, 3); i++) {
        await show(page, 'hits');
        const subject = subjectRows(page).nth(i);
        await subject.click();
        await expect(subject).toHaveAttribute('aria-selected', 'true');
        const sIdx = await subjectIndex(subject);
        const sseqid = sseqids[i]!;
        const pairRanks = queryRows.flatMap((fields, rank) => (fields[1] === sseqid ? [rank] : []));
        const description = subject.locator('[data-field="description"]');
        await expect(description).not.toHaveText('…');
        await expect(description).not.toHaveAttribute('aria-busy', 'true');
        // Empty where the subject's text is not shown (the FakeEngine's blast_formatter writes no outfmt 0).
        const descriptionText = await text(description);
        const length = (await text(subject.locator('[data-field="length"]'))).replace(/,/g, '');

        await show(page, 'hits');
        await expect(page.getByTestId('alignments-subject')).toHaveAttribute('data-subject', String(sIdx));
        await expect(page.getByTestId('alignments-summary')).toHaveText(
          new RegExp(`^\\s*Sequence ID: ${sseqid.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}\\s+Length: ${count(Number(length))}\\s+Number of Matches: ${count(pairRanks.length)}\\s*$`),
        );
        await expect(alignmentsSection(page).getByTestId('hsp-list')).toHaveAttribute('data-count', String(pairRanks.length));
        await expect(hspRows(page)).toHaveCount(Math.min(pairRanks.length, 20));
        // Every HSP's alignment is on the screen: the HSP table has no outfmt 0 column (line WPUB's DECISIONS 66, Owner
        // 2026-12-22).
        await expect(alignmentsSection(page).locator('[data-col="outfmt0"], [data-field="outfmt0"]')).toHaveCount(0);
        for (const row of await hspRows(page).all()) {
          const [, rank] = (await hspId(row)).split(':').map(Number);
          expect(pairRanks).toContain(rank);
          const fields = queryRows[rank!]!;
          const field = (name: string) => text(row.locator(`[data-field="${name}"]`));
          expect(await field('bitscore')).toBe(fields[11]);
          expect(await field('evalue')).toBe(fields[10]);
          expect(await field('pident')).toBe(fields[2]);
          expect(await field('length')).toBe(fields[3]);
          expect(await field('mismatch')).toBe(fields[4]);
          expect(await field('gapopen')).toBe(fields[5]);
          expect(await field('query')).toBe(`${fields[6]}–${fields[7]}`);
          expect(await field('subject')).toBe(`${fields[8]}–${fields[9]}`);
          const orientation = orientationOf(fields, c.units, translated);
          if (orientation !== undefined) expect(await row.getAttribute('data-orientation')).toBe(orientation);
          if (translated) {
            // TBLASTN shows the subject's frame only (W4b screen review L9), BLASTX the query's, TBLASTX both.
            const frames = await field('frames');
            expect(frames).toMatch(c.id === 'tblastx' ? /^[+-][123]\/[+-][123]$/ : /^[+-][123]$/);
            // The frames' signs agree with the coordinates' directions.
            const [q, s] = c.id === 'tblastn' ? [undefined, frames] : c.id === 'blastx' ? [frames, undefined] : frames.split('/');
            const sign = (frame: string | undefined) => (frame === undefined ? 1 : frame.startsWith('-') ? -1 : 1);
            expect(sign(q) === sign(s) ? 'forward' : 'reverse').toBe(await row.getAttribute('data-orientation'));
            seen.frames.add(frames);
          } else {
            await expect(row.locator('[data-field="frames"]')).toHaveCount(0);
          }
          seen.hsps++;
          seen.orientations.add((await row.getAttribute('data-orientation')) ?? '');
        }

        // The detail of the subject's first HSP (selected with the subject), in its Range.
        const first = hspRows(page).first();
        await expect(first).toHaveAttribute('aria-selected', 'true');
        const id = await hspId(first);
        await expect(detail).toHaveAttribute('data-hsp', id);
        await expect(detail).toHaveAttribute('data-state', 'ready');
        await expect(page.getByTestId(`range-${id.replace(':', '-')}`).getByTestId('hsp-detail')).toHaveCount(1);
        const fields = queryRows[Number(id.split(':')[1])]!;
        expect((await text(page.getByTestId('detail-row'))).replace(/\n$/, '')).toBe(fields.join('\t'));
        // At 1280 px the row shows all its fields in the Range block: it does not run past its
        // box (W4b screen review M1: the bit score was cut).
        expect(await page.getByTestId('detail-row').evaluate((row) => row.scrollWidth - row.clientWidth), 'the outfmt 6 row overflows').toBeLessThanOrEqual(0);
        await expectRanges(page, queryRows, pairRanks, out0, 3);
        seen.subjects++;
        if (descriptionText === '') {
          await expect(page.getByTestId('alignments-not-shown')).toBeVisible();
          await expect(page.getByTestId('detail-heading')).toHaveCount(0);
          continue;
        }
        const heading = await text(page.getByTestId('detail-heading'));
        const section = await text(page.getByTestId('detail-section'));
        expect(heading.length).toBeGreaterThan(0);
        expect(section.length).toBeGreaterThan(0);
        expect(out0).toContain(heading);
        expect(out0).toContain(section);
        // The description is the heading's title; the length is the heading's Length=.
        expect(heading).toContain(`${descriptionText}\nLength=${length}\n`);
        const orientation = await first.getAttribute('data-orientation');
        if (c.id === 'blastn') expect(section).toContain(` Strand=Plus/${orientation === 'reverse' ? 'Minus' : 'Plus'}\n`);
        if (translated && BUILD_HAS_ENGINE) {
          const shown = await text(first.locator('[data-field="frames"]'));
          const [q, s] = c.id === 'tblastn' ? ['', shown] : c.id === 'blastx' ? [shown, ''] : shown.split('/');
          expect(section).toContain(c.frameLine!(q!, s!));
        }
      }
      seen.queries++;
    }
    await show(page, 'hits');
    await expectTableFits(page, 'hsp-table');
    await show(page, 'hits');
    await expectTableFits(page, 'subject-table');
    // The Subject ID column is as wide as its values (from 10ch to 24ch) and starts 12 px further
    // from the lengths; the Description has the rest of the row (W4b screen review L8).
    const ids = await page.getByTestId('subject-table').evaluate((table) => {
      const rows = [...table.querySelectorAll<HTMLElement>('.table-row')];
      const ch = (n: number) => {
        const probe = document.createElement('span');
        probe.style.cssText = `position:absolute;visibility:hidden;width:${n}ch`;
        rows[0]!.append(probe);
        const width = probe.getBoundingClientRect().width;
        probe.remove();
        return width;
      };
      const cells = rows.map((row) => row.querySelector<HTMLElement>('[data-field="sseqid"]')!);
      const pad = parseFloat(getComputedStyle(cells[0]!).paddingLeft);
      return {
        all: rows.length === Number(table.querySelector('[data-testid="subject-list"]')!.getAttribute('data-count')),
        column: cells[0]!.clientWidth - pad,
        widest: Math.max(...cells.map((cell) => cell.scrollWidth - pad)),
        least: ch(10),
        most: ch(24),
        gap: cells[0]!.getBoundingClientRect().left + pad - rows[0]!.querySelector('[data-field="length"]')!.getBoundingClientRect().right,
      };
    });
    expect(ids.gap).toBeGreaterThanOrEqual(12);
    expect(ids.column).toBeLessThanOrEqual(ids.most + 1);
    expect(ids.column).toBeGreaterThanOrEqual(Math.min(ids.widest, ids.most) - 1);
    if (ids.all) expect(ids.column).toBeLessThanOrEqual(Math.max(ids.widest, ids.least) + 2);
    // The "With hits only" box sits next to its label (S13 screen review L1).
    if (queries.length > 1) expect((await page.getByTestId('filter-hits-only').boundingBox())!.width).toBeLessThan(30);
    test.info().annotations.push({
      type: 'coverage',
      description:
        `${c.id}: ${seen.queries} queries, ${seen.subjects} subjects opened, ${seen.hsps} HSP rows; ` +
        `orientations ${[...seen.orientations].sort().join(' ')}${translated ? `; frames ${[...seen.frames].sort().join(' ')}` : ''}`,
    });

    // The Graphic Summary of the last query checked; its click selects an HSP and shows its Range.
    await expectGraphicSummary(page, last.rows, last.qIdx, last.subjects);

    // The dot plot of the selected pair, in the units of the records.
    const fields = (await text(page.getByTestId('detail-row'))).replace(/\n$/, '').split('\t');
    const selected = await detail.getAttribute('data-hsp');
    const frames = translated ? await text(alignmentsSection(page).getByTestId(`hsp-row-${selected!.replace(':', '-')}`).locator('[data-field="frames"]')) : '';
    await show(page, 'dotplot');
    const canvas = page.getByTestId('dotplot-canvas');
    await expect(canvas).toHaveAttribute('data-segments', (await alignmentsSection(page).getByTestId('hsp-list').getAttribute('data-count'))!);
    await expect(page.getByTestId('dotplot')).toContainText(new RegExp(`\\([\\d,]+\\u00a0${c.units.query}\\) against subject .* \\([\\d,]+\\u00a0${c.units.subject}\\)\\.`));
    await expect(page.getByTestId('dotplot-selected')).toContainText(
      `query ${fields[6]}–${fields[7]} ${c.units.query}, subject ${fields[8]}–${fields[9]} ${c.units.subject}` +
        (c.id === 'tblastn' ? `, subject frame ${frames}.` : c.id === 'blastx' ? `, query frame ${frames}.` : translated ? `, frames ${frames.replace('/', ' / ')}.` : '.'),
    );
    // The same scale on both axes, a residue counting as 3 nt against nucleotides (S13b decision
    // 26: TBLASTN's query, BLASTX's subject), unless the shorter side was raised to 120 px (then the
    // note says so).
    const [queryLength, subjectLength] = /\(([\d,]+)\u00a0\w+\) against subject .* \(([\d,]+)\u00a0\w+\)\./
      .exec(await text(page.getByTestId('dotplot')))!
      .slice(1)
      .map((n) => Number(n.replace(/,/g, '')));
    const codon = (unit: Unit, other: Unit) => (unit === 'aa' && other === 'nt' ? 3 : 1);
    const ratio = (queryLength! * codon(c.units.query, c.units.subject)) / (subjectLength! * codon(c.units.subject, c.units.query));
    const [width, height] = (await canvas.getAttribute('data-plot'))!.split('x').map(Number);
    const toScale = (await page.getByTestId('dotplot-scale-note').count()) === 0;
    if (toScale) {
      expect(Math.min(Math.abs(width! - height! * ratio), Math.abs(height! - width! / ratio))).toBeLessThanOrEqual(0.5);
    } else expect(Math.min(width!, height!)).toBe(120);
    // The axis titles as drawn: the IDs and the units of the visible spans. The plot is drawn on
    // an animation frame, after the attributes above are rendered, so the titles are waited for.
    const titles = async () => JSON.parse((await canvas.getAttribute('data-titles'))!) as [string, string];
    await expect(canvas).toHaveAttribute('data-titles', /^\[/);
    // A protein axis against a nucleotide one says, while to scale, that it is drawn at 3 nt per aa,
    // where its room holds the note with the unit (BLASTX's short subject axis may not).
    const drawnAt = (unit: Unit, other: Unit) => (codon(unit, other) === 3 && toScale ? '(?:; drawn at 3\u00a0nt per aa)?' : '');
    // Where the room is short, the ID is cut with an ellipsis and the unit kept.
    // The titles of the pair drawn before may still be there: they are read until they are this pair's.
    await expect(async () => {
      const subjectTitle = (await titles())[1];
      const shown = new RegExp(`^Subject (.+) \\((${c.units.subject === 'aa' ? 'aa|kaa' : 'bp|kbp'})${drawnAt(c.units.subject, c.units.query)}\\)$`).exec(subjectTitle);
      expect(shown, subjectTitle).not.toBeNull();
      const shownId = shown![1]!;
      expect(shownId === fields[1] || (shownId.endsWith('…') && fields[1]!.startsWith(shownId.slice(0, -1))), subjectTitle).toBe(true);
    }).toPass({ timeout: 10_000 });
    if (c.id === 'tblastn') {
      // TBLASTN's pair is to scale at 1280 px, its protein axis drawn at 3 nt per aa, which its title
      // says; on a phone the 120 px minimum changes the scale, and the note says so instead (W4b
      // screen review finding 4).
      await expect(page.getByTestId('dotplot-scale-note')).toHaveCount(0);
      await expect.poll(async () => (await titles())[0]).toBe(`Query ${fields[0]} (aa; drawn at 3\u00a0nt per aa)`);
      await page.setViewportSize({ width: 390, height: 844 });
      await expect(page.getByTestId('dotplot-scale-note')).toBeVisible();
      await expect.poll(async () => (await titles())[0]).toBe(`Query ${fields[0]} (aa)`);
      await page.setViewportSize({ width: 1280, height: 900 });
      await expect(page.getByTestId('dotplot-scale-note')).toHaveCount(0);
    } else {
      await expect.poll(async () => (await titles())[0]).toMatch(new RegExp(`^Query ${literal(fields[0]!)} \\((${c.units.query === 'aa' ? 'aa|kaa' : 'bp|kbp'})\\)$`));
    }

    // Run details: the run's own command (default outfmt 0) matches Outputs, and nothing marks the run but a development build.
    await show(page, 'details');
    await expect(page.getByTestId('run-command-0')).toHaveText(outputs.command[0]);
    await expect(page.getByTestId('run-command-6')).toHaveCount(0);
    await expect(page.getByTestId('run-command-7')).toHaveCount(0);
    // Times in ISO 8601 form (local time), and the values of both lists start at the same x (S13 screen review L5).
    const iso = /^\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}$/;
    await expect(page.getByTestId('run-snapshot').locator('[data-detail="queued"]')).toHaveText(iso);
    await expect(page.getByTestId('run-record').locator('[data-detail="started"]')).toHaveText(iso);
    const valueStarts = await page
      .locator('[data-testid="run-snapshot"] > dd, [data-testid="run-record"] > dd')
      .evaluateAll((values) => [...new Set(values.map((dd) => Math.round(dd.getBoundingClientRect().left)))]);
    expect(valueStarts).toHaveLength(1);
    await expectRunMarks(page, c.id);
    await show(page, 'hits');
    await expectNoMarkWords(page, `${c.id}: Hits`);
  });
}

// --- outfmt 0 and the limits -------------------------------------------------------------------

// -sorthits orders outfmt 0's hit list by its key: the subjects it aligns are its first ones in that order.
test('with -sorthits, outfmt 0 shows the alignments of the first subjects in its order of -sorthits', async ({ page }) => {
  const [total, shown] = BUILD_HAS_ENGINE ? [260, 250] : [3, 2];
  await program(page, 'blastn');
  await task(page, 'blastn');
  await openParameters(page);
  await page.getByTestId('param-sorthits').selectOption('1');
  await openFiles(page, 'query', [{ name: 'many_query.fasta', text: fasta('outfmt0/many_query.fasta') }]);
  await openFiles(page, 'subject', [{ name: 'many_subject.fasta', text: fasta('outfmt0/many_subject.fasta') }]);
  await run(page, 1);
  await openRun(page, 1);
  await expect(page.getByTestId('subject-list')).toHaveAttribute('data-count', String(total));
  const partial = page.locator('[data-testid="results-notice"][data-kind="outfmt0-partial"]');
  await expect(partial).toContainText(`The run's outfmt 0 holds the alignments of the first ${shown} subjects of this query in its order of -sorthits`);
  if (!BUILD_HAS_ENGINE) return;
  // The others are not its last ones in the engine's order: the notice counts them (made, being made or shown), and each
  // has its description from the run's archive, those that outfmt 0 holds theirs from it.
  await expect(partial).toContainText(new RegExp(`[Tt]he other ${total - shown} subjects`));
  await show(page, 'hits');
  await page.getByTestId('subject-sort-order').click();
  await expect(page.getByTestId('subject-sort-order').locator('..')).toHaveAttribute('aria-sort', 'descending');
  await page.getByTestId('subject-list').evaluate((element) => (element.scrollTop = 0));
  const descriptions = subjectRows(page).locator('[data-field="description"]');
  await expect(descriptions.first()).not.toHaveAttribute('aria-busy', 'true', { timeout: 60_000 });
  for (const description of (await descriptions.all()).slice(0, 10)) {
    await expect(description).not.toHaveText(/^(…)?$/);
    await expect(description).not.toHaveAttribute('aria-busy', 'true');
  }
  await expect(partial).toContainText(`The other ${total - shown} subjects are shown from the run's archive, formatted by blast_formatter.`);
  await expect(partial).not.toContainText('are not shown');
});

// With -html the engine writes outfmt 0 as NCBI's HTML (line RG T4a2): the stored output and its export stay
// those bytes, and the lists show the text that the HTML displays (decision T4a2-5, 2026-11-23). The
// FakeEngine writes no HTML, so the engine build checks it.
test('with -html, outfmt 0 is stored as HTML and the subject list shows the plain title', async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, 'The FakeEngine writes no HTML.');
  await openParameters(page);
  await program(page, 'blastp');
  await paste(page, 'query', '>q protein query\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQ\n');
  await paste(page, 'subject', '>s1 protein <subject> & co\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ\n');
  await page.getByTestId('param-extra').fill('-html');
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await run(page, 1);
  await openRun(page, 1);
  const description = subjectRows(page).first().locator('[data-field="description"]');
  await expect(description).toContainText('protein <subject> & co');
  await expect(description).not.toContainText(/<a\b|&lt;|&amp;|<\/a>/);
  // The stored outfmt 0 is the engine's HTML.
  await showOutput(page, 1, 0, false);
  const stored = await text(page.getByTestId('result-output'));
  expect(stored.startsWith('<HTML>\n<HEAD><TITLE>BLAST Search Results</TITLE></HEAD>\n')).toBe(true);
  expect(stored).toContain('protein &lt;subject&gt; &amp; co');
  await page.getByTestId('results-download-all').click();
  const [download] = await Promise.all([page.waitForEvent('download'), page.getByTestId('results-download-menu').getByTestId('results-download-0').click()]);
  expect(readFileSync((await download.path())!, 'utf8')).toBe(stored);
});

// With -html and -outfmt 1 the run's own output (the custom output, outfmt 1) is NCBI's HTML too (line RG T4b, decision
// T4a2-5 as for outfmt 0): stored and exported as written, while the subject list (read from outfmt 0) shows the plain title.
test('with -html -outfmt 1, the custom output is stored as HTML and the subject list shows the plain title', async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, 'The FakeEngine writes no HTML.');
  await openParameters(page);
  await program(page, 'blastp');
  await paste(page, 'query', '>q protein query\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQ\n');
  await paste(page, 'subject', '>s1 protein <subject> & co\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ\n');
  await page.getByTestId('param-extra').fill('-html -outfmt 1');
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await run(page, 1);
  await openRun(page, 1);
  const description = subjectRows(page).first().locator('[data-field="description"]');
  await expect(description).toContainText('protein <subject> & co');
  await expect(description).not.toContainText(/<a\b|&lt;|&amp;|<\/a>/);
  // The stored outfmt 1 is the engine's HTML.
  await page.getByTestId('results-view-outputs').click();
  // The run's own value comes first in the Output format (WUX-3 design §5.4).
  await expect(page.getByTestId('output-format')).toHaveValue('own');
  await expect(page.getByTestId('output-format-own')).toHaveText(formatLabel('1'));
  await expect(page.getByTestId('result-output')).toHaveAttribute('data-shown', '1:1');
  const stored = await text(page.getByTestId('result-output'));
  expect(stored.startsWith('<HTML>\n<HEAD><TITLE>BLAST Search Results</TITLE></HEAD>\n')).toBe(true);
  expect(stored).toContain('protein &lt;subject&gt; &amp; co');
  await page.getByTestId('results-download-all').click();
  const [download] = await Promise.all([page.waitForEvent('download'), page.getByTestId('results-download-menu').getByTestId('results-download-custom').click()]);
  expect(readFileSync((await download.path())!, 'utf8')).toBe(stored);
});

test("a subject past the stored outfmt 0: its description and alignments from the run's archive, and a hit list that may have reached its limit", async ({ page }) => {
  // many.blastn of the outfmt 0 manifest: 260 subjects with hits, outfmt 0 shows the alignments
  // of the first 250 (BLAST+'s -num_alignments); the others are blast_formatter's outfmt 0 of the
  // run's archive (line WPUB's DECISIONS 66, Owner 2026-12-22). The FakeEngine leaves its third subject out, and its
  // blast_formatter writes no outfmt 0.
  const [total, shown] = BUILD_HAS_ENGINE ? [260, 250] : [3, 2];
  await program(page, 'blastn');
  await task(page, 'blastn');
  await openFiles(page, 'query', [{ name: 'many_query.fasta', text: fasta('outfmt0/many_query.fasta') }]);
  await openFiles(page, 'subject', [{ name: 'many_subject.fasta', text: fasta('outfmt0/many_subject.fasta') }]);
  await run(page, 1);
  await openRun(page, 1);
  await expect(page.getByTestId('subject-list')).toHaveAttribute('data-count', String(total));
  const partial = page.locator('[data-testid="results-notice"][data-kind="outfmt0-partial"]');
  await expect(partial).toContainText(`The run's outfmt 0 holds the alignments of the first ${shown} subjects of this query`);
  // Fewer subjects than the default hit list (500): no limit notice.
  expect(await noticeKinds(page)).toEqual([]);
  // The headers stay over their values when the list has a scroll bar.
  expect(await misalignedHeaders(page, 'subject-table')).toEqual([]);

  // The last subject in the engine's order: the "#" column the other way round. The sort keeps
  // the selected (first) subject, at the list's end now, and shows the list's first rows.
  await show(page, 'hits');
  const selected = await page.getByTestId('hsp-detail').getAttribute('data-hsp');
  await show(page, 'hits');
  await page.getByTestId('subject-sort-order').click();
  await expect(page.getByTestId('subject-sort-order').locator('..')).toHaveAttribute('aria-sort', 'descending');
  const subjectList = page.getByTestId('subject-list');
  await expect.poll(() => subjectList.evaluate((element) => element.scrollTop)).toBe(0);
  await subjectList.evaluate((element) => (element.scrollTop = element.scrollHeight));
  await expect(subjectRows(page).and(page.locator('[aria-selected="true"]'))).toHaveAttribute('data-order', '1');
  await show(page, 'hits');
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-hsp', selected!);
  await show(page, 'hits');
  await subjectList.evaluate((element) => (element.scrollTop = 0));
  const last = subjectRows(page).first();
  await expect(last).toHaveAttribute('data-order', String(total));
  const description = last.locator('[data-field="description"]');
  // Empty and busy while the text is made from the run's archive.
  await expect(description).not.toHaveAttribute('aria-busy', 'true', { timeout: 60_000 });
  const sseqid = await text(last.locator('[data-field="sseqid"]'));
  await last.click();
  await expect(last).toHaveAttribute('aria-selected', 'true');
  await show(page, 'hits');
  await expect(alignmentsSection(page).locator('[data-col="outfmt0"], [data-field="outfmt0"]')).toHaveCount(0);
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-state', 'ready');
  const row = (await text(page.getByTestId('detail-row'))).replace(/\n$/, '');
  const fields = row.split('\t');
  expect(fields[1]).toBe(sseqid);
  if (BUILD_HAS_ENGINE) {
    await expect(partial).toContainText(`Subjects ${shown + 1} to ${total} are shown from the run's archive, formatted by blast_formatter.`);
    await expect(partial).not.toContainText('not shown');
    // blast_formatter's heading of the subject (its description is its title) and the HSP's section, with the record's coordinates.
    const heading = await text(page.getByTestId('detail-heading'));
    expect(heading).toContain(sseqid);
    expect(heading).toContain(`${await text(description)}\nLength=`);
    const section = await text(page.getByTestId('detail-section'));
    expect(section).toMatch(/^ Score = /);
    expect(section).toMatch(new RegExp(`^Query  ${fields[6]}\\s`, 'm'));
    expect(section).toMatch(new RegExp(`^Sbjct  ${fields[8]}\\s`, 'm'));
    await expect(page.getByTestId('alignments-not-shown')).toHaveCount(0);
  } else {
    // The FakeEngine's blast_formatter writes no outfmt 0: the subject's text is not shown, and the screen says why.
    await expect(description).toHaveText('');
    await expect(description).toHaveAttribute('title', /not shown: its alignments in blast_formatter's text are not those of the run's HSPs/);
    await expect(partial).toContainText("The description and alignments of subject 3 are not shown: its alignments in blast_formatter's text are not those of the run's HSPs.");
    await expect(page.getByTestId('alignments-not-shown')).toBeVisible();
    await expect(page.getByTestId('detail-heading')).toHaveCount(0);
    await expect(page.getByTestId('detail-section')).toHaveCount(0);
    await expect(page.getByTestId('range-section')).toHaveCount(0);
  }
  await expect(page.getByTestId('detail-not-in-outfmt0')).toHaveCount(0);
  // The Alignments are the tab of the next run opened, and of the results shown again (W4b).
  await page.getByTestId('tab-search').click();
  await page.getByTestId('tab-results').click();
  await expect(page.getByTestId(TABS.hits)).toHaveAttribute('aria-selected', 'true');
  // outfmt 6 has the HSP; the run's outfmt 0 stays as the engine wrote it, with no alignment heading for its subject.
  await showOutput(page, 1, 6, false);
  expect((await text(page.getByTestId('result-output'))).split('\n')).toContain(row);
  await showOutput(page, 1, 0, false);
  const escaped = sseqid.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
  expect(await text(page.getByTestId('result-output'))).not.toMatch(new RegExp(`^> ?${escaped}(\\s|$)`, 'm'));
  await show(page, 'hits');

  // An explicit -max_target_seqs that the query's subjects reach (many.mts255.blastn): the
  // notice says that more subjects may match, not that hits were lost.
  const limit = BUILD_HAS_ENGINE ? 255 : 3;
  await page.getByTestId('tab-search').click();
  await openParameters(page);
  // 3 and 255 are not in NCBI's list: "Other" takes them.
  await page.getByTestId('param-max_target_seqs').selectOption('other');
  await page.getByTestId('param-max_target_seqs-other').fill(String(limit));
  await run(page, 2);
  await openRun(page, 2);
  await expect(page.getByTestId(TABS.hits)).toHaveAttribute('aria-selected', 'true');
  await expect(page.getByTestId('results-run-options')).toHaveText(`-task blastn -max_target_seqs ${limit}`);
  await expect(page.getByTestId('results-program')).toHaveText('BLASTN (task blastn)');
  const notice = page.locator('[data-testid="results-notice"][data-kind="subject-limit"]');
  await expect(notice).toContainText(
    `This query has ${limit} subjects, the most that the search keeps (-max_target_seqs: ${limit}). More subjects may match; ` +
      'a search with a larger -max_target_seqs would show them.',
  );
  expect(await text(notice)).not.toMatch(/\b(lost|missing|dropped|discarded|omitted|truncated)\b/i);
  expect(await noticeKinds(page)).toEqual(['subject-limit']);
  if (BUILD_HAS_ENGINE) {
    // With -max_target_seqs, outfmt 0 shows the alignments of every subject kept.
    await expect(page.getByTestId('alignments-subject')).toBeVisible();
    await show(page, 'hits');
    await expect(page.getByTestId('subject-list')).toHaveAttribute('data-count', String(limit));
    await expect(partial).toHaveCount(0);
  }
});

/** The data of the test of subjects 251 to 260 and NCBI BLAST+'s outfmt 0 of them (its README says how they were made). */
const PAST_ALIGNMENTS = join(REPOSITORY, 'web/app/tests/e2e/data/past-alignments');

/** The subjects of an outfmt 0 text of subject blocks: the heading (its `>` line to its first section), ID and title, and the HSPs' sections. */
function outfmt0Subjects(text: string): { id: string; title: string; heading: string; sections: string[] }[] {
  return text.split(/^(?=>)/m).map((block) => {
    const [heading, ...sections] = block.split(/^(?= Score = )/m) as [string, ...string[]];
    const title = heading.slice('> '.length, heading.lastIndexOf('\nLength='));
    return { id: title.split(' ', 1)[0]!, title, heading, sections };
  });
}

test("subjects 251 to 260 past the stored outfmt 0: their descriptions, Graphic Summary titles, headings and alignments are NCBI BLAST+'s", async ({
  page,
}) => {
  // 260 subjects with hits: the run's outfmt 0 holds the alignments of the first 250 (-num_alignments), and the screen
  // shows the others from blast_formatter's outfmt 0 of the run's archive (line WPUB's DECISIONS 66, Owner 2026-12-22).
  // NCBI BLAST+ 2.17.0's blastn of the same files with -num_alignments 260 writes them all; its text of subjects 251 to
  // 260 is what the screen must show.
  test.skip(!BUILD_HAS_ENGINE, "The FakeEngine's blast_formatter writes no outfmt 0.");
  const data = (name: string) => readFileSync(join(PAST_ALIGNMENTS, name));
  const ncbi = outfmt0Subjects(gunzipSync(data('ncbi-blastn-subjects-251-260.txt.gz')).toString('utf8'));
  expect(ncbi.map((subject) => subject.sections.length)).toEqual(Array(10).fill(1));
  // The query's last section ends at the two blank lines after its last alignment line; NCBI's one more before "Lambda" is the footer's.
  const last = ncbi.at(-1)!;
  expect(last.sections.at(-1)).toMatch(/ {2}\d+\n\n\n\n$/);
  last.sections[last.sections.length - 1] = last.sections.at(-1)!.replace(/\n$/, '');

  await program(page, 'blastn');
  await openFiles(page, 'query', [{ name: 'query.fa', text: data('query.fa') }]);
  await openFiles(page, 'subject', [{ name: 'subjects.fa.gz', text: data('subjects.fa.gz') }]);
  await run(page, 1);
  await openRun(page, 1);
  // NCBI's command but for its -num_alignments 260: the defaults.
  await showOutput(page, 1, 0, false);
  await expect(page.getByTestId('result-command')).toHaveText(commandPattern('losat blastn -query ', /\S+/, ' -subject ', /\S+/, ' -outfmt 0'));
  await show(page, 'hits');
  await expect(page.getByTestId('subject-list')).toHaveAttribute('data-count', '260');
  const partial = page.locator('[data-testid="results-notice"][data-kind="outfmt0-partial"]');
  // Nothing is made before one of them comes into view: the notice says when it is (review MAIN N1).
  await expect(partial).toContainText(
    "The descriptions and alignments of subjects 251 to 260 are made from the run's archive by blast_formatter when they come into view.",
  );
  await expect(partial).toHaveAttribute('data-made', 'none');

  // The Graphic Summary's last row (subject 260): the popover's title.
  await page.getByTestId('graphic-show-all').click();
  const canvas = page.getByTestId('graphic-canvas');
  await expect(canvas).toHaveAttribute('data-rows', '260');
  await page.getByTestId('graphic-summary').locator('.graphic-scroll').evaluate((element) => (element.scrollTop = element.scrollHeight));
  const lastRow = async () => {
    const targets = JSON.parse((await canvas.getAttribute('data-targets'))!) as { hsp: string; x: number; y: number }[];
    return targets.reduce((a, b) => (b.y > a.y ? b : a));
  };
  // The last HSP drawn is the query's last, subject 260's.
  const hsps = Number(await canvas.getAttribute('data-hsps'));
  await expect.poll(async () => (await lastRow()).hsp).toBe(`0:${hsps - 1}`);
  const target = await lastRow();
  await canvas.hover({ position: { x: target.x, y: target.y } });
  const popover = page.getByTestId('graphic-popover');
  await expect(popover).toHaveAttribute('data-hsp', target.hsp);
  await expect(popover.locator('.graphic-popover-title')).toHaveText(last.id);
  // Its title once the text is made from the run's archive, the popover open meanwhile: the pointer rests on the bar.
  await expect(popover.locator('p')).toHaveCount(3, { timeout: 60_000 });
  await expect(popover).toHaveAttribute('data-hsp', target.hsp);
  expect(await text(popover.locator('p').nth(1))).toBe(last.title);
  await expect(partial).toContainText("Subjects 251 to 260 are shown from the run's archive, formatted by blast_formatter.");

  // The "#" column the other way round: subjects 260 to 251 head the list.
  await page.getByTestId('subject-sort-order').click();
  await expect(page.getByTestId('subject-sort-order').locator('..')).toHaveAttribute('aria-sort', 'descending');
  await expect.poll(() => page.getByTestId('subject-list').evaluate((element) => element.scrollTop)).toBe(0);
  for (let k = 0; k < ncbi.length; k++) {
    const expected = ncbi[ncbi.length - 1 - k]!;
    const row = subjectRows(page).nth(k);
    await expect(row).toHaveAttribute('data-order', String(260 - k));
    await expect(row.locator('[data-field="sseqid"]')).toHaveText(expected.id);
    const description = row.locator('[data-field="description"]');
    await expect(description).not.toHaveAttribute('aria-busy', 'true', { timeout: 60_000 });
    await expect.poll(() => text(description)).toBe(expected.title);
    await expect(description).toHaveAttribute('title', expected.title);
    await row.click();
    await expect(row).toHaveAttribute('aria-selected', 'true');
    await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-state', 'ready');
    await expect.poll(() => text(page.getByTestId('detail-heading'))).toBe(expected.heading);
    const blocks = rangeBlocks(page);
    await expect(blocks).toHaveCount(expected.sections.length);
    for (const [n, block] of (await blocks.all()).entries()) {
      await block.scrollIntoViewIfNeeded();
      const detail = (await block.getByTestId('hsp-detail').count()) > 0;
      const section = block.getByTestId(detail ? 'detail-section' : 'range-section');
      await expect.poll(() => text(section), `${expected.id}: section ${n + 1}`).toBe(expected.sections[n]);
    }
    await expect(page.getByTestId('alignments-not-shown')).toHaveCount(0);
    await expect(page.getByTestId('detail-not-in-outfmt0')).toHaveCount(0);
  }
});

test("subjects 251 to 260 past the stored outfmt 0: Cancel ends the making of their text while it waits for another run, and Try again makes it", async ({
  page,
}) => {
  // The job that makes the text of subjects 251 to 260 from the run's archive (Coordinator.alignments) goes to the end of
  // the queue of the runs, which starts nothing while a run has the engine: behind runs 2 to 4, TBLASTX of a 310 kbp genome
  // against each of three E. coli genomes at one thread (22 s in Chromium for the 5.5 Mbp Sakai; review MAIN N2), it can
  // neither start nor end before they end, which they do here by the test's Cancel. Run 2 still runs after each click on the
  // job's Cancel and Try again. A job that makes the text of 260 subjects ends in 1 to 3 s, which a click on its Cancel races.
  test.skip(!BUILD_HAS_ENGINE, "The FakeEngine's blast_formatter writes no outfmt 0.");
  const data = (name: string) => readFileSync(join(PAST_ALIGNMENTS, name));
  const last = outfmt0Subjects(gunzipSync(data('ncbi-blastn-subjects-251-260.txt.gz')).toString('utf8')).at(-1)!;
  await program(page, 'blastn');
  await openFiles(page, 'query', [{ name: 'query.fa', text: data('query.fa') }]);
  await openFiles(page, 'subject', [{ name: 'subjects.fa.gz', text: data('subjects.fa.gz') }]);
  await run(page, 1);
  await page.getByTestId('query-source-0-remove').click();
  await page.getByTestId('subject-source-0-remove').click();
  await program(page, 'tblastx');
  await openFiles(page, 'query', [{ name: 'MjeNMV.fasta', text: fasta('MjeNMV.fasta') }]);
  const genomes = ['MG1655.fna', 'Sakai.fna', 'EDL933.fna'];
  await openFiles(page, 'subject', genomes.map((name) => ({ name, text: fasta(name) })));
  await page.getByTestId('subject-mode-separate').check();
  await page.getByTestId('threads').selectOption('1');
  await expect(page.getByTestId('run-losat')).toHaveText('Run LOSAT (3 runs)');
  await submit(page);
  const run2 = page.getByTestId('run-2-option');
  await expect(run2).toHaveAttribute('data-status', 'running', { timeout: 60_000 });
  await expect(page.getByTestId('run-4-option')).toHaveAttribute('data-status', 'queued');

  await openRun(page, 1);
  await show(page, 'hits');
  const partial = page.locator('[data-testid="results-notice"][data-kind="outfmt0-partial"]');
  const sortOrder = page.getByTestId('subject-sort-order');
  await expect(partial).toHaveAttribute('data-made', 'none');
  // Subjects 260 to 251 head the list: their text is asked, and its job waits for run 2.
  await sortOrder.click();
  const waiting = "Waiting for run 2 before making the descriptions and alignments of subjects 251 to 260 from the run's archive (blast_formatter).";
  await expect(partial).toContainText(waiting);
  await expect(partial).toHaveAttribute('data-made', 'making');
  const cancel = partial.getByTestId('made-cancel');
  await expect(cancel).toHaveText('Cancel');
  await expect(run2).toHaveAttribute('data-status', 'running');
  await cancel.click();
  await expect(partial).toContainText(
    "The descriptions and alignments of subjects 251 to 260 are not shown: making blast_formatter's text from the run's archive was cancelled.",
  );
  await expect(partial).toHaveAttribute('data-made', 'failed');
  await expect(cancel).toHaveCount(0);
  await expect(run2).toHaveAttribute('data-status', 'running');

  // Try again asks the text again: its job waits for runs 2 to 4, and makes it once they are cancelled.
  const retry = partial.getByTestId('made-retry');
  await expect(retry).toHaveText('Try again');
  await retry.click();
  await expect(partial).toContainText(waiting);
  await expect(partial).toHaveAttribute('data-made', 'making');
  await expect(retry).toHaveCount(0);
  await expect(run2).toHaveAttribute('data-status', 'running');
  await pickRun(page, 2);
  await page.getByTestId('run-status-cancel-group').click();
  for (const run of [2, 3, 4]) await waitStatus(page, run, 'cancelled');
  // Run 1 shown again: the text of subjects 251 to 260, which they ask as they come into view, is the job's.
  await openRun(page, 1);
  await show(page, 'hits');
  await sortOrder.click();
  await expect(sortOrder.locator('..')).toHaveAttribute('aria-sort', 'descending');
  await expect(partial).toContainText("Subjects 251 to 260 are shown from the run's archive, formatted by blast_formatter.", { timeout: 60_000 });
  await expect(partial).toHaveAttribute('data-made', 'ready');
  await expect(subjectRows(page).first()).toHaveAttribute('data-order', '260');
  await expect.poll(() => text(subjectRows(page).first().locator('[data-field="description"]'))).toBe(last.title);
});

test("-num_alignments 3: the records follow the tabular list, and the subject whose alignment outfmt 0's own search does not show is blast_formatter's", async ({
  page,
}) => {
  // numdesc.blastn.split_na3: outfmt 6 and 7 keep three subjects, outfmt 0 has a hit list of its own (500) and shows the
  // alignments of two of them as outfmt 6 and 7 keep their HSPs. The third subject's heading and alignment are those of
  // blast_formatter's outfmt 0 of the run's archive (line WPUB's DECISIONS 66, Owner 2026-12-22); the FakeEngine's
  // blast_formatter writes no outfmt 0.
  await program(page, 'blastn');
  await task(page, 'blastn');
  await openParameters(page);
  await page.getByTestId('param-num_alignments').fill('3');
  await openFiles(page, 'query', [{ name: 'split_q.fna', text: fasta('outfmt0/numdesc_split_q.fna') }]);
  await openFiles(page, 'subject', [{ name: 'split_s.fna', text: fasta('outfmt0/numdesc_split_s.fna') }]);
  await run(page, 1);
  await openRun(page, 1);
  await expect(page.getByTestId('results-run-options')).toHaveText('-task blastn -num_alignments 3');
  await expect(page.getByTestId('subject-list')).toHaveAttribute('data-count', '3');
  // The notice says what the run's outfmt 0 holds, that its search has a hit list of its own, and where the third subject's text is from.
  const partial = page.locator('[data-testid="results-notice"][data-kind="outfmt0-partial"]');
  await expect(partial).toHaveText(
    "The run's outfmt 0 holds the alignments of 2 of this query's 3 subjects as outfmt 6 and 7 keep their HSPs (-num_alignments: 3): its " +
      'search has a hit list of its own (500 subjects per query), because -num_descriptions and -num_alignments give it another size than ' +
      'outfmt 6 and 7. ' +
      (BUILD_HAS_ENGINE
        ? "The other subject is shown from the run's archive, formatted by blast_formatter."
        : "The description and alignments of the other subject are not shown: its alignments in blast_formatter's text are not those of the run's HSPs."),
  );
  await expect(partial).toHaveAttribute('data-made', 'ready');
  // The subject-limit notice is the tabular list's: three subjects is -num_alignments.
  expect(await noticeKinds(page)).toEqual(['subject-limit']);
  // The third subject: its description, heading and section are blast_formatter's, with its record's coordinates.
  const third = subjectRows(page).last();
  const description = third.locator('[data-field="description"]');
  await expect(description).not.toHaveAttribute('aria-busy', 'true');
  await third.click();
  await show(page, 'hits');
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-state', 'ready');
  const fields = (await text(page.getByTestId('detail-row'))).replace(/\n$/, '').split('\t');
  // The FakeEngine's three subjects are the first three records, the third (D01) left out of its outfmt 0.
  expect(fields[1]).toBe(BUILD_HAS_ENGINE ? 'D02' : 'D01');
  if (BUILD_HAS_ENGINE) {
    await expect(description).toHaveText('D02');
    expect(await text(page.getByTestId('detail-heading'))).toBe('> D02\nLength=300\n\n');
    const section = await text(page.getByTestId('detail-section'));
    expect(section).toMatch(/^ Score = .*\n Identities = .*\n Strand=Plus\/Plus\n\n/);
    expect(section).toMatch(new RegExp(`^Query  ${fields[6]}\\s`, 'm'));
    expect(section).toMatch(new RegExp(`^Sbjct  ${fields[8]}\\s`, 'm'));
    expect(section).toMatch(new RegExp(`\\s${fields[7]}\\n.*\\nSbjct  \\d+\\s+\\S+\\s+${fields[9]}\\n+$`));
    await expect(page.getByTestId('alignments-not-shown')).toHaveCount(0);
  } else {
    await expect(description).toHaveText('');
    await expect(page.getByTestId('alignments-not-shown')).toHaveText(
      "The description and alignments of this subject are not shown: its alignments in blast_formatter's text are not those of the run's HSPs.",
    );
    await expect(page.getByTestId('detail-heading')).toHaveCount(0);
    await expect(page.getByTestId('detail-section')).toHaveCount(0);
  }
  expect(await text(alignmentsSection(page))).not.toMatch(/outfmt 0 alignment|not in outfmt 0/);
});

test('-num_alignments 0: outfmt 6 and 7 have no hits, and the notice says so', async ({ page }) => {
  await program(page, 'blastn');
  await task(page, 'blastn');
  await openParameters(page);
  await page.getByTestId('param-num_alignments').fill('0');
  await openFiles(page, 'query', [{ name: 'split_q.fna', text: fasta('outfmt0/numdesc_split_q.fna') }]);
  await openFiles(page, 'subject', [{ name: 'split_s.fna', text: fasta('outfmt0/numdesc_split_s.fna') }]);
  await run(page, 1);
  await openRun(page, 1);
  await expect(page.getByTestId('results-run-options')).toHaveText('-task blastn -num_alignments 0');
  const notice = page.locator('[data-testid="results-notice"][data-kind="no-tabular-hits"]');
  await expect(notice).toContainText('-num_alignments 0 leaves the hit list of outfmt 6 and 7 empty');
  expect(await noticeKinds(page)).toEqual(['no-tabular-hits']);
  if (BUILD_HAS_ENGINE) {
    // The run is not a failure: outfmt 0 is written, and the diagnostics hold the tabular formats' error.
    await showOutput(page, 1, 0, false);
    expect(await text(page.getByTestId('result-output'))).toContain('BLASTN');
    await show(page, 'details');
    await expect(page.getByTestId('run-diagnostics')).toContainText('No hits are being saved');
  }
});

// outfmt 6 and 7 that fail alone in the run's one search (line WQA's sweep, D7, round 3, 2026-11-19): a subject titled
// `Subject_9 bad x\x81y title`, whose title NCBI's GenerateDefline cannot decode, stops the tabular formats (the CLI's
// -outfmt 6 and 7 exit 1), while outfmt 0, the argv's own, shows the hit with NCBI's "alignment skipped" line
// (web/adapter/src/run.rs, a_subject_title_ncbi_cannot_decode_fails_the_tabular_streams_the_argv_does_not_ask_for).
// The engine reports the outputs that failed (ABI v2 §5, stream 9): the notice says that outfmt 6 and 7 could not be
// written, not that the query has no hits.
test('outfmt 6 and 7 that could not be written: the notice says so, not that the query has no hits', async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine writes every output');
  const coding = 'ATGAAAACCGCGTATATTGCGAAACAGCGTCAGATTAGCTTTGTGAAAAGCCATTTTAGCCGTCAGCTGGAAGAACGTCTGGGCCTGATTGAAGTGCAGGCGCCGATTCTGAGCCGTGTGGGCGATGGCACCCAGGATAACCTGAGCGGCGCGGAAAAAGCGGTGCAGGTGAAAGTGAAAGCGCTGCCGGATGCGCAG';
  const subject = Buffer.concat([Buffer.from('>Subject_9 bad x'), Buffer.from([0x81]), Buffer.from(`y title\n${coding}\n`)]);
  await program(page, 'blastn');
  await paste(page, 'query', `>q\n${coding}\n`);
  await openFiles(page, 'subject', [{ name: 'subject.fa', text: subject }]);
  await run(page, 1);
  await openRun(page, 1);
  const notice = page.locator('[data-testid="results-notice"][data-kind="no-tabular-output"]');
  await expect(notice).toHaveText('outfmt 6 and 7 could not be written, so this run has no HSP records. Their error is under Warnings in Run details.');
  expect(await noticeKinds(page)).toEqual(['no-tabular-output']);
  await showOutput(page, 1, 0, false);
  expect(await text(page.getByTestId('result-output'))).toContain('Sequence with id Subject_1 no longer exists in database...alignment skipped');
  await expect(page.getByTestId('outputs-not-written')).toHaveCount(0);
  await showOutput(page, 1, 6, false);
  await expect(page.getByTestId('outputs-not-written')).toHaveText('outfmt 6 could not be written: its error is under Warnings in Run details.');
  await show(page, 'details');
  await expect(page.getByTestId('run-diagnostics')).toContainText('subject record 1 (Subject_9) has a title whose non-UTF-8 bytes');
});

// outfmt 0 that fails alone in the run's one search: BLASTP of a subject titled `, ,`, where NCBI BLAST+ 2.17.0 crashes in
// outfmt 0 (`x_CleanAndCompress` reads past the title's end) and LOSAT refuses that format, while the CLI writes the argv's
// -outfmt 6 (web/adapter/src/run.rs, a_blastp_title_of_punctuation_fails_stream_0_alone_where_the_argv_asks_for_another_format).
// The engine reports the outputs that failed (ABI v2 §5, stream 9): the notice says that outfmt 0 could not be written, and
// why the subject's description and alignments, which blast_formatter would make from the run's archive
// (line WPUB's DECISIONS 66, Owner 2026-12-22), are not shown either (parse-deflines.spec.ts showed them on a record
// that is both a query and a subject and has masks until line RG-KB item 12d, 2026-11-29, wrote that outfmt 0).
/** The protein of the searches of a subject titled `, ,` below (query and subject). */
const PUNCTUATION_PROTEIN =
  'CFDYQGKGFISMYSLRLTSNPFPEIFSRVERPMRGRLALIDVRHRVPYACGDESHIVAGRPARPTLTRSVRHTISPDPFFVCRCRRDYSIQYMLQPRLLRPSENVESGTCANLVMRAVVKVSAYDFAVKTSNDFDGGVCERDKSYVTLIPSGLSTPFVNLVRHAMQLKVPSRLAACYTHLAALKGLGSPRLTEYNRCSTHSGRGLFEPESTLGDPSRVQIPLTETRCNSRLVTPITNYCTSKSREPRHSCNLVRVNVILICNSARGYLCKRSRGTEYHKFTSSEFSSPPWMNLTLVNYQN';

test("outfmt 0 that could not be written: the notice says so, and why blast_formatter writes no text of the subject either", async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine writes every output');
  const protein = PUNCTUATION_PROTEIN;
  await program(page, 'blastp');
  await paste(page, 'query', `>q1 one\n${protein}\n`);
  await paste(page, 'subject', `>, ,\n${protein}\n`);
  await openParameters(page);
  await page.getByTestId('param-extra').fill('-outfmt 6');
  await run(page, 1);
  await openRun(page, 1);
  // blast_formatter refuses the subject's outfmt 0 too, in its words (its standard error, without a warning of the app's
  // -num_alignments): the refusal is not tried again.
  const refusal =
    "Error: the pairwise and query-anchored output formats (0 to 4) of a BLAST archive with a subject Bioseq with a title of punctuation that NCBI BLAST+'s " +
    "definition line generator reads past the end of (NCBI BLAST+ 2.17.0 crashes in outfmt 0) are not supported by LOSAT's BLAST_FORMATTER.";
  const notice = page.locator('[data-testid="results-notice"][data-kind="outfmt0-failed"]');
  await expect(notice).toHaveText(
    `outfmt 0 could not be written (its error is under Warnings in Run details). The description and alignments of this query's subject are not shown: ${refusal}`,
  );
  await expect(notice).toHaveAttribute('data-made', 'failed');
  const description = subjectRows(page).first().locator('[data-field="description"]');
  await expect(description).toHaveText('');
  await expect(description).toHaveAttribute('title', `The description and alignments of this subject are not shown: ${refusal}`);
  await page.getByTestId('results-view-hits').click();
  await expect(page.getByTestId('alignments-not-shown')).toHaveText(`The description and alignments of this subject are not shown: ${refusal}`);
  await expect(page.getByTestId('alignments-retry')).toHaveCount(0);
  await expect(page.getByTestId('detail-heading')).toHaveCount(0);
  await expect(page.getByTestId('detail-section')).toHaveCount(0);
  await expect(page.getByTestId('detail-row')).toHaveText(/^q1\t,\t100\.000\t300\t/);
  await showOutput(page, 1, 0, false);
  await expect(page.getByTestId('outputs-not-written')).toHaveText('outfmt 0 could not be written: its error is under Warnings in Run details.');
  await showOutput(page, 1, 6, false);
  await expect(page.getByTestId('outputs-not-written')).toHaveCount(0);
  expect(await text(page.getByTestId('result-output'))).toContain('q1\t,\t100.000\t300\t');
  await show(page, 'details');
  await expect(page.getByTestId('run-diagnostics')).toContainText('subject record 1 has a title of punctuation');
});

// Step CLEAR4B (line WPUB-COLTITLE, 2026-12-25): the Outputs' Download of a format made from the archive is disabled
// as blast_formatter refuses the format that its press made (outfmt 1 and 2 of the search above). The browser took the
// focus from it to the page's body a moment after (WA2-AX-04); it goes to the Output format select now, where another
// format is picked, with the keyboard's ring, and the next Tab goes on from there. Download is reached by keys and
// pressed with Enter and with Space.
test('Download that blast_formatter refuses the format of gives its focus to the Output format select (WA2-AX-04)', async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine writes every output');
  await program(page, 'blastp');
  await paste(page, 'query', `>q1 one\n${PUNCTUATION_PROTEIN}\n`);
  await paste(page, 'subject', `>, ,\n${PUNCTUATION_PROTEIN}\n`);
  await openParameters(page);
  await page.getByTestId('param-extra').fill('-outfmt 6');
  await run(page, 1);
  await openRun(page, 1);
  await page.getByTestId('results-view-outputs').click();
  const download = page.getByTestId('export-output');
  for (const [format, key] of [
    ['1', 'Enter'],
    ['2', 'Space'],
  ] as const) {
    await page.getByTestId('output-format').selectOption(format);
    await expect(page.getByTestId('outputs-not-made'), key).toBeVisible();
    await reachByKeys(page, download);
    await page.keyboard.press(key);
    // blast_formatter's refusal ends the press's work (seconds of a loaded machine's Firefox): Download is disabled.
    await workEnded(download.and(page.locator(':disabled')));
    await expect(page.getByTestId('outputs-problem'), key).toContainText('are not supported by LOSAT');
    // The update that disabled Download gave the focus to the select, which has it once the page has rendered (by then
    // the browser had taken the focus of the disabled Download to the page's body).
    expect(await focusedOnceRendered(page), key).toBe('output-format');
    expect(await ringed(page), `${key}: the ring on Output format`).toBe(true);
    await tabForward(page);
    expect(await focused(page), key).toBe('outputs-query-download');
  }
});

test("BLASTN: an HSP of one letter has no orientation in its record; the note points to outfmt 0's Strand= line", async ({ page }) => {
  // The example of docs/evidence/losat_web_e2c/AUTHORITY.md §P: a one-letter HSP on the minus
  // strand. The FakeEngine writes a one-letter BLASTN HSP for its third query.
  const qIdx = BUILD_HAS_ENGINE ? 0 : 2;
  await program(page, 'blastn');
  await task(page, 'blastn');
  await openParameters(page);
  await page.getByTestId('param-word_size').selectOption('other');
  await page.getByTestId('param-word_size-other').fill('4');
  await paste(page, 'query', BUILD_HAS_ENGINE ? '>q\nTAGGACGG\n' : '>q1\nACGTACGTACGT\n>q2\nACGTACGTACGT\n>q\nTAGGACGG\n');
  await paste(page, 'subject', '>s\nYCAYAANTNCRGYACT\n');
  await run(page, 1);
  await openRun(page, 1);
  // "Results for" only for the FakeEngine's three queries.
  if (BUILD_HAS_ENGINE) await expect(page.getByTestId('query-list')).toHaveCount(0);
  else await page.getByTestId(`query-row-${qIdx}`).click();
  await expect(page.getByTestId('subject-row-0')).toHaveAttribute('aria-selected', 'true');
  await show(page, 'hits');
  const single = alignmentsSection(page).getByTestId('hsp-list').locator('[data-testid^="hsp-row-"][data-orientation="unknown"]');
  await expect(single).toHaveCount(1);
  await single.click();
  await expect(single).toHaveAttribute('aria-selected', 'true');
  expect(await text(single.locator('[data-field="query"]'))).toMatch(/^(\d+)–\1$/);
  expect(await text(single.locator('[data-field="subject"]'))).toMatch(/^(\d+)–\1$/);
  await expect(single.locator('[data-field="orientation"]')).toHaveText('Not in the record');
  const note = page.getByTestId('detail-strand-note');
  await expect(note).toContainText('so its coordinates do not show its strand');
  await expect(note.locator('code')).toHaveText('Strand=');
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-state', 'ready');
  const section = await text(page.getByTestId('detail-section'));
  expect(section).toMatch(/^ Strand=(Plus|Minus)\/(Plus|Minus)$/m);
  if (BUILD_HAS_ENGINE) expect(section).toContain(' Strand=Plus/Minus\n');
  await show(page, 'dotplot');
  await expect(page.getByTestId('dotplot')).toContainText('One letter: strand unknown');
  await showOutput(page, 1, 0, false);
  expect(await text(page.getByTestId('result-output'))).toContain(section);
});

// --- selection, the Alignments, filters, notices, many queries ----------------------------------------

async function panelRun(page: Page): Promise<void> {
  await program(page, 'blastn');
  await paste(page, 'query', PANEL_QUERIES);
  await paste(page, 'subject', PANEL_SUBJECTS);
  await run(page, 1);
  await openRun(page, 1);
}

/** The Number of Matches of the selected subject: its HSPs, before the view filters. */
const matches = async (page: Page) =>
  Number(/Number of Matches: ([\d,]+)/.exec(await text(page.getByTestId('alignments-summary')))![1]!.replace(/,/g, ''));

/** Selects the first subject of the selected query with two HSPs, and returns its index. */
async function subjectWithTwoHsps(page: Page): Promise<number> {
  await show(page, 'hits');
  for (const row of await subjectRows(page).all()) {
    await row.click();
    await expect(row).toHaveAttribute('aria-selected', 'true');
    const sIdx = await subjectIndex(row);
    await expect(page.getByTestId('alignments-subject')).toHaveAttribute('data-subject', String(sIdx));
    if ((await matches(page)) === 2) return sIdx;
  }
  throw new Error('no subject with two HSPs');
}

test('selection by HSP identity: sorting keeps the selected HSP; another subject or query moves it', async ({ page }) => {
  await panelRun(page);
  await expect(page.getByTestId('query-row-0')).toHaveAttribute('aria-pressed', 'true');
  // A subject of the first query with two HSPs; choose its second HSP.
  const sIdx = await subjectWithTwoHsps(page);
  await show(page, 'hits');
  await expect(hspRows(page)).toHaveCount(2);
  const second = hspRows(page).nth(1);
  const id = await hspId(second);
  await second.click();
  await expectSelected(page, id, sIdx);

  // The "#" column the other way round: the selected HSP is now first, and still selected.
  await show(page, 'hits');
  await alignmentsSection(page).getByTestId('hsp-sort-rank').click();
  await expect(alignmentsSection(page).getByTestId('hsp-sort-rank').locator('..')).toHaveAttribute('aria-sort', 'descending');
  expect(await hspId(hspRows(page).first())).toBe(id);
  await expectSelected(page, id, sIdx);
  for (const sort of [
    'hsp-sort-bitScore',
    'hsp-sort-eValue',
    'hsp-sort-qStart',
    'hsp-sort-sStart',
    'subject-sort-max_score',
    'subject-sort-total_score',
    'subject-sort-query_cover',
    'subject-sort-e_value',
    'subject-sort-percent_identity',
    'subject-sort-length',
    'subject-sort-order',
  ]) {
    // Each column one way, then the other.
    for (let click = 0; click < 2; click++) {
      await show(page, 'hits');
      const scope = sort.startsWith('hsp-') ? alignmentsSection(page) : page;
      await scope.getByTestId(sort).click();
      await expect(scope.getByTestId(sort).locator('..')).toHaveAttribute('aria-sort', /^(ascending|descending)$/);
      await expectSelected(page, id, sIdx);
    }
  }

  // Another subject: the selection moves to its first HSP in the current order.
  const unselected = page.getByTestId('subject-list').locator('[data-testid^="subject-row-"][aria-selected="false"]').first();
  const otherIdx = await subjectIndex(unselected);
  await page.getByTestId(`subject-row-${otherIdx}`).click();
  await expect(page.getByTestId(`subject-row-${otherIdx}`)).toHaveAttribute('aria-selected', 'true');
  await show(page, 'hits');
  const firstOfOther = await hspId(hspRows(page).first());
  expect(firstOfOther).not.toBe(id);
  await expectSelected(page, firstOfOther, otherIdx);

  // Another query: the selection moves to its first subject's first HSP.
  await page.getByTestId('query-row-1').click();
  await expect(page.getByTestId('query-row-1')).toHaveAttribute('aria-pressed', 'true');
  await expect(page.getByTestId('query-row-0')).toHaveAttribute('aria-pressed', 'false');
  const firstSubject = await subjectIndex(subjectRows(page).first());
  await show(page, 'hits');
  const firstHsp = await hspId(hspRows(page).first());
  expect(firstHsp).toMatch(/^1:/);
  await expectSelected(page, firstHsp, firstSubject);
});

test('the Alignments: a block per Range; Next, Previous and First Match; the previous and next subject; Ranges far apart in a window', async ({
  page,
}) => {
  await panelRun(page);
  const sIdx = await subjectWithTwoHsps(page);
  const subjectOrder = await subjectRows(page).evaluateAll((rows) => rows.map((row) => Number((row as HTMLElement).dataset['testid']!.replace('subject-row-', ''))));
  await show(page, 'hits');
  const [firstId, secondId] = [await hspId(hspRows(page).nth(0)), await hspId(hspRows(page).nth(1))];
  const [first, second] = [page.getByTestId(`range-${firstId.replace(':', '-')}`), page.getByTestId(`range-${secondId.replace(':', '-')}`)];
  await expect(rangeBlocks(page)).toHaveCount(2);
  await expect(first.getByTestId('hsp-detail')).toHaveAttribute('data-hsp', firstId);
  // At the ends, the buttons that would leave the subject's Ranges are disabled.
  await expect(first.getByTestId('range-previous')).toBeDisabled();
  await expect(first.getByTestId('range-first')).toBeDisabled();
  await expect(second.getByTestId('range-next')).toBeDisabled();
  // Next Match: the selection, the HSP table and the focus move to the next Range.
  await first.getByTestId('range-next').click();
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-hsp', secondId);
  await expect(second.getByTestId('hsp-detail')).toHaveCount(1);
  await expect(alignmentsSection(page).getByTestId(`hsp-row-${secondId.replace(':', '-')}`)).toHaveAttribute('aria-selected', 'true');
  await expect(second.getByTestId('range-label')).toBeFocused();
  // The first Range shows its section, read when it came into view.
  await expect(first.getByTestId('range-section')).toHaveAttribute('data-state', 'ready');
  await second.getByTestId('range-previous').click();
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-hsp', firstId);
  await expect(first.getByTestId('range-label')).toBeFocused();
  await first.getByTestId('range-next').click();
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-hsp', secondId);
  await second.getByTestId('range-first').click();
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-hsp', firstId);
  // A click in the HSP table selects the HSP and brings its Range into view.
  await alignmentsSection(page).getByTestId(`hsp-row-${secondId.replace(':', '-')}`).click();
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-hsp', secondId);
  await expect(second.getByTestId('range-label')).toBeInViewport();

  // Previous and Next subject follow the Descriptions' order.
  const at = subjectOrder.indexOf(sIdx);
  const previous = page.getByTestId('alignments-prev-subject');
  const next = page.getByTestId('alignments-next-subject');
  if (at === 0) await expect(previous).toBeDisabled();
  if (at < subjectOrder.length - 1) {
    await next.click();
    await expect(page.getByTestId('alignments-subject')).toHaveAttribute('data-subject', String(subjectOrder[at + 1]));
    await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-hsp', /^0:/);
    await previous.click();
    await expect(page.getByTestId('alignments-subject')).toHaveAttribute('data-subject', String(sIdx));
  }
  // The Descriptions are on the same page, above the Alignments, with the selected subject marked.
  await expect(page.getByTestId('section-descriptions')).toBeVisible();
  await expect(page.getByTestId(`subject-row-${sIdx}`)).toHaveAttribute('aria-selected', 'true');

  if (!BUILD_HAS_ENGINE) return;
  // A pair of many HSPs (a repeated unit searched against itself, about two HSPs a copy): the
  // selected Range and 25 on each side; more on request; sections read only where they are seen.
  await page.getByTestId('tab-search').click();
  for (const role of ['query', 'subject'] as const) {
    const sources = page.locator(`[data-testid^="${role}-source-"][data-status]`);
    while ((await sources.count()) > 0) await page.getByTestId(`${role}-source-0-remove`).click();
    await openFiles(page, role, [{ name: 'repeat.fna', text: repeats(20, 60) }]);
  }
  await run(page, 2);
  await openRun(page, 2);
  await expect(page.getByTestId(TABS.hits)).toHaveAttribute('aria-selected', 'true');
  const { asked, failNext } = await watchReads(page);
  const before = await asked();
  await show(page, 'hits');
  const total = Number(await alignmentsSection(page).getByTestId('hsp-list').getAttribute('data-count'));
  expect(total).toBeGreaterThan(80);
  await expect(rangeBlocks(page)).toHaveCount(26);
  await expect(page.getByTestId('alignments-show-earlier')).toHaveCount(0);
  // Each block that was seen asked for its section once (the reads counted as they were asked
  // for): every read asked for arrived in a block; the blocks never seen still wait.
  const sectionsIn = (state: string) => page.getByTestId('alignments').locator(`[data-testid="range-section"][data-state="${state}"]`);
  await settledSections(page);
  expect((await asked()) - before).toBe(await sectionsIn('ready').count());
  // Further down: the blocks around the 13th ask for theirs. The first read asked for fails.
  await failNext(1);
  await rangeBlocks(page).nth(12).evaluate((block) => block.scrollIntoView({ block: 'start' }));
  // The block at the top of the screen has its section (or its failure) once the browser has
  // reported it in view, which WebKit did in CI only after the counts had stayed for 700 ms.
  await expect(rangeBlocks(page).nth(12).getByTestId('range-section')).toHaveAttribute('data-state', /^(ready|failed)$/);
  await settledSections(page);
  const readNow = await sectionsIn('ready').count();
  expect(readNow).toBeGreaterThan(0);
  expect((await asked()) - before).toBe(readNow + 1);
  expect(readNow).toBeLessThan(24);
  await expect(rangeBlocks(page).nth(1).getByTestId('range-section')).toHaveAttribute('data-state', 'pending');
  // The failed block says so; it is read again when it comes back into view.
  const failed = sectionsIn('failed');
  await expect(failed).toHaveCount(1);
  await expect(failed).toContainText('The alignment could not be read.');
  const failedRange = (await failed.getAttribute('data-range'))!;
  await page.evaluate(() => window.scrollTo(0, 0));
  await page.getByTestId(`range-${failedRange}`).evaluate((block) => block.scrollIntoView({ block: 'start' }));
  await expect(page.getByTestId(`range-${failedRange}`).getByTestId('range-section')).toHaveAttribute('data-state', 'ready');
  await expect(page.getByTestId(`range-${failedRange}`).getByTestId('range-section')).toHaveText(/^ Score = /);
  // The buttons are pressed without the mouse: sections read as they come into view move the blocks.
  await page.getByTestId('alignments-show-later').dispatchEvent('click');
  await expect(rangeBlocks(page)).toHaveCount(Math.min(total, 51));
  // Failed reads, read again with "Try again". Every read fails for a while, so that no section
  // arrives to move the blocks (a failed block that leaves the screen is read again on its return).
  await failNext(1000);
  await rangeBlocks(page).nth(45).evaluate((block) => block.scrollIntoView({ block: 'start' }));
  const retried = rangeBlocks(page).nth(45).getByTestId('range-section');
  // Read, and failed, once the browser has reported the block in view: the reads must still fail
  // then (in CI, WebKit reported it after failNext(0), and the block was read).
  await expect(retried).toHaveAttribute('data-state', 'failed');
  await settledSections(page);
  await failNext(0);
  await expect(retried).toHaveAttribute('data-state', 'failed');
  await expect(retried).toBeInViewport();
  await retried.getByTestId('range-retry').click();
  await expect(retried).toHaveAttribute('data-state', 'ready');
  await expect(retried).toHaveText(/^ Score = /);
  // The last Range, chosen in the HSP table: the window moves to it.
  await alignmentsSection(page).getByTestId('hsp-sort-rank').click();
  await expect(alignmentsSection(page).getByTestId('hsp-sort-rank').locator('..')).toHaveAttribute('aria-sort', 'descending');
  await hspRows(page).first().click();
  const lastId = await hspId(hspRows(page).first());
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-hsp', lastId);
  await expect(rangeBlocks(page).last()).toHaveAttribute('data-testid', `range-${lastId.replace(':', '-')}`);
  await expect(rangeBlocks(page).last()).toHaveAttribute('data-n', String(total));
  await expect(rangeBlocks(page)).toHaveCount(26);
  await expect(page.getByTestId('alignments-show-later')).toHaveCount(0);
  // Earlier Ranges are added above the blocks in view, and the screen stays where it was: it shows
  // the Ranges just before the one that was first (whose sections, read as they come into view,
  // grow below their labels), not the first Ranges added.
  const earlier = page.getByTestId('alignments-show-earlier');
  await earlier.scrollIntoViewIfNeeded();
  const firstShown = Number(await rangeBlocks(page).first().getAttribute('data-n'));
  await earlier.dispatchEvent('click');
  await expect(rangeBlocks(page)).toHaveCount(51);
  await expect(rangeBlocks(page).nth(25)).toHaveAttribute('data-n', String(firstShown));
  await page.waitForTimeout(500);
  await expect(rangeBlocks(page).first()).not.toBeInViewport();
  const nearInView = () =>
    rangeBlocks(page).evaluateAll((blocks) =>
      blocks.slice(20, 26).filter((block) => {
        const box = block.getBoundingClientRect();
        return box.bottom > 0 && box.top < window.innerHeight;
      }).length,
    );
  expect(await nearInView()).toBeGreaterThan(0);
});

/** The test ID of the element with the focus, with the Range (`data-n`) whose block holds it: `range-label@2`. */
const focusedInRange = (page: Page) =>
  page.evaluate(() => {
    const focus = document.activeElement as HTMLElement | null;
    return `${focus?.dataset['testid'] ?? focus?.tagName}@${focus?.closest('section.range-block')?.getAttribute('data-n') ?? ''}`;
  });

// A Range's Try again leaves as it is pressed: the section is read again, and "Reading the alignment…" comes in its
// place. The focus stays with the Range, on its label, and not on the page's body (WA2-AX-04); Tab goes on to its
// buttons. The label can take the focus only while it holds it: once the focus moves on, a click on its text focuses
// nothing, and Shift+Tab after the click goes to the control before it (Firefox went to the page's body from a label
// that a click focused).
test("a Range's Try again leaves the focus on the Range's label, which is text again once the focus moves on (WA2-AX-04)", async ({ page }) => {
  await panelRun(page);
  // The reads fail until the test says so, from before the subject is chosen (a section read once is kept): the second
  // Range's section fails as it is read, and so does the first Range's HSP, which the Alignments show in full.
  const { failNext } = await watchReads(page);
  // The FakeEngine's outfmt 0 holds two of the three subjects: the third's text is made from the run's archive, and
  // once it is made, every section that could not be read is read again (AlignmentsView's watch of the made text). It
  // is made before the reads fail, so that its end reads nothing before Try again.
  const partial = page.locator('[data-testid="results-notice"][data-kind="outfmt0-partial"]');
  if (!BUILD_HAS_ENGINE) await expect(partial).toHaveAttribute('data-made', 'ready');
  await failNext(1000);
  await subjectWithTwoHsps(page);
  const second = rangeBlocks(page).nth(1);
  const section = second.getByTestId('range-section');
  await second.evaluate((block) => block.scrollIntoView({ block: 'end' }));
  // The section can fail just outside the 300 px below the window in which blocks are read before they come into view
  // (1 px below it in Chromium at the tests' 1280x720 window): the block comes back into view by the scroll and is read
  // again (a failed block is read again on its return), and that read must fail too. So the reads fail until the
  // browser has reported the block in view and every read asked is answered: in CI the return was reported after
  // failNext(0), the read came through, and there was no Try again (dev run 51689655764).
  await expect(section).toBeInViewport();
  await expect(section).toHaveAttribute('data-state', 'failed');
  await settledSections(page);
  await failNext(0);
  await expect(section).toHaveAttribute('data-state', 'failed');
  // Reached with the keyboard: Firefox shows the keyboard's ring on the label only after the focus moved by a key.
  await section.getByTestId('range-retry').focus();
  await tabBack(page);
  await tabForward(page);
  await expect(section.getByTestId('range-retry')).toBeFocused();
  await page.keyboard.press('Enter');
  await expect(section).toHaveAttribute('data-state', 'ready');
  expect.soft(await focusedInRange(page), 'Try again pressed').toBe(`range-label@2`);
  // The label's keyboard ring is the browser's own, 2 px off its letters: with no room it touched the first and last.
  const label = second.getByTestId('range-label');
  const ring = (held: HTMLElement) => `${getComputedStyle(held).outlineStyle} ${getComputedStyle(held).outlineOffset}`;
  expect.soft(await label.evaluate(ring), 'the ring of the label that holds the focus').toBe('auto 2px');
  await tabForward(page);
  // The second Range is the last: its Next Match is disabled.
  expect.soft(await focusedInRange(page), 'Tab after Try again pressed').toBe('range-previous@2');
  await expect.soft(label, 'the label once the focus moved on').not.toHaveAttribute('tabindex');
  const box = (await label.boundingBox())!;
  await page.mouse.click(box.x + 20, box.y + box.height / 2);
  expect.soft(await focusedInRange(page), 'the label clicked').toBe('BODY@');
  await tabBack(page);
  // The first Range's Next Match: its Previous and First Match are disabled.
  expect.soft(await focusedInRange(page), 'Shift+Tab after the label clicked').toBe('range-next@1');
});

/**
 * Orders the browser's reports of one frame to AlignmentsView's two observers: the Alignments' (on their section) and
 * that of their blocks whose section waits to be read or could not be read (their `data-lazy`). The order of two
 * observers' callbacks in one frame is the browser's; from `hold(first)` the test takes one: the reports to the other
 * observer are held until one to the `first` is told. A held report stays queued as the browser's does until its
 * callback: its observer's takeRecords() hands it back, and it is then not told; the reports held for one observer are
 * told together in one callback, in their order, as the browser tells all that it queued for an observer since its last
 * callback. `release()` ends the hold and tells what is held; `held()` is the number of reports held; `inView()` is the
 * browser's last report on the Alignments that they took (in view, with the 300 px below the window), `blockInView(n)`
 * that on Range n's block.
 */
async function reportsInOrder(page: Page): Promise<{
  hold: (first: 'alignments' | 'blocks') => Promise<void>;
  release: () => Promise<void>;
  held: () => Promise<number>;
  inView: () => Promise<boolean | null>;
  blockInView: (n: number) => Promise<boolean | null>;
}> {
  await page.evaluate(() => {
    type Kind = 'alignments' | 'blocks';
    type Held = { observer: IntersectionObserver; entries: IntersectionObserverEntry[]; callback: IntersectionObserverCallback };
    type Reports = { first: Kind | null; held: Held[]; tellHeld: () => void; inView: boolean | null; blocks: Record<string, boolean> };
    const w = window as unknown as { __reports?: Reports };
    if (w.__reports !== undefined) return;
    const reports: Reports = {
      first: null,
      held: [],
      // One observer at a time: a report told may take another's (takeRecords).
      tellHeld: () => {
        for (let report = reports.held.shift(); report !== undefined; report = reports.held.shift()) tell(report);
      },
      inView: null,
      blocks: {},
    };
    w.__reports = reports;
    const kind = (entries: IntersectionObserverEntry[]): Kind | null =>
      entries.some((entry) => entry.target.matches('[data-testid="alignments"]'))
        ? 'alignments'
        : entries.some((entry) => entry.target.hasAttribute('data-lazy'))
          ? 'blocks'
          : null;
    const taken = (entries: IntersectionObserverEntry[]) => {
      for (const entry of entries) {
        if (entry.target.matches('[data-testid="alignments"]')) reports.inView = entry.isIntersecting;
        const n = entry.target.hasAttribute('data-lazy') ? entry.target.closest('section.range-block')?.getAttribute('data-n') : null;
        if (n != null) reports.blocks[n] = entry.isIntersecting;
      }
    };
    function tell(report: Held): void {
      taken(report.entries);
      report.callback(report.entries, report.observer);
    }
    const Native = window.IntersectionObserver;
    window.IntersectionObserver = class extends Native {
      constructor(callback: IntersectionObserverCallback, options?: IntersectionObserverInit) {
        super((entries, observer) => {
          const of = kind(entries);
          if (reports.first !== null && of !== null && of !== reports.first) {
            const queued = reports.held.find((report) => report.observer === observer);
            if (queued === undefined) reports.held.push({ observer, entries: [...entries], callback });
            else queued.entries.push(...entries);
            return;
          }
          tell({ observer, entries, callback });
          if (of !== null && of === reports.first) reports.tellHeld();
        }, options);
      }
      override takeRecords(): IntersectionObserverEntry[] {
        const held = reports.held.filter((report) => report.observer === this);
        reports.held = reports.held.filter((report) => report.observer !== this);
        const entries = [...held.flatMap((report) => report.entries), ...super.takeRecords()];
        taken(entries);
        return entries;
      }
    };
  });
  return {
    hold: (first) =>
      page.evaluate((now) => {
        (window as unknown as { __reports: { first: string | null } }).__reports.first = now;
      }, first),
    release: () =>
      page.evaluate(() => {
        const reports = (window as unknown as { __reports: { first: string | null; tellHeld: () => void } }).__reports;
        reports.first = null;
        reports.tellHeld();
      }),
    held: () =>
      page.evaluate(() =>
        (window as unknown as { __reports: { held: { entries: unknown[] }[] } }).__reports.held.reduce((n, report) => n + report.entries.length, 0),
      ),
    inView: () => page.evaluate(() => (window as unknown as { __reports: { inView: boolean | null } }).__reports.inView),
    blockInView: (n) => page.evaluate((at) => (window as unknown as { __reports: { blocks: Record<string, boolean> } }).__reports.blocks[at] ?? null, n),
  };
}

// A Range whose section could not be read is read again each time it comes back into view, also when the whole
// Alignments leave the view with it: scrolled to the page's top, their top more than 300 px below the window, they stop
// watching their blocks. The browser may report the Alignments' leave before the block's own in the same frame, and the
// block's leave was then never told: it was not read on its return in some runs (review DEVRED finding 3). The test
// holds the block's reports until the Alignments' is told, the order that lost it. While the reads fail, each return
// reads the section once, and it fails again; the focus on its Try again stays in the Range, on its label (WA2-AX-04).
// Once the reads succeed, the next return reads it.
test('a Range that could not be read is read again each time it comes back into view with the Alignments', async ({ page }) => {
  const reports = await reportsInOrder(page);
  await panelRun(page);
  const { asked, failNext } = await watchReads(page);
  // The FakeEngine's third subject's text is made from the run's archive; once it is made, the sections that could not
  // be read are read again (AlignmentsView's watch of the made text): it is made before the reads fail.
  if (!BUILD_HAS_ENGINE) await expect(page.locator('[data-testid="results-notice"][data-kind="outfmt0-partial"]')).toHaveAttribute('data-made', 'ready');
  await failNext(1000);
  await subjectWithTwoHsps(page);
  const second = rangeBlocks(page).nth(1);
  const section = second.getByTestId('range-section');
  await second.evaluate((block) => block.scrollIntoView({ block: 'end' }));
  await expect(section).toBeInViewport();
  await expect(section).toHaveAttribute('data-state', 'failed');
  await settledSections(page);
  await section.getByTestId('range-retry').focus();
  const alignments = page.getByTestId('alignments');
  for (const reads of ['failing', 'read'] as const) {
    if (reads === 'read') await failNext(0);
    await reports.hold('alignments');
    await page.evaluate(() => window.scrollTo(0, 0));
    expect(await alignments.evaluate((element) => element.getBoundingClientRect().top - window.innerHeight)).toBeGreaterThan(300);
    await expect.poll(reports.inView).toBe(false);
    await reports.release();
    const before = await asked();
    await second.evaluate((block) => block.scrollIntoView({ block: 'end' }));
    await expect.poll(asked, `reads ${reads}: the section read on its return`).toBe(before + 1);
    if (reads === 'read') await expect(section).toHaveAttribute('data-state', 'ready');
    else await expect(section).toHaveAttribute('data-state', 'failed');
    await settledSections(page);
    expect(await asked(), `reads ${reads}: no other read`).toBe(before + 1);
    expect.soft(await focusedInRange(page), `reads ${reads}: the focus`).toBe('range-label@2');
  }
});

// A block that could not be read and left the view alone, whose section the made text's end asks again (AlignmentsView's
// watch of the made text) while it is out of view, is read once as it comes back while the reads fail: its read on
// its return is the one that its leave asked for. It was read twice: the leave was still told after the first read had
// failed, and that read the section again at once.
test('a Range that could not be read and is asked again by the made text while out of view is read once on its return', fakeEngineOnly("the engine build makes no text from this run's archive (no outfmt0-partial notice)"), async ({ page }) => {
  // The reads of the made text (the run's third subject's) are held from the start: it is made when the test says so.
  await page.evaluate(() => {
    const w = window as unknown as { __madeHeld?: (() => void)[] | null };
    w.__madeHeld = [];
    const post = Worker.prototype.postMessage as (this: Worker, message: unknown, transfer: Transferable[]) => void;
    Worker.prototype.postMessage = function (this: Worker, message: unknown, transfer: Transferable[]) {
      const held = w.__madeHeld;
      if (held != null && (message as { method?: unknown } | null)?.method === 'readToolOutputRange') held.push(() => post.call(this, message, transfer));
      else post.call(this, message, transfer);
    } as typeof Worker.prototype.postMessage;
  });
  const reports = await reportsInOrder(page);
  await panelRun(page);
  const { asked, failNext } = await watchReads(page);
  await failNext(1000);
  await subjectWithTwoHsps(page);
  const second = rangeBlocks(page).nth(1);
  const section = second.getByTestId('range-section');
  await second.evaluate((block) => block.scrollIntoView({ block: 'end' }));
  await expect(section).toBeInViewport();
  await expect(section).toHaveAttribute('data-state', 'failed');
  await settledSections(page);
  // The block leaves alone: the Alignments' top 100 px below the window (in their 300 px), the block more than 300 px below.
  const alignments = page.getByTestId('alignments');
  await alignments.evaluate((element) => window.scrollBy(0, element.getBoundingClientRect().top - window.innerHeight - 100));
  expect(await section.evaluate((element) => element.getBoundingClientRect().top - window.innerHeight)).toBeGreaterThan(300);
  await expect.poll(() => reports.blockInView(2)).toBe(false);
  expect(await reports.inView()).toBe(true);
  const partial = page.locator('[data-testid="results-notice"][data-kind="outfmt0-partial"]');
  await page.evaluate(() => {
    const w = window as unknown as { __madeHeld: (() => void)[] | null };
    const held = w.__madeHeld ?? [];
    w.__madeHeld = null;
    for (const send of held) send();
  });
  await expect(partial).toHaveAttribute('data-made', 'ready');
  await expect(section).toHaveAttribute('data-state', 'pending');
  await settledSections(page);
  const before = await asked();
  await second.evaluate((block) => block.scrollIntoView({ block: 'end' }));
  await expect(section).toHaveAttribute('data-state', 'failed');
  await settledSections(page);
  expect(await asked(), 'the reads of the section on its return').toBe(before + 1);
});

// A Range that could not be read and left the view alone is read once as it comes back after one jump that takes the
// Alignments out of the view at the top (their end 20 px above the window) and brings its block into the 300 px above
// the window, whatever the browser's order of the two reports of that frame. With the block's report told first, the
// block was read at once, that read failed while the Alignments were out of view, and it was read again on their
// return: two reads in some runs, one in the others (review REREAD finding 1). The test takes each order in turn.
test('a Range that could not be read is read once as it comes back after a jump past the Alignments, in either order of the reports', async ({
  page,
}) => {
  const reports = await reportsInOrder(page);
  await panelRun(page);
  const { asked, failNext } = await watchReads(page);
  // The FakeEngine's made text asks again the sections that could not be read: it is made before the reads fail.
  if (!BUILD_HAS_ENGINE) await expect(page.locator('[data-testid="results-notice"][data-kind="outfmt0-partial"]')).toHaveAttribute('data-made', 'ready');
  await failNext(1000);
  await subjectWithTwoHsps(page);
  const second = rangeBlocks(page).nth(1);
  const section = second.getByTestId('range-section');
  const alignments = page.getByTestId('alignments');
  for (const first of ['blocks', 'alignments'] as const) {
    await second.evaluate((block) => block.scrollIntoView({ block: 'end' }));
    await expect(section).toBeInViewport();
    await expect(section).toHaveAttribute('data-state', 'failed');
    await settledSections(page);
    // The block leaves alone: the Alignments' top 100 px below the window (in their 300 px), the block more than 300 px below.
    await alignments.evaluate((element) => window.scrollBy(0, element.getBoundingClientRect().top - window.innerHeight - 100));
    await expect.poll(() => reports.blockInView(2)).toBe(false);
    expect(await reports.inView()).toBe(true);
    await settledSections(page);
    const before = await asked();
    await reports.hold(first);
    await alignments.evaluate((element) => window.scrollBy(0, element.getBoundingClientRect().bottom + 20));
    expect(await second.evaluate((block) => block.getBoundingClientRect().bottom), 'the block in the 300 px above the window').toBeGreaterThan(-300);
    // With the block's report first, the Alignments' is told only after it (or taken by the block's).
    await expect.poll(reports.inView).toBe(false);
    await reports.release();
    await settledSections(page);
    expect.soft(await asked(), `${first} first: reads while the Alignments are out of view`).toBe(before);
    await second.evaluate((block) => block.scrollIntoView({ block: 'end' }));
    await expect.poll(asked, `${first} first: the section read on its return`).toBeGreaterThan(before);
    await expect(section).toHaveAttribute('data-state', 'failed');
    await settledSections(page);
    expect(await asked(), `${first} first: the reads from the jump to the return`).toBe(before + 1);
  }
});

// A Range that could not be read and is out of view is read once on its return, also when the Alignments came into view
// and left it again before the page took the browser's reports: the browser then tells both reports in one callback,
// oldest first (its callback waits while the page is busy; the test holds the reports until the browser has made both).
// The Alignments' state is the last report. Taken as in view where any report said so, they were taken as in view while
// out of it: the block, in the 300 px above the window, was read at once (the read failed), and not on their return.
test('a Range that could not be read is read once on its return, also after the Alignments came into view and left it before the page took the reports', async ({
  page,
}) => {
  const reports = await reportsInOrder(page);
  await panelRun(page);
  const { asked, failNext } = await watchReads(page);
  // The FakeEngine's made text asks again the sections that could not be read: it is made before the reads fail.
  if (!BUILD_HAS_ENGINE) await expect(page.locator('[data-testid="results-notice"][data-kind="outfmt0-partial"]')).toHaveAttribute('data-made', 'ready');
  await failNext(1000);
  await subjectWithTwoHsps(page);
  const second = rangeBlocks(page).nth(1);
  const section = second.getByTestId('range-section');
  const alignments = page.getByTestId('alignments');
  await second.evaluate((block) => block.scrollIntoView({ block: 'end' }));
  await expect(section).toBeInViewport();
  await expect(section).toHaveAttribute('data-state', 'failed');
  await settledSections(page);
  // The block leaves alone: the Alignments' top 100 px below the window (in their 300 px), the block more than 300 px below.
  await alignments.evaluate((element) => window.scrollBy(0, element.getBoundingClientRect().top - window.innerHeight - 100));
  await expect.poll(() => reports.blockInView(2)).toBe(false);
  // Past the Alignments: their end 20 px above the window, the block in the 300 px above it.
  await alignments.evaluate((element) => window.scrollBy(0, element.getBoundingClientRect().bottom + 20));
  expect(await second.evaluate((block) => block.getBoundingClientRect().bottom), 'the block in the 300 px above the window').toBeGreaterThan(-300);
  await expect.poll(reports.inView).toBe(false);
  await settledSections(page);
  const before = await asked();
  // Back 40 px, the Alignments' end 20 px in the window, and on again: the browser's two reports are held, then told.
  await reports.hold('blocks');
  await page.evaluate(() => window.scrollBy(0, -40));
  await expect.poll(reports.held, 'the report of the Alignments in view').toBe(1);
  await page.evaluate(() => window.scrollBy(0, 40));
  await expect.poll(reports.held, 'the report of their leave after it').toBe(2);
  await reports.release();
  expect(await reports.inView()).toBe(false);
  await settledSections(page);
  const out = await asked();
  expect.soft(out, 'reads while the Alignments are out of view').toBe(before);
  await second.evaluate((block) => block.scrollIntoView({ block: 'end' }));
  await expect.poll(asked, 'the section read on its return').toBe(out + 1);
  await expect(section).toHaveAttribute('data-state', 'failed');
  await settledSections(page);
  expect(await asked(), 'the reads from the jump to the return').toBe(before + 1);
});

// "Show later matches" and "Show earlier matches" add the next 25 Ranges below or above those shown. The press that
// brings the last or the first Range takes its button away: the focus goes to the label of the first Range that the
// press brought, where the button's Tab would have gone on, and not to the page's body (WA2-AX-04); Tab goes on to its
// buttons. A pair of many HSPs (a repeated unit searched against itself) has more Ranges than the window.
test('the Show later and Show earlier matches that bring the last or the first Range leave the focus on the first Range that they bring (WA2-AX-04)', async ({
  page,
}) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine gives a subject at most 2 HSPs: one window of Ranges');
  await program(page, 'blastn');
  const repeat = repeats(20, 60);
  await openFiles(page, 'query', [{ name: 'repeat.fna', text: repeat }]);
  // Two subjects of the same sequence: the second's window of Ranges starts at its first Range again.
  const again = Buffer.from(repeat.toString().replace('>repeat', '>again'));
  await openFiles(page, 'subject', [{ name: 'repeats.fna', text: Buffer.concat([repeat, again]) }]);
  await run(page, 1);
  await openRun(page, 1);
  await show(page, 'hits');
  const total = Number(await alignmentsSection(page).getByTestId('hsp-list').getAttribute('data-count'));
  expect(total).toBeGreaterThan(51);
  await expect(rangeBlocks(page)).toHaveCount(26);

  // Show later, with Enter, until the last Range comes: the button keeps the focus while it stays.
  const later = page.getByTestId('alignments-show-later');
  let shown = 26;
  for (;;) {
    await later.focus();
    await page.keyboard.press('Enter');
    if (shown + 25 >= total) break;
    shown += 25;
    await expect(rangeBlocks(page)).toHaveCount(shown);
    expect.soft(await focusedInRange(page), `Show later pressed, ${shown} Ranges`).toBe('alignments-show-later@');
  }
  await expect(rangeBlocks(page)).toHaveCount(total);
  await expect(later).toHaveCount(0);
  expect.soft(await focusedInRange(page), 'Show later pressed, the last Range brought').toBe(`range-label@${shown + 1}`);
  await tabForward(page);
  expect.soft(await focusedInRange(page), 'Tab after Show later left').toBe(`range-next@${shown + 1}`);

  // The second subject, and its last Range chosen in the HSP table: the window moves to it. Show earlier, with Space, until
  // the first comes.
  await subjectRows(page).nth(1).click();
  await expect(page.getByTestId('alignments-subject')).toHaveAttribute('data-subject', String(await subjectIndex(subjectRows(page).nth(1))));
  await expect(rangeBlocks(page)).toHaveCount(26);
  await alignmentsSection(page).getByTestId('hsp-sort-rank').click();
  await hspRows(page).first().click();
  await expect(rangeBlocks(page).last()).toHaveAttribute('data-n', String(total));
  await expect(rangeBlocks(page)).toHaveCount(26);
  const earlier = page.getByTestId('alignments-show-earlier');
  let start = total - 26;
  for (;;) {
    await earlier.focus();
    await page.keyboard.press('Space');
    if (start <= 25) break;
    start -= 25;
    await expect(rangeBlocks(page).first()).toHaveAttribute('data-n', String(start + 1));
    expect.soft(await focusedInRange(page), `Show earlier pressed, from Range ${start + 1}`).toBe('alignments-show-earlier@');
  }
  await expect(rangeBlocks(page).first()).toHaveAttribute('data-n', '1');
  await expect(earlier).toHaveCount(0);
  expect.soft(await focusedInRange(page), 'Show earlier pressed, the first Range brought').toBe('range-label@1');
  await tabForward(page);
  expect.soft(await focusedInRange(page), 'Tab after Show earlier left').toBe('range-next@1');
});

// A press of "Show later matches" or "Show earlier matches" from the keyboard keeps the focused button where it was
// (keep-in-place.ts: the control that the last key was pressed on, while it has the focus and is on the screen): its ring
// stays in view, and the Ranges that it brings come above it (Show later) or under it (Show earlier). After Show earlier,
// Tab goes on to the first Range that it brought with no scroll, and the press that brings the first Range leaves that
// Range's label where the button was. A press of the mouse keeps what it kept before: the Range being read (Show
// earlier), also as the sections of the Ranges it brought are read above it, and the page (Show later).
const ALIGNMENTS_WINDOWS = [
  [1280, 720],
  [390, 844],
] as const;

/** A run whose two subjects have more Ranges than four windows (a repeated unit searched against itself); their number. */
async function manyRanges(page: Page, width: number, height: number): Promise<number> {
  await page.setViewportSize({ width, height });
  await program(page, 'blastn');
  await watchReads(page);
  const repeat = repeats(20, 60);
  await openFiles(page, 'query', [{ name: 'repeat.fna', text: repeat }]);
  const again = Buffer.from(repeat.toString().replace('>repeat', '>again'));
  await openFiles(page, 'subject', [{ name: 'repeats.fna', text: Buffer.concat([repeat, again]) }]);
  await run(page, 1);
  await openRun(page, 1);
  await show(page, 'hits');
  const total = Number(await alignmentsSection(page).getByTestId('hsp-list').getAttribute('data-count'));
  expect(total).toBeGreaterThan(101);
  await expect(rangeBlocks(page)).toHaveCount(26);
  return total;
}
/** The second subject, its last Range chosen in the HSP table: the window of Ranges is at its end. */
async function lastRangeOfSecond(page: Page, total: number): Promise<void> {
  await subjectRows(page).nth(1).click();
  await expect(page.getByTestId('alignments-subject')).toHaveAttribute('data-subject', String(await subjectIndex(subjectRows(page).nth(1))));
  await expect(rangeBlocks(page)).toHaveCount(26);
  await alignmentsSection(page).getByTestId('hsp-sort-rank').click();
  await hspRows(page).first().click();
  await expect(rangeBlocks(page).last()).toHaveAttribute('data-n', String(total));
}
/** Waits until the sections of the Ranges on the screen are read, and no more are asked (settledSections). */
async function readOnScreen(page: Page): Promise<void> {
  await expect
    .poll(() =>
      page.evaluate(() =>
        [...document.querySelectorAll<HTMLElement>('[data-testid="alignments"] [data-testid="range-section"]')]
          .filter((section) => section.getBoundingClientRect().bottom > 0 && section.getBoundingClientRect().top < window.innerHeight)
          .every((section) => section.dataset['state'] !== 'pending'),
      ),
    )
    .toBe(true);
  await settledSections(page);
}
const scrollOf = (page: Page) => page.evaluate(() => window.scrollY);
/**
 * Scrolls `button` into the window until it stays there: the sections that come into view with it are read, and push it
 * down as they come (the Range being read keeps its place).
 */
async function bringIntoView(page: Page, button: Locator): Promise<void> {
  await expect
    .poll(
      async () => {
        await button.scrollIntoViewIfNeeded();
        await readOnScreen(page);
        const box = (await button.boundingBox())!;
        return box.y >= 0 && box.y + box.height <= page.viewportSize()!.height;
      },
      { timeout: 60_000 },
    )
    .toBe(true);
}
/** `now` is where `was` was, within a px. */
const samePlace = (now: number, was: number, what: string) => expect.soft(Math.abs(now - was), `${what}: ${was} then ${now}`).toBeLessThanOrEqual(1);

for (const [width, height] of ALIGNMENTS_WINDOWS) {
  test(`a key press of Show later or Show earlier matches keeps the focused button where it was; after Show earlier, Tab goes on to the first Range it brought, with no scroll (${width}x${height})`, async ({
    page,
  }) => {
    test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine gives a subject at most 2 HSPs: one window of Ranges');
    test.slow();
    const total = await manyRanges(page, width, height);

    // Show later, with Enter: the 25 Ranges come above the button.
    const later = page.getByTestId('alignments-show-later');
    await bringIntoView(page, later);
    await later.focus();
    const laterTop = await topIn(later);
    await page.keyboard.press('Enter');
    await expect(rangeBlocks(page)).toHaveCount(51);
    await readOnScreen(page);
    expect.soft(await focusedInRange(page), 'Show later pressed').toBe('alignments-show-later@');
    samePlace(await topIn(later), laterTop, 'Show later pressed: the button');

    // Show earlier, with Space, from the end of the second subject's Ranges until the first comes: the Ranges come under
    // the button.
    await lastRangeOfSecond(page, total);
    const earlier = page.getByTestId('alignments-show-earlier');
    await bringIntoView(page, earlier);
    await earlier.focus();
    const top = await topIn(earlier);
    const tall = (await earlier.boundingBox())!.height;
    let start = total - 26;
    for (let press = 1; ; press++) {
      await page.keyboard.press('Space');
      if (start <= 25) break;
      start -= 25;
      await expect(rangeBlocks(page).first()).toHaveAttribute('data-n', String(start + 1));
      await readOnScreen(page);
      expect.soft(await focusedInRange(page), `Show earlier pressed ${press}`).toBe('alignments-show-earlier@');
      samePlace(await topIn(earlier), top, `Show earlier pressed ${press}: the button`);
      if (press === 1) {
        const scroll = await scrollOf(page);
        await tabForward(page);
        expect.soft(await focusedInRange(page), 'Tab after Show earlier pressed').toBe(`range-next@${start + 1}`);
        samePlace(await scrollOf(page), scroll, 'Tab after Show earlier pressed: the page');
        await tabBack(page);
        expect(await focusedInRange(page)).toBe('alignments-show-earlier@');
      }
    }
    await expect(earlier).toHaveCount(0);
    await readOnScreen(page);
    expect.soft(await focusedInRange(page), 'Show earlier pressed, the first Range brought').toBe('range-label@1');
    const label = await topIn(rangeBlocks(page).first().getByTestId('range-label'));
    expect.soft(Math.abs(label - top), `the first Range's label (${label}) where the button was (${top})`).toBeLessThanOrEqual(tall);
    const scroll = await scrollOf(page);
    await tabForward(page);
    expect.soft(await focusedInRange(page), 'Tab after Show earlier left').toBe('range-next@1');
    samePlace(await scrollOf(page), scroll, 'Tab after Show earlier left: the page');
  });

  test(`a mouse press of Show later matches leaves the page where it was, and of Show earlier matches the Range being read, as the sections it brought are read too (${width}x${height})`, async ({
    page,
  }) => {
    test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine gives a subject at most 2 HSPs: one window of Ranges');
    test.slow();
    const total = await manyRanges(page, width, height);
    const click = async (button: Locator) => {
      const box = (await button.boundingBox())!;
      await page.mouse.click(box.x + box.width / 2, box.y + box.height / 2);
    };

    const later = page.getByTestId('alignments-show-later');
    await bringIntoView(page, later);
    const scroll = await scrollOf(page);
    await click(later);
    await expect(rangeBlocks(page)).toHaveCount(51);
    await readOnScreen(page);
    samePlace(await scrollOf(page), scroll, 'Show later clicked: the page');

    // The Range being read: the first whose block starts on the screen.
    const rangeRead = () =>
      page.evaluate(() => {
        const block = [...document.querySelectorAll<HTMLElement>('[data-testid="alignments"] section.range-block')].find(
          (b) => b.getBoundingClientRect().top >= 0 && b.getBoundingClientRect().top < window.innerHeight,
        );
        return { n: block!.dataset['n']!, top: block!.getBoundingClientRect().top };
      });
    const topOfRange = (n: string) => topIn(page.getByTestId('alignments').locator(`section.range-block[data-n="${n}"]`));
    await lastRangeOfSecond(page, total);
    const earlier = page.getByTestId('alignments-show-earlier');
    await bringIntoView(page, earlier);
    const read = await rangeRead();
    // The click keeps the Range being read where it was, and so do the sections of the Ranges that it brought onto the
    // screen above it, read as they come (each kept the first of them that started on the screen: the Range being read
    // went 942 px down, out of the view).
    const { hold, release } = await holdReads(page);
    await hold();
    await click(earlier);
    await expect(rangeBlocks(page).first()).toHaveAttribute('data-n', String(total - 26 - 25 + 1));
    await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
    samePlace(await topOfRange(read.n), read.top, `Show earlier clicked: Range ${read.n}`);
    await release();
    await readOnScreen(page);
    samePlace(await topOfRange(read.n), read.top, `Show earlier clicked, the sections it brought read: Range ${read.n}`);
  });
}

test('many queries; view filters change the view, not the search; the notices tell filtered out, no hits and a failed run apart', async ({
  page,
}) => {
  await panelRun(page);
  await expect(page.getByTestId('run-1-option')).toHaveCount(1);
  // The selection is read in the Alignments; "Results for", "Filter Results" and the notices are above the tabs.
  await show(page, 'hits');
  const detail = page.getByTestId('hsp-detail');

  // A query without hits: NCBI's words; the tabs stay.
  await page.getByTestId('query-row-3').click();
  await expect(page.getByTestId('query-row-3')).toContainText('no hits');
  await expect(page.locator('[data-testid="results-notice"][data-kind="no-hits"]')).toHaveText('No significant similarity found for this query.');
  expect(await noticeKinds(page)).toEqual(['no-hits']);
  await expect(page.getByTestId('alignments')).toHaveCount(0);
  await expect(page.getByTestId(TABS.hits)).toBeVisible();
  // The Dot Plot section is omitted when there are no HSPs.
  await expect(page.getByTestId('results-dotplot')).toHaveCount(0);
  await expect(page.getByTestId('dotplot')).toHaveCount(0);
  await show(page, 'hits');
  await expect(page.getByTestId('subject-table')).toHaveCount(0);
  await show(page, 'hits');
  await expect(page.getByTestId('graphic-summary')).toHaveCount(0);
  await show(page, 'hits');

  // The query picker draws only the rows in view, and finds a query by its ID.
  const list = page.getByTestId('query-list');
  await expect(list).toHaveAttribute('data-count', '150');
  await expect(page.getByTestId('query-count')).toHaveText('150 of 150 queries');
  const drawn = await page.locator('[data-testid^="query-row-"]').count();
  expect(drawn).toBeGreaterThan(5);
  expect(drawn).toBeLessThan(40);
  await list.evaluate((element) => (element.scrollTop = element.scrollHeight));
  await expect(page.getByTestId('query-row-149')).toBeVisible();
  await expect(page.getByTestId('query-row-0')).toHaveCount(0);
  // The selected query (#4) stays drawn out of view: the list's Tab stop (WA2-AX-01).
  await expect(page.getByTestId('query-row-3')).toBeAttached();
  await expect(page.getByTestId('query-row-3')).not.toBeInViewport();
  // The selected query (#4, no hits) leaves the list: the first query listed is selected.
  await page.getByTestId('filter-hits-only').check();
  await expect(page.getByTestId('query-count')).toHaveText('113 of 150 queries');
  await expect(page.getByTestId('query-row-0')).toHaveAttribute('aria-pressed', 'true');
  await expect(detail).toHaveAttribute('data-hsp', /^0:/);
  expect(await noticeKinds(page)).not.toContain('no-hits');
  await page.getByTestId('filter-hits-only').uncheck();
  await page.getByTestId('query-filter').fill('rec137');
  await expect(page.getByTestId('query-count')).toHaveText('1 of 150 queries');
  await expect(page.locator('[data-testid^="query-row-"]')).toHaveCount(1);
  await page.getByTestId('query-row-136').click();
  await expect(page.getByTestId('query-row-136')).toHaveAttribute('aria-pressed', 'true');
  await expect(detail).toHaveAttribute('data-hsp', /^136:/);
  await page.getByTestId('query-filter').fill('');
  await expect(page.getByTestId('query-count')).toHaveText('150 of 150 queries');
  await list.evaluate((element) => (element.scrollTop = 0));
  await page.getByTestId('query-row-0').click();
  await expect(page.getByTestId('query-row-0')).toHaveAttribute('aria-pressed', 'true');

  // A subject filter that matches nothing: every HSP of the query is hidden, and one click clears it.
  await show(page, 'hits');
  const [, subjects, hsps] = /([\d,]+) subjects?, ([\d,]+) HSPs?/.exec(await text(page.getByTestId('query-row-0')))!;
  await page.getByTestId('filter-subject').fill('no-such-subject');
  await page.getByTestId('filter-apply').click();
  const filteredOut = page.locator('[data-testid="results-notice"][data-kind="filtered-out"]');
  await expect(filteredOut).toContainText(
    `No HSPs of this query match the view filters (${plural(Number(hsps), 'HSP')} on ${plural(Number(subjects), 'subject')} hidden).`,
  );
  expect(await noticeKinds(page)).toEqual(['filtered-out']);
  await expect(page.getByTestId('subject-table')).toHaveCount(0);
  await expect(page.getByTestId('results-dotplot')).toHaveCount(0);
  await expect(page.getByTestId('hsp-table')).toHaveCount(0);
  await show(page, 'hits');
  await page.getByTestId('results-notice-clear').click();
  await expect(filteredOut).toHaveCount(0);
  await expect(page.getByTestId('filter-subject')).toHaveValue('');
  await expect(subjectRows(page)).toHaveCount(Number(subjects));

  // A filter that hides some HSPs: s1 only.
  await page.getByTestId('filter-subject').fill('s1');
  await page.getByTestId('filter-subject').press('Enter');
  await expect(subjectRows(page)).toHaveCount(1);
  await expect(subjectRows(page).locator('[data-field="sseqid"]')).toHaveText('s1');
  const kept = await matches(page);
  await expect(page.locator('[data-testid="results-notice"][data-kind="filtered-some"]')).toContainText(
    `The view filters hide ${plural(Number(hsps) - kept, 'HSP')} and ${plural(Number(subjects) - 1, 'subject')} of this query.`,
  );
  // The boxes show the filters in force when the results tab is shown again (the form is drawn
  // again), and applying one box keeps the others.
  await page.getByTestId('filter-bits').fill('5000');
  await page.getByTestId('filter-apply').click();
  await expect(filteredOut).toHaveCount(1);
  await page.getByTestId('tab-search').click();
  await page.getByTestId('tab-results').click();
  await expect(page.getByTestId('filter-bits')).toHaveValue('5000');
  await expect(page.getByTestId('filter-subject')).toHaveValue('s1');
  await page.getByTestId('filter-subject').press('Enter');
  await expect(filteredOut).toHaveCount(1);
  await page.getByTestId('filter-bits').fill('');
  await page.getByTestId('filter-apply').click();
  await expect(subjectRows(page)).toHaveCount(1);
  await expect(filteredOut).toHaveCount(0);
  // A value that is not a number is not applied.
  await page.getByTestId('filter-evalue').fill('abc');
  await page.getByTestId('filter-apply').click();
  await expect(page.getByTestId('filter-problem')).toHaveText('E value must be a number, such as 1e-5 or 50.');
  await page.getByTestId('filter-clear').click();
  await expect(page.getByTestId('filter-problem')).toHaveCount(0);
  await expect(subjectRows(page)).toHaveCount(Number(subjects));
  expect(await noticeKinds(page)).toEqual([]);
  // Leaving a box applies nothing: the boxes apply on Filter, Enter and Reset only. Reset from a
  // box that holds a value that is not a number draws no message, not even for a moment.
  await page.getByTestId('filter-evalue').fill('abc');
  await page.getByTestId('filter-evalue').press('Tab');
  await expect(page.getByTestId('filter-evalue')).not.toBeFocused();
  await expect(page.getByTestId('filter-problem')).toHaveCount(0);
  await expect(subjectRows(page)).toHaveCount(Number(subjects));
  await page.evaluate(() => {
    const seen = window as unknown as { filterProblems: number };
    seen.filterProblems = 0;
    new MutationObserver((records) => {
      for (const record of records) {
        for (const node of record.addedNodes) {
          if (node instanceof Element && (node.matches('[data-testid="filter-problem"]') || node.querySelector('[data-testid="filter-problem"]'))) {
            seen.filterProblems += 1;
          }
        }
      }
    }).observe(document.body, { subtree: true, childList: true });
  });
  await page.getByTestId('filter-evalue').fill('xyz');
  await page.getByTestId('filter-clear').click();
  await expect(page.getByTestId('filter-evalue')).toHaveValue('');
  expect(await page.evaluate(() => (window as unknown as { filterProblems: number }).filterProblems)).toBe(0);
  // Text typed and not applied stays in its box while another filter changes ("With hits only",
  // the query filter), and Filter or Enter applies it.
  await page.getByTestId('filter-subject').fill('s1');
  await page.getByTestId('filter-evalue').fill('1000');
  await page.getByTestId('filter-hits-only').check();
  await expect(page.getByTestId('query-count')).toHaveText('113 of 150 queries');
  await expect(page.getByTestId('filter-subject')).toHaveValue('s1');
  await expect(page.getByTestId('filter-evalue')).toHaveValue('1000');
  await expect(subjectRows(page)).toHaveCount(Number(subjects));
  await page.getByTestId('filter-apply').click();
  await expect(subjectRows(page)).toHaveCount(1);
  await expect(subjectRows(page).locator('[data-field="sseqid"]')).toHaveText('s1');
  await expect(page.getByTestId('filter-hits-only')).toBeChecked();
  await page.getByTestId('filter-bits').fill('5000');
  await page.getByTestId('query-filter').fill('rec1');
  await expect(page.getByTestId('query-count')).toHaveText(/^\d+ of 150 queries$/);
  await expect(page.getByTestId('filter-bits')).toHaveValue('5000');
  await expect(page.getByTestId('filter-subject')).toHaveValue('s1');
  await expect(subjectRows(page)).toHaveCount(1);
  await page.getByTestId('filter-bits').press('Enter');
  await expect(filteredOut).toHaveCount(1);
  await page.getByTestId('filter-clear').click();
  await page.getByTestId('filter-hits-only').uncheck();
  await page.getByTestId('query-filter').fill('');
  await expect(page.getByTestId('query-count')).toHaveText('150 of 150 queries');
  await expect(page.getByTestId('query-row-0')).toHaveAttribute('aria-pressed', 'true');
  await expect(subjectRows(page)).toHaveCount(Number(subjects));
  expect(await noticeKinds(page)).toEqual([]);
  // "Clear the filters" of the notice empties every box, also of text typed and not applied yet,
  // and of a value that is not a number with its message: a later Filter applies none of it.
  await page.getByTestId('filter-bits').fill('5000');
  await page.getByTestId('filter-apply').click();
  await expect(filteredOut).toHaveCount(1);
  await page.getByTestId('filter-subject').fill('s2');
  await page.getByTestId('results-notice-clear').click();
  await expect(filteredOut).toHaveCount(0);
  await expect(page.getByTestId('filter-evalue')).toHaveValue('');
  await expect(page.getByTestId('filter-bits')).toHaveValue('');
  await expect(page.getByTestId('filter-subject')).toHaveValue('');
  await page.getByTestId('filter-bits').fill('5000');
  await page.getByTestId('filter-apply').click();
  await expect(filteredOut).toHaveCount(1);
  await page.getByTestId('filter-subject').fill('s2');
  await page.getByTestId('filter-evalue').fill('abc');
  await page.getByTestId('filter-apply').click();
  await expect(page.getByTestId('filter-problem')).toHaveText('E value must be a number, such as 1e-5 or 50.');
  await expect(filteredOut).toHaveCount(1);
  await page.getByTestId('results-notice-clear').click();
  await expect(filteredOut).toHaveCount(0);
  await expect(page.getByTestId('filter-problem')).toHaveCount(0);
  await expect(page.getByTestId('filter-evalue')).toHaveValue('');
  await expect(page.getByTestId('filter-bits')).toHaveValue('');
  await expect(page.getByTestId('filter-subject')).toHaveValue('');
  await page.getByTestId('filter-apply').click();
  await expect(subjectRows(page)).toHaveCount(Number(subjects));
  expect(await noticeKinds(page)).toEqual([]);
  // None of this was a search.
  await expect(page.getByTestId('results-run').locator('option:not([disabled])')).toHaveCount(1);
  await expect(page.getByTestId('run-1-option')).toHaveAttribute('data-status', 'completed');

  if (BUILD_HAS_ENGINE) {
    // A run that fails: a TBLASTX subject record without residues. `register` and `validate`
    // accept it (the engine registers every record the reader returns), and the run ends with
    // `LOSAT engine error: The average subject length is too short`, as the CLI does
    // (screens.spec.ts has the same input).
    const sequence = dna(7, 300);
    // A view filter of run 1 is not carried to the next run that opens.
    await page.getByTestId('filter-subject').fill('s1');
    await page.getByTestId('filter-subject').press('Enter');
    await expect(subjectRows(page)).toHaveCount(1);
    await page.getByTestId('tab-search').click();
    await program(page, 'tblastx');
    await paste(page, 'query', `>q1\n${sequence}\n`);
    await paste(page, 'subject', '>s1 alpha\n');
    await submit(page);
    await waitStatus(page, 2, 'failed');
    await page.getByTestId('tab-results').click();
    const select = page.getByTestId('results-run');
    await select.selectOption({ label: 'Run 2 · TBLASTX · pasted text vs pasted text (failed)' });
    const status = page.getByTestId('results-status');
    await expect(status).toHaveAttribute('data-run-status', 'failed');
    await expect(status).toHaveAttribute('data-phase', 'unavailable');
    await expect(status).toContainText('Run 2 failed: ');
    await expect(status).toContainText('It keeps the outputs written before the error.');
    // The header block still says which run this is.
    await expect(page.getByTestId('results-program')).toHaveText('TBLASTX');
    await expect(page.getByTestId('results-download-all')).toHaveCount(0);
    await expect(page.getByTestId('results-hits')).toHaveCount(0);
    await expect(page.getByTestId('results-notice')).toHaveCount(0);
    const run1 = await select.locator('option', { hasText: /^Run 1 · / }).getAttribute('value');
    await select.selectOption(run1!);
    await expect(page.getByTestId('filter-subject')).toHaveValue('');
    await expect(subjectRows(page)).toHaveCount(Number(subjects));
    expect(await noticeKinds(page)).toEqual([]);
  }
});

// --- the dot plot ------------------------------------------------------------------------------

/**
 * Counts the canvas's pixels of an HSP colour of blast2dotplot.py (#1f77b4 forward, #ff7f0e
 * reverse) at any of its opacities over the white plot (1, 0.8, 0.6, 0.4).
 */
function colouredPixels(canvas: Locator): Promise<number> {
  return canvas.evaluate((element) => {
    const c = element as HTMLCanvasElement;
    const { data } = c.getContext('2d')!.getImageData(0, 0, c.width, c.height);
    const colours = [
      [31, 119, 180],
      [255, 127, 14],
    ];
    const tints = colours.flatMap((rgb) => [1, 0.8, 0.6, 0.4].map((alpha) => rgb.map((v) => Math.round(255 - alpha * (255 - v)))));
    let n = 0;
    for (let i = 0; i < data.length; i += 4) {
      const [r, g, b] = [data[i]!, data[i + 1]!, data[i + 2]!];
      if (tints.some(([tr, tg, tb]) => Math.abs(r - tr!) + Math.abs(g - tg!) + Math.abs(b - tb!) < 30)) n++;
    }
    return n;
  });
}

test('the dot plot: the HSPs of the pair on a canvas; zoom; choosing an HSP on it or in the list; its popup', async ({ page }) => {
  // q2 is A, which the subject holds twice: two HSPs far apart (the FakeEngine also writes
  // two HSPs for its second query).
  await program(page, 'blastn');
  await paste(page, 'query', `>q1\n${dna(21, 20)}\n>q2\n${A}\n`);
  await paste(page, 'subject', `>s1\n${A}${dna(12, 60)}${A}\n`);
  await run(page, 1);
  await openRun(page, 1);
  const rows = outfmt6Rows((await readOutputs(page, 1)).text[6]);
  await page.getByTestId('query-row-1').click();
  // The HSPs of the pair are the rows of the Alignments' HSP table, above the Ranges and the plot.
  await show(page, 'dotplot');
  await expect(hspRows(page)).toHaveCount(2);
  const [firstId, secondId] = [await hspId(hspRows(page).nth(0)), await hspId(hspRows(page).nth(1))];
  const canvas = page.getByTestId('dotplot-canvas');
  await expect(canvas).toHaveAttribute('data-segments', '2');
  await expect(canvas).toHaveAttribute('data-selected', firstId);
  const full = '0,60,0,180';
  await expect(canvas).toHaveAttribute('data-view', full);

  // The canvas is drawn (in an animation frame, after the attributes): pixels of the HSPs' colours.
  await expect.poll(() => colouredPixels(canvas)).toBeGreaterThan(20);

  // Zoom in, in again, out, and back to the whole sequences.
  const span = async () => {
    const [x0, x1, y0, y1] = (await canvas.getAttribute('data-view'))!.split(',').map(Number);
    return { x: x1! - x0!, y: y1! - y0! };
  };
  await page.getByTestId('dotplot-zoom-in').click();
  await expect(canvas).not.toHaveAttribute('data-view', full);
  const once = await span();
  expect(once.x).toBeLessThan(60);
  // Both axes keep the same scale.
  expect(once.y / once.x).toBeCloseTo(3, 5);
  await page.getByTestId('dotplot-zoom-in').click();
  await expect.poll(async () => (await span()).x).toBeLessThan(once.x);
  const twice = await span();
  await page.getByTestId('dotplot-zoom-out').click();
  await expect.poll(async () => (await span()).x).toBeGreaterThan(twice.x);
  await page.getByTestId('dotplot-reset').click();
  await expect(canvas).toHaveAttribute('data-view', full);

  // The mouse wheel zooms only with Ctrl or ⌘ held; otherwise the page scrolls, as it does on a
  // phone over the plot (S13 screen review L4).
  const wheel = (keys: { ctrlKey?: boolean; metaKey?: boolean }) =>
    canvas.evaluate((element, held: { ctrlKey?: boolean; metaKey?: boolean }) => {
      const event = new WheelEvent('wheel', { deltaY: -100, bubbles: true, cancelable: true, ...held });
      element.dispatchEvent(event);
      return event.defaultPrevented;
    }, keys);
  expect(await wheel({})).toBe(false);
  await expect(canvas).toHaveAttribute('data-view', full);
  for (const modifier of [{ ctrlKey: true }, { metaKey: true }]) {
    expect(await wheel(modifier)).toBe(true);
    await expect(canvas).not.toHaveAttribute('data-view', full);
    await page.getByTestId('dotplot-reset').click();
    await expect(canvas).toHaveAttribute('data-view', full);
  }
  // Screen readers: the plot is an application (they pass its keys to it, as for the Graphic
  // Summary), whose name gives the keys.
  await expect(
    page.getByRole('application', {
      name: /^Dot plot of 2 HSPs\. .*Ctrl or ⌘ and the mouse wheel.* n and p to select the next or previous HSP; Enter to show the selected HSP, and Escape to close it\.$/,
    }),
  ).toHaveAttribute('data-testid', 'dotplot-canvas');
  await expect(canvas).toHaveCSS('touch-action', 'pan-y pinch-zoom');
  await expect(page.getByTestId('dotplot-legend-selected')).toBeVisible();

  // An HSP chosen in the Alignments' list is selected on the plot; "Zoom to HSP" frames it, from a
  // view zoomed in away from it (with the same scale on both axes, the frame of an HSP that spans
  // the whole query is the whole plot).
  await hspRows(page).nth(1).click();
  await expect(canvas).toHaveAttribute('data-selected', secondId);
  const [qStart, qEnd] = (await text(hspRows(page).nth(1).locator('[data-field="query"]'))).split('–').map(Number);
  const [sStart, sEnd] = (await text(hspRows(page).nth(1).locator('[data-field="subject"]'))).split('–').map(Number);
  await page.getByTestId('dotplot-zoom-in').click();
  await page.getByTestId('dotplot-zoom-in').click();
  await expect.poll(async () => (await span()).x).toBeLessThan(30);
  await page.getByTestId('dotplot-zoom-hsp').click();
  const frames = async () => {
    const [x0, x1, y0, y1] = (await canvas.getAttribute('data-view'))!.split(',').map(Number);
    return (
      x0! <= Math.min(qStart!, qEnd!) && x1! >= Math.max(qStart!, qEnd!) && y0! <= Math.min(sStart!, sEnd!) && y1! >= Math.max(sStart!, sEnd!)
    );
  };
  await expect.poll(frames).toBe(true);
  await page.getByTestId('dotplot-reset').click();

  // A click on the other HSP's line selects it, in the plot and in the list, and opens its popup:
  // the values of its outfmt 6 row as written.
  const targets = JSON.parse((await canvas.getAttribute('data-targets'))!) as { hsp: string; x: number; y: number }[];
  const target = targets.find((t) => t.hsp === firstId)!;
  await canvas.click({ position: { x: target.x, y: target.y } });
  await expect(canvas).toHaveAttribute('data-selected', firstId);
  await expect(hspRows(page).nth(0)).toHaveAttribute('aria-selected', 'true');
  await expect(hspRows(page).nth(1)).toHaveAttribute('aria-selected', 'false');
  const firstQuery = await text(hspRows(page).nth(0).locator('[data-field="query"]'));
  await expect(page.getByTestId('dotplot-selected')).toContainText(`query ${firstQuery} nt`);
  const popup = page.getByTestId('dotplot-popup');
  await expect(popup).toHaveAttribute('data-hsp', firstId);
  // Right of the plot, which is narrow (the query is a third of the subject): it covers no part of
  // the plot, so every line can still be clicked (WA-RS-02).
  await expect(popup).toHaveAttribute('data-place', 'right');
  await expect.poll(() => coversPlot(popup, canvas)).toBe(false);
  const fields = rows.filter((row) => row[0] === 'q2')[Number(firstId.split(':')[1])]!;
  const value = (name: string) => popup.locator(`dd[data-field="${name}"]`);
  await expect(value('bitscore')).toHaveText(fields[11]!);
  await expect(value('evalue')).toHaveText(fields[10]!);
  await expect(value('pident')).toHaveText(fields[2]!);
  await expect(value('query')).toHaveText(`${fields[6]}–${fields[7]} nt`);
  await expect(value('subject')).toHaveText(`${fields[8]}–${fields[9]} nt`);
  // Every HSP's alignment is on the screen: the details have no outfmt 0 field (line WPUB's DECISIONS 66, Owner
  // 2026-12-22).
  await expect(value('outfmt0')).toHaveCount(0);
  // Escape closes it, and the focus is on the plot.
  await page.keyboard.press('Escape');
  await expect(popup).toHaveCount(0);
  await expect(canvas).toBeFocused();
  // The keyboard: n selects the next HSP; Enter opens its popup, with the focus in it; Escape
  // closes it and gives the focus back to the plot.
  await page.keyboard.press('n');
  await expect(canvas).toHaveAttribute('data-selected', secondId);
  await expect(hspRows(page).nth(1)).toHaveAttribute('aria-selected', 'true');
  await page.keyboard.press('Enter');
  await expect(popup).toHaveAttribute('data-hsp', secondId);
  await expect(popup).toBeFocused();
  await expect.poll(() => coversPlot(popup, canvas)).toBe(false);
  await expect(page.getByRole('dialog', { name: `HSP ${Number(secondId.split(':')[1]) + 1}` })).toHaveAttribute('data-testid', 'dotplot-popup');
  await page.keyboard.press('Escape');
  await expect(popup).toHaveCount(0);
  await expect(canvas).toBeFocused();
  // Reached with Tab, the plot opens the popup with Enter, and the popup shows its focus in every
  // browser (W4b screen review L11: Firefox showed none).
  await page.getByTestId('dotplot-reset').focus();
  await tabForward(page);
  await expect(canvas).toBeFocused();
  await page.keyboard.press('Enter');
  await expect(popup).toBeFocused();
  await expect(popup).toHaveCSS('outline-style', 'solid');
  await expect(popup).toHaveCSS('outline-width', '2px');
  // "Show alignment": the Alignments, with the HSP's Range in view and the focus on its label.
  await popup.getByTestId('dotplot-popup-alignment').click();
  await expect(page.getByTestId(TABS.hits)).toHaveAttribute('aria-selected', 'true');
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-hsp', secondId);
  const range = page.getByTestId(`range-${secondId.replace(':', '-')}`);
  await expect(range.getByTestId('range-label')).toBeFocused();
  await expect(range).toBeInViewport();
});

// --- the phone size (S13 screen review) ------------------------------------------------------------


/** Whether the popup's box overlaps the canvas's on the page. */
async function coversPlot(popup: Locator, canvas: Locator): Promise<boolean> {
  const [at, plot] = [(await popup.boundingBox())!, (await canvas.boundingBox())!];
  return at.x < plot.x + plot.width && at.x + at.width > plot.x && at.y < plot.y + plot.height && at.y + at.height > plot.y;
}

/** The distance from a point to a line from (ax, ay) to (bx, by). */
function distanceToLine(x: number, y: number, [ax, ay, bx, by]: readonly number[]): number {
  const [dx, dy] = [bx! - ax!, by! - ay!];
  const t = dx === 0 && dy === 0 ? 0 : Math.max(0, Math.min(1, ((x - ax!) * dx + (y - ay!) * dy) / (dx * dx + dy * dy)));
  return Math.hypot(x - (ax! + t * dx), y - (ay! + t * dy));
}

test('the dot plot: the HSP popup is outside the plot, so a click on any line selects it while the popup is open', async ({ page }) => {
  // One record of six copies of a unit against itself: a diagonal for each offset between the
  // copies, over the whole plot (the FakeEngine writes one HSP).
  const record = repeats(300, 6).toString();
  await program(page, 'blastn');
  await paste(page, 'query', record);
  await paste(page, 'subject', record);
  await run(page, 1);
  await openRun(page, 1);
  await show(page, 'dotplot');
  const canvas = page.getByTestId('dotplot-canvas');
  const popup = page.getByTestId('dotplot-popup');
  const targets = JSON.parse((await canvas.getAttribute('data-targets'))!) as { hsp: string; x: number; y: number; ends: number[] }[];
  expect(targets.length).toBeGreaterThan(BUILD_HAS_ENGINE ? 6 : 0);
  // The midpoints that no other line passes near, so that a click there picks that line.
  const clear = targets.filter((t) => targets.every((other) => other === t || distanceToLine(t.x, t.y, other.ends) > 12));
  expect(clear.length).toBeGreaterThan(BUILD_HAS_ENGINE ? 4 : 0);
  for (const target of [...clear, ...clear.slice().reverse()]) {
    // The point in view, clicked where it is on the screen: on whatever is drawn there.
    await canvas.evaluate((element, y) => window.scrollBy(0, element.getBoundingClientRect().top + y - window.innerHeight / 2), target.y);
    const plot = (await canvas.boundingBox())!;
    await page.mouse.click(plot.x + target.x, plot.y + target.y);
    // The frame that the click asked for places the popup and scrolls it into view: it comes no later
    // than a frame asked for after the click.
    await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
    await expect(canvas).toHaveAttribute('data-selected', target.hsp);
    await expect(popup).toHaveAttribute('data-hsp', target.hsp);
    await expect(page.getByTestId(TABS.hits)).toHaveAttribute('aria-selected', 'true');
    await expect.poll(() => coversPlot(popup, canvas), `the popup of ${target.hsp} covers the plot`).toBe(false);
  }
  await expectNoSideScroll(page, 'dot plot popup');
});

test('the dot plot: the section shows its plot only as it comes near the window, never from a scroll while Outputs or Run details shows', async ({ page }) => {
  // A short window: the section starts past its reach when the results open.
  await page.setViewportSize({ width: 1280, height: 400 });
  const record = repeats(300, 6).toString();
  await program(page, 'blastn');
  await paste(page, 'query', record);
  await paste(page, 'subject', record);
  await run(page, 1);
  await openRun(page, 1);
  const section = page.getByTestId('results-dotplot');
  await expect(section).toBeAttached();
  // Two frames: the observer has seen the section, more than its 300 px below the window, so the
  // plot is not there because the section is far, not because the observer has yet to run.
  await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
  expect(await section.evaluate((element) => element.getBoundingClientRect().top - window.innerHeight)).toBeGreaterThan(300);
  await expect(section.getByTestId('dotplot')).toHaveCount(0);
  for (const tab of ['outputs', 'details'] as const) {
    await show(page, tab);
    // The window scrolled to its end, and a scroll event whatever the page's height: the hidden section is at the
    // window's top by its box.
    await page.evaluate(() => {
      window.scrollTo(0, document.documentElement.scrollHeight);
      window.dispatchEvent(new Event('scroll'));
    });
    await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
    await expect(section.getByTestId('dotplot')).toHaveCount(0);
  }
  // Back on Hits, the window at its top: the section is far again, and the plot is not there.
  await show(page, 'hits');
  await page.evaluate(() => window.scrollTo(0, 0));
  await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
  await expect(section.getByTestId('dotplot')).toHaveCount(0);
  // The section scrolled to: the scroll event runs in the frame that shows the scroll, before that frame's animation
  // frames, and mounts the plot, which draws its first frame in that frame. The observer alone reports in a task
  // after the frame, so the plot is not drawn by the next animation frame. No time is read: only the order of frames.
  const drawn = await section.evaluate(
    (element) =>
      new Promise<string | null>((resolve) => {
        window.scrollBy(0, element.getBoundingClientRect().top);
        requestAnimationFrame(() =>
          resolve(element.querySelector<HTMLElement>('[data-testid="dotplot-canvas"]')?.dataset['drawn'] ?? null),
        );
      }),
  );
  expect(drawn ?? 'no canvas', 'the plot is drawn in the frame of the scroll that brought the section near').toMatch(/^[1-9]/);
  // And it stays: the section in view, the plot there, drawn.
  await expect(section.getByTestId('dotplot-canvas')).toHaveAttribute('data-drawn', /^[1-9]/);
});

// macOS's Chromium in CI (run 52735280205) was at the page's end, pressed "Test this browser" and had its heading in the
// window before the frame that shows the scroll there; that frame's scroll event then brought the plot above it, about
// 500 px taller than its place, and the heading left the window. Here one task does the three, so no frame comes between.
// In a window of 720 px the section's heading is above the window then; in a taller one (showHeadingAtEnd) it is in the
// window, and the focus alone tells where the reader is.
for (const above of [true, false]) {
  test(`the dot plot: what is read below the section stays in its place as the plot comes, the section's heading ${above ? 'above' : 'in'} the window`, async ({ page }) => {
    await page.setViewportSize({ width: 1280, height: 720 });
    // The panel's code is loaded: the panel opens again within the task of its press.
    await page.getByTestId('self-test').click();
    const heading = page.getByTestId('self-test-panel').getByRole('heading');
    await expect(heading).toBeInViewport({ ratio: 1 });
    await page.getByTestId('self-test-close').click();
    await openRepeats(page);
    const section = page.getByTestId('results-dotplot');
    await expect(section).toBeAttached();
    if (!above) await showHeadingAtEnd(page, section);
    const before = await section.evaluate(async (element) => {
      const button = document.querySelector<HTMLElement>('[data-testid="self-test"]')!;
      window.scrollTo(0, document.documentElement.scrollHeight);
      button.focus({ preventScroll: true });
      button.click();
      const title = document.querySelector('[data-testid="self-test-panel"] h2')!;
      for (let turn = 0; turn < 100 && document.activeElement !== title; turn++) await Promise.resolve();
      return {
        plot: element.querySelector('[data-testid="dotplot"]') !== null,
        focused: document.activeElement === title,
        above: element.querySelector('h3')!.getBoundingClientRect().bottom <= 0,
        top: title.getBoundingClientRect().top,
      };
    });
    expect(before, 'the panel is open, and the plot has yet to come').toMatchObject({ plot: false, focused: true, above });
    await expect(section.getByTestId('dotplot-canvas')).toHaveAttribute('data-drawn', /^[1-9]/);
    await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
    await expect(heading).toBeFocused();
    await expect(heading).toBeInViewport({ ratio: 1 });
    expect(Math.abs((await topIn(heading)) - before.top), 'the heading moved').toBeLessThanOrEqual(1);
  });
}

// The same scroll to the page's end with no focus below the section: the section's heading tells where the reader is.
for (const { above, reads, stays } of [
  { above: true, reads: 'the footer, with no focus and the section\'s heading above the window', stays: 'self-test' },
  { above: false, reads: 'the section, with its heading in the window and the focus above it', stays: 'results-dotplot' },
]) {
  test(`the dot plot: as it comes, the page stays where the reader reads ${reads}`, async ({ page }) => {
    await page.setViewportSize({ width: 1280, height: 720 });
    // One HSP, so one Range, and it is read: a Range read near the window's top while the plot comes keeps its own top, and
    // moves the section below it.
    const record = `>r\n${dna(51, 1800)}\n`;
    await program(page, 'blastn');
    await paste(page, 'query', record);
    await paste(page, 'subject', record);
    await run(page, 1);
    await openRun(page, 1);
    await expect(rangeBlocks(page)).toHaveCount(1);
    await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-state', 'ready');
    const section = page.getByTestId('results-dotplot');
    await expect(section).toBeAttached();
    if (!above) await showHeadingAtEnd(page, section);
    const before = await section.evaluate(
      (element, { above, stays, tab }) => {
        const top = (testid: string) => document.querySelector(`[data-testid="${testid}"]`)!.getBoundingClientRect().top;
        window.scrollTo(0, document.documentElement.scrollHeight);
        (document.activeElement as HTMLElement).blur();
        if (!above) document.querySelector<HTMLElement>(`[data-testid="${tab}"]`)!.focus({ preventScroll: true });
        return {
          plot: element.querySelector('[data-testid="dotplot"]') !== null,
          above: element.querySelector('h3')!.getBoundingClientRect().bottom <= 0,
          focusAbove: document.activeElement!.getBoundingClientRect().top < 0,
          height: element.getBoundingClientRect().height,
          top: top(stays),
        };
      },
      { above, stays, tab: TABS.hits },
    );
    expect(before, 'the plot has yet to come').toMatchObject({ plot: false, above, focusAbove: true });
    await expect(section.getByTestId('dotplot-canvas')).toHaveAttribute('data-drawn', /^[1-9]/);
    await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
    expect((await section.boundingBox())!.height, 'the plot is taller than its place').toBeGreaterThan(before.height + 100);
    expect(Math.abs((await topIn(page.getByTestId(stays))) - before.top), 'what is read moved').toBeLessThanOrEqual(1);
  });
}

test('the dot plot: made again while Outputs shows, as another query is chosen there, it is drawn at its stage width on Hits', async ({ page }) => {
  // Narrower than the plot's largest side: the plot's size follows the width of its stage.
  await page.setViewportSize({ width: 900, height: 720 });
  const record = repeats(300, 6).toString();
  const sequence = record.slice(record.indexOf('\n') + 1);
  // Queries 1 to 3 are the record, with hits; query 4 is unrelated, with none (as the FakeEngine leaves every fourth
  // query).
  await program(page, 'blastn');
  await paste(page, 'query', `${[1, 2, 3].map((n) => `>q${n}\n${sequence}`).join('')}>q4\n${dna(51, 1800)}\n`);
  await paste(page, 'subject', record);
  await run(page, 1);
  await openRun(page, 1);
  await show(page, 'dotplot');
  const section = page.getByTestId('results-dotplot');
  const canvas = section.getByTestId('dotplot-canvas');
  const ruler = section.locator('.plot-ruler');
  const width = (locator: Locator) => locator.evaluate((element) => element.getBoundingClientRect().width);
  await expect(canvas).toHaveAttribute('data-drawn', /^[1-9]/);
  const plot = (await canvas.getAttribute('data-plot'))!;
  // While Outputs shows, the query without hits takes the section away and the first query makes it again: its plot
  // is made in the hidden Hits, where its stage has no width.
  await show(page, 'outputs');
  await page.getByTestId('query-row-3').click();
  await expect(page.getByTestId('query-row-3')).toHaveAttribute('aria-pressed', 'true');
  await expect(section).toHaveCount(0);
  await page.getByTestId('query-row-0').click();
  await expect(page.getByTestId('query-row-0')).toHaveAttribute('aria-pressed', 'true');
  await expect(canvas).toBeAttached();
  expect(await width(ruler)).toBe(0);
  // On Hits it is drawn at the width of its stage, the size it had when first shown.
  await show(page, 'dotplot');
  await expect(canvas).toHaveAttribute('data-drawn', /^[1-9]/);
  await expect(canvas).toHaveAttribute('data-plot', plot);
  expect(Math.abs((await width(ruler)) - (await width(canvas)))).toBeLessThanOrEqual(1);
});

// The plot keeps its place while the reader is at it (the pointer over its section, or the focus in it) and it is on
// the screen: what the Alignments above it read or show then (a Range's section, the alignment of the HSP chosen on it,
// a subject's heading) moves nothing under the reader. A jump to the Alignments keeps the Range jumped to instead. The
// reads are held back (holdReads), so that what they bring comes while the reader is there. These need several HSPs.

/** Runs BLASTN of a record of six copies of a unit against `subjects` copies of it (about 11 HSPs each) and opens it. */
async function openRepeats(page: Page, subjects = 1): Promise<void> {
  const record = repeats(300, 6).toString();
  const sequence = record.slice(record.indexOf('\n') + 1);
  await program(page, 'blastn');
  await paste(page, 'query', record);
  await paste(page, 'subject', subjects === 1 ? record : Array.from({ length: subjects }, (_, i) => `>s${i + 1}\n${sequence}`).join(''));
  await run(page, 1);
  await openRun(page, 1);
}

/**
 * Makes the window so tall that the Dot Plot's section, its plot yet to come, starts 200 px below the window's top at the
 * page's end (the panel of "Test this browser" opened there takes about 100 px of them). Measured on the page: what
 * follows the section has another height in each browser.
 */
async function showHeadingAtEnd(page: Page, section: Locator): Promise<void> {
  const toEnd = await section.evaluate(
    (element) => document.documentElement.scrollHeight - window.scrollY - element.getBoundingClientRect().top,
  );
  await page.setViewportSize({ width: 1280, height: Math.ceil(toEnd) + 200 });
}

/** Where an element's top is in the window. */
const topIn = async (locator: Locator): Promise<number> => (await locator.boundingBox())!.y;
/**
 * Where a canvas's top is drawn in the window: at the px nearest its top in the layout, in WebKit too, whose pages here have
 * two device px to a px (a box: drawnBoxTop). A change above the plot by a fraction of a px leaves it up to a px from its
 * place in the layout, drawn where it was (press-hold.ts's scrollToDraw); before, WebKit drew it a px lower, and each
 * change's fraction was added to the last's: 1.25 px down in the layout (dev run 48221752632; review of #2013, 2026-12-09).
 */
const drawnTop = async (locator: Locator): Promise<number> => Math.round(await topIn(locator));
/** Where a box's top is drawn in the window: at the device px nearest its top in the layout. */
const drawnBoxTop = (locator: Locator): Promise<number> =>
  locator.evaluate((element) => Math.round(element.getBoundingClientRect().top * devicePixelRatio) / devicePixelRatio);
/**
 * Scrolls the page so that `locator`'s top is `y` in the window, to a whole px, which every browser draws at the px nearest
 * the layout (Firefox goes to a fraction of a px too, where it drew a canvas a px off).
 */
const scrollTopTo = (locator: Locator, y: number): Promise<void> =>
  locator.evaluate((element, y) => {
    window.scrollTo({ top: Math.round(window.scrollY + element.getBoundingClientRect().top - y), behavior: 'instant' });
  }, y);

test('the dot plot stays under the pointer while a Range above it is read', async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine writes one HSP');
  const reads = await holdReads(page);
  await openRepeats(page);
  await show(page, 'hits');
  const last = rangeBlocks(page).last().getByTestId('range-section');
  await expect(last).toHaveAttribute('data-state', 'pending');
  await reads.hold();
  // The last Range, not read yet, at the window's top, and the plot under it, under the pointer.
  await scrollTopTo(rangeBlocks(page).last(), 20);
  const canvas = page.getByTestId('dotplot-canvas');
  await expect(canvas).toHaveAttribute('data-drawn', /^[1-9]/);
  const plot = (await canvas.boundingBox())!;
  expect(plot.y).toBeLessThan(page.viewportSize()!.height - 80);
  await page.mouse.move(plot.x + plot.width / 2, plot.y + 40);
  await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
  const before = await drawnTop(canvas);
  await expect(last).toHaveAttribute('data-state', 'pending');
  expect(await reads.release()).toBeGreaterThan(0);
  await expect(last).toHaveAttribute('data-state', 'ready');
  await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
  expect(await drawnTop(canvas)).toBe(before);
});

test('the dot plot stays where it is as a subject chosen in it brings its heading and alignment', async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine writes one HSP');
  const reads = await holdReads(page);
  await openRepeats(page, 3);
  await show(page, 'dotplot');
  const canvas = page.getByTestId('dotplot-canvas');
  await expect(canvas).toHaveAttribute('data-drawn', /^[1-9]/);
  await reads.hold();
  await scrollTopTo(canvas, 300);
  const select = page.getByTestId('dotplot-subject');
  const far = (await select.locator('option').last().getAttribute('value'))!;
  await select.focus();
  await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
  const before = await drawnTop(canvas);
  await select.selectOption(far);
  await expect(page.getByTestId('alignments-subject')).toHaveAttribute('data-subject', far);
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-state', 'loading');
  expect(await reads.release()).toBeGreaterThan(0);
  await expect(page.getByTestId('detail-heading')).toBeVisible();
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-state', 'ready');
  await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
  expect(await drawnTop(canvas)).toBe(before);
});

/**
 * The run of "-num_alignments 3" above, its last subject chosen: the third subject's text is blast_formatter's. Its job is
 * held until the returned function lets it go.
 */
async function openHeldText(page: Page): Promise<() => Promise<void>> {
  await page.evaluate(() => {
    const w = window as unknown as { __jobs: (() => void)[] | null };
    w.__jobs = [];
    const post = Worker.prototype.postMessage as (this: Worker, message: unknown, transfer: Transferable[]) => void;
    Worker.prototype.postMessage = function (this: Worker, message: unknown, transfer: Transferable[]) {
      const send = () => post.call(this, message, transfer);
      if (w.__jobs !== null && (message as { method?: unknown } | null)?.method === 'openToolRun') w.__jobs.push(send);
      else send();
    } as typeof Worker.prototype.postMessage;
  });
  await program(page, 'blastn');
  await task(page, 'blastn');
  await openParameters(page);
  await page.getByTestId('param-num_alignments').fill('3');
  await openFiles(page, 'query', [{ name: 'split_q.fna', text: fasta('outfmt0/numdesc_split_q.fna') }]);
  await openFiles(page, 'subject', [{ name: 'split_s.fna', text: fasta('outfmt0/numdesc_split_s.fna') }]);
  await run(page, 1);
  await openRun(page, 1);
  await subjectRows(page).last().click();
  await expect(page.getByTestId('alignments-making')).toBeVisible();
  await expect(page.getByTestId('detail-heading')).toHaveCount(0);
  await expect.poll(() => page.evaluate(() => (window as unknown as { __jobs: unknown[] }).__jobs.length)).toBeGreaterThan(0);
  return () =>
    page.evaluate(() => {
      const w = window as unknown as { __jobs: (() => void)[] | null };
      const jobs = w.__jobs!;
      w.__jobs = null;
      for (const send of jobs) send();
    });
}

// The notice says that the alignments are being made, with a Cancel, which goes as they are there.
for (const [what, testid] of [
  ['the tabs of the results stay', 'results-view-details'],
  ["the Alignments' Next stays", 'alignments-next-subject'],
] as const) {
  test(`${what} under the pointer as the notice above changes`, async ({ page }) => {
    test.skip(!BUILD_HAS_ENGINE, "the FakeEngine's blast_formatter writes no outfmt 0");
    const release = await openHeldText(page);
    // The notice's Cancel on a line of its own, as it is at some widths of the window: that line goes with it.
    await page.getByTestId('made-cancel').evaluate((cancel) => (cancel.style.display = 'block'));
    const button = page.getByTestId(testid);
    await scrollTopTo(button, 300);
    await button.hover();
    await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
    const before = await drawnBoxTop(button);
    const notices = () => page.getByTestId('results-notice').evaluateAll((all) => all.map((one) => one.getBoundingClientRect().height));
    const heights = await notices();
    await release();
    await expect(page.getByTestId('detail-heading')).toBeVisible({ timeout: 60_000 });
    await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-state', 'ready');
    await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
    const after = await drawnBoxTop(button);
    expect(Math.abs(after - before), `the button drawn at ${before} px, then at ${after} px`).toBeLessThanOrEqual(0.5);
    // A notice that got shorter keeps its height until the pointer leaves the buttons; the focus is still in the chosen
    // subject's row.
    expect(await page.evaluate(() => document.activeElement?.closest('[data-testid="subject-list"]') != null), 'the focus is in the Descriptions').toBe(true);
    expect(await notices(), 'the height is kept').toEqual(heights);
    await page.mouse.move(1, 1);
    await expect.poll(notices, 'the notice has another height').not.toEqual(heights);
  });
}

test("the table of the HSPs stays under the pointer as its subject's heading comes above it from the run's archive", async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, "the FakeEngine's blast_formatter writes no outfmt 0");
  const release = await openHeldText(page);
  const rows = page.getByTestId('hsp-list');
  // The table with its heading is what is kept (HspTable.vue). Its rows are at another fraction of a px: a scroll that
  // keeps the table leaves the rows less than a px from where they were.
  const table = page.getByTestId('hsp-table').getByRole('grid');
  await scrollTopTo(rows, 300);
  const box = (await rows.boundingBox())!;
  await page.mouse.move(box.x + box.width / 2, box.y + 10);
  await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
  const before = await drawnBoxTop(table);
  const rowsBefore = await topIn(rows);
  const above = async () => (await rows.boundingBox())!.y - (await page.getByTestId('section-alignments').boundingBox())!.y;
  const height = await above();
  await release();
  await expect(page.getByTestId('detail-heading')).toBeVisible({ timeout: 60_000 });
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-state', 'ready');
  await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
  expect((await above()) - height, 'the heading is higher than the line in its place').toBeGreaterThan(12);
  // Drawn where it was, or at the device px next to it: WebKit scrolls by whole px, so after a change of 43.5 px above the
  // table no scroll draws it closer than half a px. With one device px to a px (Chromium, Firefox) that is where it was.
  const after = await drawnBoxTop(table);
  expect(Math.abs(after - before), `the table drawn at ${before} px, then at ${after} px`).toBeLessThanOrEqual(0.5);
  expect(Math.abs((await topIn(rows)) - rowsBefore)).toBeLessThan(1);
});

test('the dot plot: "Show alignment" while the HSP is read keeps the Range jumped to at the top', async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine writes one HSP');
  const reads = await holdReads(page);
  await openRepeats(page);
  await reads.hold();
  await show(page, 'dotplot');
  const canvas = page.getByTestId('dotplot-canvas');
  await expect(canvas).toHaveAttribute('data-drawn', /^[1-9]/);
  await canvas.focus();
  // p from the first HSP selects the last: its Range is the Alignments' last, just above the plot.
  const first = (await canvas.getAttribute('data-selected'))!;
  await page.keyboard.press('p');
  await expect(canvas).not.toHaveAttribute('data-selected', first);
  const chosen = (await canvas.getAttribute('data-selected'))!;
  await page.keyboard.press('Enter');
  const popup = page.getByTestId('dotplot-popup');
  await expect(popup).toBeFocused();
  await popup.getByTestId('dotplot-popup-alignment').focus();
  await page.keyboard.press('Enter');
  const label = page.getByTestId(`range-${chosen.replace(':', '-')}`).getByTestId('range-label');
  await expect(label).toBeFocused();
  const detail = page.getByTestId('hsp-detail');
  await expect(detail).toHaveAttribute('data-hsp', chosen);
  await expect(detail).toHaveAttribute('data-state', 'loading');
  expect(await reads.release()).toBeGreaterThan(0);
  await expect(detail).toHaveAttribute('data-state', 'ready');
  await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
  const top = await topIn(label);
  expect(top).toBeGreaterThanOrEqual(-1);
  expect(top).toBeLessThanOrEqual(16);
  await expect(label).toBeFocused();
});

test('the dot plot stays where it is as n or p chooses an HSP, whose alignment is read above it', async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine writes one HSP');
  const reads = await holdReads(page);
  await openRepeats(page);
  await reads.hold();
  await show(page, 'dotplot');
  const canvas = page.getByTestId('dotplot-canvas');
  await expect(canvas).toHaveAttribute('data-drawn', /^[1-9]/);
  await scrollTopTo(canvas, 300);
  await canvas.focus();
  const detail = page.getByTestId('hsp-detail');
  await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
  // Where it was drawn before the first key: each key keeps it there. Measured again before each key, a plot that went a
  // px down at each would pass (review r1 of #2013, M2).
  const before = await drawnTop(canvas);
  // p: the last HSP, not read yet; p: the one before it, maybe read with the last's neighbours; n: the last again, read.
  for (const [key, unread] of [['p', true], ['p', false], ['n', false]] as const) {
    await reads.hold();
    const selected = (await canvas.getAttribute('data-selected'))!;
    await page.keyboard.press(key);
    await expect(canvas).not.toHaveAttribute('data-selected', selected);
    const chosen = (await canvas.getAttribute('data-selected'))!;
    await expect(detail).toHaveAttribute('data-hsp', chosen);
    if (unread) await expect(detail).toHaveAttribute('data-state', 'loading');
    await reads.release();
    await expect(detail).toHaveAttribute('data-state', 'ready');
    await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
    expect(await drawnTop(canvas), `${key}: the plot moved`).toBe(before);
  }
});

test('the dot plot: a popup taller than a short plot is under it, and stays there', async ({ page }) => {
  // A wide stage and a plot of a long query against a short subject: room on the right, but the
  // canvas is shorter than the popup.
  await page.setViewportSize({ width: 1800, height: 900 });
  const query = dna(41, 2400);
  await program(page, 'blastn');
  await paste(page, 'query', `>q\n${query}\n`);
  await paste(page, 'subject', `>s\n${query.slice(1000, 1200)}\n`);
  await run(page, 1);
  await openRun(page, 1);
  await show(page, 'dotplot');
  const canvas = page.getByTestId('dotplot-canvas');
  await canvas.focus();
  await page.keyboard.press('Enter');
  const popup = page.getByTestId('dotplot-popup');
  await expect(popup).toHaveAttribute('data-place', 'below');
  // Under the plot for its height: the stage has room on the right.
  const [stage, plot] = [(await page.locator('.plot-stage').boundingBox())!, (await canvas.boundingBox())!];
  expect(stage.width - plot.width).toBeGreaterThan(400);
  expect((await popup.boundingBox())!.height).toBeGreaterThan(plot.height);
  await expect.poll(() => coversPlot(popup, canvas)).toBe(false);
  // Frames later (a scroll bar may have come with it), it is still there.
  await page.waitForTimeout(500);
  await expect(popup).toHaveAttribute('data-place', 'below');
  await expectNoSideScroll(page, 'dot plot popup under a short plot');
});

// The plot follows the window's width without a loop of its resize observer (line WQA's sweep 2, S2-2, 2026-11-20): the
// observer of the plot's stage set the plot's width, and the square plot then changed the stage's height in the same
// frame, so that each change of the width ended with "ResizeObserver loop completed with undelivered notifications." on
// the window (in the three engines; an uncaught page error in WebKit).
test('the dot plot follows changes of the window width without a ResizeObserver loop error', async ({ page }) => {
  const uncaught: string[] = [];
  page.on('pageerror', (error) => uncaught.push(String(error)));
  // A record against itself: a square plot, whose height follows its width.
  await program(page, 'blastn');
  await paste(page, 'query', `>q\n${S1}\n`);
  await paste(page, 'subject', `>s\n${S1}\n`);
  await run(page, 1);
  await openRun(page, 1);
  await show(page, 'dotplot');
  const canvas = page.getByTestId('dotplot-canvas');
  await expect(canvas).toHaveAttribute('data-segments', /^[1-9]/);
  await page.evaluate(() => {
    const errors: string[] = [];
    (window as unknown as { __windowErrors: string[] }).__windowErrors = errors;
    window.addEventListener('error', (event) => errors.push(event.message));
  });
  const sides = new Map<number, string>();
  for (const width of [1024, 320, 1280, 500, 1000, 900, 1100]) {
    await page.setViewportSize({ width, height: 800 });
    // The frame of the new width, and the next.
    await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
    sides.set(width, (await canvas.getAttribute('data-plot'))!);
  }
  expect(await page.evaluate(() => (window as unknown as { __windowErrors: string[] }).__windowErrors)).toEqual([]);
  expect(uncaught).toEqual([]);
  // The plot took each width: narrower at 320 px than at 1280 px, and square.
  const side = (width: number) => sides.get(width)!.split('x').map(Number);
  expect(side(320)[0]).toBeLessThan(side(1280)[0]!);
  for (const [w, h] of [side(320), side(1280)]) expect(w).toBe(h);
});

// Where scroll bars take space (Windows and Linux; Playwright's Chromium hides them unless it starts without
// --hide-scrollbars), the page's width depended on whether it scrolled, and the square plot's height decided that: in a
// window a few pixels taller than the page, the scroll bar went away, the wider plot made the page scroll again, and the
// bar, the plot (563 and 578 px at 700 px) and "ResizeObserver loop completed with undelivered notifications." came back
// every frame (line WQA's sweep 2, S2-2, review M1, 2026-11-20). The page now always keeps the scroll bar (styles.css).
test('the dot plot keeps one size in a window a few pixels taller than the page, where scroll bars take space', async ({
  playwright,
  browserName,
}) => {
  test.skip(browserName !== 'chromium', "the scroll bars of Playwright's Firefox and WebKit take no space");
  // A browser of its own: the launch options are the worker's, and one test cannot change them.
  const browser = await playwright.chromium.launch({ ignoreDefaultArgs: ['--hide-scrollbars'] });
  try {
    const page = await browser.newPage({ baseURL: E2E_ORIGIN, viewport: { width: 700, height: 600 } });
    const uncaught: string[] = [];
    page.on('pageerror', (error) => uncaught.push(String(error)));
    await openSearch(page);
    await program(page, 'blastn');
    await paste(page, 'query', `>q\n${S1}\n`);
    await paste(page, 'subject', `>s\n${S1}\n`);
    await run(page, 1);
    await openRun(page, 1);
    await show(page, 'dotplot');
    const canvas = page.getByTestId('dotplot-canvas');
    await expect(canvas).toHaveAttribute('data-segments', /^[1-9]/);
    await page.evaluate(() => {
      const errors: string[] = [];
      (window as unknown as { __windowErrors: string[] }).__windowErrors = errors;
      window.addEventListener('error', (event) => errors.push(event.message));
    });
    const frame = () => page.evaluate(() => new Promise((resolve) => requestAnimationFrame(resolve)));
    const takeErrors = () =>
      page.evaluate(() => (window as unknown as { __windowErrors: string[] }).__windowErrors.splice(0).length);
    const unsteady: string[] = [];
    for (const width of [700, 500, 1000]) {
      await page.setViewportSize({ width, height: 600 });
      await frame();
      await frame();
      await takeErrors();
      // The page scrolls here, and its scroll bar takes space: else this test could not see the loop.
      expect(await page.evaluate(() => window.innerWidth - document.documentElement.clientWidth)).toBeGreaterThan(0);
      const tall = await page.evaluate(() => document.documentElement.scrollHeight);
      for (const height of [tall + 3, tall + 8]) {
        await page.setViewportSize({ width, height });
        const sizes = new Set<string>();
        for (let i = 0; i < 12; i++) {
          await frame();
          sizes.add((await canvas.getAttribute('data-plot'))!);
        }
        const errors = await takeErrors();
        if (sizes.size !== 1 || errors !== 0) unsteady.push(`${width}x${height}: plot ${[...sizes].join(', ')}; ${errors} errors`);
      }
    }
    expect(unsteady).toEqual([]);
    expect(uncaught).toEqual([]);
  } finally {
    await browser.close();
  }
});

test('the E value filter compares the values that the lists show: an E value written 0.0 passes "E value ≤ 0"', async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, 'NCBI writes an E value below 1e-180 as 0.0; the FakeEngine writes FAKE');
  // 450 identical letters: an E value of about 1e-240, not 0 (1,200 letters underflow to 0), written 0.0.
  const sequence = dna(31, 450);
  await program(page, 'blastn');
  await paste(page, 'query', `>q\n${sequence}\n`);
  await paste(page, 'subject', `>s\n${sequence}\n>t\n${sequence.slice(0, 200)}\n`);
  await run(page, 1);
  await openRun(page, 1);
  const rows = outfmt6Rows((await readOutputs(page, 1)).text[6]);
  const zero = rows.filter((row) => row[10] === '0.0');
  expect(zero.map((row) => row[1])).toEqual(['s']);
  expect(rows.find((row) => row[1] === 't')![10]).not.toBe('0.0');
  await show(page, 'hits');
  await page.getByTestId('filter-evalue').fill('0');
  await page.getByTestId('filter-apply').click();
  await expect(subjectRows(page)).toHaveCount(1);
  await expect(subjectRows(page).locator('[data-field="sseqid"]')).toHaveText('s');
  await expect(subjectRows(page).locator('[data-field="evalue"]')).toHaveText('0.0');
});

test('the dot plot: its Subject list chooses the plotted subject, the same selection as a Descriptions row', async ({ page }) => {
  // The Owner (2026-11-02): chosen only by a Descriptions row on another tab, the plotted pair was
  // a riddle. q1 is A; both subjects hold it.
  await program(page, 'blastn');
  await paste(page, 'query', `>q1\n${A}\n`);
  await paste(page, 'subject', `>s1\n${A}${dna(12, 60)}\n>s2\n${dna(13, 40)}${A}\n`);
  await run(page, 1);
  await openRun(page, 1);
  await show(page, 'dotplot');
  const select = page.getByTestId('dotplot-subject');
  const options = select.locator('option');
  await expect(options).toHaveCount(2);
  const [first, second] = [(await options.nth(0).getAttribute('value'))!, (await options.nth(1).getAttribute('value'))!];
  const secondId = (await options.nth(1).textContent())!.trim().split(' · ')[0]!;
  await expect(select).toHaveValue(first);

  await select.selectOption(second);
  await expect(page.getByTestId('dotplot-title')).toHaveText(`Plot of q1 vs ${secondId}`);
  await show(page, 'hits');
  await expect(page.getByTestId(`subject-row-${second}`)).toHaveAttribute('aria-selected', 'true');

  // And back: a Descriptions row chooses the plotted subject too.
  await page.getByTestId(`subject-row-${first}`).click();
  await show(page, 'dotplot');
  await expect(select).toHaveValue(first);
});
/** The test ID of the element that has the focus (its tag name without one). */
const focusedId = (page: Page) => page.evaluate(() => document.activeElement?.getAttribute('data-testid') ?? document.activeElement?.tagName ?? '');
/** The focus left the rows whose test IDs start with `prefix`, for another element than the page. */
async function expectFocusLeft(page: Page, prefix: string): Promise<void> {
  const id = await focusedId(page);
  expect(id).not.toMatch(new RegExp(`^${prefix}`));
  expect(id).not.toBe('BODY');
}

test('the Descriptions and HSP tables are grids: one row is a Tab stop, with its check box, arrow keys between rows, Enter or Space selects; axe finds nothing in them', async ({
  page,
}) => {
  // WA2-AX-01 (a Tab stop per row), WA2-AX-02 (rows without a table), WA2-SC-04 (the HSP count).
  await panelRun(page);
  await show(page, 'hits');
  const grid = page.getByRole('grid', { name: 'Subjects' });
  const rows = subjectRows(page);
  const count = Number(await page.getByTestId('subject-list').getAttribute('data-count'));
  expect(count).toBeGreaterThanOrEqual(2);
  await expect(grid).toHaveAttribute('aria-rowcount', String(count + 1));
  const columns = await grid.getByRole('columnheader').count();
  expect(columns).toBe(10);
  for (const [i, row] of (await rows.all()).entries()) {
    await expect(row).toHaveAttribute('aria-rowindex', String(i + 2));
    await expect(row.getByRole('gridcell')).toHaveCount(columns);
  }

  // One row takes the Tab key: from the last sort button to the selected row, its check box, and on out of the table.
  const selected = rows.and(page.locator('[aria-selected="true"]'));
  const first = await subjectIndex(selected);
  const firstMark = page.getByTestId(`subject-mark-${first}`);
  await page.getByTestId('subject-sort-length').focus();
  await tabForward(page);
  await expect(selected).toBeFocused();
  await tabForward(page);
  await expect(firstMark).toBeFocused();
  await tabForward(page);
  await expectFocusLeft(page, 'subject-(row|mark)-');
  await tabBack(page);
  await expect(firstMark).toBeFocused();
  // The arrow keys go from check box to check box; Space marks the row's sequence and does not select the row.
  await page.keyboard.press('ArrowDown');
  const secondMark = page.getByTestId(`subject-mark-${await subjectIndex(rows.nth(1))}`);
  await expect(secondMark).toBeFocused();
  await page.keyboard.press(' ');
  await expect(secondMark).toBeChecked();
  await expect(rows.nth(1)).toHaveAttribute('aria-selected', 'false');
  await page.keyboard.press(' ');
  await expect(secondMark).not.toBeChecked();
  await page.keyboard.press('ArrowUp');
  await expect(firstMark).toBeFocused();
  await tabBack(page);
  await expect(selected).toBeFocused();
  // Down moves the focus, not the selection; Enter selects; Home and Space select the first again.
  await page.keyboard.press('ArrowDown');
  await expect(rows.nth(1)).toBeFocused();
  await expect(rows.nth(1)).toHaveAttribute('aria-selected', 'false');
  await page.keyboard.press('Enter');
  await expect(rows.nth(1)).toHaveAttribute('aria-selected', 'true');
  await expect(page.getByTestId(`subject-row-${first}`)).toHaveAttribute('aria-selected', 'false');
  await expect(rows.nth(1)).toBeFocused();
  await page.keyboard.press('Home');
  await expect(rows.first()).toBeFocused();
  await page.keyboard.press(' ');
  await expect(rows.first()).toHaveAttribute('aria-selected', 'true');
  await page.keyboard.press('End');
  await expect(rows.last()).toBeFocused();
  await page.keyboard.press('ArrowDown');
  await expect(rows.last()).toBeFocused();

  // The HSP table of the Alignments: the same, and Space chooses the HSP that the Alignments show.
  await subjectWithTwoHsps(page);
  const hsps = alignmentsSection(page).getByRole('grid', { name: 'HSPs' });
  await expect(hsps).toHaveAttribute('aria-rowcount', '3');
  await expect(alignmentsSection(page).getByTestId('hsp-count')).toHaveText('2 shown');
  await alignmentsSection(page).getByTestId('hsp-sort-sStart').focus();
  await tabForward(page);
  await expect(hspRows(page).nth(0)).toBeFocused();
  await page.keyboard.press('ArrowDown');
  await expect(hspRows(page).nth(1)).toBeFocused();
  await page.keyboard.press(' ');
  await expect(hspRows(page).nth(1)).toHaveAttribute('aria-selected', 'true');
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-hsp', await hspId(hspRows(page).nth(1)));
  await expect(hspRows(page).nth(1)).toBeFocused();
  await tabForward(page);
  await expectFocusLeft(page, 'hsp-row-');

  expect(await axeViolations(page, ['[data-testid="subject-table"]', '[data-testid="section-alignments"] [data-testid="hsp-table"]', '[data-testid="query-list"]'])).toEqual([]);
});

test('the query list: one Tab stop; the keys move the focus beyond the drawn rows, and a focused row scrolled out of view keeps it', async ({
  page,
}) => {
  // WA2-AX-01, WA2-SC-02 (the focus fell to the page), WA2-SC-03 (the place among all items).
  await panelRun(page);
  const list = page.getByTestId('query-list');
  const item = (qIdx: number) => page.getByTestId(`query-row-${qIdx}`);
  await expect(item(0)).toHaveAttribute('aria-pressed', 'true');
  await expect(list.getByRole('listitem').first()).toHaveAttribute('aria-setsize', '150');
  await expect(item(0).locator('..')).toHaveAttribute('aria-posinset', '1');

  // The whole list in the window: the keys then move the list only.
  await list.evaluate((element) => element.scrollIntoView({ block: 'center' }));
  await item(0).focus();
  await page.keyboard.press('End');
  await expect(item(149)).toBeFocused();
  await expect(item(149)).toBeInViewport();
  await expect(item(149).locator('..')).toHaveAttribute('aria-posinset', '150');
  await expect(item(149)).toHaveAttribute('aria-pressed', 'false');
  // A page is the rows in view (8) less one.
  await page.keyboard.press('PageUp');
  await expect(item(142)).toBeFocused();
  // The list scrolled back to its first rows: the focused row stays drawn, with the focus.
  const pageY = await page.evaluate(() => window.scrollY);
  await list.evaluate((element) => (element.scrollTop = 0));
  await expect(item(0)).toBeInViewport();
  await expect(item(142)).toBeFocused();
  await expect(item(142)).not.toBeInViewport();
  // The next key moves the list, not the page, and brings the row into view.
  await page.keyboard.press('PageDown');
  await expect(item(149)).toBeFocused();
  await expect(item(149)).toBeInViewport();
  expect(await page.evaluate(() => window.scrollY)).toBe(pageY);
  await page.keyboard.press('ArrowUp');
  await expect(item(148)).toBeFocused();
  await page.keyboard.press('Enter');
  await expect(item(148)).toHaveAttribute('aria-pressed', 'true');
  // Chosen while the list is scrolled away from it, a row comes back into view in the list, and the page stays.
  await page.keyboard.press('ArrowUp');
  await expect(item(147)).toBeFocused();
  await list.evaluate((element) => (element.scrollTop -= 90));
  await expect(item(147)).not.toBeInViewport();
  const chosenAt = await page.evaluate(() => window.scrollY);
  await page.keyboard.press('Enter');
  await expect(item(147)).toHaveAttribute('aria-pressed', 'true');
  await expect(item(147)).toBeInViewport();
  // The query has no hits: its page is so short that its end may be above where the page was.
  const end = await page.evaluate(() => document.documentElement.scrollHeight - window.innerHeight);
  // To a px: Firefox ends the page at a fraction of one.
  expect(Math.abs((await page.evaluate(() => window.scrollY)) - Math.min(chosenAt, end))).toBeLessThan(1);
  await page.keyboard.press('ArrowDown');
  await page.keyboard.press('Enter');
  await expect(item(148)).toHaveAttribute('aria-pressed', 'true');
  await tabForward(page);
  await expectFocusLeft(page, 'query-row-');
  await tabBack(page);
  await expect(item(148)).toBeFocused();
});

test('over a thousand subjects: the Descriptions show a subject chosen in the Dot Plot; the keys reach every row; the rows are the subjects of the CLI outfmt 6 with the values of the table in its outfmt 0', async ({
  page,
}, testInfo) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine has three subjects');
  // WA2-SC-01 (a reveal while the Hits were hidden), WA2-SC-02, WA2-AX-01 with 1,100 subjects:
  // each holds 60 to 109 letters of the query.
  const query = `>q1\n${dna(500, 300)}\n`;
  const subjects = Array.from({ length: 1100 }, (_, i) => {
    const at = (i * 13) % 190;
    return `>s${i + 1} subject ${i + 1}\n${dna(2000 + i, 20 + (i % 7))}${query.slice(4 + at, 4 + at + 60 + (i % 50))}${dna(5000 + i, 30)}\n`;
  }).join('');
  await program(page, 'blastn');
  await openFiles(page, 'query', [{ name: 'query.fa', text: query }]);
  await openFiles(page, 'subject', [{ name: 'subject.fa', text: subjects }]);
  await openParameters(page);
  await page.getByTestId('param-max_target_seqs').selectOption('other');
  await page.getByTestId('param-max_target_seqs-other').fill('5000');
  await run(page, 1);
  await openRun(page, 1);
  await expect(page.getByTestId('results-run-options')).toHaveText('-max_target_seqs 5000');
  const list = page.getByTestId('subject-list');
  await expect(list).toHaveAttribute('data-count', '1100');

  // The first HSP of each subject in the CLI's outfmt 6, in its order (the Descriptions' order).
  let firstRows: string[][] | undefined;
  let table: Map<string, string[]> | undefined;
  if (NATIVE === undefined) testInfo.annotations.push({ type: 'skip', description: `The rows' values: ${NO_NATIVE_REASON}` });
  else {
    const directory = testInfo.outputPath('many-subjects');
    mkdirSync(directory, { recursive: true });
    writeFileSync(join(directory, 'query.fa'), query);
    writeFileSync(join(directory, 'subject.fa'), subjects);
    const cli = spawnSync(NATIVE, ['blastn', '-query', 'query.fa', '-subject', 'subject.fa', '-max_target_seqs', '5000', '-outfmt', '6', '-num_threads', '1'], {
      cwd: directory,
      maxBuffer: 1 << 28,
    });
    expect(cli.status, String(cli.stderr)).toBe(0);
    const seen = new Set<string>();
    firstRows = [];
    for (const line of String(cli.stdout).split('\n')) {
      const fields = line.split('\t');
      if (fields.length < 12 || seen.has(fields[1]!)) continue;
      seen.add(fields[1]!);
      firstRows.push(fields);
    }
    expect(firstRows).toHaveLength(1100);
    // The values of the Descriptions: the rows of NCBI's table in the CLI's outfmt 0 of the same search.
    const tables = nativeTables(NATIVE, ['blastn', '-query', 'query.fa', '-subject', 'subject.fa', '-max_target_seqs', '5000'], directory);
    expect([...tables.keys()]).toEqual(['q1']);
    table = tables.get('q1')!;
    expect(table.size).toBe(1100);
  }
  const expectRow = async (row: Locator) => {
    const order = Number(await row.getAttribute('data-order'));
    if (firstRows === undefined || table === undefined) return;
    const fields = firstRows[order - 1]!;
    await expect(row.locator('[data-field="sseqid"]')).toHaveText(fields[1]!);
    const values = table.get(fields[1]!);
    expect(values, `the row of ${fields[1]} in NCBI's table`).toBeDefined();
    for (const [i, field] of TABLE_CELLS.entries()) await expect(row.locator(`[data-field="${field}"]`)).toHaveText(values![i]!);
  };
  const byOrder = (order: number) => subjectRows(page).and(page.locator(`[data-order="${order}"]`));

  // The Dot Plot chooses the last subject while the Descriptions are hidden; back in the Hits, its row is in view.
  await show(page, 'dotplot');
  const options = page.getByTestId('dotplot-subject').locator('option');
  await expect(options).toHaveCount(1100);
  const lastIdx = (await options.nth(1099).getAttribute('value'))!;
  await page.getByTestId('dotplot-subject').selectOption(lastIdx);
  await show(page, 'hits');
  const chosen = page.getByTestId(`subject-row-${lastIdx}`);
  await expect(chosen).toHaveAttribute('aria-selected', 'true');
  // The Graphic Summary of 1,100 subjects is above: the whole table in the window (its list keeps its scroll).
  await page.getByTestId('subject-table').evaluate((element) => element.scrollIntoView({ block: 'start' }));
  await expect(chosen).toBeInViewport();
  await expect(chosen).toHaveAttribute('data-order', '1100');
  await expectRow(chosen);

  // One Tab stop, at the chosen row; the keys reach the first rows and the last.
  await page.getByTestId('subject-sort-length').focus();
  await tabForward(page);
  await expect(chosen).toBeFocused();
  await page.keyboard.press('Home');
  await expect(byOrder(1)).toBeFocused();
  await expect(byOrder(1)).toBeInViewport();
  await expectRow(byOrder(1));
  // A page is the rows in view (10) less one.
  await page.keyboard.press('PageDown');
  await page.keyboard.press('PageDown');
  await expect(byOrder(19)).toBeFocused();
  await expectRow(byOrder(19));
  // The list scrolled away with the wheel's distance (WA2-SC-02): the row keeps the focus, and the
  // next key moves the list, not the page.
  const pageY = await page.evaluate(() => window.scrollY);
  await list.evaluate((element) => (element.scrollTop += 900));
  await expect(byOrder(19)).toBeFocused();
  await expect(byOrder(19)).not.toBeInViewport();
  await page.keyboard.press('ArrowDown');
  await expect(byOrder(20)).toBeFocused();
  await expect(byOrder(20)).toBeInViewport();
  expect(await page.evaluate(() => window.scrollY)).toBe(pageY);
  await expectRow(byOrder(20));
  await page.keyboard.press('End');
  await expect(byOrder(1100)).toBeFocused();
  await expect(byOrder(1100)).toBeInViewport();
  // At 1280 px the # column holds the 4-digit row numbers whole, and each column of numbers its
  // values (the # column was 4ch, and cut "1100" to "11…").
  expect(page.viewportSize()?.width).toBe(1280);
  expect(await cutValues(page, 'subject-table')).toEqual([]);
  await page.keyboard.press('Enter');
  await expect(byOrder(1100)).toHaveAttribute('aria-selected', 'true');
  await expect(page.getByRole('grid', { name: 'Subjects' })).toHaveAttribute('aria-rowcount', '1101');
  await expect(byOrder(1100)).toHaveAttribute('aria-rowindex', '1101');
  // The same on a phone.
  const desktop = page.viewportSize()!;
  await page.setViewportSize({ width: 390, height: 844 });
  await expect(byOrder(1100).locator('[data-field="order"]')).toHaveText('1100');
  await expect.poll(() => cutValues(page, 'subject-table')).toEqual([]);
  await page.setViewportSize(desktop);

  // The list scrolled to rows 500 to 509, the Dot Plot and back, the selection unchanged: the same rows.
  await list.evaluate((element) => (element.scrollTop = 499 * 28));
  await expect(byOrder(500)).toBeVisible();
  await show(page, 'dotplot');
  await show(page, 'hits');
  await page.getByTestId('subject-table').evaluate((element) => element.scrollIntoView({ block: 'start' }));
  await expect.poll(() => list.evaluate((element) => element.scrollTop)).toBe(499 * 28);
  await expect(byOrder(500)).toBeInViewport();
  await expect(byOrder(509)).toBeInViewport();
});

// Under load, the last step of the test below failed now and then in WebKit with "viewport ratio 0.98" (line WPUB, 2026-12-21).
test('"Run LOSAT" shows the results\' heading whole where it lies at a part of a pixel', async ({ page }) => {
  await page.setViewportSize({ width: 390, height: 844 });
  const c = PROGRAM_CASES.find((programCase) => programCase.id === 'tblastx')!;
  await program(page, c.id);
  await openFiles(page, 'query', [{ name: basename(c.query), text: fasta(c.query) }]);
  await openFiles(page, 'subject', [{ name: basename(c.subject), text: fasta(c.subject) }]);
  const heading = page.getByTestId('results-heading');
  for (const [i, part] of [0, 0.25, 0.5, 0.75].entries()) {
    await page.getByTestId('tab-search').click();
    // The page stays taller than the window, so that the end of the page does not move the heading down.
    await page.evaluate((part) => {
      document.body.style.minHeight = '3000px';
      document.body.style.paddingTop = `${part}px`;
      window.scrollTo(0, document.documentElement.scrollHeight);
    }, part);
    await submit(page);
    await expect(heading).toBeFocused();
    await waitStatus(page, i + 1, 'completed');
    const { top } = (await heading.evaluate((element) => element.getBoundingClientRect().toJSON())) as { top: number };
    expect(top, `the heading's distance from the window's top, ${part} px lower`).toBeGreaterThanOrEqual(0);
    expect(top).toBeLessThan(12);
    await expect(heading).toBeInViewport({ ratio: 1 });
  }
});

test('over a thousand HSPs of a subject: the HSP numbers from 1000 on and every value of the HSP table are whole at 1280 and 390 px', async ({
  page,
}, testInfo) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine writes at most two HSPs of a subject');
  // RF1 N5 (2026-12-22): the # column was 3.5ch and showed "1…" from HSP 1000. The query is an
  // element of 100 letters; the subject holds 1,100 copies of it, each with 2 to 4 mismatches in its
  // last 30 letters (so that its first 70 letters seed megablast), apart by 60 to 99 random letters.
  const element = dna(600, 100);
  const query = `>q1\n${element}\n`;
  let copies = '';
  for (let i = 0; i < 1100; i++) {
    const copy = [...element];
    for (let k = 0; k < 2 + (i % 3); k++) {
      const at = 70 + ((i * 7 + k * 11) % 30);
      copy[at] = copy[at] === 'A' ? 'C' : 'A';
    }
    copies += `${dna(7000 + i, 60 + (i % 40))}${copy.join('')}`;
  }
  const subject = `>copies 1,100 copies of q1\n${copies}\n`;
  await program(page, 'blastn');
  await openFiles(page, 'query', [{ name: 'query.fa', text: query }]);
  await openFiles(page, 'subject', [{ name: 'copies.fa', text: subject }]);
  await run(page, 1);
  await openRun(page, 1);
  await show(page, 'hits');
  const list = alignmentsSection(page).getByTestId('hsp-list');
  const count = Number(await list.getAttribute('data-count'));
  expect(count).toBeGreaterThan(1000);
  // The HSPs are the CLI's outfmt 6 rows of the same search (-max_hsps unset).
  if (NATIVE === undefined) testInfo.annotations.push({ type: 'skip', description: `The CLI's rows: ${NO_NATIVE_REASON}` });
  else {
    const directory = testInfo.outputPath('many-hsps');
    mkdirSync(directory, { recursive: true });
    writeFileSync(join(directory, 'query.fa'), query);
    writeFileSync(join(directory, 'copies.fa'), subject);
    const cli = spawnSync(NATIVE, ['blastn', '-query', 'query.fa', '-subject', 'copies.fa', '-outfmt', '6', '-num_threads', '1'], { cwd: directory, maxBuffer: 1 << 26 });
    expect(cli.status, String(cli.stderr)).toBe(0);
    expect(outfmt6Rows(String(cli.stdout))).toHaveLength(count);
  }
  for (const width of [1280, 390]) {
    await page.setViewportSize({ width, height: width === 390 ? 844 : 900 });
    // The rows of HSPs 1000 to 1009 (ranks 999 to 1008 of the engine), the first one at the list's top.
    await list.evaluate((element) => (element.scrollTop = 999 * 28));
    await expect(page.getByTestId('hsp-row-0-999').locator('[data-field="rank"]')).toHaveText('1000');
    await expect(page.getByTestId('hsp-row-0-1008')).toBeVisible();
    // At 1280 px the table fits its pane: no sideways scroll, and no number cut whatever its title.
    if (width === 1280) await expectTableFits(page, 'hsp-table');
    expect(await columnsCut(page, 'hsp-table', []), `${width} px`).toEqual([]);
  }
});

test("the HSP table holds wide values of NCBI's outfmt 6 whole, sorted or not, at 1280 and 390 px", fakeEngineOnly(`the FakeEngine writes them for its query "${WIDE_QUERY}"`), async ({ page }) => {
  // Wide values that NCBI's outfmt 6 can write (LOSAT/src/report/outfmt6.rs): Identity "%.3f" (at
  // most "100.000"), the E value "%.2e" below 0.0009 ("1.02e-129"), the bit score "%5.3le" above
  // 99999 ("1.213e+06"), and the length, mismatches, gap opens and coordinates as integers of 10
  // digits (as many as a 32-bit integer has). An E value of 10 or more is written whole ("%.0f")
  // and can be wider.
  await program(page, 'blastn');
  await paste(page, 'query', `>${WIDE_QUERY}\n${dna(41, 120)}\n`);
  await paste(page, 'subject', `>s1\n${dna(42, 200)}\n`);
  await run(page, 1);
  await openRun(page, 1);
  await show(page, 'hits');
  const first = hspRows(page).first();
  const wide = {
    rank: '1',
    bitscore: '1.213e+06',
    evalue: '1.02e-129',
    pident: '100.000',
    length: '1147483647',
    mismatch: '1000000000',
    gapopen: '1000000000',
    query: '1000000001–2147483647',
    subject: '1000000001–2147483647',
  };
  for (const [field, value] of Object.entries(wide)) await expect(first.locator(`[data-field="${field}"]`)).toHaveText(value);
  for (const width of [1280, 390]) {
    await page.setViewportSize({ width, height: width === 390 ? 844 : 900 });
    await show(page, 'hits');
    expect(await columnsCut(page, 'hsp-table', []), `${width} px`).toEqual([]);
    // Sorted by each column that sorts, its header's ▲ or ▼ stays beside its last word and no value
    // is cut; then the engine's order again.
    for (const [key, sort] of [
      ['bitScore', 'descending'],
      ['eValue', 'ascending'],
      ['qStart', 'ascending'],
      ['sStart', 'ascending'],
      ['rank', 'ascending'],
    ] as const) {
      const button = alignmentsSection(page).getByTestId(`hsp-sort-${key}`);
      await button.click();
      await expect(button.locator('..')).toHaveAttribute('aria-sort', sort);
      expect(await columnsCut(page, 'hsp-table', []), `${width} px, sorted by ${key}`).toEqual([]);
    }
  }
});

test('phones: the Descriptions show the E value without a sideways scroll, whatever the width of the letters', async ({ page }) => {
  const c = PROGRAM_CASES.find((programCase) => programCase.id === 'blastn')!;
  await openFiles(page, 'query', [{ name: basename(c.query), text: fasta(c.query) }]);
  await openFiles(page, 'subject', [{ name: basename(c.subject), text: fasta(c.subject) }]);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await show(page, 'hits');
  const scroll = tableLocator(page, 'subject-table').locator('.table-scroll');
  // The width of "0" (1ch) is 8.0 px or 8.28 px here, by whether the browser rounds it to whole pixels.
  for (const [width, letters] of [[390, [7, 8, 8.28, 9, 9.5]], [360, [7, 8, 8.28, 8.5]]] as const) {
    await page.setViewportSize({ width, height: 844 });
    for (const letter of letters) {
      const one = await scroll.evaluate((element, wanted) => {
        const probe = document.createElement('span');
        probe.style.cssText = 'position:absolute;visibility:hidden;width:100ch';
        // The browser may round the letter's width: the largest type size whose letter is no wider than the one wanted.
        const ch = () => {
          element.append(probe);
          const one = probe.getBoundingClientRect().width / 100;
          probe.remove();
          return one;
        };
        element.style.fontSize = '20px';
        for (let size = (20 * wanted) / ch() + 0.5; size > 8; size -= 0.05) {
          element.style.fontSize = `${size}px`;
          if (ch() <= wanted) break;
        }
        return ch();
      }, letter);
      // #, Max Score and E value are as wide as their values in the new type once the table has measured them again:
      // useColumnWidths looks at its samples' new sizes in the animation callbacks of the frame after they changed, so
      // the third frame from here has the new widths.
      await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(() => requestAnimationFrame(resolve)))));
      const subject = await scroll.evaluate(
        (element, one) => element.querySelector('.table-row [data-field="sseqid"]')!.getBoundingClientRect().width / one,
        one,
      );
      const at = `${width} px, 1ch = ${letter} px`;
      expect((await columnsInView(page, 'subject-table')).slice(0, 5), at).toEqual(['mark', 'order', 'sseqid', 'maxscore', 'evalue']);
      expect(subject, `${at}: Subject`).toBeGreaterThan(7.95);
    }
  }
});

test('on a phone the HSP table measures each subject chosen: the HSPs of a subject with wider ranges than the one before are whole', fakeEngineOnly("the FakeEngine's HSPs run over the first half of their subject"), async ({ page }) => {
  // RH1 N4 (2026-12-22): the HSP table measures its columns when the subject chosen changes (on a
  // phone its columns of numbers are as wide as their values alone). The FakeEngine's HSPs of the
  // subject of 9 letters run over 1–4, those of the subject of 200,000 letters over 1–100000 and
  // 100001–2, wider than the header "Subject (bp)".
  await page.setViewportSize({ width: 390, height: 844 });
  await program(page, 'blastn');
  await paste(page, 'query', `>q1\n${dna(51, 120)}\n`);
  await openFiles(page, 'subject', [{ name: 'subjects.fa', text: `>short\n${dna(52, 9)}\n>long\n${dna(53, 200_000)}\n` }]);
  await run(page, 1);
  await openRun(page, 1);
  await show(page, 'hits');
  for (const [sIdx, ranges] of [
    [0, ['1–4']],
    [1, ['1–100000', '100001–2']],
  ] as const) {
    await page.getByTestId(`subject-row-${sIdx}`).click();
    await expect(page.getByTestId(`subject-row-${sIdx}`)).toHaveAttribute('aria-selected', 'true');
    await expect(hspRows(page).locator('[data-field="subject"]')).toHaveText([...ranges]);
    expect(await columnsCut(page, 'hsp-table', []), `subject ${sIdx}`).toEqual([]);
  }
});

/**
 * Opens on a phone (390 px) the FakeEngine's results for a query named `query` (WIDE_QUERY: its wide
 * values), measured: both tables' scrollers carry their widths, and no value of their columns of
 * numbers is cut. Returns the errors of the page, read two frames later: the uncaught ones from the
 * start, and those that reach the window from the end of this call, such as "ResizeObserver loop
 * completed with undelivered notifications." (as the Dot Plot's test watches them; an uncaught page
 * error in WebKit).
 */
async function openOnPhone(page: Page, query: string): Promise<() => Promise<string[]>> {
  const uncaught: string[] = [];
  page.on('pageerror', (error) => uncaught.push(String(error)));
  await page.setViewportSize({ width: 390, height: 844 });
  await program(page, 'blastn');
  await paste(page, 'query', `>${query}\n${dna(61, 120)}\n`);
  await paste(page, 'subject', `>s1\n${dna(62, 200)}\n`);
  await run(page, 1);
  await openRun(page, 1);
  await show(page, 'hits');
  for (const [table, column] of [
    ['subject-table', 'order'],
    ['hsp-table', 'rank'],
  ] as const) {
    await expect(tableLocator(page, table).locator('.table-scroll')).toHaveAttribute('style', new RegExp(`--w-${column}:`));
    expect(await columnsCut(page, table, []), `${table} as first measured`).toEqual([]);
  }
  const errors = await windowErrors(page);
  return async () => [...(await errors()), ...uncaught];
}

/**
 * Watches from now on the errors that reach the window, such as "ResizeObserver loop completed with
 * undelivered notifications." (as the Dot Plot's test watches them); the returned reader gives them
 * two frames later.
 */
async function windowErrors(page: Page): Promise<() => Promise<string[]>> {
  await page.evaluate(() => {
    const errors: string[] = [];
    (window as unknown as { __windowErrors: string[] }).__windowErrors = errors;
    window.addEventListener('error', (event) => errors.push(event.message));
  });
  return () =>
    page.evaluate(
      () =>
        new Promise<string[]>((resolve) =>
          requestAnimationFrame(() => requestAnimationFrame(() => resolve((window as unknown as { __windowErrors: string[] }).__windowErrors))),
        ),
    );
}

/** The values of the columns of numbers that the Descriptions and the HSPs cut, as columnsCut gives them. */
const cutInBoth = async (page: Page) => [
  ...(await columnsCut(page, 'subject-table', [])).map((what) => `subject-table: ${what}`),
  ...(await columnsCut(page, 'hsp-table', [])).map((what) => `hsp-table: ${what}`),
];

test('on a phone, type enlarged while the results are open: the columns of numbers of the Descriptions and the HSPs grow with it', fakeEngineOnly(`the FakeEngine writes wide values for its query "${WIDE_QUERY}"`), async ({ page }) => {
  // RH1 N6 (2026-12-22): a text-only zoom (Firefox's View > Zoom > Zoom Text Only) enlarges the type
  // and not the px; on a phone the columns of numbers are as wide as their values alone, so the
  // widths measured before cut them. Here the page's base size goes from 15 px to 20 px.
  const errors = await openOnPhone(page, WIDE_QUERY);
  await page.evaluate(() => (document.documentElement.style.fontSize = '20px'));
  await expect.poll(() => page.evaluate(() => getComputedStyle(document.body).fontSize)).toBe('20px');
  await expect.poll(() => cutInBoth(page), { message: 'at 20 px' }).toEqual([]);
  expect(await errors()).toEqual([]);
});

test("on a phone, the cells' type enlarged alone while the results are open: the columns of numbers of the Descriptions and the HSPs grow with it", fakeEngineOnly(`the FakeEngine writes wide values for its query "${WIDE_QUERY}"`), async ({ page }) => {
  // RH2 N1 (2026-12-23): a browser's minimum font size raised to 14 or 15 px while the results are
  // open enlarges the cells' type (13.125 px) and not the headings above the tables (15 px and
  // 15.75 px). Here the tables' type goes from 13.125 px to 15 px, the headings' stays.
  const errors = await openOnPhone(page, WIDE_QUERY);
  for (const table of ['subject-table', 'hsp-table'] as const) {
    const scroll = tableLocator(page, table).locator('.table-scroll');
    // A property of the element's style, which the table's own style binding keeps.
    await scroll.evaluate((element) => (element.style.fontSize = '15px'));
    await expect(scroll).toHaveCSS('font-size', '15px');
  }
  await expect.poll(() => cutInBoth(page), { message: "the tables' type at 15 px" }).toEqual([]);
  expect(await errors()).toEqual([]);
});

test("on a phone, the headers' labels enlarged alone while the results are open: the columns of the Descriptions and the HSPs grow with their words", fakeEngineOnly('the FakeEngine writes the values "0" and "FAKE", narrower than their headers'), async ({ page }) => {
  // A browser's minimum font size of 12 or 13 px set while the results are open enlarges the
  // headers' labels (0.86em of the cells' 13.125 px: 11.29 px) and neither the cells nor the
  // headings; on a phone a column as wide as a word of its header ("Mismatches" over "0") is then
  // narrower than the word. Here every element in the labels' type goes to 13 px, the measurer's
  // copies of the labels too (a constructed style sheet: the page's CSP refuses a style element).
  const errors = await openOnPhone(page, 'q1');
  for (const table of ['subject-table', 'hsp-table'] as const) {
    // The columns of numbers that a word of their header makes as wide as they are.
    const fitted = await tableLocator(page, table)
      .locator('.table-head')
      .evaluate((head) =>
        [...head.querySelectorAll<HTMLElement>('.num-head[data-col]')].flatMap((header) => {
          const range = document.createRange();
          const walker = document.createTreeWalker(header, NodeFilter.SHOW_TEXT);
          let widest = 0;
          for (let node = walker.nextNode(); node !== null; node = walker.nextNode()) {
            for (const word of (node.textContent ?? '').matchAll(/\S+/g)) {
              range.setStart(node, word.index);
              range.setEnd(node, word.index + word[0].length);
              widest = Math.max(widest, range.getBoundingClientRect().width);
            }
          }
          return widest >= header.getBoundingClientRect().width - 2 ? [header.dataset['col']] : [];
        }),
      );
    expect(fitted, `${table}: columns as wide as a word of their header`).not.toEqual([]);
    // The app's own rule sets the measurer's hidden text in the labels' type, at whatever size the
    // labels take (the style sheet below names it only to raise it with them).
    const type = (element: Element) => {
      const { fontSize, fontWeight } = getComputedStyle(element);
      return `${fontSize} ${fontWeight}`;
    };
    const label = await tableLocator(page, table).locator('.table-head > [data-col]').first().evaluate(type);
    expect(await tableLocator(page, table).locator('.column-probe > .head-sample').evaluate(type), `${table}: the hidden text's type`).toBe(label);
  }
  await page.evaluate(() => {
    const sheet = new CSSStyleSheet();
    sheet.replaceSync('.table-head > *, .column-probe > .head-sample { font-size: 13px; }');
    document.adoptedStyleSheets = [...document.adoptedStyleSheets, sheet];
  });
  for (const table of ['subject-table', 'hsp-table'] as const) {
    await expect(tableLocator(page, table).locator('.table-head > [data-col]').first()).toHaveCSS('font-size', '13px');
  }
  await expect.poll(() => cutInBoth(page), { message: "the headers' labels at 13 px" }).toEqual([]);
  expect(await errors()).toEqual([]);
});

for (const width of [390, 1280]) {
  test(`at ${width} px, results opened on Outputs: "Hits" shows the Descriptions and the HSPs measured in the frame that shows them`, fakeEngineOnly(`the FakeEngine writes wide values for its query "${WIDE_QUERY}"`), async ({ page }) => {
    // RH4 N1 (2026-12-23): the results' view is kept when another run opens (AppView), so after
    // "Run LOSAT" from Outputs the tables of the new run are hidden (v-show) when they are to be
    // measured: they have no widths of their own, or those of the run before. They are measured
    // when "Hits" shows them, in the frame that shows them: in the second frame after the click
    // they have the widths that they keep, and no value is cut. Run 1 searches a query whose values
    // are "0", run 2 one whose values are wide.
    const uncaught: string[] = [];
    page.on('pageerror', (error) => uncaught.push(String(error)));
    await page.setViewportSize({ width, height: width === 390 ? 844 : 900 });
    await program(page, 'blastn');
    await paste(page, 'query', `>q1\n${dna(61, 120)}\n`);
    await paste(page, 'subject', `>s1\n${dna(62, 200)}\n`);
    await run(page, 1);
    await openRun(page, 1);
    await show(page, 'outputs');
    await page.getByTestId('tab-search').click();
    await paste(page, 'query', `>${WIDE_QUERY}\n${dna(61, 120)}\n`);
    await submit(page);
    await waitStatus(page, 2, 'completed');
    await expect(page.getByTestId('results-hits')).toHaveAttribute('data-run', '2');
    await expect(page.getByTestId(TABS.outputs)).toHaveAttribute('aria-selected', 'true');
    await expect(page.getByTestId('results-hits')).toBeHidden();
    for (const table of ['subject-table', 'hsp-table'] as const) await expect(tableLocator(page, table).locator('.table-row').first()).toBeAttached();
    const errors = await windowErrors(page);
    /** Each table's widths (its scroller's `--w-<field>` of the columns of numbers) and the values those columns cut, in the second frame after now, after a click of "Hits" if `click`. */
    const tables = (click: boolean) =>
      page.evaluate(
        ([click, hits, tables]) => {
          if (click) document.querySelector<HTMLElement>(`[data-testid="${hits}"]`)!.click();
          const read = () =>
            tables.map(([selector, fields]) => {
              const scroll = document.querySelector<HTMLElement>(selector)!;
              const widths = fields.map((field) => `${field} ${scroll.style.getPropertyValue(`--w-${field}`)}`);
              const cut = [...scroll.querySelectorAll<HTMLElement>('.table-row')].flatMap((row) =>
                fields.flatMap((field) => {
                  const cell = row.querySelector<HTMLElement>(`[data-field="${field}"]`);
                  return cell !== null && cell.scrollWidth > cell.clientWidth ? [`${field}: "${cell.textContent}" is cut`] : [];
                }),
              );
              return { selector, widths, cut };
            });
          return new Promise<ReturnType<typeof read>>((resolve) => requestAnimationFrame(() => requestAnimationFrame(() => resolve(read()))));
        },
        [
          click,
          TABS.hits,
          [
            ['[data-testid="subject-table"] .table-scroll', numberColumns('subject-table')],
            ['[data-testid="section-alignments"] [data-testid="hsp-table"] .table-scroll', numberColumns('hsp-table')],
          ],
        ] as const,
      );
    const first = await tables(true);
    const kept = await tables(false);
    for (const { selector, widths, cut } of kept) {
      expect(widths.filter((width) => !/ \d+px$/.test(width)), `${selector}: measured`).toEqual([]);
      expect(cut, `${selector}: kept`).toEqual([]);
    }
    expect(first, 'in the second frame after the click').toEqual(kept);
    expect([...(await errors()), ...uncaught]).toEqual([]);
  });
}

test('narrow screens: the results are no wider than the screen; "Run LOSAT" opens them; the tables show the key values first', async ({ page }) => {
  await page.setViewportSize({ width: 390, height: 844 });
  // A translated search (frames) of files with long names: the run's label in the run picker is long.
  const c = PROGRAM_CASES.find((programCase) => programCase.id === 'tblastx')!;
  await program(page, c.id);
  await openFiles(page, 'query', [{ name: basename(c.query), text: fasta(c.query) }]);
  await openFiles(page, 'subject', [{ name: basename(c.subject), text: fasta(c.subject) }]);
  // "Run LOSAT" opens the results of the run: the results' heading comes into view and has the focus.
  await submit(page);
  await waitStatus(page, 1, 'completed');
  const heading = page.getByTestId('results-heading');
  await expect(heading).toBeFocused();
  await expect(heading).toBeInViewport();
  await expect(page.getByTestId('results-hits')).toHaveAttribute('data-run', '1');
  await expect(page.getByTestId('subject-table')).toBeVisible();
  await expectNoSideScroll(page, 'descriptions');

  // The key values first; the tables say that they scroll sideways.
  expect((await columnsInView(page, 'subject-table')).slice(0, 5)).toEqual(['mark', 'order', 'sseqid', 'maxscore', 'evalue']);
  // The Subject column is at least 12ch wide, so that IDs with a common prefix stay apart.
  const subjectWidth = await page
    .getByTestId('subject-table')
    .locator('.table-row')
    .first()
    .evaluate((row) => {
      const probe = document.createElement('span');
      probe.style.cssText = 'position:absolute;visibility:hidden;width:12ch';
      row.append(probe);
      const twelve = probe.getBoundingClientRect().width;
      probe.remove();
      return row.querySelector<HTMLElement>('[data-field="sseqid"]')!.getBoundingClientRect().width - twelve;
    });
  expect(subjectWidth).toBeGreaterThanOrEqual(-0.5);
  // At rest the five key columns are whole in the table's box, headers and values (each column of
  // numbers is as wide as its widest value listed); the table scrolls sideways for the rest.
  expect(await keyColumnsCut(page)).toEqual([]);
  // Sorted by E value or Per. Ident, the header's ▲ or ▼ stays beside its last word and the columns
  // stay whole (after a plain space the mark went alone to a second line at 390 px, measured
  // 2026-12-22); then the engine's order again.
  for (const [key, sort] of [
    ['e_value', 'ascending'],
    ['percent_identity', 'descending'],
    ['order', 'ascending'],
  ] as const) {
    const button = page.getByTestId(`subject-sort-${key}`);
    await button.click();
    await expect(button.locator('..')).toHaveAttribute('aria-sort', sort);
    expect(await keyColumnsCut(page), `sorted by ${key}`).toEqual([]);
  }
  /**
   * The table's sideways scroll after a click on a row (W4 screen review middle 2: Firefox scrolled
   * it). The mouse presses the row where it is in view: Playwright's click() would first scroll the
   * whole row into view itself.
   */
  const clickKeepsScroll = async (table: 'subject-table' | 'hsp-table', row: Locator) => {
    const scroll = tableLocator(page, table).locator('.table-scroll');
    await scroll.evaluate((element) => (element.scrollLeft = 0));
    await row.scrollIntoViewIfNeeded();
    await scroll.evaluate((element) => (element.scrollLeft = 0));
    const box = (await row.boundingBox())!;
    await page.mouse.click(box.x + 24, box.y + box.height / 2);
    await expect(row).toHaveAttribute('aria-selected', 'true');
    await page.waitForTimeout(100);
    expect(await scroll.evaluate((element) => element.scrollLeft), `${table}: scrolled sideways by a click`).toBe(0);
  };
  await clickKeepsScroll('subject-table', subjectRows(page).first());

  await show(page, 'hits');
  await expect(page.getByTestId('hsp-detail')).toHaveAttribute('data-state', 'ready');
  await expectNoSideScroll(page, 'alignments');
  // The HSP table: the frames before the ranges, so that they are in view (W4 screen review middle 2).
  expect((await columnsInView(page, 'hsp-table')).slice(0, 4)).toEqual(['rank', 'bitscore', 'evalue', 'frames']);
  await clickKeepsScroll('hsp-table', hspRows(page).nth(Math.min(1, (await hspRows(page).count()) - 1)));
  for (const table of ['subject-table', 'hsp-table'] as const) {
    await show(page, 'hits');
    // Each value is under its header.
    const offsets = await tableLocator(page, table)
      .locator('.table-scroll')
      .evaluate((scroll) => {
        const row = scroll.querySelector('.table-row')!;
        return [...scroll.querySelectorAll<HTMLElement>('.table-head [data-col]')].map((head) => {
          const cell = row.querySelector<HTMLElement>(`[data-field="${head.dataset['col']}"]`);
          return `${head.dataset['col']} ${cell === null ? 'missing' : Math.round(cell.getBoundingClientRect().left - head.getBoundingClientRect().left)}`;
        });
      });
    expect(offsets.filter((offset) => !offset.endsWith(' 0'))).toEqual([]);
    // Sort headers are touch targets of at least 24 px (WCAG 2.5.8).
    for (const button of await page.locator('.sort-button').all()) expect((await button.boundingBox())!.height).toBeGreaterThanOrEqual(24);
  }

  // The Graphic Summary, the dot plot, the run details and the outputs.
  await show(page, 'hits');
  await expect(page.getByTestId('graphic-canvas')).toHaveAttribute('data-rows', /^[1-9]/);
  await expectNoSideScroll(page, 'graphic summary');
  await show(page, 'dotplot');
  await expect(page.getByTestId('dotplot-canvas')).toHaveAttribute('data-segments', /^[1-9]/);
  await expectNoSideScroll(page, 'dot plot');
  // The HSP popup is under the plot on a phone, not over it (W4b screen review L10).
  await page.getByTestId('dotplot-canvas').focus();
  await page.keyboard.press('Enter');
  const popup = page.getByTestId('dotplot-popup');
  await expect(popup).toHaveAttribute('data-place', 'below');
  await expect(popup).toBeFocused();
  expect((await popup.boundingBox())!.y).toBeGreaterThanOrEqual((await page.getByTestId('dotplot-canvas').boundingBox())!.y + (await page.getByTestId('dotplot-canvas').boundingBox())!.height);
  await expectNoSideScroll(page, 'dot plot popup');
  await page.keyboard.press('Escape');
  await expect(popup).toHaveCount(0);
  await show(page, 'details');
  await expect(page.getByTestId('run-details')).toBeVisible();
  await expectNoSideScroll(page, 'run details');
  await showOutput(page, 1, 0, false);
  await expectNoSideScroll(page, 'outputs');

  // "Run LOSAT" again from the search tab, the page scrolled to its end, while the results of run 1
  // are read: the heading of the new run's page comes into view.
  await page.getByTestId('tab-search').click();
  await page.evaluate(() => window.scrollTo(0, document.documentElement.scrollHeight));
  await submit(page);
  await expect(page.getByTestId('tab-results')).toHaveAttribute('aria-selected', 'true');
  await expect(heading).toBeFocused();
  await expect(page.getByTestId('run-2-option')).toHaveCount(1);
  await expect(heading).toBeInViewport({ ratio: 1 });
});

// Long option names (line WQA's sweep 2, S2-1, 2026-11-20): a name was one box that could not break, so that at 320 and
// 360 px -min_raw_gapped_score made Run details' Arguments and the results' Options line wider than the window (in the
// three engines; -max_target_seqs in Chromium). A name stays whole where its line holds it, goes whole to the next line
// where that one does, and breaks at its line's end only where it is longer than a line, never after its hyphen. Below
// 480 px each label of Run details and of the header block is above its value, so that at 320 and 390 px these names
// are whole there (S2-1 round 2: beside the labels, "-min_raw_gap" "ped_score" read as wrong).
test('long option names: from 320 to 1280 px the results are no wider than the window, and a name is whole where its line holds it', async ({
  page,
}) => {
  // -export_search_strategy and -logfile make files of the run, which the FakeEngine does not make. Each file is shown
  // under its option's name, with its own (long) name (the strategy file since line RG item F1w).
  const extra = `-min_raw_gapped_score 20 -off_diagonal_range 0${BUILD_HAS_ENGINE ? ' -export_search_strategy strategy.asn -logfile a_log_file_name_longer_than_a_line.log' : ''}`;
  await program(page, 'blastn');
  await paste(page, 'query', `>q1\n${A}\n`);
  await paste(page, 'subject', `>s1\n${S1}\n`);
  await openParameters(page);
  await page.getByTestId('param-max_target_seqs').selectOption('10');
  await page.getByTestId('param-extra').fill(extra);
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await run(page, 1);
  await openRun(page, 1);
  const longNames = ['-max_target_seqs', '-min_raw_gapped_score', '-off_diagonal_range', ...(BUILD_HAS_ENGINE ? ['-export_search_strategy', '-logfile'] : [])];
  await expect(page.getByTestId('results-run-options').locator('.option-name')).toHaveText(longNames);
  for (const width of [320, 360, 390, 768, 1280]) {
    await page.setViewportSize({ width, height: 800 });
    for (const tab of ['hits', 'details', 'outputs', ...(BUILD_HAS_ENGINE ? ['run files' as const] : [])] as const) {
      if (tab === 'run files') await page.getByTestId('format-run-files').click();
      else await show(page, tab);
      const state = `${tab} at ${width} px`;
      await expectNoSideScroll(page, state);
      // Each option name shown: the width of its line (its block's content box), its own width on one line, the lines
      // it takes, and whether its hyphen and first letter share a line.
      const names = await page.evaluate(() =>
        [...document.querySelectorAll<HTMLElement>('.option-name')]
          .filter((name) => name.getClientRects().length > 0)
          .map((name) => {
            let block = name.parentElement!;
            while (getComputedStyle(block).display.startsWith('inline') || getComputedStyle(block).display === 'contents') block = block.parentElement!;
            const style = getComputedStyle(block);
            const line = block.clientWidth - parseFloat(style.paddingLeft) - parseFloat(style.paddingRight);
            const probe = document.createElement('span');
            probe.textContent = name.textContent;
            probe.style.cssText = 'position: absolute; visibility: hidden; white-space: nowrap';
            name.parentElement!.append(probe);
            const own = probe.getBoundingClientRect().width;
            probe.remove();
            // The lines of a range: the tops of its characters' boxes.
            const linesOf = (range: Range) => new Set([...range.getClientRects()].filter((rect) => rect.width > 0).map((rect) => Math.round(rect.top))).size;
            const range = document.createRange();
            range.selectNodeContents(name);
            const lines = linesOf(range);
            // The hyphen and the letter after it, wherever their text nodes are.
            const texts: Text[] = [];
            const walker = document.createTreeWalker(name, NodeFilter.SHOW_TEXT);
            for (let node = walker.nextNode(); node !== null; node = walker.nextNode()) texts.push(node as Text);
            const at = (offset: number): [Text, number] => {
              let rest = offset;
              for (const text of texts) {
                if (rest <= text.length) return [text, rest];
                rest -= text.length;
              }
              return [texts.at(-1)!, texts.at(-1)!.length];
            };
            range.setStart(...at(0));
            range.setEnd(...at(2));
            const hyphen = linesOf(range);
            const box = name.getBoundingClientRect();
            const listed = name.closest('[data-testid="run-details"], [data-testid="results-run-options"]') !== null;
            return { text: name.textContent ?? '', line, own, lines, hyphen, right: box.right, listed };
          }),
      );
      const inner = await page.evaluate(() => window.innerWidth);
      for (const name of names) {
        const which = `${state}: ${name.text} (${Math.round(name.own)} px in a line of ${Math.round(name.line)} px)`;
        expect(name.right, `${which} reaches beyond the window`).toBeLessThanOrEqual(inner + 0.5);
        expect(name.hyphen, `${which} is broken after its hyphen`).toBe(1);
        if (name.own <= name.line) expect(name.lines, `${which} is broken although its line holds it`).toBe(1);
        // On a phone, Run details and the Options line give each value the whole width: no name breaks there.
        if (width <= 390 && name.listed) expect(name.lines, `${which} is broken in Run details or the Options line`).toBe(1);
      }
      expect(names.map((name) => name.text)).toEqual(expect.arrayContaining(longNames));
    }
  }
  // The command as text, its lines broken on a phone, keeps its words on one line (a copy of it can be pasted into a shell).
  await page.setViewportSize({ width: 320, height: 800 });
  await show(page, 'details');
  const argv = page.getByTestId('run-argv');
  expect((await argv.innerText()).trim()).toBe(((await argv.textContent()) ?? '').trim());
});

test('the Outputs view lays out blocks of lines near the view, and shows, finds and selects every line', async ({ page, browserName }) => {
  test.skip(!BUILD_HAS_ENGINE, 'an output of many lines');
  await openSearch(page);
  await program(page, 'tblastx');
  await openFiles(page, 'query', [{ name: 'q.fasta', text: fasta('small_test.fasta') }]);
  await openFiles(page, 'subject', [{ name: 's.fasta', text: fasta('small_test.fasta') }]);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await expect(page.getByTestId('results-hits')).toHaveAttribute('data-run', '1');
  const output = page.getByTestId('result-output');
  // A block says when the browser starts or stops skipping its contents: heard from before the Outputs open, whose
  // first output is the run's own (0), so that its blocks' first events are heard too.
  await page.evaluate(() => {
    const skipped = new WeakMap<EventTarget, boolean>();
    (window as unknown as { skippedBlocks: typeof skipped }).skippedBlocks = skipped;
    document.addEventListener(
      'contentvisibilityautostatechange',
      (event) => skipped.set(event.target!, (event as Event & { skipped: boolean }).skipped),
      true,
    );
  });
  await page.getByTestId('results-view-outputs').click();
  // Outfmt 6 after 0: the blocks of one output do not keep the heights of the other's.
  for (const format of [0, 6, 0] as const) {
    await page.getByTestId('output-format').selectOption(String(format));
    await expect(output).toHaveAttribute('data-shown', `1:${format}`);
    const view = await output.evaluate(async (element, format) => {
      const frame = () => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
      // The page marks the blocks that a selection spans when it hears that the selection changed: the
      // browser queues that event as a task, and WebKit can let more than two frames go by before it runs
      // it (CI, 2026-12-07: the marks of the last change not yet there). A change waits for the event,
      // which the page's own listener hears in the same dispatch, then for the frames. Each change here
      // leaves a selection unlike the one before, so the event comes; one that does not ends the test
      // with what changed, not with the test's timeout.
      const change = async (what: string, changeSelection: () => void) => {
        let timer = 0;
        const heard = new Promise((resolve, reject) => {
          document.addEventListener('selectionchange', resolve, { once: true });
          timer = window.setTimeout(() => reject(new Error(`no selectionchange within 10 s of ${what}`)), 10_000);
        });
        changeSelection();
        await heard.finally(() => window.clearTimeout(timer));
        await frame();
      };
      await frame();
      const blocks = [...element.children];
      const text = element.textContent ?? '';
      const { skippedBlocks } = window as unknown as { skippedBlocks: WeakMap<EventTarget, boolean> };
      const skipped = (block: Element) => skippedBlocks.get(block) === true;
      // The browser tells a block whether it skips its contents in an event that it queues after a
      // rendering update, as it queues `selectionchange`, so it too can come frames later. A block's
      // state is read once its first event has come; one that does not come ends the test with the
      // block's name.
      const toldSkipped = async (block: Element, what: string) => {
        if (!skippedBlocks.has(block)) {
          let timer = 0;
          await new Promise((resolve, reject) => {
            block.addEventListener('contentvisibilityautostatechange', resolve, { once: true });
            timer = window.setTimeout(() => reject(new Error(`no contentvisibilityautostatechange within 10 s for ${what}`)), 10_000);
          }).finally(() => window.clearTimeout(timer));
        }
        return skipped(block);
      };
      const marked = () => element.querySelectorAll('.output-chunk-selected').length;
      const style = getComputedStyle(element);
      const lineHeight = blocks[0]!.getBoundingClientRect().height / (blocks[0]!.textContent!.split('\n').length - 1);
      const selection = document.getSelection()!;
      const lastLine = text.trimEnd().split('\n').at(-1)!;
      // Checked for outfmt 0, whose last block is far below the view (the blocks are new with each format).
      const lastSkipped = format === 0 && blocks.length > 2 ? await toldSkipped(blocks.at(-1)!, 'the last block of outfmt 0') : null;
      // Two lines over the boundary of the first two blocks: those two are laid out, the last not.
      const range = document.createRange();
      range.setStart(blocks[0]!.firstChild!, blocks[0]!.textContent!.length - 2);
      range.setEnd(blocks[1]!.firstChild!, 2);
      await change('the range over the boundary', () => {
        selection.removeAllRanges();
        selection.addRange(range);
      });
      const overBoundary = { marked: marked(), lastSkipped: blocks.length > 2 ? skipped(blocks.at(-1)!) : null };
      await change('selecting all the output', () => selection.selectAllChildren(element));
      // Firefox on Windows writes a selection's text with the system's line ends (CRLF).
      const all = { marked: marked(), chars: selection.toString().replaceAll('\r\n', '\n').trimEnd().length };
      await change('removing that selection', () => selection.removeAllRanges());
      const found = (window as unknown as { find(text: string): boolean }).find(lastLine);
      selection.removeAllRanges();
      await frame();
      return {
        blocks: blocks.length,
        lines: text.split('\n').length - 1,
        lineHeight,
        contentHeight: element.scrollHeight - parseFloat(style.paddingTop) - parseFloat(style.paddingBottom),
        chars: text.trimEnd().length,
        lastSkipped,
        overBoundary,
        all,
        found,
        markedAfter: marked(),
      };
    }, format);
    expect(view.blocks).toBeGreaterThan(1);
    if (format === 0) {
      expect(view.lastSkipped).toBe(true);
      expect(view.overBoundary).toEqual({ marked: 2, lastSkipped: true });
    }
    expect(Math.round(view.contentHeight / view.lineHeight)).toBe(view.lines);
    expect(view.all).toEqual({ marked: view.blocks, chars: view.chars });
    expect(view.found).toBe(true);
    expect(view.markedAfter).toBe(0);
  }
  // Select all of the page, as the keyboard does, with the output's end in it (WPE WebKit binds
  // no key to the command).
  await output.click();
  if (browserName === 'webkit') await page.evaluate(() => document.execCommand('selectAll'));
  else await page.keyboard.press('ControlOrMeta+a');
  // Every block is marked when the page hears of the selection, which can be frames later (above); the
  // selection's text is read two frames after that, as above.
  await expect(output.locator('.output-chunk-selected')).toHaveCount(await output.locator('.output-chunk').count());
  const hasLast = await output.evaluate(async (element) => {
    await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
    const last = (element.textContent ?? '').trimEnd().split('\n').at(-1)!;
    return document.getSelection()!.toString().includes(last);
  });
  expect(hasLast).toBe(true);
});

// The browser can remove the stored results under an open tab (clearing the site's data, or some of the files). The
// Outputs then show no text of another format: reading an output, Download and "Download All" say why, as the Results do
// when they are opened again (WA2-BR-01). Playwright's WebKit refuses OPFS in its default (incognito) contexts, and the
// application keeps results in memory there.
test('after the browser removed the stored results, the Outputs, Download and Download All say why, and show no other format', async ({ page }) => {
  // A failure that reaches no message reaches the page as an uncaught error.
  const uncaught: string[] = [];
  page.on('pageerror', (error) => uncaught.push(String(error)));
  await program(page, 'blastn');
  await paste(page, 'query', `>q1\n${A}\n`);
  await paste(page, 'subject', `>s1\n${S1}\n`);
  test.skip((await storageStarted(page)) !== 'opfs', 'this browser keeps results in memory');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  const [session] = await sessionDirectories(page);
  const runDirectory = (files: readonly string[]) => [...new Set(files.filter((f) => f.startsWith('runs/')).map((f) => f.split('/')[1]!))];
  const [first] = runDirectory(await sessionFiles(page, session!));
  await page.getByTestId('tab-search').click();
  await submit(page);
  await waitStatus(page, 2, 'completed');
  expect(runDirectory(await sessionFiles(page, session!))).toHaveLength(2);
  await showOutput(page, 1, 6);
  const output = page.getByTestId('result-output');
  const problem = page.getByTestId('outputs-problem');
  await expect(output).not.toHaveText('');
  await expect(problem).toHaveCount(0);
  // The stored results of run 1 go; run 2's stay. A synchronous access handle holds its file for a moment after it is
  // closed: the removal is tried again.
  await expect
    .poll(
      () =>
        page.evaluate(
          async ({ tmp, session, run }) => {
            try {
              const runs = await (await (await navigator.storage.getDirectory()).getDirectoryHandle(tmp)).getDirectoryHandle(session);
              await (await runs.getDirectoryHandle('runs')).removeEntry(run, { recursive: true });
              return 'removed';
            } catch (error) {
              return (error as Error).name;
            }
          },
          { tmp: TMP_DIRECTORY, session: session!, run: first! },
        ),
      { timeout: 10_000 },
    )
    .toBe('removed');
  const removed = RESULTS_REMOVED_MESSAGE;
  const downloads: string[] = [];
  page.on('download', (download) => downloads.push(download.suggestedFilename()));

  // Download of the output shown says why next to its button, under the text, which stays.
  await page.getByTestId('export-output').click();
  await expect(problem).toHaveText(`Not saved: ${removed}`);
  await expect(output).toHaveAttribute('data-shown', '1:6');
  const box = async (testid: string) => (await page.getByTestId(testid).boundingBox())!;
  expect((await box('outputs-problem')).y).toBeGreaterThanOrEqual((await box('result-output')).y + (await box('result-output')).height);
  expect((await box('outputs-problem')).y + (await box('outputs-problem')).height).toBeLessThanOrEqual((await box('export-output')).y);

  // Another format: its command, the reason, and no text of the format shown before.
  await page.getByTestId('output-format').selectOption('0');
  await expect(problem).toHaveAttribute('data-failed', '1:0');
  await expect(problem).toHaveText(`The results of run 1 could not be read: ${removed}`);
  await expect(output).toHaveCount(0);
  await expect(page.getByTestId('output-format')).toHaveValue('0');
  await expect(page.getByTestId('result-command')).toHaveText(
    commandPattern('losat blastn -query ', { source: madeName(1, 'blastn', 'query') }, ' -subject ', { source: madeName(1, 'blastn', 'subject') }, ' -outfmt 0'),
  );
  // Download saves nothing and says why, in the same place.
  await page.getByTestId('export-output').click();
  await expect(problem).toHaveText(`Not saved: ${removed}`);
  await expect(output).toHaveCount(0);
  // The format shown before cannot be read either.
  await page.getByTestId('output-format').selectOption('6');
  await expect(problem).toHaveAttribute('data-failed', '1:6');
  await expect(problem).toHaveText(`The results of run 1 could not be read: ${removed}`);
  await expect(output).toHaveCount(0);
  // "Download All" says why under the run's line, where its list was.
  await page.getByTestId('results-download-all').click();
  await page.getByTestId('results-download-menu').getByTestId('results-download-7').click();
  await expect(page.getByTestId('results-download-problem')).toHaveText(`Not saved: ${removed}`);
  await expect(page.getByTestId('results-download-all')).toBeFocused();
  expect(downloads).toEqual([]);
  // The message stays on the run's line in the other tabs, and goes when the run picker shows another run, whose
  // outputs are read and saved.
  await page.getByTestId('results-view-hits').click();
  await expect(page.getByTestId('results-download-problem')).toHaveText(`Not saved: ${removed}`);
  await chooseRun(page, 2);
  await expect(page.getByTestId('results-download-problem')).toHaveCount(0);
  await showOutput(page, 2, 0, false);
  await expect(problem).toHaveCount(0);
  await page.getByTestId('export-output').click();
  await expect.poll(() => downloads).toEqual([expect.stringMatching(/^losat-run2-blastn-.*\.outfmt0\.txt$/)]);
  await expect(problem).toHaveCount(0);
  expect(uncaught).toEqual([]);
});

// The output of the argv's own -outfmt (WA2-OP-03, Owner 2026-11-05): -outfmt 6 or 7 with fields in Additional
// options adds it to the Outputs, Download and "Download All", named by its value, and to the commands of Run details; the
// formats of every run keep their commands. With the engine, its text is the native CLI's for the same argv (the same
// commit, one thread), in BLASTN and BLASTP.
test("Additional options' -outfmt with fields adds its output to the Outputs, Download and Download All", async ({ page }, testInfo) => {
  const extra = page.getByTestId('param-extra');
  const validation = page.getByTestId('argv-validation');
  await openParameters(page);
  await program(page, 'blastn');
  await extra.fill('-num_threads 2');
  await expect(validation).toHaveText('-num_threads is set in the form: Threads');
  // Test protein: N-terminal part of E. coli AsnA (RefSeq NP_418200.1), Cys51 changed to Ala.
  const protein = '>q protein query\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQ\n';
  const inputs = {
    blastn: [`>q1 first query\n${A}\n`, `>s1 first subject\n${S1}\n`],
    blastp: [protein, '>s protein subject\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ\n'],
  } as const;
  const cases = BUILD_HAS_ENGINE
    ? (['blastn', 'blastp'] as const).flatMap((id) => ['6 qseqid sseqid pident', '7 std qcovs'].map((outfmt) => [id, outfmt] as const))
    : ([['blastn', '6 qseqid sseqid']] as const);
  if (BUILD_HAS_ENGINE && NATIVE === undefined) testInfo.annotations.push({ type: 'skip', description: `The text of the outputs: ${NO_NATIVE_REASON}` });
  const downloads: Download[] = [];
  page.on('download', (download) => downloads.push(download));
  const output = page.getByTestId('result-output');
  const command = page.getByTestId('result-command');
  for (const [index, [id, outfmt]] of cases.entries()) {
    const run = index + 1;
    if (run > 1) await page.getByTestId('tab-search').click();
    await program(page, id);
    await paste(page, 'query', inputs[id][0]);
    await paste(page, 'subject', inputs[id][1]);
    await openParameters(page);
    await extra.fill(`-outfmt '${outfmt}'`);
    await expect(validation).toHaveAttribute('data-state', 'ok');
    await submit(page);
    await waitStatus(page, run, 'completed');
    await chooseRun(page, run);
    await page.getByTestId('results-view-outputs').click();
    // The run's own -outfmt comes first in the Output format (WUX-3 design §5.4).
    await expect(page.getByTestId('output-format')).toHaveValue('own');
    await expect(page.getByTestId('output-format-own')).toHaveText(formatLabel(outfmt));
    await expect(output).toHaveAttribute('data-shown', `${run}:${outfmt}`);
    const names = inputNames((await command.textContent()) ?? '');
    await expect(command).toHaveText(
      commandPattern(`losat ${id} -query `, { source: madeName(run, id, 'query') }, ' -subject ', { source: madeName(run, id, 'subject') }, ` -outfmt '${outfmt}'`),
    );
    await expect(page.getByTestId('export-output')).toHaveText('Download');
    const text = (await output.textContent()) ?? '';
    if (!BUILD_HAS_ENGINE) expect(text).toContain(`# -outfmt ${outfmt}\n`);
    else if (NATIVE !== undefined) {
      const directory = testInfo.outputPath(`custom-${run}`);
      mkdirSync(directory, { recursive: true });
      writeFileSync(join(directory, names.query), inputs[id][0]);
      writeFileSync(join(directory, names.subject), inputs[id][1]);
      const cli = spawnSync(NATIVE, [id, '-query', names.query, '-subject', names.subject, '-outfmt', outfmt, '-num_threads', '1'], { cwd: directory });
      expect(cli.status, String(cli.stderr)).toBe(0);
      expect(text, `${id} -outfmt '${outfmt}'`).toBe(String(cli.stdout));
      expect(text.length).toBeGreaterThan(0);
    }
    // The formats of every run: their own -outfmt in place of the argv's.
    await page.getByTestId('output-format').selectOption('6');
    await expect(output).toHaveAttribute('data-shown', `${run}:6`);
    await expect(command).toHaveText(`losat ${id} -query ${names.query} -subject ${names.subject} -outfmt 6`);
    // Download and "Download All" save it byte for byte, as BLAST+'s custom format of its number.
    await page.getByTestId('output-format').selectOption('own');
    await expect(output).toHaveAttribute('data-shown', `${run}:${outfmt}`);
    await page.getByTestId('export-output').click();
    await page.getByTestId('results-download-all').click();
    const item = page.getByTestId('results-download-menu').getByTestId('results-download-custom');
    await expect(item).toHaveText(`${outfmt} — ${outfmt.startsWith('7') ? 'Tabular with comment lines' : 'Tabular'}`);
    await item.click();
    await expect.poll(() => downloads.length).toBe(2 * run);
    for (const download of downloads.slice(-2)) {
      expect(download.suggestedFilename()).toMatch(new RegExp(`^losat-run${run}-${id}-.*\\.outfmt${outfmt[0]}-custom\\.txt$`));
      expect(readFileSync((await download.path())!, 'utf8')).toBe(text);
    }
    // Run details: the run's own command only.
    await page.getByTestId('results-view-details').click();
    await expect(page.getByTestId('run-command-7')).toHaveCount(0);
    await expect(page.getByTestId('run-command-custom')).toHaveText(`losat ${id} -query ${names.query} -subject ${names.subject} -outfmt '${outfmt}'`);
  }
  // A run without -outfmt has the formats of every run only.
  await chooseRun(page, 1);
  await page.getByTestId('tab-search').click();
  await extra.fill('');
  await submit(page);
  await waitStatus(page, cases.length + 1, 'completed');
  await chooseRun(page, cases.length + 1);
  await page.getByTestId('results-view-outputs').click();
  const last = cases[cases.length - 1]![0];
  await expect(page.getByTestId('output-format')).toHaveValue('0');
  await expect(page.getByTestId('output-format').locator('option')).toHaveText(offeredFormats(last).map((number) => formatLabel(String(number))));
  await page.getByTestId('results-download-all').click();
  // The formats offered (`offeredFormats`), and the query and subject that were pasted: files of LOSAT's that the command
  // names (line WQA's D22).
  await expect(page.getByTestId('results-download-menu').getByRole('button')).toHaveText([
    ...offeredFormats(last).map((number) => formatLabel(String(number))),
    new RegExp(`^${madeName(cases.length + 1, cases[cases.length - 1]![0], 'query')} \\(-query\\)$`),
    new RegExp(`^${madeName(cases.length + 1, cases[cases.length - 1]![0], 'subject')} \\(-subject\\)$`),
  ]);
});

/** A SAM document without the CL tag of its @PG line, where the CLI writes its own command line (the SAM rows' rule). */
const withoutCl = (sam: string) => sam.replace(/(\n@PG\tID:0\tVN:[^\t\n]*)\tCL:[^\n]*?(\tPN:blastn\n)/, '$1$2');

// Every other format that the CLI writes (W11, Owner 2026-11-05 "all output formats"): Additional options' -outfmt adds
// its output to the Outputs, Download (with the format's extension) and "Download All" (BLAST+'s name of the format). A
// binary output (outfmt 9, and the ZIP archive of the files of 13 and 14) is saved, not shown. With the engine, the output
// is the native CLI's for the same argv (SAM without the command line of its @PG line, which is each one's own; for 13 and
// 14 the files of `-out results`, the master file as results.json or results.xml), in BLASTN, BLASTP and BLASTX.
test("Additional options' -outfmt of another format adds its output to the Outputs, Download and Download All", async ({ page }, testInfo) => {
  const extra = page.getByTestId('param-extra');
  const validation = page.getByTestId('argv-validation');
  const protein = '>q protein query\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQ\n';
  const inputs = {
    blastn: [`>q1 first query\n${A}\n`, `>s1 first subject\n${S1}\n`],
    blastp: [protein, '>s protein subject\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ\n'],
    blastx: [fasta('outfmt0/pd_sub_q.fna').toString('utf8'), fasta('outfmt0/pd_sub_p.faa').toString('utf8')],
  } as const;
  type Case = readonly [keyof typeof inputs, string, string, string];
  // Program, -outfmt, the file's extension, and BLAST+'s name of the format.
  const all: readonly Case[] = [
    ['blastn', '5', 'outfmt5.xml', 'BLAST XML'],
    ['blastn', '9', 'outfmt9.asnb', 'Seqalign (Binary ASN.1)'],
    ['blastn', '11', 'outfmt11.asn', 'BLAST archive (ASN.1)'],
    ['blastn', '17 SQ', 'outfmt17-custom.sam', 'Sequence Alignment/Map (SAM)'],
    ['blastp', '10 qseqid sseqid evalue', 'outfmt10-custom.csv', 'Comma-separated values'],
    ['blastn', '13', 'outfmt13.zip', 'Multiple-file BLAST JSON'],
    ['blastp', '12', 'outfmt12.json', 'Seqalign (JSON)'],
    ['blastp', '14', 'outfmt14.zip', 'Multiple-file BLAST XML2'],
    ['blastx', '11', 'outfmt11.asn', 'BLAST archive (ASN.1)'],
    ['blastx', '15', 'outfmt15.json', 'Single-file BLAST JSON'],
    ['blastx', '20', 'outfmt20.csv', 'Comma-separated values with header lines'],
  ];
  const cases = BUILD_HAS_ENGINE ? all : all.filter(([, outfmt]) => ['5', '9', '13'].includes(outfmt));
  if (BUILD_HAS_ENGINE && NATIVE === undefined) testInfo.annotations.push({ type: 'skip', description: `The bytes of the outputs: ${NO_NATIVE_REASON}` });
  const downloads: Download[] = [];
  page.on('download', (download) => downloads.push(download));
  const output = page.getByTestId('result-output');
  for (const [index, [id, outfmt, extension, name]] of cases.entries()) {
    const run = index + 1;
    const binary = ['9', '13', '14'].includes(outfmt);
    const files = outfmt === '13' || outfmt === '14';
    if (run > 1) await page.getByTestId('tab-search').click();
    await program(page, id);
    await paste(page, 'query', inputs[id][0]);
    await paste(page, 'subject', inputs[id][1]);
    await openParameters(page);
    await extra.fill(outfmt.includes(' ') ? `-outfmt '${outfmt}'` : `-outfmt ${outfmt}`);
    await expect(validation).toHaveAttribute('data-state', 'ok');
    await submit(page);
    await waitStatus(page, run, 'completed');
    await chooseRun(page, run);
    await page.getByTestId('results-view-outputs').click();
    // The run's own -outfmt comes first in the Output format (WUX-3 design §5.4).
    await expect(page.getByTestId('output-format')).toHaveValue('own');
    await expect(page.getByTestId('output-format-own')).toHaveText(formatLabel(outfmt));
    await expect(page.getByTestId('export-output')).toHaveText('Download');
    if (binary) await expect(output).toHaveCount(0);
    else await expect(output).toHaveAttribute('data-shown', `${run}:${outfmt}`);
    const text = binary ? '' : ((await output.textContent()) ?? '');
    await page.getByTestId('export-output').click();
    await page.getByTestId('results-download-all').click();
    const item = page.getByTestId('results-download-menu').getByTestId('results-download-custom');
    await expect(item).toHaveText(`${outfmt} — ${name}`);
    await item.click();
    await expect.poll(() => downloads.length).toBe(2 * run);
    const saved: Buffer[] = [];
    for (const download of downloads.slice(-2)) {
      expect(download.suggestedFilename()).toMatch(new RegExp(`^losat-run${run}-${id}-.*\\.${extension.replace('.', '\\.')}$`));
      saved.push(readFileSync((await download.path())!));
    }
    expect(saved[0]!.equals(saved[1]!)).toBe(true);
    if (!binary) expect(saved[0]!.toString('utf8')).toBe(text);
    // The names that the run's command gives its pasted inputs (the run's own, DECISIONS 44).
    await page.getByTestId('results-view-details').click();
    const names = inputNames((await page.getByTestId('run-argv').textContent()) ?? '');
    expect(names.query).toMatch(new RegExp(`^${madeName(run, id, 'query')}$`));
    if (!BUILD_HAS_ENGINE) expect(saved[0]!.toString('utf8')).toContain(`# -outfmt ${outfmt}\n`);
    else if (NATIVE !== undefined) {
      const directory = testInfo.outputPath(`format-${run}`);
      mkdirSync(directory, { recursive: true });
      writeFileSync(join(directory, names.query), inputs[id][0]);
      writeFileSync(join(directory, names.subject), inputs[id][1]);
      const out = files ? ['-out', 'results'] : [];
      const cli = spawnSync(NATIVE, [id, '-query', names.query, '-subject', names.subject, '-outfmt', outfmt, '-num_threads', '1', ...out], { cwd: directory });
      expect(cli.status, String(cli.stderr)).toBe(0);
      expect(saved[0]!.length).toBeGreaterThan(0);
      if (files) {
        const entries = storedZipEntries(saved[0]!);
        const expected = resultsFiles(directory, outfmt);
        expect(expected.length).toBeGreaterThan(1);
        expect(entries.map(([name]) => name)).toEqual(expected.map(([name]) => name));
        for (const [index, [name, bytes]] of entries.entries()) expect(bytes.equals(expected[index]![1]), name).toBe(true);
      } else if (outfmt.startsWith('17')) {
        // The run's own command line: the argv that the engine ran, with the form's threads.
        expect(text).toContain(`\tCL:losat ${id} -query ${names.query} -subject ${names.subject} -outfmt ${outfmt} -num_threads `);
        expect(withoutCl(text), `${id} -outfmt '${outfmt}'`).toBe(withoutCl(String(cli.stdout)));
      } else expect(saved[0]!.equals(cli.stdout), `${id} -outfmt '${outfmt}'`).toBe(true);
    }
    // Run details: the command of the output.
    await page.getByTestId('results-view-details').click();
    await expect(page.getByTestId('run-command-custom')).toHaveText(
      `losat ${id} -query ${names.query} -subject ${names.subject} -outfmt ${outfmt.includes(' ') ? `'${outfmt}'` : outfmt}${files ? ' -out results' : ''}`,
    );
  }
});

// A format made from the run's archive (WUX-3 design §5.4; PR-2 review round 1, B M1, B L3-L5; line WUX's D-33-2,
// 2026-12-09): before it is made the Outputs say that Download makes it; Download shows its progress, which Cancel ends
// with nothing to tell; a second Download of a made format saves it at once. SAM's tags go in the order they were ticked.
// The made bytes are made-formats.spec.ts's (engine build); here the FakeEngine's tool run waits on the page's timers.
test('a made format: Download shows its progress, Cancel ends it, a second Download is at once, and tags keep their order', fakeEngineOnly("the FakeEngine's runs wait on the page's timers, which the test holds"), async ({ page }) => {
  await page.clock.install();
  await openSearch(page);
  // Run 1 writes -outfmt 5 as its own value (stored, served as written); run 2 is a default run, whose archive the
  // FakeEngine writes (stream 13), and from which 5 is made.
  for (const run of [1, 2]) {
    if (run > 1) await page.getByTestId('tab-search').click();
    await program(page, 'blastn');
    await paste(page, 'query', `>q1 first query\n${A}\n`);
    await paste(page, 'subject', `>s1 first subject\n${S1}\n`);
    await openParameters(page);
    await page.getByTestId('param-extra').fill(run === 1 ? '-outfmt 5' : '');
    await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
    await submit(page);
    await waitStatus(page, run, 'completed');
  }
  const format = page.getByTestId('output-format');
  const progress = page.getByTestId('format-progress');
  const notMade = page.getByTestId('outputs-not-made');
  const download = page.getByTestId('export-output');

  // B L5: each run's Outputs open on the run's own value, not on the value chosen for another run: run 1's 5, chosen
  // first; run 2's first, 0.
  await chooseRun(page, 2);
  await page.getByTestId('results-view-outputs').click();
  await expect(format).toHaveValue('0');
  await format.selectOption('6');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-outputs').click();
  await expect(format).toHaveValue('own');
  await chooseRun(page, 2);
  await page.getByTestId('results-view-outputs').click();
  await expect(format).toHaveValue('0');
  await expect(notMade).toHaveCount(0);

  // D-33-2: a format that the run did not store says that Download makes it, in place of its text.
  await format.selectOption('5');
  await expect(notMade).toHaveText("Download makes this format from the search's archive.");
  await expect(page.getByTestId('result-output')).toHaveCount(0);

  // B M1: the making holds while the page's clock does: its progress line shows, and Cancel ends it.
  await page.clock.pauseAt((await page.evaluate(() => Date.now())) + 1000);
  await download.click();
  await expect(progress).toBeVisible();
  await expect(page.getByTestId('format-progress-phase')).toHaveText('Formatting outfmt 5…');
  await expect(page.getByTestId('format-progress-elapsed')).toBeVisible();
  await expect(notMade).toHaveCount(0);
  await page.getByTestId('format-progress-cancel').click();
  await expect(progress).toHaveCount(0);
  await expect(notMade).toBeVisible();
  // The user's Cancel is no failure: no "Not saved: run <id> was cancelled".
  await expect(page.getByTestId('outputs-problem')).toHaveCount(0);

  // Download makes it, then a second Download saves it at once: with the clock held, nothing is made again.
  await page.clock.resume();
  const [first] = await Promise.all([page.waitForEvent('download'), download.click()]);
  await expect(progress).toHaveCount(0);
  await expect(notMade).toHaveCount(0);
  await expect(page.getByTestId('result-output')).toHaveAttribute('data-shown', '2:5');
  await page.clock.pauseAt((await page.evaluate(() => Date.now())) + 1000);
  const [second] = await Promise.all([page.waitForEvent('download'), download.click()]);
  await expect(progress).toHaveCount(0);
  expect(readFileSync((await second.path())!).equals(readFileSync((await first.path())!))).toBe(true);
  await page.clock.resume();

  // B L3, B L4: SAM's tags are a group named Tags, and go into the command in the order they were ticked.
  await format.selectOption('17');
  const tags = page.getByRole('group', { name: 'Tags' });
  await tags.getByTestId('output-tag-SR').check();
  await tags.getByTestId('output-tag-SQ').check();
  const steps = ((await page.getByTestId('result-command').textContent()) ?? '').trim().split(' && ').map((step) => parseShellWords(step));
  expect(steps).toHaveLength(2);
  expect(steps[1]![steps[1]!.indexOf('-outfmt') + 1]).toBe('17 SR SQ');
});

// PR #2072 review round 2 L3: a tag of the run's own -outfmt 17, unticked and ticked again, goes back to its place in the
// run's own value, in either order: the output that the run wrote, served as written (one step on the Command: line).
test("a tag of the run's own -outfmt 17, ticked again, gives the run's own output", async ({ page }) => {
  await openSearch(page);
  const owns = ['17 SR SQ', '17 SQ SR'];
  for (const [index, own] of owns.entries()) {
    const run = index + 1;
    if (run > 1) await page.getByTestId('tab-search').click();
    await program(page, 'blastn');
    await paste(page, 'query', `>q1 first query\n${A}\n`);
    await paste(page, 'subject', `>s1 first subject\n${S1}\n`);
    await openParameters(page);
    await page.getByTestId('param-extra').fill(`-outfmt '${own}'`);
    await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
    await submit(page);
    await waitStatus(page, run, 'completed');
  }
  const output = page.getByTestId('result-output');
  const notMade = page.getByTestId('outputs-not-made');
  const outfmts = async () =>
    ((await page.getByTestId('result-command').textContent()) ?? '')
      .trim()
      .split(' && ')
      .map((step) => parseShellWords(step))
      .map((words) => words[words.indexOf('-outfmt') + 1]);
  for (const [index, own] of owns.entries()) {
    const run = index + 1;
    await chooseRun(page, run);
    await page.getByTestId('results-view-outputs').click();
    await expect(page.getByTestId('output-format')).toHaveValue('own');
    await expect(output).toHaveAttribute('data-shown', `${run}:${own}`);
    // The run's first tag: the one that, ticked again last, went after the other before this fix.
    const tag = page.getByRole('group', { name: 'Tags' }).getByTestId(`output-tag-${own.split(' ')[1]}`);
    await tag.uncheck();
    await expect(notMade).toBeVisible();
    await tag.check();
    await expect(output).toHaveAttribute('data-shown', `${run}:${own}`);
    await expect(notMade).toHaveCount(0);
    await expect.poll(outfmts).toEqual([own]);
  }
});

// On a phone's width, the output of a long -outfmt (fields, and one long delim= token) wraps in its tab, its command,
// Download and "Download All": no horizontal scrolling (W10).
test("the output of a long -outfmt fits a phone's width", async ({ page }) => {
  await page.setViewportSize({ width: 390, height: 844 });
  const outfmt = `7 delim=${'|'.repeat(60)} qseq sseq evalue bitscore score length pident nident mismatch positive gapopen gaps ppos btop`;
  await openParameters(page);
  await program(page, 'blastn');
  await paste(page, 'query', `>q1\n${A}\n`);
  await paste(page, 'subject', `>s1\n${S1}\n`);
  await page.getByTestId('param-extra').fill(`-outfmt '${outfmt}'`);
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-outputs').click();
  await expect(page.getByTestId('output-format')).toHaveValue('own');
  await expect(page.getByTestId('result-output')).toHaveAttribute('data-shown', `1:${outfmt}`);
  await page.getByTestId('results-download-all').click();
  await expect(page.getByTestId('results-download-custom')).toBeVisible();
  const wide = await page.evaluate(() => [document.documentElement.scrollWidth, window.innerWidth]);
  expect(wide[0], 'the page is wider than the window').toBeLessThanOrEqual(wide[1]!);
  // Columns and Delimiter, which make another value from the run's archive, fit too.
  for (const id of ['output-format', 'column-picker', 'output-delimiter', 'export-output', 'results-download-custom', 'result-command']) {
    const box = (await page.getByTestId(id).boundingBox())!;
    expect(box.x + box.width, id).toBeLessThanOrEqual(390);
  }
});
