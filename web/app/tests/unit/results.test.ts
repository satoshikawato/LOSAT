// The results screen's domain and application parts (S13): the HSP table and its index,
// sorting and filtering with engine values, the limits and the orientation, the
// approved difference from NCBI BLAST+ of a local subject's genetic code, and the ResultsBrowser's selection by HSP identity.
import { describe, expect, it, vi } from 'vitest';
import { computed, createSSRApp, nextTick, ref, shallowRef, type Component, type ComponentPublicInstance, type ShallowRef } from 'vue';
import { renderToString } from 'vue/server-renderer';
import { ARCHIVE_STREAM, CUSTOM_OUTPUT, recordIds, recordKeys, type MessagePlace, type StoredOutput } from 'losat/domain';
import { RunCancelledError, type HspRecord, type ProgramDescription } from 'losat/ports';
import { NotMadeError, type AppState, type Coordinator, type MadeOutput, type RunView, type ToolRunView } from '../../src/application/coordinator';
import { developmentBuildNote, noHspReason, ResultsBrowser, type ResultsDeps } from '../../src/application/results';
import { SessionFile } from '../../src/application/session-file';
import { archiveOf, formatProblem, formatSourceOf, keptOutputOf, keptOutputs } from '../../src/application/run-kept';
import type { DescriptionsSource, ExtractOptions, SequenceFilesState, SequencesSummary } from '../../src/application/sequence-files';
import { Store } from '../../src/application/store';
import type { ExtractionRegion } from '../../src/domain/extraction';
import { hspTable, out0Range, out6Range, frame, subjectSpan } from '../../src/domain/hsp-table';
import { commandWords, ncbiCommandWords, shellWords, type CommandInputs } from '../../src/domain/argv';
import { recordName, subjectLength } from '../../src/domain/dataset';
import { MadeOutfmt0Indexer } from '../../src/domain/made-outfmt0';
import { headingTitle } from '../../src/domain/outfmt0';
import { exportPrefix } from '../../src/domain/output-format';
import { htmlShownText } from '../../src/domain/outfmt0-html';
import { shownScores, splitOutfmt6Row } from '../../src/domain/outfmt6';
import {
  buildResultIndex,
  filterQuery,
  flagGiven,
  hitLimits,
  orientation,
  querySpan,
  sortHsps,
  sortSubjects,
  windowAround,
  type SubjectGroup,
  type SubjectSortKey,
} from '../../src/domain/result-index';
import { subjectTable, subjectValues } from '../../src/domain/subject-values';
import { approvedDifference, commandInputsNote, refusedByNcbi } from '../../src/domain/ncbi-difference';
import { readDifferenceText } from '../../src/domain/input-parts';
import { runInputRecord, type DatabaseSnapshot, type RunRecord, type RunSnapshot } from '../../src/domain/run';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import type { ArchiveLoss, FailedOutput } from '../../src/ports/data';
import { told } from '../../src/ui/announcer';
import { FASTA_FILES, type AskedFile, type FastaFileItem, type FastaFiles } from '../../src/ui/fasta-files';
import { NO_HSP_TEXT } from '../../src/ui/no-hsp-text';
import { NO_MARKS, subjectList, subjectPlace, type SubjectMarks } from '../../src/ui/subject-marks';
import { archiveProblemParts, NO_WARNINGS, placeParts, placeText, sentenceParts, warningsPlaceParts, warningsPlaceText } from '../../src/ui/message-place-text';
import AlignmentsView from '../../src/ui/AlignmentsView.vue';
import FastaDownload from '../../src/ui/FastaDownload.vue';
import HspTable from '../../src/ui/HspTable.vue';
import ResultNotices from '../../src/ui/ResultNotices.vue';
import ResultsPanel from '../../src/ui/ResultsPanel.vue';
import SubjectTable from '../../src/ui/SubjectTable.vue';
import { runSetup } from './support/component-setup';
import { optionText, renderHtml } from './support/ssr';

// --- a small run: two queries (the second without hits), three subjects ----------------------

interface Spec {
  readonly q: number;
  readonly s: number;
  readonly round?: number;
  /** psiblast's PHI-BLAST round: the HSP's pattern occurrence and the positions of every occurrence. */
  readonly occurrence?: readonly [number, readonly number[]];
  readonly bits: number;
  readonly e: number;
  readonly coords: readonly [number, number, number, number];
  readonly shown?: boolean;
  readonly frames?: readonly [number | null, number | null];
  /** The outfmt 6 texts of the E value and the bit score, where they are not the numbers as JavaScript writes them. */
  readonly text?: { readonly e?: string; readonly bits?: string };
  /** The outfmt 0 text of the subject's heading and of the HSP's section, where they are not the plain ones. */
  readonly out0?: { readonly heading?: string; readonly section?: string };
  /** NCBI's table has no row for the subject (at its first HSP). */
  readonly noValues?: true;
  /** The query has no letters (at the subject's first HSP): no Query Cover, its text `N/A` (NCBI's tabular qcovs). */
  readonly noCover?: true;
}

const SPECS: readonly Spec[] = [
  { q: 0, s: 1, bits: 90, e: 1e-20, coords: [1, 50, 101, 150] },
  { q: 0, s: 1, bits: 40, e: 1e-5, coords: [60, 80, 300, 280] },
  { q: 0, s: 0, bits: 70, e: 1e-12, coords: [5, 45, 1, 41] },
  { q: 0, s: 2, bits: 70, e: 1e-12, coords: [7, 7, 9, 9], shown: false },
];

/**
 * Stream 15 of the run: one line for each query, round and subject, and in a PHI-BLAST round for each pattern
 * occurrence and subject, with the occurrence, in the order of their first HSPs (as the engine writes it).
 */
function subjectLines(specs: readonly Spec[]): Uint8Array {
  const groups = new Map<string, Spec[]>();
  for (const spec of specs) {
    const key = `${spec.q}:${spec.round ?? 0}:${spec.occurrence?.[0] ?? 0}:${spec.s}`;
    groups.set(key, [...(groups.get(key) ?? []), spec]);
  }
  const lines = [...groups.values()].map((hsps) => {
    const { q, s, round, occurrence, noValues, noCover } = hsps[0]!;
    const best = hsps.reduce((a, b) => (b.bits > a.bits ? b : a));
    const total = hsps.reduce((sum, hsp) => sum + hsp.bits, 0);
    const cover = noCover ? null : 10 * (s + 1);
    const numbers = { max_score: best.bits, total_score: total, query_cover: cover, e_value: best.e, percent_identity: 90 + s };
    const text = { max_score: `${best.bits} bits`, total_score: `${total} bits`, query_cover: cover === null ? 'N/A' : `${cover}%`, e_value: `${best.e} E`, percent_identity: `${90 + s}.00%` };
    const none = { max_score: null, total_score: null, query_cover: null, e_value: null, percent_identity: null, text: null };
    return JSON.stringify({
      q_idx: q,
      s_idx: s,
      ...(round === undefined ? {} : { round }),
      ...(occurrence === undefined ? {} : { occurrence: occurrence[0] }),
      ...(noValues ? none : { ...numbers, text }),
    });
  });
  return new TextEncoder().encode(lines.map((line) => `${line}\n`).join(''));
}

function makeRun(specs: readonly Spec[] = SPECS) {
  let out6 = '';
  let out0 = 'header\n';
  const records: HspRecord[] = [];
  const ranks = new Map<string, number>();
  const headings = new Map<string, [number, number]>();
  specs.forEach((spec, index) => {
    const [qs, qe, ss, se] = spec.coords;
    const row = [`q${spec.q}`, `s${spec.s}`, '99.000', '50', '0', '0', qs, qe, ss, se, spec.text?.e ?? String(spec.e), spec.text?.bits ?? String(spec.bits)].join('\t') + '\n';
    const out6Start = out6.length;
    out6 += row;
    const shown = spec.shown ?? true;
    const round = spec.round ?? 0;
    // A PHI-BLAST round's outfmt 0 has a subject's heading in each occurrence's alignments.
    const key = `${spec.q}:${round}:${spec.occurrence?.[0] ?? 0}:${spec.s}`;
    if (shown && !headings.has(key)) {
      const heading = spec.out0?.heading ?? `> s${spec.s} subject number ${spec.s}\nLength=500\n\n`;
      headings.set(key, [out0.length, out0.length + heading.length]);
      out0 += heading;
    }
    const sectionStart = out0.length;
    if (shown) out0 += spec.out0?.section ?? ` Score = ${spec.bits} bits\n\nQuery  ${qs}  ACGT  ${qe}\n`;
    const rankKey = `${spec.q}:${round}`;
    const rank = ranks.get(rankKey) ?? 0;
    ranks.set(rankKey, rank + 1);
    records.push({
      index,
      q_idx: spec.q,
      s_idx: spec.s,
      rank,
      raw_score: spec.bits * 2,
      bit_score: spec.bits,
      e_value: spec.e,
      q_start: qs,
      q_end: qe,
      s_start: ss,
      s_end: se,
      query_frame: spec.frames?.[0] ?? null,
      subject_frame: spec.frames?.[1] ?? null,
      subject_length: 500,
      query_aligned: null,
      subject_aligned: null,
      out6: [out6Start, out6.length],
      out0: shown ? [sectionStart, out0.length] : null,
      out0_subject: shown ? headings.get(key)! : null,
      ...(spec.round === undefined ? {} : { round: spec.round }),
      ...(spec.occurrence === undefined ? {} : { occurrence: spec.occurrence[0], occurrences: spec.occurrence[1] }),
    });
  });
  return { records, scores: subjectLines(specs), out6: new TextEncoder().encode(out6), out0: new TextEncoder().encode(out0) };
}

describe('outfmt 6 rows and outfmt 0 headings', () => {
  it('splits a row into its twelve fields, and refuses another number of fields', () => {
    const row = splitOutfmt6Row('q1\ts1\t98.684\t76\t1\t0\t1\t76\t1\t76\t2.37e-38\t138\n');
    expect(row).toMatchObject({ qseqid: 'q1', sseqid: 's1', pident: '98.684', evalue: '2.37e-38', bitscore: '138', send: '76' });
    expect(() => splitOutfmt6Row('q1\ts1\t1\n')).toThrow(/12 fields, this one 3/);
  });

  it('reads the E value and bit score that each row shows, and keeps the record value where there is no row', () => {
    const rows = ['q\ts\t100.000\t9\t0\t0\t1\t9\t1\t9\t0.0\t400\n', 'q\ts\t99.0\t9\t0\t0\t1\t9\t1\t9\t2e-50\t 45.4\r\n'];
    const out6 = new TextEncoder().encode(rows.join(''));
    const record = (index: number, e: number, bits: number, range: readonly [number, number] | null): HspRecord => ({
      ...{ index, q_idx: 0, s_idx: 0, rank: index, raw_score: 1, bit_score: bits, e_value: e },
      ...{ q_start: 1, q_end: 9, s_start: 1, s_end: 9, query_frame: null, subject_frame: null, subject_length: 9 },
      ...{ query_aligned: null, subject_aligned: null, out6: range, out0: null, out0_subject: null },
    });
    const table = hspTable([
      record(0, 3e-200, 400.4, [0, rows[0]!.length]),
      // A range that ends past the stored output reads what there is.
      record(1, 2.4e-50, 45.42, [rows[0]!.length, out6.length + 10]),
      record(2, 0.5, 20.1, null),
    ]);
    const scores = shownScores(table, out6);
    expect([...scores.eValue]).toEqual([0, 2e-50, 0.5]);
    expect([...scores.bitScore]).toEqual([400, 45.4, 20.1]);
    // A field that is empty or not a number (the FakeEngine writes FAKE) keeps the record value.
    const odd = new TextEncoder().encode('q\ts\t1\t9\t0\t0\t1\t9\t1\t9\tFAKE\t\n');
    const kept = shownScores(hspTable([record(0, 1e-5, 33.3, [0, odd.length])]), odd);
    expect([...kept.eValue, ...kept.bitScore]).toEqual([1e-5, 33.3]);
    // The record's values stay as they are.
    expect([...table.eValue]).toEqual([3e-200, 2.4e-50, 0.5]);
  });

  it('takes the title of a subject heading as written', () => {
    expect(headingTitle('> s1 a long title that NCBI\nwrapped here\nLength=500\n\n')).toBe('s1 a long title that NCBI\nwrapped here');
  });
});

describe('the HSP table and its index', () => {
  const { records } = makeRun();
  // The records in another order: the index follows the HSP index, not the record order.
  const table = hspTable([records[2]!, records[0]!, records[3]!, records[1]!]);
  const index = buildResultIndex(table);

  it('keeps the small fields of each record, with null as -1 or 0', () => {
    expect(table.count).toBe(4);
    const row = [...table.index].indexOf(3);
    expect(out0Range(table, row)).toBeUndefined();
    expect(out6Range(table, row)).toEqual(records[3]!.out6);
    expect(frame(table.queryFrame, row)).toBeUndefined();
  });

  it('groups the HSPs by query and subject in the engine order', () => {
    expect([...index.queries.keys()]).toEqual([0]);
    const query = index.queries.get(0)!;
    expect(query.hspCount).toBe(4);
    expect(query.subjects.map((s) => s.sIdx)).toEqual([1, 0, 2]);
    expect(query.subjects[0]!.rows.map((row) => table.index[row])).toEqual([0, 1]);
  });

  it('sorts subjects and HSPs by engine values, ties in the engine order', () => {
    const subjects = index.queries.get(0)!.subjects;
    const order = (list: readonly SubjectGroup[]) => list.map((s) => s.sIdx);
    const values = subjectValues(subjectTable(makeRun().scores), 0, 0);
    const by = (key: SubjectSortKey, descending: boolean) => order(sortSubjects(subjects, { key, descending }, table, (s) => [10, 5, 20][s]!, values));
    expect(by('max_score', true)).toEqual([1, 0, 2]);
    expect(by('max_score', false)).toEqual([0, 2, 1]);
    expect(by('total_score', true)).toEqual([1, 0, 2]);
    expect(by('query_cover', true)).toEqual([2, 1, 0]);
    expect(by('e_value', false)).toEqual([1, 0, 2]);
    expect(by('percent_identity', true)).toEqual([2, 1, 0]);
    expect(by('length', true)).toEqual([2, 0, 1]);
    expect(by('order', true)).toEqual([2, 0, 1]);
    const rows = subjects[0]!.rows;
    expect(sortHsps(rows, { key: 'bitScore', descending: false }, table).map((r) => table.index[r])).toEqual([1, 0]);
    expect(sortHsps(rows, { key: 'sStart', descending: true }, table).map((r) => table.index[r])).toEqual([1, 0]);
  });

  it('filters HSPs by E value, bit score and subject text, and counts what it hides', () => {
    const query = index.queries.get(0)!;
    const ids = (s: SubjectGroup) => [`s${s.sIdx}`];
    const byE = filterQuery(query, { maxEValue: 1e-10 }, table, ids);
    expect(byE.subjects.map((s) => s.sIdx)).toEqual([1, 0, 2]);
    expect(byE.subjects[0]!.rows).toHaveLength(1);
    expect(byE).toMatchObject({ hiddenHsps: 1, hiddenSubjects: 0 });
    const byBits = filterQuery(query, { minBitScore: 80 }, table, ids);
    expect(byBits.subjects.map((s) => s.sIdx)).toEqual([1]);
    expect(byBits).toMatchObject({ hiddenHsps: 3, hiddenSubjects: 2 });
    expect(filterQuery(query, { subjectText: 'S2' }, table, ids).subjects.map((s) => s.sIdx)).toEqual([2]);
    expect(filterQuery(query, { minBitScore: 1000 }, table, ids)).toMatchObject({ subjects: [], hiddenHsps: 4, hiddenSubjects: 3 });
    // Query filters do not hide HSPs.
    expect(filterQuery(query, { queriesWithHitsOnly: true, queryText: 'x' }, table, ids).subjects).toBe(query.subjects);
  });

  it("gives an HSP's subject coordinates in ascending order (NCBI's Range)", () => {
    const rowOf = (i: number) => [...table.index].indexOf(i);
    expect(subjectSpan(table, rowOf(0))).toEqual([101, 150]);
    expect(subjectSpan(table, rowOf(1))).toEqual([280, 300]);
    expect(subjectSpan(table, rowOf(3))).toEqual([9, 9]);
  });

  it('puts a window of Ranges around a position, within the list', () => {
    expect(windowAround(30, 100, 25)).toEqual({ start: 5, end: 56 });
    expect(windowAround(0, 100, 25)).toEqual({ start: 0, end: 26 });
    expect(windowAround(99, 100, 25)).toEqual({ start: 74, end: 100 });
    expect(windowAround(3, 5, 25)).toEqual({ start: 0, end: 5 });
    expect(windowAround(-1, 5, 25)).toEqual({ start: 0, end: 5 });
    expect(windowAround(7, 5, 1)).toEqual({ start: 3, end: 5 });
    expect(windowAround(0, 0, 25)).toEqual({ start: 0, end: 0 });
  });

  it('gives the orientation from coordinates, frames, or not at all', () => {
    const nucleotide = { query: 'nucleotide', subject: 'nucleotide' } as const;
    const rowOf = (i: number) => [...table.index].indexOf(i);
    expect(orientation(table, rowOf(0), nucleotide)).toBe('forward');
    expect(orientation(table, rowOf(1), nucleotide)).toBe('reverse');
    expect(orientation(table, rowOf(3), nucleotide)).toBe('unknown');
    expect(orientation(table, rowOf(3), { query: 'protein', subject: 'protein' })).toBe('forward');
    const framed = hspTable(makeRun([{ q: 0, s: 0, bits: 1, e: 1, coords: [3, 3, 9, 9], frames: [1, -2] }]).records);
    expect(orientation(framed, 0, nucleotide)).toBe('reverse');
    const both = hspTable(makeRun([{ q: 0, s: 0, bits: 1, e: 1, coords: [30, 1, 90, 61], frames: [-1, -3] }]).records);
    expect(orientation(both, 0, nucleotide)).toBe('forward');
  });
});

// psiblast's PHI-BLAST round (line WUX's WUX-WEB-PHI): the pattern has three occurrences in the query (at 20,
// 209 and 300), the third without HSPs; subject 2 is in the first two, with other values in each. Round 2 is PSI-BLAST's.
const PHI_AT = [20, 209, 300] as const;
const PHI: readonly Spec[] = [
  { q: 0, s: 1, round: 1, occurrence: [1, PHI_AT], bits: 116, e: 2e-34, coords: [1, 50, 101, 150] },
  { q: 0, s: 2, round: 1, occurrence: [1, PHI_AT], bits: 3.6, e: 1.2, coords: [10, 40, 11, 41] },
  { q: 0, s: 2, round: 1, occurrence: [2, PHI_AT], bits: 5.8, e: 0.25, coords: [200, 230, 51, 81] },
  { q: 0, s: 0, round: 1, occurrence: [2, PHI_AT], bits: 2.7, e: 2.1, coords: [205, 220, 5, 20] },
  { q: 0, s: 1, round: 2, bits: 120, e: 1e-35, coords: [1, 52, 101, 152] },
];
const PHI_ARGV = ['psiblast', '-query', 'q.fa', '-subject', 's.fa', '-phi_pattern', 'p.pat', '-num_iterations', '2'];

/** The stored result of a PHI-BLAST run, with its -outfmt 11 (stream 13). */
const PHI_RESULT: RunView['result'] = { runId: 'r1', byteLengths: { 0: 1, 6: 1, 7: 1 }, hitCount: 4, failed: [], archiveByteLength: 8 };

const PHI_WHY =
  "blast_formatter cannot read a PHI-BLAST search's -outfmt 11, which holds the first round as a report and not as an archive.";

describe("PHI-BLAST's round: a description table per pattern occurrence", () => {
  it('says why a subject past the stored outfmt 0 has no text and asks blast_formatter nothing; a subject shown in another occurrence keeps its description', async () => {
    // -num_alignments cuts each occurrence: subject 2 is cut in occurrence 1 and shown in 2, subject 0 is shown in none.
    const cut = PHI.map((spec, i) => (i === 1 || i === 3 ? { ...spec, shown: false } : spec));
    const { results, madeAsked } = setup({ specs: cut, argv: PHI_ARGV, result: PHI_RESULT, made: 'a text of another search' });
    await results.open('r1');
    expect(results.state.get().made).toMatchObject({ phase: 'failed', final: true });
    results.selectRound(1);
    results.requestHeadings([0, 1, 2]);
    await settle();
    await settle();
    const state = results.state.get();
    const why = `The description and alignments of this subject are not shown: ${PHI_WHY}`;
    expect(new Map(state.subjects.map((s) => [s.sIdx, [s.text, s.noHeading]]))).toEqual(
      new Map([[1, ['stored', undefined]], [2, ['stored', undefined]], [0, ['missing', why]]]),
    );
    expect(state.occurrences.map((o) => o.subjects.map((s) => [s.sIdx, s.text]))).toEqual([[[1, 'stored'], [2, 'stored']], [[2, 'stored'], [0, 'missing']], []]);
    expect([...state.headings.keys()].sort()).toEqual([1, 2]);
    results.selectSubject(2);
    await settle();
    expect(results.state.get().ranges.map((range) => range.text)).toEqual(['missing', 'stored']);
    const alignments = plainHtml(await renderHtml(AlignmentsView, { results, state: results.state.get(), files: pageFiles() }));
    expect(alignments.split('data-testid="range-not-shown"')).toHaveLength(2);
    expect(alignments).toContain(`The alignment of this HSP is not shown: ${PHI_WHY}`);
    const notice = shownText(await renderHtml(ResultNotices, { state }));
    expect(notice).toContain("The run's outfmt 0 holds the alignments of 2 subjects of this query's 3 (-num_alignments: 250 for each pattern occurrence, or");
    expect(notice).toContain(`The description and alignments of the other subject are not shown: ${PHI_WHY}`);
    const hidden = state.subjects.find((s) => s.sIdx === 0)!;
    const table = (await results.readSection({ runId: 'r1', qIdx: 0, round: 1, rank: 3 }).catch((error: Error) => error)) as Error;
    expect([hidden.hspCount, table.message]).toEqual([1, PHI_WHY.slice(0, -1)]);
    results.retryMade();
    expect(madeAsked).toEqual([]);
  });

  it('takes the description of a subject from a row that has a heading where its first alignment is skipped (an empty one)', async () => {
    const line = 'Sequence with id s2 no longer exists in database...alignment skipped\n';
    const specs = PHI.map((spec, i) => (i === 1 || i === 3 ? { ...spec, out0: { heading: '', section: line } } : spec));
    // Also where the skipped alignment is selected, and its own heading read, before the list asks.
    for (const selected of [undefined, 2]) {
      const { results } = setup({ specs, argv: PHI_ARGV, result: PHI_RESULT });
      await results.open('r1');
      results.selectRound(1);
      if (selected !== undefined) results.selectSubject(selected);
      await settle();
      results.requestHeadings([0, 1, 2]);
      await settle();
      await settle();
      const { headings } = results.state.get();
      expect(headings.get(2)).toBe('> s2 subject number 2\nLength=500\n\n');
      // No row of subject 0 has a heading with text.
      expect(headings.get(0) ?? '').toBe('');
    }
  });

  it('takes the description of a subject whose alignments are all skipped in one query from another query that shows it', async () => {
    const line = 'Sequence with id s2 no longer exists in database...alignment skipped\n';
    const { results } = setup({
      specs: [
        { q: 0, s: 1, bits: 90, e: 1e-20, coords: [1, 50, 101, 150] },
        { q: 0, s: 2, bits: 70, e: 1e-12, coords: [7, 17, 9, 19], out0: { heading: '', section: line } },
        { q: 1, s: 2, bits: 60, e: 1e-10, coords: [5, 45, 1, 41] },
      ],
    });
    await results.open('r1');
    results.requestHeadings([1, 2]);
    await settle();
    await settle();
    expect(results.state.get().headings.get(2)).toBe('');
    const asked = results.state.get();
    results.requestHeadings([1, 2]);
    await settle();
    // The same answer makes no new state, at whose change the lists would ask again.
    expect(results.state.get()).toBe(asked);
    results.selectQuery(1);
    results.requestHeadings([2]);
    await settle();
    await settle();
    const { headings, detail } = results.state.get();
    expect([headings.get(2), detail?.heading]).toEqual(Array(2).fill('> s2 subject number 2\nLength=500\n\n'));
  });

  it('keeps the description of a subject that an outfmt 0 of its own search shows in one occurrence only', async () => {
    // -num_alignments 1 makes outfmt 0 a second search, which shows the first subject of each occurrence: subject 1 in
    // occurrence 1, subject 2 in occurrence 2 and not in 1.
    const specs = PHI.slice(0, 3).map((spec, i) => (i === 1 ? { ...spec, shown: false } : spec));
    const { results, madeAsked } = setup({ specs, argv: [...PHI_ARGV, '-num_alignments', '1'], result: PHI_RESULT, made: 'a text of another search' });
    await results.open('r1');
    results.requestHeadings([1, 2]);
    results.selectSubject(2);
    await settle();
    await settle();
    const state = results.state.get();
    expect(state.occurrences.map((o) => o.subjects.map((s) => [s.sIdx, s.text]))).toEqual([[[1, 'stored'], [2, 'stored']], [[2, 'stored']], []]);
    expect([...state.headings.keys()].sort()).toEqual([1, 2]);
    // Both subjects are shown, so no notice says that some are not; the HSP of occurrence 1 says so at its Range.
    expect(state.outfmt0Subjects).toBe(2);
    expect(await renderHtml(ResultNotices, { state })).not.toContain('data-kind="outfmt0-partial"');
    expect(state.ranges.map((range) => range.text)).toEqual(['missing', 'stored']);
    expect(madeAsked).toEqual([]);
  });

  it('groups the HSPs of each occurrence, with every occurrence of the pattern in the query, those without HSPs too', () => {
    const table = hspTable(makeRun(PHI).records);
    const [first, second] = buildResultIndex(table).queries.get(0)!.rounds;
    expect(first!.subjects.map((s) => s.sIdx)).toEqual([1, 2, 0]);
    expect(first!.occurrences.map((o) => [o.occurrence, o.position, o.subjects.map((s) => s.sIdx), o.hspCount])).toEqual([
      [1, 20, [1, 2], 2],
      [2, 209, [2, 0], 2],
      [3, 300, [], 0],
    ]);
    expect(second!.occurrences).toEqual([]);
  });

  it("lists each occurrence with its own rows of NCBI's table (stream 15) and order, and the round once for the other views", async () => {
    const { results } = setup({ specs: PHI, argv: [...PHI_ARGV, '-max_target_seqs', '3'] });
    await results.open('r1');
    results.selectRound(1);
    let state = results.state.get();
    // The Graphic Summary, Alignments and Dot Plot show each subject once, with its HSPs of every occurrence.
    expect(state.subjects.map((s) => [s.sIdx, s.first.bitscore, s.hspCount])).toEqual([
      [1, '116', 1],
      [2, '3.6', 2],
      [0, '2.7', 1],
    ]);
    // Each occurrence's rows are the engine's for that occurrence: subject 2 has other values in each.
    const tables = state.occurrences.map((o) => ({
      occurrence: o.occurrence,
      position: o.position,
      total: o.total,
      rows: o.subjects.map((s) => [s.order, s.sIdx, s.values?.occurrence, s.values?.text?.max_score, s.values?.text?.e_value]),
    }));
    expect(tables).toEqual([
      { occurrence: 1, position: 20, total: 2, rows: [[1, 1, 1, '116 bits', '2e-34 E'], [2, 2, 1, '3.6 bits', '1.2 E']] },
      { occurrence: 2, position: 209, total: 2, rows: [[1, 2, 2, '5.8 bits', '0.25 E'], [2, 0, 2, '2.7 bits', '2.1 E']] },
      { occurrence: 3, position: 300, total: 0, rows: [] },
    ]);
    expect(state.occurrences[1]!.subjects.map((s) => s.values?.text?.total_score)).toEqual(['5.8 bits', '2.7 bits']);
    // The hit list limit is the round's (NCBI cuts the query's one hit list, then splits it by occurrence): three subjects
    // in the round with -max_target_seqs 3 reach it, though no occurrence has more than two.
    expect(state.atSubjectLimit).toBe(true);
    expect(await renderHtml(ResultNotices, { state })).toContain('data-kind="subject-limit"');
    // The sort orders each table by its own values.
    results.setSubjectSort({ key: 'max_score', descending: false });
    expect(results.state.get().occurrences[0]!.subjects.map((s) => s.sIdx)).toEqual([2, 1]);
    results.selectRound(2);
    state = results.state.get();
    expect(state.occurrences).toEqual([]);
    expect(state.subjects.map((s) => s.sIdx)).toEqual([1]);
  });

  it("captions each table with its occurrence and position, and says that an occurrence's table has no hits", async () => {
    const { results } = setup({ specs: PHI, argv: PHI_ARGV });
    await results.open('r1');
    results.selectRound(1);
    const state = results.state.get();
    const second = withoutComments(await renderHtml(SubjectTable, { results, state, files: pageFiles(), marks: NO_MARKS, occurrence: state.occurrences[1]! }));
    expect(second).toContain('data-occurrence="2"');
    expect(second).toMatch(/data-testid="subject-occurrence"[^>]*>for pattern occurrence 2 at position 209</);
    // A space between the caption and the count: Vue drops the whitespace between two elements on separate lines.
    expect(second).toMatch(/at position 209<\/span> <span[^>]*data-testid="subject-count"[^>]*>2 shown</);
    expect(second).not.toContain('subject-none');
    // Every row has its values: no cell says that NCBI's table has no row for the subject.
    expect(second).toContain('5.8 bits');
    expect(second).not.toContain('No value');
    // Each table's grid has a name of its own.
    expect(second).toContain('aria-label="Subjects, pattern occurrence 2"');
    const third = await renderHtml(SubjectTable, { results, state, files: pageFiles(), marks: NO_MARKS, occurrence: state.occurrences[2]! });
    expect(third).toContain('No hits found for this pattern occurrence.');
    // Nothing to select there: pressed, the box would stay checked over no marks.
    const markAll = (html: string) => /<input[^>]*data-testid="subject-mark-all"[^>]*>/.exec(html)![0];
    expect([second, third].map((html) => / disabled/.test(markAll(html)))).toEqual([false, true]);
    const round = await renderHtml(SubjectTable, { results, state, files: pageFiles(), marks: NO_MARKS });
    expect(round).not.toContain('subject-occurrence');
    expect(round).toContain('aria-label="Subjects"');
  });

  it('says why outfmt 0 has no hits for a query whose first pattern occurrence found none, not a hit list limit', async () => {
    // outfmt 0 writes "No hits found" for the query (NCBI's PrintPhiResult asks only the first occurrence): no HSP has a
    // section in it, while outfmt 6 and 7 hold the HSPs of occurrences 2 and 3.
    const LATER: readonly Spec[] = [
      { q: 0, s: 1, round: 1, occurrence: [2, PHI_AT], bits: 5.8, e: 0.25, coords: [200, 230, 51, 81], shown: false },
      { q: 0, s: 1, round: 1, occurrence: [3, PHI_AT], bits: 4.1, e: 0.9, coords: [300, 320, 90, 110], shown: false },
      { q: 0, s: 0, round: 1, occurrence: [3, PHI_AT], bits: 2.7, e: 2.1, coords: [301, 316, 5, 20], shown: false },
    ];
    const notices = async (argv: readonly string[]) => {
      const { results } = setup({ specs: LATER, argv, result: PHI_RESULT });
      await results.open('r1');
      results.selectRound(1);
      const state = results.state.get();
      expect(state.outfmt0Subjects).toBe(0);
      return plainHtml(await renderHtml(ResultNotices, { state }));
    };
    const html = await notices(PHI_ARGV);
    expect(html).toContain('data-kind="outfmt0-phi-no-hits"');
    expect(html).toContain(
      'outfmt 0 writes "No hits found" for this query, because the first pattern occurrence (at position 20) found no hits: outfmt 0 then shows none of the later occurrences\' hits either. Their HSPs are in outfmt 6 and 7. ' +
        `The descriptions and alignments of this query's 2 subjects are not shown: ${PHI_WHY}`,
    );
    expect(html).not.toContain('data-kind="outfmt0-partial"');
    // -num_alignments of the tabular formats' size: outfmt 0 is the same search, with the same answer.
    expect(await notices([...PHI_ARGV, '-num_alignments', '500', '-num_descriptions', '500'])).toContain('data-kind="outfmt0-phi-no-hits"');
    // An outfmt 0 of its own search (another hit list size) may find hits in the first occurrence: the notice of that search.
    const separate = await notices([...PHI_ARGV, '-num_alignments', '7']);
    expect(separate).not.toContain('outfmt0-phi-no-hits');
    expect(separate).toContain('data-kind="outfmt0-partial"');
  });
});

describe('hitLimits', () => {
  // The hit list options have no default in NCBI's argument table (BLAST+ tells them given from not
  // given): describe's `defaults` give the values that the engine resolves, by task.
  const resolved = (value: string) => ({ resolvedDefault: { byTask: { blastp: value, 'blastp-short': value } } });
  const described = [
    { flag: '-task', defaultValue: 'blastp' },
    { flag: '-max_target_seqs', ...resolved('500') },
    { flag: '-max_hsps' },
  ];

  it('reads the limits of the argv, or the default that the engine describes', () => {
    expect(hitLimits(['blastp', '-query', 'q', '-subject', 's'], described, 'blastp')).toEqual({ maxTargetSeqs: 500 });
    expect(hitLimits(['blastp', '-max_target_seqs', '5', '-max_hsps', '2'], described, 'blastp')).toEqual({ maxTargetSeqs: 5, maxHsps: 2 });
    expect(hitLimits(['blastp'], [{ flag: '-max_target_seqs', defaultValue: '100' }], undefined)).toEqual({ maxTargetSeqs: 100 });
    // The run's task (RunSnapshot.task, resolved when the run was queued: WUX-3 W5) chooses the resolved value; '' for a
    // program without -task.
    const byTask = [{ flag: '-task', defaultValue: 'blastp' }, { flag: '-max_target_seqs', resolvedDefault: { byTask: { blastp: '500', 'blastp-short': '7' } } }];
    expect(hitLimits(['blastp', '-task', 'blastp-short'], byTask, 'blastp-short')).toEqual({ maxTargetSeqs: 7 });
    expect(hitLimits(['blastp'], byTask, 'blastp')).toEqual({ maxTargetSeqs: 500 });
    expect(hitLimits(['tblastx'], [{ flag: '-max_target_seqs', resolvedDefault: { byTask: { '': '500' } } }], undefined)).toEqual({ maxTargetSeqs: 500 });
    // The task is the snapshot's, not read again from the argv: a run whose task is not known (the engine could not
    // describe the program when it was queued) claims no default by task.
    expect(hitLimits(['blastp', '-task=blastp-short'], byTask, 'blastp-short')).toEqual({ maxTargetSeqs: 7 });
    expect(hitLimits(['blastp'], byTask, undefined)).toEqual({});
    // The engine's value for the task comes before NCBI's default, as in the search form (taskDefault).
    const both = [{ flag: '-task', defaultValue: 'blastp' }, { flag: '-max_target_seqs', defaultValue: '500', resolvedDefault: { byTask: { 'blastp-short': '7' } } }];
    expect(hitLimits(['blastp', '-task', 'blastp-short'], both, 'blastp-short')).toEqual({ maxTargetSeqs: 7 });
    expect(hitLimits(['blastp'], both, 'blastp')).toEqual({ maxTargetSeqs: 500 });
  });

  // The tabular formats keep -max_target_seqs, else -num_alignments, else the default of -max_target_seqs;
  // outfmt 0 the larger of -num_descriptions (500) and -num_alignments (250) where either is given
  // (BLAST+ blast_args.cpp:2894-2973), and the run searches twice when the sizes differ (abi_v2.md §7).
  it('reads the hit list sizes of -num_descriptions and -num_alignments', () => {
    const sized = [
      ...described,
      { flag: '-num_descriptions', ...resolved('500') },
      { flag: '-num_alignments', ...resolved('250') },
    ];
    const limits = (...words: string[]) => hitLimits(['blastp', '-query', 'q', '-subject', 's', ...words], sized, 'blastp');
    // -num_alignments is the tabular formats' hit list; outfmt 0 keeps 500 (the larger of 500 and 3).
    expect(limits('-num_alignments', '3')).toEqual({
      maxTargetSeqs: 3,
      subjectFlag: '-num_alignments',
      outfmt0: { alignments: 3, hitList: 500, separate: true },
    });
    // -num_descriptions 3 alone: outfmt 0 keeps 250 and the tabular formats 500.
    expect(limits('-num_descriptions', '3')).toEqual({ maxTargetSeqs: 500, outfmt0: { alignments: 250, hitList: 250, separate: true } });
    // The numbers that make the sizes equal are one search.
    expect(limits('-num_descriptions', '2', '-num_alignments', '4')).toEqual({
      maxTargetSeqs: 4,
      subjectFlag: '-num_alignments',
      outfmt0: { alignments: 4, hitList: 4, separate: false },
    });
    expect(limits('-num_descriptions', '500').outfmt0).toEqual({ alignments: 250, hitList: 500, separate: false });
    expect(limits('-num_alignments', '600').outfmt0).toEqual({ alignments: 600, hitList: 600, separate: false });
    expect(limits('-num_descriptions', '4', '-num_alignments', '2').outfmt0).toEqual({ alignments: 2, hitList: 4, separate: true });
    // The adapter accepts `-flag=value` as the CLI does: the same limits as the two words, and flagGiven sees it.
    expect(limits('-num_alignments=3')).toEqual(limits('-num_alignments', '3'));
    expect(limits('-num_descriptions=4', '-num_alignments=2').outfmt0).toEqual({ alignments: 2, hitList: 4, separate: true });
    expect(limits('-max_target_seqs=7')).toEqual({ maxTargetSeqs: 7 });
    // -sorthits (any value, also 0) orders outfmt 0's hit list by its key, in either spelling.
    expect(limits('-sorthits', '3')).toEqual({ maxTargetSeqs: 500, sorted: true });
    expect(limits('-sorthits=0', '-num_alignments', '3').sorted).toBe(true);
    expect(limits('-sorthsps', '1').sorted).toBeUndefined();
    expect(flagGiven(['blastp', '-num_alignments=3'], '-num_alignments')).toBe(true);
    expect(flagGiven(['blastp', '-num_alignments=3'], '-num_descriptions')).toBe(false);
    expect(flagGiven(['blastp', '-num_alignments', '3'], '-num_alignments')).toBe(true);
    // -max_target_seqs excludes both options: the same hit list in every format, no outfmt 0 entry.
    expect(limits('-max_target_seqs', '7')).toEqual({ maxTargetSeqs: 7 });
    // Without the described defaults, outfmt 0's size is not claimed (and a separate search is assumed).
    expect(hitLimits(['blastp', '-num_descriptions', '3'], described, 'blastp').outfmt0).toEqual({ separate: true });
  });

  it('claims no limit that it cannot read', () => {
    // NCBI's help text states a default (Default = `500'), but the limits read no help text.
    expect(hitLimits(['blastp'], [{ flag: '-max_target_seqs' }], 'blastp')).toEqual({});
    expect(hitLimits(['blastp', '-max_target_seqs', '1e3'], [], undefined)).toEqual({});
  });
});

// --- the approved difference from NCBI BLAST+ of a local subject's genetic code ----------------

describe('approvedDifference', () => {
  it('is said of a local subject searched with a non-default subject genetic code, and of no other search', () => {
    expect(approvedDifference('tblastn', ['tblastn', '-subject', 's.fa', '-db_gencode', '4'])).toMatch(/PD-TLOSAN-LOCAL-GENCODE-32.*-db_gencode 4/);
    expect(approvedDifference('tblastx', ['tblastx', '-subject', 's.fa', '-db_gencode', '11'])).toMatch(/^Approved exception: LOSAT translates.*-db_gencode 11/);
    expect(approvedDifference('tblastx', ['tblastx', '-subject', 's.fa', '-db_gencode=4'])).toMatch(/-db_gencode 4/);
    expect(approvedDifference('tblastx', ['tblastx', '-subject', 's.fa', '-db_gencode', '1'])).toBeUndefined();
    expect(approvedDifference('tblastx', ['tblastx', '-subject', 's.fa', '-db_gencode=1'])).toBeUndefined();
    expect(approvedDifference('tblastx', ['tblastx', '-subject', 's.fa'])).toBeUndefined();
    expect(approvedDifference('tblastn', ['tblastn', '-db', 'nt', '-db_gencode', '4'])).toBeUndefined();
    expect(approvedDifference('tblastn', ['tblastn', '-db=nt', '-db_gencode=4'])).toBeUndefined();
    expect(approvedDifference('blastn', ['blastn', '-subject', 's.fa', '-db_gencode', '4'])).toBeUndefined();
    // The search takes the genetic code of the search strategy file, not the option's.
    expect(approvedDifference('tblastx', ['tblastx', '-subject', 's.fa', '-db_gencode', '4', '-import_search_strategy', 'saved.asn'])).toBeUndefined();
  });

  // docs/evidence/tlosan_stage_a: `tblastn -db_gencode 32` ends with an argument error in NCBI BLAST+, with -subject and with -db.
  it('says that NCBI BLAST+ refuses the genetic code 32 of TBLASTN, with a database too', () => {
    for (const words of [['-subject', 's.fa', '-db_gencode', '32'], ['-db', 'nt', '-db_gencode', '32'], ['-db', 'nt', '-db_gencode= 32'], ['-subject', 's.fa', '-db_gencode', '32', '-import_search_strategy', 's.asn']]) {
      expect(refusedByNcbi('tblastn', ['tblastn', ...words])).toBe(true);
      expect(approvedDifference('tblastn', ['tblastn', ...words])).toBe(
        'Approved exception (PD-TLOSAN-LOCAL-GENCODE-32): LOSAT accepts -db_gencode 32 in TBLASTN. NCBI BLAST+ refuses this genetic code, so it has no command for this search.',
      );
    }
    expect(refusedByNcbi('tblastn', ['tblastn', '-subject', 's.fa', '-db_gencode', '33'])).toBe(false);
    expect(refusedByNcbi('tblastn', ['tblastn', '-subject', 's.fa'])).toBe(false);
    expect(refusedByNcbi('tblastx', ['tblastx', '-subject', 's.fa', '-query_gencode', '32'])).toBe(false);
  });

  // The page shows each option name of the line unbroken (`option-name`): at 390 px "-db_gencode" broke after its hyphen.
  it('gives its option names as parts of their own, and the values that start with a hyphen as words', () => {
    const options = (text: string) => sentenceParts(text).filter((part) => part.option === true).map((part) => part.text);
    for (const argv of [['tblastn', '-subject', 's.fa', '-db_gencode', '32'], ['tblastx', '-subject', 's.fa', '-db_gencode', '11']]) {
      const text = approvedDifference(argv[0] as 'tblastn' | 'tblastx', argv)!;
      expect(sentenceParts(text).map((part) => part.text).join('')).toBe(text);
      expect(options(text)).toEqual(argv[0] === 'tblastn' ? ['-db_gencode'] : ['-db_gencode', '-db_gencode', '-subject']);
    }
    expect(options('-penalty -3 (-reward), a non-default code; -db_gencode.')).toEqual(['-penalty', '-db_gencode']);
  });
});

describe('commandInputsNote', () => {
  const argv = (query: string, subject: string) => ['blastn', '-query', query, '-subject', subject, '-evalue', '1'];
  // Run details: both commands of the run's own output, as they are shown.
  const ncbiInputsNote = (words: readonly string[], inputs: CommandInputs, output: StoredOutput = 0) =>
    commandInputsNote(words, inputs, commandWords(words, output, undefined, inputs), ncbiCommandWords(words, output, undefined, inputs));
  it('says which compressed file to decompress to which name, each file once, and nothing of a search without one', () => {
    expect(ncbiInputsNote(argv('q.fa', 's.fa'), {})).toBeUndefined();
    expect(ncbiInputsNote(argv('q.fa.gz', 's.fa'), { query: { plainName: 'q.fa' } })).toBe('NCBI BLAST+ does not read compressed files: decompress q.fa.gz to q.fa first.');
    expect(ncbiInputsNote(argv('q.fa.gz', 's.fa.zst'), { query: { plainName: 'q.fa' }, subject: { plainName: 's.fa' } })).toMatch(/: decompress q\.fa\.gz to q\.fa and s\.fa\.zst to s\.fa first\.$/);
    expect(ncbiInputsNote(argv('q.fa.gz', 'q.fa.gz'), { query: { plainName: 'q.fa' }, subject: { plainName: 'q.fa' } })).toMatch(/: decompress q\.fa\.gz to q\.fa first\.$/);
    // REV-NCBICMD1 N1: `zstd -d Q.FA.ZST` stops at the suffix and `bunzip2 Q.FA.BZ2` writes Q.FA.BZ2.out: the name is said.
    expect(ncbiInputsNote(argv('Q.FA.ZST', 's.fa.bz2'), { query: { plainName: 'Q.FA' }, subject: { plainName: 's.fa' } })).toMatch(/: decompress Q\.FA\.ZST to Q\.FA and s\.fa\.bz2 to s\.fa first\.$/);
  });

  it("names the file that the command reads where the decompressed name is the other input's (REV-NCBICMD1 S1)", () => {
    // gunzip leaves x.fa.gz compressed beside the subject x.fa ("already exists"), and BLAST+ searched the subject against itself.
    expect(ncbiInputsNote(argv('x.fa.gz', 'x.fa'), { query: { plainName: 'x.fa' } })).toMatch(/: decompress x\.fa\.gz to x_1\.fa first\.$/);
    expect(ncbiInputsNote(argv('x.fa.gz', 'x.fa.zst'), { query: { plainName: 'x.fa' }, subject: { plainName: 'x.fa' } })).toMatch(/: decompress x\.fa\.gz to x\.fa and x\.fa\.zst to x_1\.fa first\.$/);
  });

  // The reasons said where two names are one only once the dots and spaces at their end are dropped (and case is ignored).
  const atEnd = 'where the dots and spaces at the end of a name are dropped, as Windows drops them';
  const inBoth = 'where case is ignored and the dots and spaces at the end of a name are dropped, as Windows drops them';
  it('says which file to copy to which name where the query and the subject are two files of one name', () => {
    const two = { query: { sha256: 'a1' }, subject: { sha256: 'b2' } };
    expect(ncbiInputsNote(argv('x.fa', 'x.fa'), two)).toBe('The query and the subject are two files of one name: copy the subject x.fa to x_1.fa first.');
    expect(ncbiInputsNote(argv('x.fa', 'x.fa'), { query: { sha256: 'a1' }, subject: { sha256: 'a1' } })).toBeUndefined();
    // REV-NCBICMD3 N4: names that are one where case is ignored (Unicode's caseless match: ß is ss) are said as they are.
    expect(ncbiInputsNote(argv('X.fa', 'x.fa'), two)).toBe('The query X.fa and the subject x.fa are two files of one name where case is ignored: copy the subject x.fa to x_1.fa first.');
    expect(ncbiInputsNote(argv('ß.fa', 'ss.fa'), two)).toBe("The query 'ß.fa' and the subject ss.fa are two files of one name where case is ignored: copy the subject ss.fa to ss_1.fa first.");
    // REV-NCBICMD6 F1: names that are one because the dots and spaces at a name's end are dropped are said with that reason,
    // and with both reasons where they also differ in case; not "where case is ignored", which is false for them.
    expect(ncbiInputsNote(argv('x.fa', 'x.fa.'), two)).toBe(`The query x.fa and the subject x.fa. are two files of one name ${atEnd}: copy the subject x.fa. to x.fa_1. first.`);
    expect(ncbiInputsNote(argv('x.fa', 'x.fa '), two)).toBe(`The query x.fa and the subject 'x.fa ' are two files of one name ${atEnd}: copy the subject 'x.fa ' to 'x_1.fa ' first.`);
    expect(ncbiInputsNote(argv('x.fa. .', 'x.fa'), two)).toBe(`The query 'x.fa. .' and the subject x.fa are two files of one name ${atEnd}: copy the subject x.fa to x_1.fa first.`);
    expect(ncbiInputsNote(argv('X.fa', 'x.fa.'), two)).toBe(`The query X.fa and the subject x.fa. are two files of one name ${inBoth}: copy the subject x.fa. to x.fa_1. first.`);
    // One name in two Unicode forms (é composed, and e with its accent) looks the same: the sentence of one name.
    expect(ncbiInputsNote(argv('caf\u00e9.fa', 'cafe\u0301.fa'), two)).toBe("The query and the subject are two files of one name: copy the subject 'cafe\u0301.fa' to 'cafe\u0301_1.fa' first.");
    // Two compressed files of one name: the role says which goes to which name.
    // Two compressed files of one name: LOSAT reads them as they are and needs the copy alone.
    expect(ncbiInputsNote(argv('x.fa.gz', 'x.fa.gz'), { query: { plainName: 'x.fa', sha256: 'a1' }, subject: { plainName: 'x.fa', sha256: 'b2' } })).toBe(
      'NCBI BLAST+ does not read compressed files: decompress the query x.fa.gz to x.fa and the subject x.fa.gz to x_1.fa first. ' +
        'The query and the subject are two files of one name: copy the subject x.fa.gz to x.fa_1.gz for the losat command.',
    );
  });

  // REV-NCBICMD7 N1: Windows is named for what it does, the dropping, never as taking the two for one name. NTFS maps case
  // one character to one (`ß` is not `SS` there) and keeps Unicode's two forms of a letter apart (`é`, and `e` with its
  // accent U+0301): each pair below is two files on Windows, though the page copies them as one name.
  it.each([
    ['ß.fa ', 'SS.fa', `The query 'ß.fa ' and the subject SS.fa are two files of one name ${inBoth}: copy the subject SS.fa to SS_1.fa first.`],
    ['ß.fa', 'ss.fa.', `The query 'ß.fa' and the subject ss.fa. are two files of one name ${inBoth}: copy the subject ss.fa. to ss.fa_1. first.`],
    ['caf\u00e9.fa', 'cafe\u0301.fa.', `The query 'caf\u00e9.fa' and the subject 'cafe\u0301.fa.' are two files of one name ${atEnd}: copy the subject 'cafe\u0301.fa.' to 'cafe\u0301.fa_1.' first.`],
  ])('does not say that Windows takes %j and %j for one name', (query, subject, said) => {
    expect(ncbiInputsNote(argv(query, subject), { query: { sha256: 'a1' }, subject: { sha256: 'b2' } })).toBe(said);
  });

  // REV-NCBICMD2 O2 and S1 (a): BLAST+ and LOSAT open -out first, which empties a file of that name.
  it('says which file to copy where the commands write a file of its name', () => {
    const files = (query: string, subject: string) => ['blastn', '-query', query, '-subject', subject, '-outfmt', '13'];
    // REV-NCBICMD3 N2: "write results" read as search results, "the query results" as the query's results.
    expect(ncbiInputsNote(files('results', 's.fa'), {}, CUSTOM_OUTPUT)).toBe('Both commands write a file named results: copy the query file results to results_1 first.');
    expect(ncbiInputsNote(files('results', 'results'), {}, CUSTOM_OUTPUT)).toBe('Both commands write a file named results: copy the file results to results_1 first.');
    expect(ncbiInputsNote(files('results_1.json', 's.fa'), {}, CUSTOM_OUTPUT)).toBe(
      'Both commands write a file named results_1.json: copy the query file results_1.json to results_1_1.json first.',
    );
    expect(ncbiInputsNote(files('results.gz', 's.fa'), { query: { plainName: 'results' } }, CUSTOM_OUTPUT)).toBe(
      'NCBI BLAST+ does not read compressed files: decompress results.gz to results_1 first.',
    );
    expect(ncbiInputsNote(files('results', 's.fa'), {}, 6)).toBeUndefined();
    // REV-NCBICMD6 F1: a subject results. of other bytes is a second file results where the dot at its end is dropped.
    expect(ncbiInputsNote(files('results', 'results.'), { query: { sha256: 'a1' }, subject: { sha256: 'b2' } }, CUSTOM_OUTPUT)).toBe(
      'Both commands write a file named results: copy the query file results to results_1 first. ' +
        `The query results and the subject results. are two files of one name ${atEnd}: copy the subject results. to results_2. first.`,
    );
    // Without BLAST+'s command (it refuses the search), and in the Outputs: LOSAT's command alone.
    const pssm = ['tblastn', '-in_pssm', 'results', '-subject', 's.fa', '-outfmt', '14'];
    expect(commandInputsNote(pssm, {}, commandWords(pssm, CUSTOM_OUTPUT))).toBe('The command writes a file named results: copy the -in_pssm file results to results_1 first.');
  });

  // A name with a space, a quote or a letter that a shell needs quoted is in quotes in every sentence, as the commands write
  // it: a space at a name's end was not seen in "copy the subject x.fa  to x_1.fa  first.".
  it('writes each file name as the commands write it', () => {
    const files = (query: string, subject: string) => ['blastn', '-query', query, '-subject', subject, '-outfmt', '13'];
    const two = { query: { sha256: 'a1' }, subject: { sha256: 'b2' } };
    const spaced = argv('x.fa', 'x.fa ');
    expect(shellWords(commandWords(spaced, 0, undefined, two))).toContain("-subject 'x_1.fa '");
    expect(ncbiInputsNote(spaced, two)).toContain("copy the subject 'x.fa ' to 'x_1.fa ' first.");
    expect(ncbiInputsNote(argv('my q.fa.gz', "5'.fa.zst"), { query: { plainName: 'my q.fa' }, subject: { plainName: "5'.fa" } })).toBe(
      "NCBI BLAST+ does not read compressed files: decompress 'my q.fa.gz' to 'my q.fa' and '5'\\''.fa.zst' to '5'\\''.fa' first.",
    );
    expect(ncbiInputsNote(files('results ', 's.fa'), {}, CUSTOM_OUTPUT)).toBe(
      "Both commands write a file named 'results ': copy the query file 'results ' to 'results _1' first.",
    );
  });

  // REV-NCBICMD3 SF2: the steps of one line, made in one folder in their order, leave each command its own files.
  it('says the names of both commands, one name for each file', () => {
    const files = ['blastn', '-query', 'results.gz', '-subject', 'results', '-outfmt', '13'];
    expect(ncbiInputsNote(files, { query: { plainName: 'results' } }, CUSTOM_OUTPUT)).toBe(
      'NCBI BLAST+ does not read compressed files: decompress results.gz to results_1 first. ' +
        'Both commands write a file named results: copy the subject file results to results_2 first.',
    );
  });

  it('says what a kept command was made with, from its words', () => {
    const two = { query: { sha256: 'a1' }, subject: { sha256: 'b2' } };
    expect(commandInputsNote(argv('x.fa', 'x.fa'), two, ['losat', ...argv('x.fa', 'x.fa'), '-outfmt', '11'])).toBeUndefined();
    expect(commandInputsNote(argv('x.fa', 'x.fa'), two, ['BLASTDB=d', 'losat', ...argv('x.fa', 'x_1.fa')])).toBe(
      'The query and the subject are two files of one name: copy the subject x.fa to x_1.fa first.',
    );
  });
});

// --- ResultsBrowser ---------------------------------------------------------------------------

const DESCRIPTION: ProgramDescription = {
  program: 'blastn',
  formats: [0, 6, 7],
  outfmts: [0, 6, 7],
  fields: [['qseqid', 'query id']],
  delimiter: true,
  parameters: [
    { flag: '-task', help: 'Task', takesValue: true, defaultValue: 'megablast' },
    {
      flag: '-max_target_seqs',
      help: "Maximum number of aligned sequences to keep \n(value of 5 or more is recommended)\nDefault = `500'",
      takesValue: true,
      resolvedDefault: { byTask: { megablast: '500' } },
    },
    { flag: '-max_hsps', help: 'Maximum number of HSPs per subject', takesValue: true },
  ],
};

function snapshot(runId: string, argv: readonly string[] = ['blastn', '-query', 'q.fa', '-subject', 's.fa']): RunSnapshot {
  const input = (records: readonly string[]) => ({
    name: 'x.fa',
    bytes: new Uint8Array(),
    sha256: '0',
    revisionIds: [],
    records: recordKeys(records.map((id) => ({ id, length: 500 }))),
  });
  return { runId, number: 1, program: 'blastn', argv, query: input(['q0', 'q1']), subject: input(['s0', 's1', 's2']), requestedThreads: 1, queuedAt: 0 };
}

function setup(
  options: {
    status?: RunView['status'];
    specs?: readonly Spec[];
    argv?: readonly string[];
    unreadable?: boolean;
    error?: string;
    snapshot?: Partial<RunSnapshot>;
    record?: Partial<RunRecord>;
    result?: RunView['result'];
    /** blast_formatter's outfmt 0 text of the run's archive (`ResultsDeps.alignments`), or its rejection. */
    made?: string | Error;
    /** blast_formatter's `-outfmt "6 sseqid sallseqid"` rows that the made text comes with (`MadeOutput.seqIds`). */
    seqIds?: string;
  } = {},
) {
  const run = makeRun(options.specs);
  let made = options.made;
  const madeAsked: Array<readonly [string, number]> = [];
  const madeHeld: Array<() => void> = [];
  let holdMade = false;
  const madeReads: Array<readonly [number, number]> = [];
  const view: RunView = {
    snapshot: { ...snapshot('r1', options.argv), ...options.snapshot },
    status: options.status ?? 'completed',
    record: { runtimePath: 'serial', threads: 1, messages: 'diagnostics', ...(options.status === 'failed' ? { error: options.error ?? 'boom' } : {}), ...options.record },
    ...(options.result === undefined ? {} : { result: options.result }),
  };
  const runs = new Store<AppState>({ runs: [view] });
  const pending: Array<() => void> = [];
  let hold = false;
  let tableReads = 0;
  let rangeReads = 0;
  let failRanges = false;
  const deps: ResultsDeps = {
    data: {
      readHitTable: async () => {
        tableReads++;
        if (options.unreadable === true) throw new Error('the stored records are gone');
        return hspTable(run.records);
      },
      readSubjectTable: async () => subjectTable(run.scores.slice()),
      readOutput: async (_id, format) => (format === 6 ? run.out6.slice() : run.out0.slice()),
      readOutputRange: (id, _format, start, end) =>
        new Promise((resolve, reject) => {
          rangeReads++;
          // Run r3 has the same records with other titles.
          const out0 = id === 'r3' ? new TextEncoder().encode(new TextDecoder().decode(run.out0).replaceAll('subject number', 'SUBJECT NUMBER')) : run.out0;
          const answer = () => (failRanges ? reject(new Error('the stored output is gone')) : resolve(out0.slice(start, end)));
          if (hold) pending.push(answer);
          else answer();
        }),
      readDiagnostics: async () => '',
      readToolOutputRange: async (id, key, start, end) => {
        if (id === 'seqids-1' && key === 'stdout' && options.seqIds !== undefined) return new TextEncoder().encode(options.seqIds).slice(start, end);
        if (id !== 'made-1' || key !== 'stdout' || typeof made !== 'string') throw new Error(`no tool output ${id} ${key}`);
        madeReads.push([start, end]);
        return new TextEncoder().encode(made).slice(start, end);
      },
    },
    describe: async () => DESCRIPTION,
    runs,
    alignments: async (runId, alignments) => {
      madeAsked.push([runId, alignments]);
      if (holdMade) await new Promise<void>((resolve) => madeHeld.push(resolve));
      if (made === undefined) throw new Error('no made text in this test');
      if (made instanceof Error) throw made;
      const seqIds = options.seqIds === undefined ? {} : { seqIds: { id: 'seqids-1', stdoutSize: new TextEncoder().encode(options.seqIds).length } };
      const output: MadeOutput = { kind: 'made', id: 'made-1', command: [], stdoutSize: new TextEncoder().encode(made).length, files: [], ...seqIds };
      return output;
    },
  };
  const results = new ResultsBrowser(deps);
  return {
    results,
    runs,
    view,
    hold: (on: boolean) => (hold = on),
    /** Answers the held reads in the order they were made, or the last first. */
    release: (lastFirst = false) => {
      const answers = pending.splice(0);
      (lastFirst ? answers.reverse() : answers).forEach((answer) => answer());
    },
    tableReads: () => tableReads,
    rangeReads: () => rangeReads,
    failRanges: (on: boolean) => (failRanges = on),
    /** The requests of the made text (run, -num_alignments) and the ranges of it read. */
    madeAsked,
    madeReads,
    /** Holds the made text's requests until `releaseMade`; `setMade` changes what the next request answers. */
    holdMade: (on: boolean) => (holdMade = on),
    releaseMade: () => madeHeld.splice(0).forEach((resolve) => resolve()),
    setMade: (next: string | Error | undefined) => (made = next),
  };
}

// --- the outfmt 0 text that blast_formatter makes from the run's archive (line WPUB's DECISIONS 66, Owner 2026-12-22) ----

/** An HSP section of the made text: score lines, one alignment block, and the two blank lines after it. */
function madeSection(q: readonly [number, number], s: readonly [number, number]): string {
  return ` Score = 50.0 bits (25),  Expect = 1e-10\n Identities = 25/25 (100%)\n\nQuery  ${q[0]}  ACGTACGTAC  ${q[1]}\n       ||||||||||\nSbjct  ${s[0]}  ACGTACGTAC  ${s[1]}\n\n\n`;
}
const madeHeading = (lines: string) => `${lines}\nLength=500\n\n`;
const MADE_FOOTER = '\nLambda      K        H\n    1.33    0.621     1.12 \n\nEffective search space used: 1000\n\n\n';
/** The made text of SPECS: q0's subjects s1, s0 and s2 (s2 is not in the stored outfmt 0) in the records' order, then q1 without hits. */
function madeText(s2: { heading?: string; section?: string } = {}): string {
  return (
    'BLASTN 2.17.0+\n\n\nQuery= q0\n\nLength=100\n\n\n' +
    madeHeading('> s1 made heading of s1') +
    madeSection([1, 50], [101, 150]) +
    madeSection([60, 80], [300, 280]) +
    madeHeading('> s0 made heading of s0') +
    madeSection([5, 45], [1, 41]) +
    madeHeading(s2.heading ?? '> s2 subject two, made') +
    (s2.section ?? madeSection([7, 7], [9, 9])) +
    MADE_FOOTER +
    'Query= q1\n\nLength=100\n\n\n***** No hits found *****\n\n' +
    MADE_FOOTER
  );
}
const S2_RANK = { runId: 'r1', qIdx: 0, round: 0, rank: 3 } as const;
const subjectOf = (results: ResultsBrowser, sIdx: number) => results.state.get().subjects.find((subject) => subject.sIdx === sIdx)!;

const settle = () => new Promise((resolve) => setTimeout(resolve, 0));

// The results of a run with a search strategy file are of the program that its report names (`searchedProgram`).
describe('a run with a search strategy file', () => {
  const strategy = { name: 's.asn', fileName: 'my.ss', size: 1, sha256: '0' };
  const loaded = async (options: Parameters<typeof setup>[0]) => {
    const { results } = setup(options);
    await results.open('r1');
    return results.state.get().loaded!;
  };
  it('has the kinds of the program that searched, and of the limits only those that the command puts in place of the file\'s', async () => {
    const argv = ['blastx', '-query', 'q.fa', '-subject', 's.fa', '-max_target_seqs', '5'];
    const plain = await loaded({ argv, snapshot: { program: 'blastx' } });
    expect(plain.kinds).toEqual({ query: 'nucleotide', subject: 'protein' });
    expect(plain.limits).toEqual({ maxTargetSeqs: 5 });
    const other = await loaded({ argv, snapshot: { program: 'blastx', strategy }, record: { program: 'tblastx' } });
    expect(other.kinds).toEqual({ query: 'nucleotide', subject: 'nucleotide' });
    expect(other.limits).toEqual({ maxTargetSeqs: 5 });
    const limitsOf = async (...words: string[]) =>
      (await loaded({ argv: [...argv.slice(0, 5), ...words], snapshot: { program: 'blastx', strategy }, record: { program: 'tblastx' } })).limits;
    expect(await limitsOf('-max_hsps', '1')).toEqual({});
    expect(await limitsOf('-sorthits', '3')).toEqual({ sorted: true });
    expect(await limitsOf('-num_alignments', '3')).toMatchObject({ maxTargetSeqs: 3, subjectFlag: '-num_alignments', outfmt0: { alignments: 3 } });
    // The FASTA files and the frames of an HSP are of the program that searched too.
    const specs = SPECS.map((spec) => ({ ...spec, frames: [1, 2] as const }));
    const { results } = setup({ argv, specs, snapshot: { program: 'blastx', strategy }, record: { program: 'tblastx' } });
    await results.open('r1');
    expect(results.hitSources(results.hspIdsOfSubjects([1]))[0]!.run.program).toBe('tblastx');
    // A TBLASTX hit has a frame on both sides; one of the command's program, BLASTX, on the query's only.
    expect(results.state.get().hsps[0]).toMatchObject({ queryFrame: 1, subjectFrame: 2 });
    const own = setup({ argv, specs, snapshot: { program: 'blastx' } }).results;
    await own.open('r1');
    expect(own.state.get().hsps[0]).toHaveProperty('queryFrame');
    expect(own.state.get().hsps[0]).not.toHaveProperty('subjectFrame');
    // BLASTN, the command's program here, has no frames.
    const inBlastn = setup({ specs, snapshot: { strategy }, record: { program: 'tblastx' } }).results;
    await inBlastn.open('r1');
    expect(inBlastn.state.get().hsps[0]).toMatchObject({ queryFrame: 1, subjectFrame: 2 });
    // The report named no program: the command's stands.
    expect((await loaded({ argv, snapshot: { program: 'blastx', strategy } })).kinds).toEqual({ query: 'nucleotide', subject: 'protein' });
  });
});

// WUX-3 design §5.3 (review r6 L-r6-1): the one rule of whether a run's archive can be read, and from which output.
describe('archiveOf', () => {
  const own11 = ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-outfmt', '11'];
  const view = (
    options: {
      argv?: readonly string[];
      status?: RunView['status'];
      failed?: readonly FailedOutput[];
      archiveLost?: ArchiveLoss;
      result?: false;
      /** The bytes of the run's archive (stream 13) or of its own -outfmt 11 (8; `null`: the run opened no stream 13). */
      archiveBytes?: number | null;
    } = {},
  ): RunView => {
    const own11Run = options.argv === own11;
    const archiveBytes = options.archiveBytes === undefined ? 8 : options.archiveBytes;
    return {
      snapshot: snapshot('r1', options.argv),
      status: options.status ?? 'completed',
      record: { runtimePath: 'serial', threads: 1, messages: 'diagnostics' },
      ...(options.result === false
        ? {}
        : {
            result: {
              runId: 'r1',
              byteLengths: { 0: 1, 6: 1, 7: 1, ...(own11Run ? { [CUSTOM_OUTPUT]: archiveBytes ?? 0 } : {}) },
              hitCount: 0,
              failed: options.failed ?? [],
              ...(options.archiveLost === undefined ? {} : { archiveLost: options.archiveLost }),
              ...(own11Run || options.archiveLost !== undefined || archiveBytes === null ? {} : { archiveByteLength: archiveBytes }),
            },
          }),
    };
  };

  it('gives stream 13 where the run stored its archive, and why not where the result reports it lost', () => {
    expect(archiveOf(view())).toEqual({ output: ARCHIVE_STREAM });
    expect(archiveOf(view({ archiveLost: { reason: 'storage-full' } }))).toEqual({ lost: { reason: 'storage-full' } });
    expect(archiveOf(view({ archiveLost: { reason: 'failed', error: 'diagnostics' } }))).toEqual({ lost: { reason: 'failed', error: 'diagnostics' } });
    // The failure of an output of the run is not the archive's.
    expect(archiveOf(view({ failed: [{ output: 6, error: 'diagnostics' }] }))).toEqual({ output: ARCHIVE_STREAM });
  });

  it('gives the output of an own -outfmt 11, or where its error is when the run could not write it', () => {
    expect(archiveOf(view({ argv: own11 }))).toEqual({ output: CUSTOM_OUTPUT });
    expect(archiveOf(view({ argv: own11, failed: [{ output: CUSTOM_OUTPUT, error: 'diagnostics' }] }))).toEqual({
      lost: { reason: 'failed', error: 'diagnostics' },
    });
    expect(archiveOf(view({ argv: own11, failed: [{ output: 0, error: 'diagnostics' }] }))).toEqual({ output: CUSTOM_OUTPUT });
  });

  it('gives none for an archive of no bytes: an engine that writes none, or a run that searched nothing (D-33-1)', () => {
    expect(archiveOf(view({ archiveBytes: 0 }))).toBeUndefined();
    expect(archiveOf(view({ archiveBytes: null }))).toBeUndefined();
    expect(archiveOf(view({ argv: own11, archiveBytes: 0 }))).toBeUndefined();
    // Bytes, however few, are an archive.
    expect(archiveOf(view({ archiveBytes: 1 }))).toEqual({ output: ARCHIVE_STREAM });
    expect(archiveOf(view({ argv: own11, archiveBytes: 1 }))).toEqual({ output: CUSTOM_OUTPUT });
  });

  // blast_formatter refuses a PHI-BLAST search's -outfmt 11 (WUX-WEB-PHI), which stays an output of the run as written.
  it("says that blast_formatter cannot read a PHI-BLAST search's archive, stored or lost; its file is served as 11", () => {
    const unreadable = { unreadable: PHI_WHY.slice(0, -1), remedy: 'run the search again with that -outfmt in Additional options (psiblast writes no 8, 9 or 12 for a PHI-BLAST search)' };
    for (const argv of [PHI_ARGV, ['psiblast', '-query', 'q.fa', '-subject', 's.fa', '-phi_pattern=p.pat']]) {
      const phi = view({ argv });
      expect(archiveOf(phi)).toEqual(unreadable);
      expect(formatSourceOf(phi, '11')).toEqual({ output: ARCHIVE_STREAM });
      expect(['5', '9', '6 qseqid'].map((value) => formatProblem(phi, value))).toEqual([unreadable, unreadable, unreadable]);
      expect(['0', '6', '7', '11'].map((value) => formatProblem(phi, value))).toEqual([undefined, undefined, undefined, undefined]);
    }
    const lost = view({ argv: PHI_ARGV, archiveLost: { reason: 'storage-full' } });
    // Lost too: one problem for 11 and for the others, which tells both (review 9 of #2242, L1).
    const both = { ...unreadable, lost: { reason: 'storage-full' } };
    expect(archiveOf(lost)).toEqual(both);
    expect(['11', '5'].map((value) => formatProblem(lost, value))).toEqual([both, both]);
    // A run that searched nothing (-dryrun) has none, and nothing is said of it.
    expect(archiveOf(view({ argv: PHI_ARGV, archiveBytes: 0 }))).toBeUndefined();
    // Any other psiblast search's is read.
    const psi = view({ argv: ['psiblast', '-query', 'q.fa', '-subject', 's.fa', '-num_iterations', '2'] });
    expect(archiveOf(psi)).toEqual({ output: ARCHIVE_STREAM });
    expect(formatProblem(psi, '5')).toBeUndefined();
  });

  // A session file only names the database of a run (domain/saved-session-runs.ts), and the archive has no letters of it.
  it('says that a run opened from a session file is without its database; its file is served as 11', () => {
    const searched = view();
    const database = { name: 'mydb/nr', kind: 'protein', fileCount: 1, totalBytes: 9, files: [], taxdb: false, sqlite: false } as const;
    const inSession: RunView = { ...searched, snapshot: { ...searched.snapshot, number: 3, database } };
    const opened: RunView = { ...searched, snapshot: { ...searched.snapshot, number: 3, database: { ...database, notHeld: true } } };
    expect(formatProblem(inSession, '5')).toBeUndefined();
    expect(['0', '6', '7', '11'].map((value) => formatProblem(opened, value))).toEqual([undefined, undefined, undefined, undefined]);
    expect(formatSourceOf(opened, '11')).toEqual({ output: ARCHIVE_STREAM });
    expect(archiveProblemParts(formatProblem(opened, '5')!, opened).map((part) => part.text).join('')).toBe(
      'Other formats cannot be made from this run: blast_formatter needs the files of the database, and run 3 was opened from a session file, which does not have those of mydb/nr. ' +
        'To get another format, run the search again (Edit Search asks for the database).',
    );
  });

  it('gives none for a run that is not a completed search with a result', () => {
    // A failed run keeps the outputs written before its error, and no archive (the engine discards it).
    expect(archiveOf(view({ status: 'failed' }))).toBeUndefined();
    expect(archiveOf(view({ argv: own11, status: 'failed' }))).toBeUndefined();
    expect(archiveOf(view({ status: 'running', result: false }))).toBeUndefined();
    expect(archiveOf(view({ result: false }))).toBeUndefined();
    const tool: ToolRunView = {
      snapshot: { kind: 'tool', runId: 't1', number: 2, tool: 'blast_formatter', stage: 'format', argv: ['blast_formatter'], directory: [], queuedAt: 0 },
      status: 'completed',
      record: { runtimePath: 'serial', exitStatus: 0 },
    };
    expect(archiveOf(tool)).toBeUndefined();
  });

  // WUX-3 design §5.4: the one rule of what is served as the run wrote it (`Coordinator.format`, the Outputs, Download All).
  it('keptOutputOf: 0, 6 and 7 without words and the own value are served as stored; 11 and the rest are not', () => {
    expect(['0', '6', '7', ' 6 '].map((value) => keptOutputOf(view(), value))).toEqual([0, 6, 7, 6]);
    expect(['6 qseqid', '5', '11', '10', '0 qseqid'].map((value) => keptOutputOf(view(), value))).toEqual([undefined, undefined, undefined, undefined, 0]);
    const own = ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-outfmt', '6 qseqid sseqid'];
    expect(keptOutputOf(view({ argv: own }), '6 qseqid sseqid')).toBe(CUSTOM_OUTPUT);
    expect(keptOutputOf(view({ argv: own }), '6')).toBe(6);
    // The own -outfmt 11 is the archive: it is served through `archiveOf`, not as a kept output.
    expect(keptOutputOf(view({ argv: own11 }), '11')).toBe(CUSTOM_OUTPUT);
    // An output that a failed run did not keep is not served.
    const failed = view({ status: 'failed', failed: [{ output: 6, error: 'run' }] });
    expect(keptOutputOf(failed, '6')).toBeUndefined();
    expect(keptOutputOf(failed, '0')).toBe(0);
    expect(keptOutputOf(view({ result: false }), '0')).toBeUndefined();
  });

  // WUX-3 design §5.2: why the formats made from a lost archive cannot be had, with where the engine's error is.
  it('archiveProblemParts: the storage was full, the archive was not written and where its error is, or it cannot be read', () => {
    const run = view();
    const text = (loss: ArchiveLoss) => archiveProblemParts({ lost: loss }, run).map((part) => part.text).join('');
    expect(text({ reason: 'storage-full' })).toBe(
      'The archive of this run was not stored (storage full); run the search again to make other formats.',
    );
    expect(text({ reason: 'failed', error: 'diagnostics' })).toBe(
      'The archive of this run was not written (its error is under Warnings in Run details), so other formats cannot be made.',
    );
    // A PHI-BLAST search's: what the user can do, with the option names as parts of their own.
    const unreadable = archiveProblemParts(formatProblem(view({ argv: PHI_ARGV }), '5')!, run);
    expect(unreadable.map((part) => part.text).join('')).toBe(
      `Other formats cannot be made from this run: ${PHI_WHY} To get another format, run the search again with that -outfmt in Additional options (psiblast writes no 8, 9 or 12 for a PHI-BLAST search).`,
    );
    expect(unreadable.filter((part) => part.option).map((part) => part.text)).toEqual(['-outfmt', '-outfmt']);
    // Its archive lost too: why 11 cannot be had comes first, and nothing says that the same search again gives the others.
    const lostToo = (loss: ArchiveLoss) =>
      archiveProblemParts(formatProblem(view({ argv: PHI_ARGV, archiveLost: loss }), '11')!, run).map((part) => part.text).join('');
    const others = unreadable.map((part) => part.text).join('');
    expect(lostToo({ reason: 'storage-full' })).toBe(`The archive of this run was not stored (storage full). ${others}`);
    expect(lostToo({ reason: 'failed', error: 'diagnostics' })).toBe(
      `The archive of this run was not written (its error is under Warnings in Run details). ${others}`,
    );
  });
});

describe('ResultsBrowser: the headings and sections of the subjects past the stored outfmt 0, from the made text', () => {
  it('reads them from the made text, made once for the run with its largest hit list; the stored ones stay', async () => {
    const { results, madeAsked, madeReads } = setup({ made: madeText() });
    await results.open('r1');
    await settle();
    expect(results.state.get().made).toBeUndefined();
    expect(subjectOf(results, 2).text).toBe('making');
    // Two views ask at once: one request of the made text.
    results.requestHeadings([0, 1, 2]);
    const section = results.readSection(S2_RANK);
    expect(results.state.get().made).toEqual({ phase: 'making' });
    expect(await section).toBe(madeSection([7, 7], [9, 9]));
    await settle();
    expect(madeAsked).toEqual([['r1', 3]]);
    const state = results.state.get();
    expect(state.made).toEqual({ phase: 'ready' });
    expect(state.headings.get(2)).toBe(madeHeading('> s2 subject two, made'));
    // The stored outfmt 0's headings and sections are read from it, not from the made text.
    expect(state.headings.get(1)).toBe('> s1 subject number 1\nLength=500\n\n');
    expect(state.headings.get(0)).toBe('> s0 subject number 0\nLength=500\n\n');
    expect(await results.readSection({ ...S2_RANK, rank: 0 })).toBe(' Score = 90 bits\n\nQuery  1  ACGT  50\n');
    expect(subjectOf(results, 1).text).toBe('stored');
    expect(subjectOf(results, 2)).toMatchObject({ text: 'made' });
    expect(subjectOf(results, 2).noHeading).toBeUndefined();
    expect(state.madeUnmatched).toBe(0);
    // Read whole once, in pieces; the sections and headings then by their ranges.
    const length = new TextEncoder().encode(madeText()).length;
    expect(madeReads[0]).toEqual([0, length]);
    results.requestHeadings([2]);
    await results.readSection(S2_RANK);
    await settle();
    expect(madeAsked).toHaveLength(1);
  });

  it('reads a made text longer than a piece in pieces of 512 KiB, the next asked before this one is indexed; a boundary in a heading changes nothing', async () => {
    // The report's lines before its first query hold no heading: they put the boundary of the two pieces in s2's heading,
    // 5 bytes after its `>`, so that each main-thread task indexes at most one piece (review MAIN N3).
    const piece = 512 * 1024;
    const plain = madeText();
    const head = 'BLASTN 2.17.0+\n\n\n';
    const fill = piece - plain.indexOf('> s2 subject two, made') - 5;
    const lines = '.'.repeat(79) + '\n';
    const made = head + lines.repeat(Math.floor(fill / 80)) + (fill % 80 === 0 ? '' : '.'.repeat((fill % 80) - 1) + '\n') + plain.slice(head.length);
    expect(made.slice(piece - 5, piece + 5)).toBe('> s2 subje');
    const { results, madeReads } = setup({ made });
    // How many pieces were asked when each piece is indexed.
    const asked: number[] = [];
    const push = MadeOutfmt0Indexer.prototype.push;
    const spy = vi.spyOn(MadeOutfmt0Indexer.prototype, 'push').mockImplementation(function (this: MadeOutfmt0Indexer, bytes: Uint8Array) {
      asked.push(madeReads.length);
      push.call(this, bytes);
    });
    try {
      await results.open('r1');
      await settle();
      expect(await results.readSection(S2_RANK)).toBe(madeSection([7, 7], [9, 9]));
      await settle();
      expect(madeReads.slice(0, 2)).toEqual([
        [0, piece],
        [piece, made.length],
      ]);
      expect(asked).toEqual([2, 2]);
      results.requestHeadings([2]);
      await settle();
      await settle();
      const state = results.state.get();
      expect(state.made).toEqual({ phase: 'ready' });
      expect(state.headings.get(2)).toBe(madeHeading('> s2 subject two, made'));
      expect(state.madeUnmatched).toBe(0);
    } finally {
      spy.mockRestore();
    }
  });

  it('reads the stored headings at once while the made text is made: none of them waits for it', async () => {
    const { results, holdMade, releaseMade } = setup({ made: madeText() });
    await results.open('r1');
    await settle();
    holdMade(true);
    // s2 asks the made text; s1 and s0, asked after it (another sort, another query, the Graphic Summary), are stored.
    results.requestHeadings([2]);
    await settle();
    results.requestHeadings([1, 0]);
    await settle();
    await settle();
    const held = results.state.get().headings;
    expect([held.get(1), held.get(0), held.has(2)]).toEqual(['> s1 subject number 1\nLength=500\n\n', '> s0 subject number 0\nLength=500\n\n', false]);
    expect(results.state.get().made).toEqual({ phase: 'making' });
    holdMade(false);
    releaseMade();
    await settle();
    await settle();
    expect(results.state.get().headings.get(2)).toBe(madeHeading('> s2 subject two, made'));
  });

  it("shows the selected HSP's heading and section from the made text in its detail", async () => {
    const { results } = setup({ made: madeText() });
    await results.open('r1');
    await settle();
    results.selectSubject(2);
    await settle();
    await settle();
    expect(results.state.get().detail).toMatchObject({ state: 'ready', heading: madeHeading('> s2 subject two, made'), section: madeSection([7, 7], [9, 9]) });
    expect(results.state.get().ranges[0]).toMatchObject({ text: 'made' });
  });

  it("says why there is no made text: the run's answer is not asked again, a failure of the page's side is", async () => {
    const refusal = new NotMadeError('BLAST options error: not formatted');
    const { results, madeAsked, holdMade, releaseMade } = setup({ made: refusal });
    await results.open('r1');
    await settle();
    holdMade(true);
    results.requestHeadings([2]);
    await settle();
    expect(results.state.get().made).toEqual({ phase: 'making' });
    expect(subjectOf(results, 2).text).toBe('making');
    holdMade(false);
    releaseMade();
    await settle();
    expect(results.state.get().made).toEqual({ phase: 'failed', reason: 'BLAST options error: not formatted', final: true });
    expect(subjectOf(results, 2)).toMatchObject({
      text: 'missing',
      noHeading: 'The description and alignments of this subject are not shown: BLAST options error: not formatted.',
    });
    expect(results.state.get().headings.has(2)).toBe(false);
    await expect(results.readSection(S2_RANK)).rejects.toThrow('BLAST options error: not formatted');
    results.requestHeadings([2]);
    await settle();
    expect(madeAsked).toHaveLength(1);
    // The stored ones are read still.
    results.requestHeadings([1]);
    await settle();
    expect(results.state.get().headings.get(1)).toBe('> s1 subject number 1\nLength=500\n\n');

    const page = setup({ made: new Error('The Data worker stopped') });
    await page.results.open('r1');
    await settle();
    page.results.requestHeadings([2]);
    await settle();
    expect(page.results.state.get().made).toEqual({ phase: 'failed', reason: 'The Data worker stopped', final: false });
    expect(page.results.state.get().subjects.find((subject) => subject.sIdx === 2)).toMatchObject({
      text: 'missing',
      noHeading: 'The description and alignments of this subject are not shown: The Data worker stopped.',
    });
    page.setMade(madeText());
    // A section's read makes it again (a heading's does not: 'makes the text again after a failure of the page side ...').
    await page.results.readSection(S2_RANK);
    page.results.requestHeadings([2]);
    await settle();
    await settle();
    expect(page.madeAsked).toHaveLength(2);
    expect(page.results.state.get().made).toEqual({ phase: 'ready' });
    expect(page.results.state.get().headings.get(2)).toBe(madeHeading('> s2 subject two, made'));
  });

  it('attaches no text to a subject whose sections do not show its records, and counts it', async () => {
    const { results } = setup({ made: madeText({ section: madeSection([7, 8], [9, 10]) }) });
    await results.open('r1');
    await settle();
    results.requestHeadings([2]);
    await settle();
    await settle();
    expect(results.state.get().made).toEqual({ phase: 'ready' });
    expect(results.state.get().madeUnmatched).toBe(1);
    expect(results.state.get().headings.has(2)).toBe(false);
    expect(subjectOf(results, 2).text).toBe('missing');
    expect(subjectOf(results, 2).noHeading).toBeDefined();
    expect(await results.readSection(S2_RANK)).toBeUndefined();
  });

  // FINDINGS (d): with a negative list, blast_formatter's heading of an entry of several definition lines keeps the lines
  // that the search left out. The heading is NCBI's bytes (made-outfmt0.test.ts, negative-seqidlist.formatter.txt).
  it('shows no made heading of several definition lines in a run with a negative list; its sections, and one-line headings, stay', async () => {
    const several = madeText({ heading: '>AAA00004.1 zero\n AAA00005.1 one\n AAA00006.1 two' });
    for (const flag of ['-negative_seqidlist', '-negative_gilist', '-negative_taxids', '-negative_taxidlist']) {
      const { results } = setup({ made: several, argv: ['blastn', '-query', 'q.fa', '-subject', 's.fa', flag, 'x'] });
      await results.open('r1');
      await settle();
      results.requestHeadings([2]);
      await settle();
      await settle();
      expect(results.state.get().headings.has(2), flag).toBe(false);
      expect(subjectOf(results, 2), flag).toMatchObject({ text: 'made' });
      expect(subjectOf(results, 2).noHeading, flag).toContain(flag);
      expect(results.state.get().withheldHeadings, flag).toBe(1);
      expect(await results.readSection(S2_RANK), flag).toBe(madeSection([7, 7], [9, 9]));
    }
    const one = setup({ made: madeText(), argv: ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-negative_seqidlist', 'x'] });
    await one.results.open('r1');
    await settle();
    one.results.requestHeadings([2]);
    await settle();
    await settle();
    expect(one.results.state.get().headings.get(2)).toBe(madeHeading('> s2 subject two, made'));
    expect(one.results.state.get().withheldHeadings).toBe(0);
    const none = setup({ made: several });
    await none.results.open('r1');
    await settle();
    none.results.requestHeadings([2]);
    await settle();
    await settle();
    expect(none.results.state.get().headings.get(2)).toBe(madeHeading('>AAA00004.1 zero\n AAA00005.1 one\n AAA00006.1 two'));
    // A title that wraps is one line: its heading is shown (NCBI's bytes, wraps.formatter.txt).
    const wrapped = madeText({
      heading: '>AAA00001.1 pppppppppppppppppppppppppppppppppppppppppppppppppppppppppppp \n>only one line zzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzz \n Score = 1',
    });
    const long = setup({ made: wrapped, argv: ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-negative_seqidlist', 'x'] });
    await long.results.open('r1');
    await settle();
    long.results.requestHeadings([2]);
    await settle();
    await settle();
    expect(long.results.state.get().withheldHeadings).toBe(0);
    expect(long.results.state.get().headings.get(2)).toContain('\n>only one line ');
  });

  it('reads the text that the HTML shows of a run made with -html', async () => {
    const html = madeText({ heading: '><a name="s2"></a> s2 two &amp; more' });
    const { results } = setup({ made: html, argv: ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-html'] });
    await results.open('r1');
    await settle();
    results.requestHeadings([2]);
    // The range's read waits for the app's `import()` of `htmlShownText`.
    await expect.poll(() => results.state.get().headings.get(2), { timeout: 10_000 }).toBe('> s2 two & more\nLength=500\n\n');
  });

  it("gives a run opened while the made text of the run before is made none of that run's text", async () => {
    const { results, runs, view, holdMade, releaseMade, madeReads, madeAsked } = setup({ made: madeText() });
    runs.set({ runs: [view, { ...view, snapshot: snapshot('r2') }] });
    await results.open('r1');
    await settle();
    holdMade(true);
    results.requestHeadings([2]);
    const section = results.readSection(S2_RANK);
    await settle();
    await results.open('r2');
    await settle();
    holdMade(false);
    releaseMade();
    await settle();
    await settle();
    const state = results.state.get();
    expect(madeAsked).toEqual([['r1', 3]]);
    expect(state.runId).toBe('r2');
    expect(state.made).toBeUndefined();
    expect(state.headings.has(2)).toBe(false);
    // The run left reads none of its text, and its section read gives nothing to another run.
    expect(madeReads).toEqual([]);
    expect(await section).toBeUndefined();
  });

  it('makes the text again after a failure of the page side for a section, not for each heading that a view asks', async () => {
    const { results, madeAsked, setMade } = setup({ made: new Error('The Data worker stopped') });
    await results.open('r1');
    await settle();
    results.requestHeadings([2]);
    await settle();
    expect(results.state.get().made).toEqual({ phase: 'failed', reason: 'The Data worker stopped', final: false });
    // The lists ask for the headings in view at every change of the state: that makes nothing again.
    results.requestHeadings([0, 1, 2]);
    results.requestHeadings([2]);
    await settle();
    await settle();
    expect(madeAsked).toHaveLength(1);
    expect(results.state.get().headings.get(1)).toBe('> s1 subject number 1\nLength=500\n\n');
    expect(results.state.get().headings.has(2)).toBe(false);
    // A section asked (its block in view, its "Try again", the selected HSP) makes it again; the headings follow.
    setMade(madeText());
    expect(await results.readSection(S2_RANK)).toBe(madeSection([7, 7], [9, 9]));
    await settle();
    expect(madeAsked).toHaveLength(2);
    results.requestHeadings([2]);
    await settle();
    await settle();
    expect(results.state.get().headings.get(2)).toBe(madeHeading('> s2 subject two, made'));
  });

  it("keeps the selected HSP's outfmt 6 row where its alignment could not be made, and reads it again once the text is made", async () => {
    const { results, setMade } = setup({ made: new Error('The Data worker stopped') });
    await results.open('r1');
    await settle();
    results.selectSubject(2);
    await settle();
    await settle();
    expect(results.state.get().detail).toMatchObject({
      state: 'failed',
      error: 'The Data worker stopped',
      row: 'q0\ts2\t99.000\t50\t0\t0\t7\t7\t9\t9\t1e-12\t70\n',
    });
    setMade(madeText());
    await results.readSection(S2_RANK);
    await settle();
    await settle();
    expect(results.state.get().detail).toMatchObject({ state: 'ready', heading: madeHeading('> s2 subject two, made'), section: madeSection([7, 7], [9, 9]) });
  });
});

/** Text of HTML as a user reads it: tags out, entities decoded, white space as one space. */
function shownText(html: string): string {
  return htmlShownText(html).replace(/\s+/g, ' ').trim();
}
/** Rendered HTML without the comments that Vue writes around fragments and conditions (`<!--[-->`, `<!---->`). */
function withoutComments(html: string): string {
  const [first, ...rest] = html.split('<!--');
  return first + rest.map((part) => part.slice(part.indexOf('-->') + 3)).join('');
}
/** Rendered HTML with its tags: Vue's comments out, white space as one space, quotes as characters. */
function plainHtml(html: string): string {
  return withoutComments(html).replace(/\s+/g, ' ').replaceAll('&quot;', '"').replaceAll('&#39;', "'");
}
function unescapeHtml(text: string): string {
  return text.replace(/&#39;/g, "'").replace(/&quot;/g, '"').replace(/&lt;/g, '<').replace(/&gt;/g, '>').replace(/&amp;/g, '&');
}

describe("the screen of the subjects past the stored outfmt 0 (line WPUB's DECISIONS 66, Owner 2026-12-22)", () => {
  /** The Descriptions cell of a subject: its attributes and its text. */
  async function descriptionCell(results: ResultsBrowser, sIdx: number): Promise<{ tag: string; text: string; title?: string; busy: boolean }> {
    const html = await renderHtml(SubjectTable, { results, state: results.state.get(), files: pageFiles(), marks: NO_MARKS });
    expect(html).not.toContain('not in outfmt 0');
    const cell = new RegExp(`data-testid="subject-row-${sIdx}"[\\s\\S]*?(<span[^>]*data-field="description"[^>]*>)([^<]*)</span>`).exec(html);
    expect(cell, `expected the description of subject ${sIdx} in ${html}`).not.toBeNull();
    const tag = cell![1]!;
    const title = /\btitle="([^"]*)"/.exec(tag)?.[1];
    return { tag, text: unescapeHtml(cell![2]!), ...(title === undefined ? {} : { title: unescapeHtml(title) }), busy: /\baria-busy="true"/.test(tag) };
  }
  /** The notice of the selected query on the stored outfmt 0 and the made text, as read. */
  async function notice(results: ResultsBrowser, waiting?: string): Promise<string> {
    const html = await renderHtml(ResultNotices, { state: results.state.get(), waiting });
    const match = /<p[^>]*data-kind="outfmt0-(?:partial|failed)"[^>]*>([\s\S]*?)<\/p>/.exec(html);
    expect(match, `expected the outfmt 0 notice in ${html}`).not.toBeNull();
    return shownText(match![1]!);
  }
  const STORED = "The run's outfmt 0 holds the alignments of the first 2 subjects of this query (-num_alignments: 250, or -max_target_seqs when it is given).";

  it('Descriptions: a subject being made has an empty busy cell, then its made description; the notice says which subjects come from the archive', async () => {
    // Before the made text is first needed, the notice says it of a run whose archive can be read only.
    const none = setup({ made: madeText() });
    await none.results.open('r1');
    await settle();
    expect(await notice(none.results)).toBe(STORED);
    const { results, holdMade, releaseMade } = setup({
      made: madeText(),
      result: { runId: 'r1', byteLengths: { 0: 1, 6: 1, 7: 1 }, hitCount: 4, failed: [], archiveByteLength: 8 },
    });
    await results.open('r1');
    await settle();
    // Nothing is made yet: the notice says when it is, not that it is shown (review MAIN N1).
    expect(await notice(results)).toBe(
      `${STORED} The description and alignments of subject 3 are made from the run's archive by blast_formatter when they come into view.`,
    );
    holdMade(true);
    results.requestHeadings([0, 1, 2]);
    await settle();
    // While its job waits in the queue of the runs, the notice says what for (ResultsPanel's `alignmentsWaiting`).
    expect(await notice(results, 'Waiting for run 2')).toBe(
      `${STORED} Waiting for run 2 before making the description and alignments of subject 3 from the run's archive (blast_formatter).`,
    );
    expect(await descriptionCell(results, 2)).toMatchObject({ text: '', busy: true });
    expect((await descriptionCell(results, 2)).title).toBeUndefined();
    expect(await descriptionCell(results, 1)).toMatchObject({ text: 's1 subject number 1', busy: false });
    expect(await notice(results)).toBe(`${STORED} Making the description and alignments of subject 3 from the run's archive (blast_formatter).`);
    holdMade(false);
    releaseMade();
    await settle();
    await settle();
    expect(await descriptionCell(results, 2)).toMatchObject({ text: 's2 subject two, made', title: 's2 subject two, made', busy: false });
    expect(await notice(results)).toBe(`${STORED} Subject 3 is shown from the run's archive, formatted by blast_formatter.`);
  });

  it("Descriptions: a subject whose text could not be made is empty, and says why in its title and in the query's notice", async () => {
    const { results } = setup({ made: new NotMadeError('run 1 keeps no archive') });
    await results.open('r1');
    await settle();
    results.requestHeadings([2]);
    await settle();
    expect(await descriptionCell(results, 2)).toMatchObject({
      text: '',
      title: 'The description and alignments of this subject are not shown: run 1 keeps no archive.',
      busy: false,
    });
    expect(await notice(results)).toBe(`${STORED} The description and alignments of subject 3 are not shown: run 1 keeps no archive.`);

    const unmatched = setup({ made: madeText({ section: madeSection([7, 8], [9, 10]) }) });
    await unmatched.results.open('r1');
    await settle();
    unmatched.results.requestHeadings([2]);
    await settle();
    await settle();
    expect(await descriptionCell(unmatched.results, 2)).toMatchObject({
      text: '',
      title: "The description and alignments of this subject are not shown: its alignments in blast_formatter's text are not those of the run's HSPs.",
    });
    expect(await notice(unmatched.results)).toBe(
      `${STORED} The description and alignments of subject 3 are not shown: its alignments in blast_formatter's text are not those of the run's HSPs.`,
    );
  });

  it('the notice counts the subjects shown from the made text apart from those it could not be matched to, and says one subject in the singular', async () => {
    const { results } = setup({ made: madeText({ section: madeSection([7, 8], [9, 10]) }) });
    await results.open('r1');
    await settle();
    results.requestHeadings([2]);
    await settle();
    await settle();
    const state = results.state.get();
    // Subjects 3 to 6 past the stored two, of which some could not be matched: the shown ones are counted, not all four said to be shown.
    const of = async (unmatched: number) => {
      const html = await renderHtml(ResultNotices, { state: { ...state, queryTotals: { ...state.queryTotals, subjects: 6 }, madeUnmatched: unmatched } });
      return shownText(/<p[^>]*data-kind="outfmt0-partial"[^>]*>([\s\S]*?)<\/p>/.exec(html)![1]!);
    };
    expect(await of(1)).toBe(
      `${STORED} Of subjects 3 to 6, 3 are shown from the run's archive, formatted by blast_formatter. The description and alignments of the other one are not shown: its alignments in blast_formatter's text are not those of the run's HSPs.`,
    );
    expect(await of(3)).toBe(
      `${STORED} Of subjects 3 to 6, 1 is shown from the run's archive, formatted by blast_formatter. The descriptions and alignments of the other 3 are not shown: their alignments in blast_formatter's text are not those of the run's HSPs.`,
    );
    expect(await of(4)).toBe(`${STORED} The descriptions and alignments of subjects 3 to 6 are not shown: their alignments in blast_formatter's text are not those of the run's HSPs.`);
  });

  // I3F: under a negative list the alignments job also gives blast_formatter's `-outfmt "6 sseqid sallseqid"` rows
  // (domain/made-seqids.ts), and a made heading is withheld only where its entry has several definition lines there. The
  // headings and rows are NCBI 2.17.0's bytes (made-seqids.test.ts fixtures k and negseq).
  it('shows the made heading of an entry of one Seq-id under a negative list, though it wraps with a leading space; withholds one of three', async () => {
    const wrapsOnce = `>nid two ${'x'.repeat(52)} \n tail of it`;
    const oneId = setup({
      made: madeText({ heading: wrapsOnce }),
      seqIds: 's1\ts1\ns1\ts1\ns0\ts0\nnid\tnid\n',
      argv: ['blastp', '-query', 'q.fa', '-db', 'nid', '-negative_taxids', '10090'],
    });
    await oneId.results.open('r1');
    await settle();
    oneId.results.requestHeadings([2]);
    await settle();
    await settle();
    expect(subjectOf(oneId.results, 2).noHeading).toBeUndefined();
    expect(oneId.results.state.get().headings.get(2)).toBe(madeHeading(wrapsOnce));
    expect(oneId.results.state.get().withheldHeadings).toBe(0);
    const threeIds = setup({
      made: madeText({ heading: '>AAA00004.1 zero\n AAA00005.1 one\n AAA00006.1 two' }),
      seqIds: 's1\ts1\ns1\ts1\ns0\ts0\ngb|AAA00005.1|\tgb|AAA00004.1|;gb|AAA00005.1|;gb|AAA00006.1|\n',
      argv: ['blastp', '-query', 'q.fa', '-db', 'md', '-negative_seqidlist', 'neg.txt'],
    });
    await threeIds.results.open('r1');
    await settle();
    threeIds.results.requestHeadings([2]);
    await settle();
    await settle();
    expect(threeIds.results.state.get().headings.has(2)).toBe(false);
    expect(subjectOf(threeIds.results, 2).noHeading).toBe(
      "The definition lines of this subject are not shown: with -negative_seqidlist the search's output may leave some of them out, and blast_formatter writes them all.",
    );
    expect(threeIds.results.state.get().withheldHeadings).toBe(1);
    expect(await threeIds.results.readSection(S2_RANK)).toBe(madeSection([7, 7], [9, 9]));
  });

  // I3K (review MAIN round 2, R2-1): the search of -import_search_strategy applies its strategy's negative list and ignores
  // the argv's (NCBI 2.17.0: made-outfmt0's negative-taxids.strategy.search.txt writes `>AAA00005.1 one\n AAA00006.1 two`,
  // blast_formatter's .formatter.txt the heading below; the rows are made-seqids' strategy.sallseqid.txt). The heading of
  // three lines is withheld, naming -import_search_strategy; the heading of one line is shown.
  it('withholds a made heading of several definition lines in a run of -import_search_strategy, naming it, not the argv\'s list', async () => {
    const argv = ['blastp', '-import_search_strategy', 'strategy.ss', '-db', 'mt'];
    const REASON =
      "The definition lines of this subject are not shown: with -import_search_strategy the search's output may leave some of them out, and blast_formatter writes them all.";
    // The argv of the review's run has no -negative_* word; one that it gives is ignored by the search, so not named.
    for (const words of [argv, [...argv, '-negative_seqidlist', 'x']]) {
      const strategy = setup({
        made: madeText({ heading: '>AAA00004.1 zero\n AAA00005.1 one\n AAA00006.1 two' }),
        seqIds: 's1\ts1\ns1\ts1\ns0\ts0\ngb|AAA00005.1|\tgb|AAA00004.1|;gb|AAA00005.1|;gb|AAA00006.1|\n',
        argv: words,
      });
      await strategy.results.open('r1');
      await settle();
      strategy.results.requestHeadings([2]);
      await settle();
      await settle();
      expect(strategy.results.state.get().headings.has(2), words.join(' ')).toBe(false);
      expect(subjectOf(strategy.results, 2).noHeading).toBe(REASON);
      expect(strategy.results.state.get().withheldHeadings).toBe(1);
      expect(await descriptionCell(strategy.results, 2)).toMatchObject({ text: '', title: REASON });
      expect(await notice(strategy.results)).toBe(
        `${STORED} Subject 3 is shown from the run's archive, formatted by blast_formatter. The definition lines of 1 subject are not shown: with -import_search_strategy the search's output may leave some of its lines out, and blast_formatter writes them all.`,
      );
    }
    const one = setup({ made: madeText({ heading: '>AAA00001.1 plain' }), seqIds: 's1\ts1\ns1\ts1\ns0\ts0\ngb|AAA00001.1|\tgb|AAA00001.1|\n', argv });
    await one.results.open('r1');
    await settle();
    one.results.requestHeadings([2]);
    await settle();
    await settle();
    expect(one.results.state.get().headings.get(2)).toBe(madeHeading('>AAA00001.1 plain'));
    expect(one.results.state.get().withheldHeadings).toBe(0);
  });

  it('Descriptions: a made heading of several definition lines in a run with a negative list is not shown, and the notice says why', async () => {
    const { results } = setup({
      made: madeText({ heading: '>AAA00004.1 zero\n AAA00005.1 one\n AAA00006.1 two' }),
      argv: ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-negative_seqidlist', 'x'],
    });
    await results.open('r1');
    await settle();
    results.requestHeadings([2]);
    await settle();
    await settle();
    expect(await descriptionCell(results, 2)).toMatchObject({
      text: '',
      title:
        "The definition lines of this subject are not shown: with -negative_seqidlist the search's output may leave some of them out, and blast_formatter writes them all.",
    });
    expect(await notice(results)).toBe(
      `${STORED} Subject 3 is shown from the run's archive, formatted by blast_formatter. The definition lines of 1 subject are not shown: with -negative_seqidlist the search's output may leave some of its lines out, and blast_formatter writes them all.`,
    );
  });

  it("the HSP table has no outfmt 0 column, and the Alignments show a made subject's heading and sections", async () => {
    const { results } = setup({ made: madeText() });
    await results.open('r1');
    await settle();
    results.selectSubject(2);
    await settle();
    await settle();
    const table = await renderHtml(HspTable, { results, state: results.state.get() });
    expect(table).toContain('data-field="orientation"');
    expect(table).not.toContain('outfmt0');
    expect(table).not.toContain('not shown');
    const html = await renderHtml(AlignmentsView, { results, state: results.state.get(), files: pageFiles() });
    expect(html).not.toContain('outfmt 0 does not show');
    expect(html).not.toContain('not-in-outfmt0');
    expect(html).not.toContain('not shown');
    expect(shownText(/<pre[^>]*data-testid="detail-heading"[^>]*>([\s\S]*?)<\/pre>/.exec(html)?.[1] ?? '')).toBe('> s2 subject two, made Length=500');
    expect(shownText(/data-testid="detail-section"[^>]*>([\s\S]*?)<\/pre>/.exec(html)?.[1] ?? '')).toBe(shownText(madeSection([7, 7], [9, 9])));
  });

  // Review MAIN N1: while the job that makes the text waits in the queue of the runs, the subject's Alignments say what for.
  it('the Alignments of a subject being made say that it is made, or what its job waits for', async () => {
    const { results, holdMade, releaseMade } = setup({ made: madeText() });
    await results.open('r1');
    await settle();
    holdMade(true);
    results.selectSubject(2);
    await settle();
    const making = async (waiting?: string) =>
      shownText(/<p[^>]*data-testid="alignments-making"[^>]*>([\s\S]*?)<\/p>/.exec(await renderHtml(AlignmentsView, { results, state: results.state.get(), files: pageFiles(), waiting }))?.[1] ?? '');
    expect(await making()).toBe("Making the description and alignments of this subject from the run's archive (blast_formatter)…");
    expect(await making('Waiting for run 2')).toBe(
      "Waiting for run 2 before making the description and alignments of this subject from the run's archive (blast_formatter)…",
    );
    holdMade(false);
    releaseMade();
    await settle();
    await settle();
    expect(await making('Waiting for run 2')).toBe('');
  });

  it('the Alignments of a subject whose text could not be made say why once, and keep its outfmt 6 row', async () => {
    const { results } = setup({ made: new NotMadeError('run 1 keeps no archive') });
    await results.open('r1');
    await settle();
    results.selectSubject(2);
    await settle();
    await settle();
    const html = await renderHtml(AlignmentsView, { results, state: results.state.get(), files: pageFiles() });
    expect(html).not.toContain('data-testid="detail-heading"');
    expect(html).not.toContain('data-testid="detail-error"');
    expect(shownText(/<p[^>]*data-testid="alignments-not-shown"[^>]*>([\s\S]*?)<\/p>/.exec(html)?.[1] ?? '')).toBe(
      'The description and alignments of this subject are not shown: run 1 keeps no archive.',
    );
    expect(html).not.toContain('data-testid="alignments-retry"');
    expect(shownText(/data-testid="detail-row"[^>]*>([\s\S]*?)<\/pre>/.exec(html)?.[1] ?? '')).toBe('q0 s2 99.000 50 0 0 7 7 9 9 1e-12 70');

    // A failure of the page's side can be tried again.
    const page = setup({ made: new Error('The Data worker stopped') });
    await page.results.open('r1');
    await settle();
    page.results.selectSubject(2);
    await settle();
    await settle();
    expect(await renderHtml(AlignmentsView, { results: page.results, state: page.results.state.get(), files: pageFiles() })).toContain('data-testid="alignments-retry"');
  });

  // Review MAIN round 2, L3: a run opened again while the job that makes its text is queued or making (ResultsPanel's
  // `madeJob`: `cancellable`, `waiting`) has no `made` until a subject past the stored outfmt 0 comes into view; the notice
  // says what the job does and carries its Cancel at once.
  it("the notice of a run opened again while its text's job is queued or making says so, with its Cancel", async () => {
    const { results } = setup({ made: madeText(), result: { runId: 'r1', byteLengths: { 0: 1, 6: 1, 7: 1 }, hitCount: 4, failed: [], archiveByteLength: 8 } });
    await results.open('r1');
    await settle();
    expect(results.state.get().made).toBeUndefined();
    const html = (props: { cancellable?: boolean; waiting?: string }) => renderHtml(ResultNotices, { state: results.state.get(), ...props });
    const words = async (props: { cancellable?: boolean; waiting?: string }) => shownText(/data-kind="outfmt0-partial"[^>]*>([\s\S]*?)<\/p>/.exec(await html(props))?.[1] ?? '');
    expect(await words({})).toBe(`${STORED} The description and alignments of subject 3 are made from the run's archive by blast_formatter when they come into view.`);
    expect(await words({ cancellable: true, waiting: 'Waiting for run 2' })).toBe(
      `${STORED} Waiting for run 2 before making the description and alignments of subject 3 from the run's archive (blast_formatter). Cancel`,
    );
    expect(await words({ cancellable: true })).toBe(`${STORED} Making the description and alignments of subject 3 from the run's archive (blast_formatter). Cancel`);
    expect(await html({ cancellable: true })).toMatch(/data-kind="outfmt0-partial"[^>]*>[^]*data-testid="made-cancel"[^>]*>Cancel<\/button>[^]*?<\/p>/);
    expect(await html({})).not.toContain('data-testid="made-cancel"');
  });

  // Review MAIN N2: the job that makes the text is cancelled where its progress is shown (the notice's line, the Alignments'),
  // through the one stop of the outputs made from a run's archive (ResultsPanel: `Coordinator.cancelFormat` of the job);
  // the subjects then say that it was cancelled, in words without a run's id, and Try again makes it again.
  it('a cancelled making: Cancel where it is shown; the subjects say that it was cancelled; Try again makes it again', async () => {
    const { results, holdMade, releaseMade, setMade, madeAsked } = setup({
      made: madeText(),
      result: { runId: 'r1', byteLengths: { 0: 1, 6: 1, 7: 1 }, hitCount: 4, failed: [], archiveByteLength: 8 },
    });
    await results.open('r1');
    await settle();
    holdMade(true);
    results.selectSubject(2);
    await settle();
    // While its job is queued or making (ResultsPanel's `cancellable`), both lines carry its Cancel.
    const noticeHtml = (cancellable: boolean) => renderHtml(ResultNotices, { state: results.state.get(), cancellable });
    const alignmentsHtml = (cancellable: boolean) => renderHtml(AlignmentsView, { results, state: results.state.get(), files: pageFiles(), cancellable });
    expect(await noticeHtml(true)).toMatch(/data-kind="outfmt0-partial"[^>]*>[^]*data-testid="made-cancel"[^>]*>Cancel<\/button>[^]*?<\/p>/);
    expect(await noticeHtml(false)).not.toContain('data-testid="made-cancel"');
    expect(await alignmentsHtml(true)).toMatch(/data-testid="alignments-making"[^>]*>[^]*data-testid="alignments-cancel"[^>]*>Cancel<\/button>[^]*?<\/p>/);
    expect(await alignmentsHtml(false)).not.toContain('data-testid="alignments-cancel"');
    // The cancel rejects the request as a cancel (`RunCancelledError` of the job's id).
    setMade(new RunCancelledError('job-7'));
    holdMade(false);
    releaseMade();
    await settle();
    await settle();
    const CANCELLED = "making blast_formatter's text from the run's archive was cancelled";
    const state = results.state.get();
    expect(state.made).toEqual({ phase: 'failed', reason: CANCELLED, final: false });
    expect(state.subjects.find((subject) => subject.sIdx === 2)).toMatchObject({
      text: 'missing',
      noHeading: `The description and alignments of this subject are not shown: ${CANCELLED}.`,
    });
    expect(state.detail).toMatchObject({ state: 'failed', error: CANCELLED });
    expect(await notice(results)).toBe(`${STORED} The description and alignments of subject 3 are not shown: ${CANCELLED}. Try again`);
    expect(await noticeHtml(false)).toContain('data-testid="made-retry"');
    expect(await noticeHtml(false)).not.toContain('job-7');
    expect(await alignmentsHtml(false)).toContain('data-testid="alignments-retry"');
    expect(await alignmentsHtml(false)).not.toContain('job-7');
    // The headings that the lists ask for make nothing again; the notice's Try again does, and the subject is shown.
    results.requestHeadings([0, 1, 2]);
    await settle();
    expect(madeAsked).toHaveLength(1);
    setMade(madeText());
    results.retryMade();
    await settle();
    await settle();
    expect(madeAsked).toHaveLength(2);
    expect(results.state.get().made).toEqual({ phase: 'ready' });
    expect(await notice(results)).toBe(`${STORED} Subject 3 is shown from the run's archive, formatted by blast_formatter.`);
    // Once made, Try again asks nothing.
    results.retryMade();
    await settle();
    expect(madeAsked).toHaveLength(2);
  });
});

/** "Save session" and "Open session…" of the panel, which these tests do not use. */
const noSession = () => new SessionFile(() => Promise.reject(new Error('not used')));

describe('what a run read otherwise than its record tables (ResultsPanel)', () => {
  // Review 2 of WPUB-DB-READ (2026-12-26): each draw of the panel compared all records of a role up to four times.
  it('is told for each role from one pass over its records', async () => {
    let reads = 0;
    /** Records whose lengths count each time that they are asked for. */
    const counted = (...given: Parameters<typeof recordKeys>) => {
      const keys = recordKeys(...given);
      return {
        ...keys,
        get lengths() {
          reads++;
          return keys.lengths;
        },
      };
    };
    const { query, subject } = snapshot('r1');
    const readRecords = {
      query: counted([{ id: 'q0', length: 500 }, { id: 'q1', length: 499 }]),
      subject: counted([{ id: 's0', length: 500 }, { id: 'S1', length: 500 }, { id: 's2', length: 500 }]),
    };
    const said = {
      query: readDifferenceText(query.records, readRecords.query, 1),
      subject: readDifferenceText(subject.records, readRecords.subject, 1),
    };
    const onePass = reads;
    expect(onePass).toBeGreaterThan(0);
    const { results, runs, view } = setup({ record: { readRecords } });
    await results.open('r1');
    // The chosen HSP's alignment is read by now: a panel measures the page at each change of the results.
    await settle();
    const props = { session: noSession(), coordinator: { state: runs } as unknown as Coordinator, results, files: pageFiles(), marks: NO_MARKS, runs: [view] };
    // Its setup listens to the document.
    vi.stubGlobal('document', new EventTarget());
    const { state, stop } = runSetup<{ readonly readDiffs: typeof said; view: string }>(ResultsPanel, () => props);
    reads = 0;
    // As a draw asks: up to four times for each role, and again when something else of the panel changes.
    for (const tab of ['hits', 'details', 'outputs']) {
      state.view = tab;
      for (let time = 0; time < 4; time++) expect(state.readDiffs).toEqual(said);
    }
    expect(reads).toBe(onePass);
    stop();
    vi.unstubAllGlobals();
    const html = (await renderHtml(ResultsPanel, props)).replaceAll('&quot;', '"');
    for (const role of ['query', 'subject'] as const) {
      expect(said[role]).toBeDefined();
      expect(html).toContain(`data-testid="results-${role}-read-diff">${said[role]}</span>`);
    }
  });
});

describe("the Run select's options (ResultsPanel)", () => {
  it('name each run by its number, its Job Title when it has one, the program and the inputs (B-4)', async () => {
    const { results } = setup();
    const run = (number: number, title: string | undefined, status: RunView['status'] = 'completed'): RunView => ({
      snapshot: { ...snapshot(`r${number}`), number, ...(title === undefined ? {} : { title }) },
      status,
      record: {},
    });
    const runs = [run(1, undefined), run(2, 'Strict E-value 1e-10'), run(3, '   '), run(4, '  Live compare ', 'running')];
    // The panel reads `coordinator.state` (the formats being made) when it is set up: a state without any.
    const coordinator = { state: new Store<AppState>({ runs }) } as unknown as Coordinator;
    const html = await renderHtml(ResultsPanel, { coordinator, results, files: pageFiles(), session: noSession(), runs, marks: NO_MARKS });
    expect(optionText(html, 'run-1-option')).toBe('Run 1 · BLASTN · x.fa vs x.fa');
    expect(optionText(html, 'run-2-option')).toBe('Run 2 · Strict E-value 1e-10 · BLASTN · x.fa vs x.fa');
    expect(optionText(html, 'run-3-option')).toBe('Run 3 · BLASTN · x.fa vs x.fa');
    expect(optionText(html, 'run-4-option')).toBe('Run 4 · Live compare · BLASTN · x.fa vs x.fa (running)');
  });
});

describe('ResultsBrowser', () => {
  it('uses RunRecord.readRecords for query and subject metadata when an assembled input read differently (D17)', async () => {
    const { results } = setup({
      record: {
        readRecords: {
          query: recordKeys([
            { id: 'q0', length: 120 },
            { id: 'q1', length: 180 },
            { id: 'q2', length: 90 },
          ]),
          subject: recordKeys([
            { id: 's0', length: 300 },
            { id: 's1', length: 310 },
            { id: 's2', length: 320 },
          ]),
        },
      },
    });
    await results.open('r1');
    await settle();
    const state = results.state.get();
    expect(state.queries.map((q) => [q.id, q.length])).toEqual([
      ['q0', 120],
      ['q1', 180],
      ['q2', 90],
    ]);
    expect(state.subjects.map((s) => [s.recordId, s.length])).toEqual([
      ['s1', 310],
      ['s0', 300],
      ['s2', 320],
    ]);
  });

  // Each list of the subjects reads their IDs and lengths from the record table's columns, and those of a subject that the table
  // does not hold (a run without its subject's records) from its HSPs: the round's list and each occurrence's.
  it("names and measures a subject by its record, and one past the record table by its HSPs, also in an occurrence's table", async () => {
    const { records: _, ...input } = snapshot('r1').subject;
    void _;
    const subject = { ...input, records: recordKeys([{ id: 'rec-0', length: 900 }, { id: 'rec-1', length: 300 }]) };
    const { results } = setup({ specs: PHI, argv: PHI_ARGV, snapshot: { subject } });
    await results.open('r1');
    results.selectRound(1);
    const listed = (subjects: ReturnType<typeof results.state.get>['subjects']) => subjects.map((s) => [s.sIdx, s.recordId, s.length]);
    const tables = () => {
      const { subjects, occurrences } = results.state.get();
      return [subjects, ...occurrences.map((o) => o.subjects)].map(listed);
    };
    const [s0, s1, s2] = [[0, 'rec-0', 900], [1, 'rec-1', 300], [2, 's2', 500]];
    expect(tables()).toEqual([[s1, s2, s0], [s1, s2], [s2, s0], []]);
    results.setSubjectSort({ key: 'length', descending: true });
    expect(tables()).toEqual([[s0, s2, s1], [s2, s1], [s0, s2], []]);
    // The filter reads the record's own ID, which the rows of outfmt 6 (s1) do not hold, and the row's ID of one past the table.
    results.setFilters({ subjectText: 'REC-1' });
    expect(tables()).toEqual([[s1], [s1], [], []]);
    results.setFilters({ subjectText: 'S2' });
    expect(tables()).toEqual([[s2], [s2], [s2], []]);
    results.setFilters({ subjectText: 'subject_3' });
    expect(tables()).toEqual([[], [], [], []]);
  });

  // Seed 655789719 of the random walk, 2026-12-28: "S" kept every subject of a database search, by a name `Subject_N` that no row shows.
  it("filters a database's subjects by the IDs that their rows show, not by a name made from their numbers", async () => {
    const argv = ['blastn', '-query', 'q.fa', '-db', 'nt'];
    const { results } = setup({ argv, snapshot: { subject: { ...snapshot('r1').subject, records: recordKeys([]) } } });
    await results.open('r1');
    const found = (subjectText: string) => {
      results.setFilters({ subjectText });
      return results.state.get().subjects.map((s) => s.sIdx);
    };
    expect(found('S')).toEqual([1, 0, 2]);
    expect(found('s1')).toEqual([1]);
    for (const text of ['subj', '_1', 'Subject_2']) expect(found(text)).toEqual([]);
    expect(results.state.get().hidden).toEqual({ subjects: 3, hsps: 4 });
  });

  it('filters the records of a subject input by their IDs, and one without an ID by its name Subject_N', async () => {
    const records = recordKeys(['s0', '', 's2'].map((id) => ({ id, length: 500 })));
    const { results } = setup({ snapshot: { subject: { ...snapshot('r1').subject, records } } });
    await results.open('r1');
    const found = (subjectText: string) => {
      results.setFilters({ subjectText });
      return results.state.get().subjects.map((s) => s.sIdx);
    };
    expect(found('s0')).toEqual([0]);
    expect(found('subject_')).toEqual([1]);
    expect(found('Subject_2')).toEqual([1]);
    for (const text of ['Subject_1', 'Subject_3']) expect(found(text)).toEqual([]);
  });

  it('gives no record of a run input for an index that is none of its records', () => {
    const run = { snapshot: snapshot('r1'), record: {} };
    // The Dot Plot and the Graphic Summary ask for -1 while no query is chosen.
    expect([-1, 0, 1, 2, 0.5, Number.NaN].map((index) => runInputRecord(run, 'query', index)?.id)).toEqual([undefined, 'q0', 'q1', undefined, undefined, undefined]);
    const read = { ...run, record: { readRecords: { query: recordKeys([{ id: 'only', length: 7 }]) } } };
    expect([0, 1].map((index) => runInputRecord(read, 'query', index))).toEqual([{ id: 'only', length: 7 }, undefined]);
  });

  it('finds a query by its number where its record has no title', async () => {
    const { records: _, ...input } = snapshot('r1').query;
    void _;
    const query = { ...input, records: recordKeys(['q0', '', 'Query_9'].map((id) => ({ id, length: 500 }))) };
    const { results } = setup({ snapshot: { query } });
    await results.open('r1');
    const found = (queryText: string) => {
      results.setFilters({ queryText });
      return results.state.get().queries.map((q) => [q.qIdx, q.id]);
    };
    expect(found('QUERY_')).toEqual([[1, 'Query_2'], [2, 'Query_9']]);
    expect(found('query_2')).toEqual([[1, 'Query_2']]);
    expect(found('')).toHaveLength(3);
  });

  it('finds queries among those with hits without reading the names of the others', async () => {
    const { results } = setup();
    await results.open('r1');
    await settle();
    const found = (queryText: string, queriesWithHitsOnly: boolean) => {
      results.setFilters({ queryText, queriesWithHitsOnly });
      return results.state.get().queries.map((q) => q.id);
    };
    expect(found('Q', false)).toEqual(['q0', 'q1']);
    const decode = vi.spyOn(TextDecoder.prototype, 'decode');
    try {
      expect(found('Q', true)).toEqual(['q0']);
      expect(found('q1', true)).toEqual([]);
      const read = decode.mock.results.map((result) => String(result.value));
      expect(read.filter((text) => text.includes('q1'))).toEqual([]);
    } finally {
      decode.mockRestore();
    }
  });

  it('opens a run on its first query with hits, its first subject and HSP, and reads the HSP as written', async () => {
    const { results } = setup();
    await results.open('r1');
    await settle();
    const state = results.state.get();
    expect(state.phase).toBe('ready');
    expect(state.queries.map((q) => [q.id, q.subjects, q.hsps])).toEqual([
      ['q0', 3, 4],
      ['q1', 0, 0],
    ]);
    expect(state.subjects.map((s) => [s.sIdx, s.first.sseqid, s.first.bitscore, s.hspCount, s.text])).toEqual([
      [1, 's1', '90', 2, 'stored'],
      [0, 's0', '70', 1, 'stored'],
      [2, 's2', '70', 1, 'making'],
    ]);
    expect(state.hsp).toEqual({ runId: 'r1', qIdx: 0, round: 0, rank: 0 });
    expect(state.hsps.map((h) => [h.id.rank, h.orientation])).toEqual([
      [0, 'forward'],
      [1, 'reverse'],
    ]);
    expect(state.detail).toMatchObject({ state: 'ready', heading: '> s1 subject number 1\nLength=500\n\n' });
    expect(state.detail!.section).toBe(' Score = 90 bits\n\nQuery  1  ACGT  50\n');
    expect(state.detail!.row).toBe('q0\ts1\t99.000\t50\t0\t0\t1\t50\t101\t150\t1e-20\t90\n');
    expect(state.outfmt0Subjects).toBe(2);
    expect(state.atSubjectLimit).toBe(false);
  });

  it('follows an HSP of another subject, and shows a query without hits', async () => {
    const { results } = setup({ made: madeText() });
    await results.open('r1');
    results.selectHsp({ runId: 'r1', qIdx: 0, round: 0, rank: 3 });
    await settle();
    await settle();
    let state = results.state.get();
    expect(state.sIdx).toBe(2);
    expect(state.hsps[0]!.orientation).toBe('unknown');
    expect(state.detail).toMatchObject({ state: 'ready' });
    // Not in the stored outfmt 0: the made text's section (line WPUB's DECISIONS 66, Owner 2026-12-22).
    expect(state.detail!.section).toBe(madeSection([7, 7], [9, 9]));
    results.selectQuery(1);
    state = results.state.get();
    expect(state.queryTotals).toEqual({ subjects: 0, hsps: 0 });
    expect(state.subjects).toEqual([]);
    expect(state.hsp).toBeUndefined();
  });

  it('drops a detail that arrives after the selection moved on', async () => {
    const { results, hold, release } = setup();
    await results.open('r1');
    await settle();
    hold(true);
    results.selectHsp({ runId: 'r1', qIdx: 0, round: 0, rank: 1 });
    results.selectHsp({ runId: 'r1', qIdx: 0, round: 0, rank: 2 });
    // The reads for rank 2 answer first: rank 1's detail arrives last, and is dropped.
    release(true);
    await settle();
    hold(false);
    const { detail, hsp } = results.state.get();
    expect(hsp).toEqual({ runId: 'r1', qIdx: 0, round: 0, rank: 2 });
    expect(detail!.id).toEqual(hsp);
    expect(detail!.section).toBe(' Score = 70 bits\n\nQuery  5  ACGT  45\n');
  });

  it('filters by the E value and bit score that the lists show: 0.0 is 0, 122 is 122 (WA-RS-01)', async () => {
    // NCBI's outfmt 6 writes an E value below 1e-180 as 0.0, one below 0.0009 with two decimals, and a
    // bit score above 99.9 with its fraction cut off (122.6 as 122).
    const specs: readonly Spec[] = [
      { q: 0, s: 0, bits: 400.4, e: 3e-200, coords: [1, 50, 1, 50], text: { e: '0.0', bits: '400' } },
      { q: 0, s: 1, bits: 122.6, e: 2.443e-50, coords: [1, 50, 1, 50], text: { e: '2.44e-50', bits: '122' } },
      { q: 0, s: 2, bits: 40.2, e: 1e-5, coords: [1, 50, 1, 50], text: { e: '1.00e-05', bits: '40.2' } },
    ];
    const { results } = setup({ specs });
    await results.open('r1');
    const shown = () => results.state.get().subjects.map((s) => [s.sIdx, s.first.evalue, s.first.bitscore]);
    results.setFilters({ maxEValue: 0 });
    expect(shown()).toEqual([[0, '0.0', '400']]);
    results.setFilters({ maxEValue: 2.44e-50 });
    expect(shown()).toEqual([
      [0, '0.0', '400'],
      [1, '2.44e-50', '122'],
    ]);
    results.setFilters({ minBitScore: 122 });
    expect(shown()).toEqual([
      [0, '0.0', '400'],
      [1, '2.44e-50', '122'],
    ]);
    // 122.6 is above the bound, the 122 that the list shows is not.
    results.setFilters({ minBitScore: 122.5 });
    expect(shown()).toEqual([[0, '0.0', '400']]);
    results.setFilters({ minBitScore: 400.4 });
    expect(shown()).toEqual([]);
    expect(results.state.get().hidden).toEqual({ subjects: 3, hsps: 3 });
  });

  it('keeps the selected HSP through a filter that shows it, and moves off one that hides it', async () => {
    const { results } = setup();
    await results.open('r1');
    results.selectHsp({ runId: 'r1', qIdx: 0, round: 0, rank: 1 });
    results.setFilters({ maxEValue: 1e-4 });
    expect(results.state.get().hsp).toEqual({ runId: 'r1', qIdx: 0, round: 0, rank: 1 });
    results.setFilters({ maxEValue: 1e-10 });
    expect(results.state.get().hsp).toEqual({ runId: 'r1', qIdx: 0, round: 0, rank: 0 });
    expect(results.state.get().hidden).toEqual({ subjects: 0, hsps: 1 });
    results.setFilters({ minBitScore: 1000 });
    const state = results.state.get();
    expect(state.subjects).toEqual([]);
    expect(state.hsp).toBeUndefined();
    expect(state.hidden).toEqual({ subjects: 3, hsps: 4 });
    results.setFilters({ queriesWithHitsOnly: true });
    expect(results.state.get().queries.map((q) => q.id)).toEqual(['q0']);
  });

  it('moves off a query that a query filter hides, and selects none when no query is listed', async () => {
    const { results } = setup();
    await results.open('r1');
    results.selectQuery(1);
    results.setFilters({ queriesWithHitsOnly: true });
    let state = results.state.get();
    expect(state.queries.map((q) => q.id)).toEqual(['q0']);
    expect(state.qIdx).toBe(0);
    expect(state.hsp).toEqual({ runId: 'r1', qIdx: 0, round: 0, rank: 0 });
    expect(state.queryTotals).toEqual({ subjects: 3, hsps: 4 });

    results.setFilters({ queryText: 'none' });
    state = results.state.get();
    expect(state.queries).toEqual([]);
    expect([state.qIdx, state.sIdx, state.hsp, state.queryTotals]).toEqual([undefined, undefined, undefined, undefined]);
    expect(state.subjects).toEqual([]);

    results.setFilters({ queryText: 'q1' });
    state = results.state.get();
    expect(state.qIdx).toBe(1);
    expect(state.queryTotals).toEqual({ subjects: 0, hsps: 0 });
    results.setFilters({ queryText: 'q' });
    expect(results.state.get().qIdx).toBe(1);
  });

  // line WQA's sweep, D7, 2026-11-19: a run of -parse_deflines names its records by the IDs that its
  // outputs show (the run record's shownIds), in the query list and in the filters.
  it('lists and filters the records of a -parse_deflines run by the IDs that the outputs show', async () => {
    const { results } = setup({ record: { shownIds: { query: recordIds(['AB000001.1', 'AB000002.1']), subject: recordIds(['NP_1.1', 'NP_2.1', 'NP_3.1']) } } });
    await results.open('r1');
    expect(results.state.get().queries.map((q) => q.id)).toEqual(['AB000001.1', 'AB000002.1']);
    results.setFilters({ queryText: 'ab000002' });
    expect(results.state.get().queries.map((q) => q.id)).toEqual(['AB000002.1']);
    results.setFilters({ queryText: 'AB000001', subjectText: 'np_1.1' });
    expect(results.state.get().subjects.map((s) => s.sIdx)).toEqual([0]);
  });

  // Decision D-53-1 (WUX-3 W1 review round 2, Medium-B, 2026-12-16): a subject that the run found as a query is shown as
  // that query in every row; the Engine worker puts the found query's ID into the run's shownIds (ABI v2 §9 *found*), and
  // the app names the subject by it, as the rows do.
  it('names a subject that the run found as a query by the found query\'s ID', async () => {
    const shownIds = { query: recordIds(['KCW91004.1']), subject: recordIds(['kco1', 'KCW91004', 'kcb3']), foundIds: { 1: 'KCW91004.1' } };
    const { results, view } = setup({ record: { shownIds } });
    await results.open('r1');
    expect(recordName('KCW91004', 'subject', 1, view.record.shownIds)).toBe('KCW91004.1');
    results.setFilters({ subjectText: 'kcw91004.1' });
    expect(results.state.get().subjects.map((s) => s.sIdx)).toEqual([1]);
    results.setFilters({ subjectText: 'kcb3' });
    expect(results.state.get().subjects.map((s) => s.sIdx)).toEqual([2]);
  });

  // Decision D-53-2 (WUX-3 W1 review round 3, Low-C, 2026-12-17): every output shows a subject that the run found as a
  // query with the found query's letters (outfmt 6 slen, outfmt 0 Length=: 960 for the record gb|KCW91004| of 360); the
  // run's shownIds keep them (ABI v2 §9 *found*), and the app shows and sorts the subject by them, as the outputs do.
  it("shows a subject that the run found as a query with the found query's letters", async () => {
    const shownIds = {
      query: recordIds(['KCW91004.1', 'q1']),
      subject: recordIds(['kco1', 'KCW91004', 'kcb3']),
      foundIds: { 1: 'KCW91004.1' },
      subjectLengths: { 1: 960 },
    };
    const { results, view } = setup({ record: { shownIds } });
    await results.open('r1');
    const lengths = () => new Map(results.state.get().subjects.map((s) => [s.sIdx, s.length]));
    expect(lengths()).toEqual(new Map([[0, 500], [1, 960], [2, 500]]));
    results.setSubjectSort({ key: 'length', descending: true });
    expect(results.state.get().subjects[0]!.sIdx).toBe(1);
    results.setSubjectSort({ key: 'length', descending: false });
    expect(results.state.get().subjects.at(-1)!.sIdx).toBe(1);
    // The run's header (ResultsPanel's results-subject-length) reads it with the same function.
    expect(subjectLength(500, 1, view.record.shownIds)).toBe(960);
    expect(subjectLength(500, 0, view.record.shownIds)).toBe(500);
    expect(subjectLength(500, 1, { query: recordIds([]), subject: recordIds([]) })).toBe(500);
    expect(subjectLength(500, 1, undefined)).toBe(500);
  });

  it('opens another run without view filters, and keeps them for the same run', async () => {
    const { results, runs, view } = setup();
    runs.set({ runs: [view, { ...view, snapshot: snapshot('r2') }] });
    await results.open('r1');
    results.setFilters({ subjectText: 's0' });
    await results.open('r1');
    expect(results.state.get().filters).toEqual({ subjectText: 's0' });
    expect(results.state.get().subjects.map((s) => s.sIdx)).toEqual([0]);
    await results.open('r2');
    const state = results.state.get();
    expect(state.runId).toBe('r2');
    expect(state.filters).toEqual({});
    expect(state.subjects.map((s) => s.sIdx)).toEqual([1, 0, 2]);
  });

  it("shows NCBI's columns with the strings of the engine, and no HSPs column", async () => {
    const { results } = setup();
    await results.open('r1');
    const html = await renderHtml(SubjectTable, { results, state: results.state.get(), files: pageFiles(), marks: NO_MARKS });
    // The mark first: the subjects of every run have NCBI's check boxes.
    expect([...html.matchAll(/data-col="(\w+)"/g)].map((m) => m[1])).toEqual([
      'mark', 'order', 'description', 'maxscore', 'totalscore', 'querycover', 'evalue', 'pident', 'length', 'sseqid',
    ]);
    expect(html).not.toContain('HSPs');
  });

  it("says in each of its five cells why a subject without a row in NCBI's table has no values", async () => {
    const { results } = setup({
      specs: [
        { q: 0, s: 0, bits: 50, e: 1e-16, coords: [5, 45, 1, 41] },
        { q: 0, s: 1, bits: 95, e: 0, coords: [1, 9, 1, 9], noValues: true },
      ],
    });
    await results.open('r1');
    const html = await renderHtml(SubjectTable, { results, state: results.state.get(), files: pageFiles(), marks: NO_MARKS });
    // The HTML of a row's cell, by its `data-field`: from its opening tag to the next cell.
    const cell = (sIdx: number, field: string) => {
      const row = html.slice(html.indexOf(`data-testid="subject-row-${sIdx}"`));
      const at = row.indexOf(`data-field="${field}"`);
      return row.slice(row.lastIndexOf('<span', at), row.indexOf('role="gridcell"', at));
    };
    const words = "No value: NCBI&#39;s table writes no row for this subject.";
    for (const field of ['maxscore', 'totalscore', 'querycover', 'evalue', 'pident']) {
      // Empty to the eye (the words are visually hidden), with the words as its title.
      expect(cell(1, field), field).toMatch(new RegExp(`^<span [^>]*title="${words}"[^>]*><span class="visually-hidden">${words}</span></span>`));
      expect(cell(0, field), field).not.toContain('No value');
    }
  });

  it("shows Query Cover N/A, as NCBI's tabular qcovs, where the query has no letters", async () => {
    const { results } = setup({
      specs: [
        { q: 0, s: 0, bits: 50, e: 1e-16, coords: [5, 45, 1, 41] },
        { q: 0, s: 1, bits: 95, e: 0, coords: [1, 9, 1, 9], noCover: true },
      ],
    });
    await results.open('r1');
    expect(results.state.get().subjects.find((s) => s.sIdx === 1)!.values?.query_cover).toBeNull();
    const html = await renderHtml(SubjectTable, { results, state: results.state.get(), files: pageFiles(), marks: NO_MARKS });
    const cell = (sIdx: number, field: string) => {
      const row = html.slice(html.indexOf(`data-testid="subject-row-${sIdx}"`));
      const at = row.indexOf(`data-field="${field}"`);
      return row.slice(row.lastIndexOf('<span', at), row.indexOf('role="gridcell"', at));
    };
    // The engine's text with its title, as every other value: not the cells of a subject without a row in NCBI's table.
    expect(cell(1, 'querycover')).toMatch(/^<span [^>]*title="N\/A"[^>]*>N\/A(?:<!---->)?<\/span>/);
    expect(cell(1, 'maxscore')).toMatch(/^<span [^>]*title="95 bits"[^>]*>95 bits(?:<!---->)?<\/span>/);
    expect(cell(0, 'querycover')).toMatch(/^<span [^>]*title="10%"[^>]*>10%(?:<!---->)?<\/span>/);
    expect(html).not.toContain('No value');
  });

  it('spans the positions of the HSPs in the pictures where the query has no letters, else its length', () => {
    const specs: readonly Spec[] = [
      { q: 0, s: 1, round: 1, occurrence: [1, PHI_AT], bits: 116, e: 2e-34, coords: [1, 50, 101, 150] },
      { q: 0, s: 0, round: 1, occurrence: [2, PHI_AT], bits: 5.8, e: 0.25, coords: [230, 200, 51, 81] },
      { q: 0, s: 1, round: 2, bits: 50, e: 1e-16, coords: [5, 380, 1, 41] },
    ];
    const index = buildResultIndex(hspTable(makeRun(specs).records));
    // The arguments that the Graphic Summary and the Dot Plot give: the state's query and round, the last round without one.
    expect([querySpan(index, 0, 1, 0), querySpan(index, 0, 2, 0), querySpan(index, 0, undefined, 0)]).toEqual([230, 380, 380]);
    expect([querySpan(index, 0, 1, 398), querySpan(undefined, 0, 1, 398)]).toEqual([398, 398]);
    // A query without HSPs, no selected query, and results that are not loaded.
    expect([querySpan(index, 1, 1, 0), querySpan(index, undefined, 1, 0), querySpan(undefined, 0, 1, 0)]).toEqual([1, 1, 1]);
  });

  it('keeps the engine order by Query Cover in both directions where the query has no letters', async () => {
    const { results } = setup({
      specs: [
        { q: 0, s: 2, bits: 95, e: 0, coords: [1, 9, 1, 9], noCover: true },
        { q: 0, s: 0, bits: 60, e: 1e-10, coords: [1, 50, 101, 150], noCover: true },
        { q: 0, s: 1, bits: 50, e: 1e-16, coords: [5, 45, 1, 41], noCover: true },
      ],
    });
    await results.open('r1');
    const subjects = () => results.state.get().subjects.map((s) => s.sIdx);
    for (const descending of [false, true]) {
      results.setSubjectSort({ key: 'query_cover', descending });
      expect(subjects(), `${descending}`).toEqual([2, 0, 1]);
    }
  });

  it('sorts the subjects without a row in the table of NCBI last, in both directions', async () => {
    const { results } = setup({
      specs: [
        { q: 0, s: 2, bits: 95, e: 0, coords: [1, 9, 1, 9], noValues: true },
        { q: 0, s: 1, bits: 60, e: 1e-10, coords: [1, 50, 101, 150] },
        { q: 0, s: 0, bits: 50, e: 1e-16, coords: [5, 45, 1, 41] },
      ],
    });
    await results.open('r1');
    const subjects = () => results.state.get().subjects.map((s) => s.sIdx);
    expect(results.state.get().subjects[0]!.values?.text).toBeNull();
    for (const key of ['max_score', 'total_score', 'query_cover', 'e_value', 'percent_identity'] as const) {
      for (const descending of [false, true]) {
        results.setSubjectSort({ key, descending });
        expect(subjects()[2], `${key} ${descending}`).toBe(2);
      }
    }
  });

  it('shows the values of the round and the query that are selected', async () => {
    const { results } = setup({
      specs: [
        { q: 0, s: 0, round: 1, bits: 50, e: 1e-16, coords: [5, 45, 1, 41] },
        { q: 1, s: 0, round: 1, bits: 30, e: 1e-3, coords: [5, 45, 1, 41] },
        { q: 0, s: 0, round: 2, bits: 70, e: 1e-26, coords: [5, 45, 1, 41] },
      ],
    });
    await results.open('r1');
    const maxScore = () => results.state.get().subjects.map((s) => s.values?.text?.max_score);
    expect(maxScore()).toEqual(['70 bits']);
    results.selectRound(1);
    expect(maxScore()).toEqual(['50 bits']);
    results.selectQuery(1);
    expect(maxScore()).toEqual(['30 bits']);
  });

  it('says that a query reached the hit list limit, and a subject the HSP limit', async () => {
    const { results } = setup({ argv: ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-max_target_seqs', '3', '-max_hsps', '2'] });
    await results.open('r1');
    const state = results.state.get();
    expect(state.atSubjectLimit).toBe(true);
    expect(state.subjects.map((s) => s.atHspLimit)).toEqual([true, false, false]);
    const summary = async () => (await renderHtml(AlignmentsView, { results, state: results.state.get(), files: pageFiles() })).includes('data-testid="hsp-limit"');
    expect(await summary()).toBe(true);
    results.selectSubject(0);
    expect(await summary()).toBe(false);
  });

  it('shows why a run has no results, and opens it when it completes', async () => {
    const failed = setup({ status: 'failed' });
    await failed.results.open('r1');
    expect(failed.results.state.get()).toMatchObject({ phase: 'unavailable', message: 'Run 1 failed: boom. It keeps no outputs.' });

    // One full stop at the end of the reason, whatever it ends with (WA-RN-02).
    for (const [error, said] of [
      ['Earlier results are kept.', 'Earlier results are kept.'],
      ['LOSAT engine error: Warning: Sequence contains no data \n', 'LOSAT engine error: Warning: Sequence contains no data.'],
      ['Is it full?', 'Is it full?'],
      ['The file (see the log.)', 'The file (see the log.)'],
      ['', 'no reason was recorded.'],
    ] as const) {
      const run = setup({ status: 'failed', error });
      await run.results.open('r1');
      expect(run.results.state.get().message).toBe(`Run 1 failed: ${said} It keeps no outputs.`);
    }

    // A failed run that made the file of its -logfile keeps it (line RG E1w-3b).
    const logged = setup({ status: 'failed', error: 'LOSAT engine error: The average subject length is too short', record: { runFiles: [{ name: 'run.log', bytes: new Uint8Array([65]) }] } });
    await logged.results.open('r1');
    expect(logged.results.state.get().message).toBe(
      'Run 1 failed: LOSAT engine error: The average subject length is too short. It keeps the file of its -logfile, run.log.',
    );
    // ...and its search strategy file, each under its option (line RG item F1w).
    const both = setup({
      status: 'failed',
      error: 'LOSAT engine error: x',
      record: {
        runFiles: [
          { name: 'out/s.asn', bytes: new Uint8Array(), option: 'export_search_strategy' },
          { name: 'run.log', bytes: new Uint8Array([65]) },
        ],
      },
    });
    await both.results.open('r1');
    expect(both.results.state.get().message).toBe(
      'Run 1 failed: LOSAT engine error: x. It keeps the file of its -export_search_strategy, out/s.asn. It keeps the file of its -logfile, run.log.',
    );
    // A failed run keeps the warnings written before its error (line WQA's sweep, D3, 2026-11-19); white space alone is none.
    const warned = setup({
      status: 'failed',
      error: 'LOSAT engine error: The average subject length is too short',
      record: { diagnostics: 'Warning: [blastn] Subject_1 empty record: Subject sequence contains no data\n' },
    });
    await warned.results.open('r1');
    expect(warned.results.state.get().message).toBe(
      'Run 1 failed: LOSAT engine error: The average subject length is too short. It keeps the warnings written before the error.',
    );
    const blank = setup({ status: 'failed', error: 'boom', record: { diagnostics: '\n' } });
    await blank.results.open('r1');
    expect(blank.results.state.get().message).toBe('Run 1 failed: boom. It keeps no outputs.');

    // A failed run keeps the outputs written before its error (line WQA's sweep, D15, 2026-11-20): said when one holds bytes,
    // with the others' words after it, and not said for an output of no bytes. The outputs that the engine dropped (place
    // `run`) are not the run's.
    const result = (lengths: { 0: number; 6: number; 7: number }, failed: readonly FailedOutput[]) => ({
      runId: 'r1',
      byteLengths: lengths,
      hitCount: 0,
      failed,
    });
    const dropped: readonly FailedOutput[] = [
      { output: 6, error: 'run' },
      { output: 7, error: 'run' },
    ];
    const wrote = setup({ status: 'failed', error: 'boom', result: result({ 0: 282, 6: 0, 7: 0 }, dropped), record: { diagnostics: 'Warning: x\n' } });
    await wrote.results.open('r1');
    expect(wrote.results.state.get().message).toBe('Run 1 failed: boom. It keeps the outputs written before the error. It keeps the warnings written before the error.');
    expect(keptOutputs(wrote.view)).toEqual([0]);
    const empty = setup({ status: 'failed', error: 'boom', result: result({ 0: 0, 6: 0, 7: 0 }, dropped) });
    await empty.results.open('r1');
    expect(empty.results.state.get().message).toBe('Run 1 failed: boom. It keeps no outputs.');
    // The bytes of an output that the engine dropped do not count (they are none, but the rule is the engine's).
    const lost = setup({ status: 'failed', error: 'boom', result: result({ 0: 0, 6: 9, 7: 0 }, dropped) });
    await lost.results.open('r1');
    expect(lost.results.state.get().message).toBe('Run 1 failed: boom. It keeps no outputs.');
    // A completed run keeps every output of its argv.
    expect(keptOutputs({ ...wrote.view, status: 'completed', result: result({ 0: 1, 6: 1, 7: 1 }, []) })).toEqual([0, 6, 7]);

    const running = setup({ status: 'running' });
    await running.results.open('r1');
    expect(running.results.state.get().phase).toBe('unavailable');
    running.runs.set({ runs: [{ ...running.view, status: 'completed' }] });
    await settle();
    await settle();
    expect(running.results.state.get().phase).toBe('ready');
  });

  // The outputs that the run could not write, and where their errors are, are the engine's word (its signal of
  // stream 9, `ResultSetRef.failed`), not a guess from their lengths or the program: outfmt 0 that failed alone in the
  // search of the other formats, or whose search of its own (-num_alignments) failed; outfmt 6 and 7 that failed,
  // which leave the run without HSP records; their errors on stream 3 or in the file of TBLASTX's -logfile, or nowhere
  // (line WQA's sweep, D7, 2026-11-19 and 2026-11-20).
  it('takes the outputs that could not be written, and where their errors are, from the engine', async () => {
    const result = (failed: readonly FailedOutput[], out0 = 0) => ({ runId: 'r1', byteLengths: { 0: out0, 6: 10, 7: 10 }, hitCount: 4, failed });
    const one = ['blastn', '-query', 'q.fa', '-subject', 's.fa'];
    const separate = [...one, '-num_alignments', '3'];
    const failedIn = (error: MessagePlace, ...outputs: readonly (0 | 6 | 7)[]): FailedOutput[] => outputs.map((output) => ({ output, error }));
    const cases: ReadonlyArray<readonly [readonly string[], readonly FailedOutput[], number, MessagePlace | undefined, MessagePlace | undefined]> = [
      [one, failedIn('diagnostics', 0), 0, 'diagnostics', undefined],
      [separate, failedIn('diagnostics', 0), 0, 'diagnostics', undefined],
      [separate, failedIn('logfile', 0), 0, 'logfile', undefined],
      // An empty outfmt 0 that the engine did not name: written, as the engine said.
      [one, [], 0, undefined, undefined],
      [separate, [], 0, undefined, undefined],
      [one, failedIn('diagnostics', 6, 7), 100, undefined, 'diagnostics'],
      [one, failedIn('nowhere', 6, 7), 100, undefined, 'nowhere'],
    ];
    for (const [argv, failed, out0, outfmt0Error, tabularError] of cases) {
      const { results } = setup({ argv, result: result(failed, out0) });
      await results.open('r1');
      const loaded = results.state.get().loaded!;
      expect(loaded.outfmt0Error, JSON.stringify([argv, failed])).toBe(outfmt0Error);
      expect(loaded.tabularError, JSON.stringify([argv, failed])).toBe(tabularError);
    }
    const tabular = setup({ specs: [], result: result(failedIn('logfile', 6, 7), 100) });
    await tabular.results.open('r1');
    expect(noHspReason(tabular.results.state.get())).toBe('no-tabular-output');
    expect(NO_HSP_TEXT['no-tabular-output']).toBe('outfmt 6 and 7 could not be written, so this run has no HSP records.');
    // The words of each place: the run's Warnings, the file of its -logfile under Outputs (by the name of the run's
    // file), or nowhere.
    const run = tabular.results.state.get().loaded!.run;
    const logged = { ...run, record: { ...run.record, runFiles: [{ name: 'run.log', bytes: new Uint8Array(0) }] } };
    expect(placeText('diagnostics', run)).toBe('under Warnings in Run details');
    expect(placeText('logfile', logged)).toBe("in the file of the run's -logfile, run.log, under Outputs");
    expect(placeText('nowhere', run)).toBe("not kept, as the run's -logfile writes its messages nowhere");
    // -num_alignments 0 keeps its own notice: the tabular search fails because of that hit list.
    const zero = setup({
      specs: [],
      argv: ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-num_alignments', '0'],
      result: result(failedIn('diagnostics', 6, 7), 100),
    });
    await zero.results.open('r1');
    expect(noHspReason(zero.results.state.get())).toBe('no-tabular-hits');
  });

  // Where the run's messages went is the engine's word (RunRecord.messages, its signal of stream 10), not a guess from
  // the program or the argv: empty diagnostics mean no warnings where the messages go to them; for TBLASTX with
  // -logfile they are in that file (under Outputs) or nowhere, also when the diagnostics hold lines, and an empty file
  // holds none (line WQA's sweep, D7, 2026-11-20).
  it("takes where the run's messages went from the engine, and says where its warnings are", async () => {
    for (const messages of ['diagnostics', 'logfile', 'nowhere'] as const) {
      const { results } = setup({ record: { messages } });
      await results.open('r1');
      expect(results.state.get().loaded!.messages).toBe(messages);
    }
    const warning = new TextEncoder().encode('Warning: [tblastx] Examining 5 or more matches is recommended\n');
    const { results } = setup({ record: { messages: 'logfile', runFiles: [{ name: 'run.log', bytes: warning }] } });
    await results.open('r1');
    const run = results.state.get().loaded!.run;
    expect(NO_WARNINGS).toBe('The engine wrote no warnings.');
    expect(warningsPlaceText('diagnostics', '', run)).toBe(NO_WARNINGS);
    expect(warningsPlaceText('diagnostics', 'Warning: x\n', run)).toBeUndefined();
    expect(warningsPlaceText('logfile', '', run)).toBe("The run's warnings are in the file of the run's -logfile, run.log, under Outputs.");
    expect(warningsPlaceText('logfile', 'Warning: x\n', run)).toBe("The run's other warnings are in the file of the run's -logfile, run.log, under Outputs.");
    expect(warningsPlaceText('nowhere', '', run)).toBe("The run's warnings are not kept, as the run's -logfile writes its messages nowhere.");
    expect(warningsPlaceText('nowhere', 'Warning: x\n', run)).toBe("The run's other warnings are not kept, as the run's -logfile writes its messages nowhere.");
    // TBLASTX with -logfile run.log on a search without warnings: the file is empty, as the CLI's, and Run details says
    // that the engine wrote none (review 3 L1), or nothing besides the diagnostics where they hold lines.
    const empty = setup({ record: { messages: 'logfile', runFiles: [{ name: 'run.log', bytes: new Uint8Array(0) }] } });
    await empty.results.open('r1');
    const emptyRun = empty.results.state.get().loaded!.run;
    expect(warningsPlaceText('logfile', '', emptyRun)).toBe(NO_WARNINGS);
    expect(warningsPlaceText('logfile', 'Error: x\n', emptyRun)).toBeUndefined();
    // The search strategy file is not the file of -logfile: an empty one beside a log that holds warnings says nothing,
    // and its name is not the log's (line RG item F1w).
    const strategy = { name: 's.asn', bytes: new Uint8Array(0), option: 'export_search_strategy' } as const;
    const withStrategy = setup({ record: { messages: 'logfile', runFiles: [strategy, { name: 'run.log', bytes: warning }] } });
    await withStrategy.results.open('r1');
    const strategyRun = withStrategy.results.state.get().loaded!.run;
    expect(warningsPlaceText('logfile', '', strategyRun)).toBe("The run's warnings are in the file of the run's -logfile, run.log, under Outputs.");
    const strategyOnly = setup({ record: { messages: 'logfile', runFiles: [strategy] } });
    await strategyOnly.results.open('r1');
    expect(warningsPlaceText('logfile', '', strategyOnly.results.state.get().loaded!.run)).toBe(
      "The run's warnings are in the file of the run's -logfile under Outputs.",
    );
    // A -logfile on the file of another option (line WQA D37, DECISIONS 66): the run's one file `L` is shown under
    // Outputs as the option whose bytes it holds, and the words say so, named as Outputs shows it, without saying which
    // messages it still holds (TBLASTX -max_target_seqs 1: the strategy's first write is over the warning; -evalue 0:
    // the error follows the strategy file's emptying). Any spelling of the name that opens `L` is that file.
    const sharedStrategy = { name: 'L', bytes: new TextEncoder().encode('Blast4-request ::= {\n'), option: 'export_search_strategy' } as const;
    const tblastx = ['tblastx', '-query', 'q.fa', '-subject', 's.fa', '-max_target_seqs', '1'];
    for (const spelled of ['L', './L', 'sub/../L', ' L']) {
      const shared = setup({ argv: [...tblastx, '-logfile', spelled, '-export_search_strategy', 'L'], record: { messages: 'logfile', runFiles: [sharedStrategy] } });
      await shared.results.open('r1');
      const sharedRun = shared.results.state.get().loaded!.run;
      expect(warningsPlaceText('logfile', '', sharedRun), spelled).toBe(
        "The run's warnings are sent to the file of the run's -logfile, the same file as its -export_search_strategy, shown under Outputs as -export_search_strategy L.",
      );
      expect(warningsPlaceText('logfile', 'Warning: x\n', sharedRun), spelled).toBe(
        "The run's other warnings are sent to the file of the run's -logfile, the same file as its -export_search_strategy, shown under Outputs as -export_search_strategy L.",
      );
      expect(placeText('logfile', sharedRun), spelled).toBe(
        "sent to the file of the run's -logfile, the same file as its -export_search_strategy, shown under Outputs as -export_search_strategy L",
      );
      expect(placeParts('logfile', sharedRun).filter((part) => part.option === true).map((part) => part.text)).toEqual([
        '-logfile',
        '-export_search_strategy',
        '-export_search_strategy',
      ]);
    }
    // An empty file of the other option is that option's bytes, not an empty log: it does not say that no warning was written.
    const emptied = setup({
      argv: [...tblastx, '-logfile=L', '-export_search_strategy', 'L'],
      record: { messages: 'logfile', runFiles: [{ ...sharedStrategy, bytes: new Uint8Array(0) }] },
    });
    await emptied.results.open('r1');
    expect(warningsPlaceText('logfile', '', emptied.results.state.get().loaded!.run)).toBe(
      "The run's warnings are sent to the file of the run's -logfile, the same file as its -export_search_strategy, shown under Outputs as -export_search_strategy L.",
    );
    // The PSSM file of psiblast -logfile P -out_pssm P is shown as -out_pssm.
    const pssm = setup({
      argv: ['psiblast', '-query', 'q.fa', '-subject', 's.fa', '-logfile', 'P', '-out_pssm', 'P'],
      record: { messages: 'logfile', runFiles: [{ name: 'P', bytes: new Uint8Array(3), option: 'out_pssm' }] },
    });
    await pssm.results.open('r1');
    expect(placeText('logfile', pssm.results.state.get().loaded!.run)).toBe(
      "sent to the file of the run's -logfile, the same file as its -out_pssm, shown under Outputs as -out_pssm P",
    );
    // A -logfile whose name has its own file, or no file under Outputs, keeps its words.
    const own = setup({ argv: [...tblastx, '-logfile', 'run.log', '-export_search_strategy', 's.asn'], record: { messages: 'logfile', runFiles: [strategy, { name: 'run.log', bytes: warning }] } });
    await own.results.open('r1');
    expect(warningsPlaceText('logfile', '', own.results.state.get().loaded!.run)).toBe("The run's warnings are in the file of the run's -logfile, run.log, under Outputs.");
    const other = setup({ argv: [...tblastx, '-logfile', 'run.log', '-export_search_strategy', 's.asn'], record: { messages: 'logfile', runFiles: [strategy] } });
    await other.results.open('r1');
    expect(warningsPlaceText('logfile', '', other.results.state.get().loaded!.run)).toBe("The run's warnings are in the file of the run's -logfile under Outputs.");
    // Files that are not kept say nothing of what they held.
    const unkept = setup({ record: { messages: 'logfile' } });
    await unkept.results.open('r1');
    expect(warningsPlaceText('logfile', '', unkept.results.state.get().loaded!.run)).toBe("The run's warnings are in the file of the run's -logfile under Outputs.");
    // The page shows the option name unbroken (`option-name`): a narrow screen broke "-logfile" after its hyphen.
    for (const place of ['logfile', 'nowhere'] as const) {
      expect(placeParts(place, run).filter((part) => part.option === true).map((part) => part.text)).toEqual(['-logfile']);
      expect(warningsPlaceParts(place, '', run)!.filter((part) => part.option === true).map((part) => part.text)).toEqual(['-logfile']);
    }
    expect(placeParts('diagnostics', run).some((part) => part.option === true)).toBe(false);
    // A completed run whose record does not say where its messages went is not read as one without warnings.
    const unsaid = setup();
    const record: RunRecord = Object.fromEntries(Object.entries(unsaid.view.record).filter(([key]) => key !== 'messages'));
    unsaid.runs.set({ runs: [{ ...unsaid.view, record }] });
    await unsaid.results.open('r1');
    expect(unsaid.results.state.get().phase).toBe('failed');
  });

  // A dry run (-dryrun; line RG E1w-3b) completes without a search: its notice says so in place of "no hits".
  it('says that a completed dry run searched nothing', async () => {
    const { results } = setup({ specs: [], snapshot: { dryRun: true } });
    await results.open('r1');
    expect(results.state.get().phase).toBe('ready');
    expect(noHspReason(results.state.get())).toBe('dry-run');
    expect(NO_HSP_TEXT['dry-run']).toBe('This run was a dry run (-dryrun): LOSAT read the arguments and the settings and ran no search.');
    const searched = setup({ specs: [] });
    await searched.results.open('r1');
    expect(noHspReason(searched.results.state.get())).toBe('no-hits');
  });

  // Line WQA's D14, 2026-11-20: a run of a help or version word completes without a search: its notice says so and where
  // the text is, in place of "no hits", also when the argv has -dryrun (the command line prints the text first).
  it("says that a completed run printed the command line's help or version and searched nothing", async () => {
    for (const prints of ['help', 'version'] as const) {
      const { results } = setup({ specs: [], snapshot: { prints, dryRun: true } });
      await results.open('r1');
      expect(results.state.get().phase).toBe('ready');
      expect(noHspReason(results.state.get())).toBe(`printed-${prints}`);
    }
    expect(NO_HSP_TEXT['printed-help']).toBe("This run printed the command line's help and ran no search. The text is in Outputs.");
    expect(NO_HSP_TEXT['printed-version']).toBe("This run printed the command line's version and ran no search. The text is in Outputs.");
  });

  // A run that printed the command line's help or version has no outputs of the fake engine to mark (line WQA's D20, 2026-11-23).
  it('marks the outputs that the fake engine wrote as those of the development build, and no others', () => {
    const run = (options: Parameters<typeof setup>[0]) => setup(options).view;
    expect(developmentBuildNote(run({ record: { runtimePath: 'fake' } }))).toBe('The fake engine wrote these outputs. They are not search results.');
    expect(developmentBuildNote(run({}))).toBeUndefined();
    expect(developmentBuildNote(run({ status: 'failed', record: { runtimePath: 'fake' } }))).toBeUndefined();
    expect(developmentBuildNote(run({ snapshot: { prints: 'help' }, record: { runtimePath: 'fake' } }))).toBeUndefined();
  });

  // WA-FM-07: the command of a run without results is read with the engine's options too.
  it("says which options of the run's mode take a value, for its command, also for a run without results", async () => {
    for (const options of [{ status: 'failed' }, { status: 'completed' }, { unreadable: true }] as const) {
      const { results } = setup(options);
      await results.open('r1');
      await settle();
      const { takesValue } = results.state.get();
      expect(takesValue?.('-max_hsps'), JSON.stringify(options)).toBe(true);
      expect(takesValue?.('-lcase_masking'), JSON.stringify(options)).toBe(false);
    }
  });

  it('reads a run whose results could not be read once, not at each change of the runs', async () => {
    const { results, runs, view, tableReads } = setup({ unreadable: true });
    await results.open('r1');
    expect(results.state.get().phase).toBe('failed');
    expect(results.state.get().message).toContain('The results of run 1 could not be read: ');
    runs.set({ runs: [view, { ...view, snapshot: snapshot('r2'), status: 'running' }] });
    await settle();
    expect(tableReads()).toBe(1);
    expect(results.state.get().phase).toBe('failed');
  });

  it('reads the headings of a run opened while those of the run before were being read', async () => {
    const { results, runs, view, hold, release } = setup();
    runs.set({ runs: [view, { ...view, snapshot: snapshot('r2') }] });
    await results.open('r1');
    await settle();
    hold(true);
    results.requestHeadings([0, 1]);
    hold(false);
    await results.open('r2');
    await settle();
    results.requestHeadings([1]);
    await settle();
    release();
    await settle();
    const state = results.state.get();
    expect(state.runId).toBe('r2');
    expect([...state.headings]).toEqual([[1, '> s1 subject number 1\nLength=500\n\n']]);
  });

  it('sorts subjects by the values that the list shows: the first HSP and the HSP count before the filters', async () => {
    const { results } = setup({
      specs: [
        { q: 0, s: 1, bits: 60, e: 1e-10, coords: [1, 50, 101, 150] },
        { q: 0, s: 1, bits: 40, e: 1e-20, coords: [60, 80, 300, 280] },
        { q: 0, s: 0, bits: 50, e: 1e-16, coords: [5, 45, 1, 41] },
      ],
    });
    await results.open('r1');
    // The filter hides the first HSP of s1 and keeps its second.
    results.setFilters({ maxEValue: 1e-15 });
    const shown = () => results.state.get().subjects.map((s) => [s.sIdx, s.values?.text?.max_score, s.values?.text?.total_score, s.values?.text?.e_value, s.hspCount, s.rows.length]);
    results.setSubjectSort({ key: 'e_value', descending: false });
    expect(shown()).toEqual([
      [0, '50 bits', '50 bits', '1e-16 E', 1, 1],
      [1, '60 bits', '100 bits', '1e-10 E', 2, 1],
    ]);
    results.setSubjectSort({ key: 'max_score', descending: true });
    expect(shown().map(([sIdx]) => sIdx)).toEqual([1, 0]);
    results.setSubjectSort({ key: 'total_score', descending: false });
    expect(shown().map(([sIdx]) => sIdx)).toEqual([0, 1]);
  });

  it("lists the selected subject's Ranges in the engine's order, numbered among all its HSPs, as the filters show them", async () => {
    const { results } = setup({
      specs: [
        { q: 0, s: 1, bits: 60, e: 1e-10, coords: [1, 50, 101, 150] },
        { q: 0, s: 0, bits: 50, e: 1e-16, coords: [5, 45, 1, 41] },
        { q: 0, s: 1, bits: 40, e: 1e-20, coords: [60, 80, 300, 280] },
      ],
    });
    await results.open('r1');
    const ranges = () => results.state.get().ranges.map((r) => [r.id.rank, r.n, r.from, r.to, r.text]);
    expect(results.state.get().sIdx).toBe(1);
    expect(ranges()).toEqual([
      [0, 1, 101, 150, 'stored'],
      [2, 2, 280, 300, 'stored'],
    ]);
    // The HSP table's order does not change the Ranges' or replace subjects/ranges references.
    const subjectsBefore = results.state.get().subjects;
    const rangesBefore = results.state.get().ranges;
    results.setHspSort({ key: 'bitScore', descending: false });
    expect(results.state.get().subjects).toBe(subjectsBefore);
    expect(results.state.get().ranges).toBe(rangesBefore);
    expect(results.state.get().hsps.map((h) => h.id.rank)).toEqual([2, 0]);
    expect(ranges()).toEqual([
      [0, 1, 101, 150, 'stored'],
      [2, 2, 280, 300, 'stored'],
    ]);
    // Sorting back to rank ascending restores the engine's order.
    results.setHspSort({ key: 'rank', descending: false });
    expect(results.state.get().hsps.map((h) => h.id.rank)).toEqual([0, 2]);
    // A filter that hides the first HSP keeps the second's number.
    results.setFilters({ maxEValue: 1e-15 });
    expect(ranges()).toEqual([[2, 2, 280, 300, 'stored']]);
    results.selectSubject(0);
    expect(ranges()).toEqual([[1, 1, 1, 41, 'stored']]);
    results.setFilters({ minBitScore: 1000 });
    expect(results.state.get().ranges).toEqual([]);
  });

  it("reads a section of outfmt 0 once per run, the made text's for an HSP that the stored one does not show, and again after a failed read", async () => {
    const { results, runs, view, rangeReads, failRanges } = setup({ made: madeText() });
    runs.set({ runs: [view, { ...view, snapshot: snapshot('r2') }] });
    await results.open('r1');
    await settle();
    // The selected HSP's detail has read its section: the Range reads none.
    const reads = rangeReads();
    expect(await results.readSection({ runId: 'r1', qIdx: 0, round: 0, rank: 0 })).toBe(' Score = 90 bits\n\nQuery  1  ACGT  50\n');
    expect(rangeReads()).toBe(reads);
    const secondHsp = { runId: 'r1', qIdx: 0, round: 0, rank: 1 };
    for (let i = 0; i < 2; i++) {
      expect(await results.readSection(secondHsp)).toBe(' Score = 40 bits\n\nQuery  60  ACGT  80\n');
    }
    expect(rangeReads()).toBe(reads + 1);
    expect(await results.readSection({ runId: 'r1', qIdx: 0, round: 0, rank: 3 })).toBe(madeSection([7, 7], [9, 9]));
    expect(await results.readSection({ runId: 'r2', qIdx: 0, round: 0, rank: 1 })).toBeUndefined();
    expect(rangeReads()).toBe(reads + 1);
    // Another run reads its own sections.
    await results.open('r2');
    await settle();
    const before = rangeReads();
    failRanges(true);
    await expect(results.readSection({ runId: 'r2', qIdx: 0, round: 0, rank: 2 })).rejects.toThrow('the stored output is gone');
    failRanges(false);
    expect(await results.readSection({ runId: 'r2', qIdx: 0, round: 0, rank: 2 })).toBe(' Score = 70 bits\n\nQuery  5  ACGT  45\n');
    expect(rangeReads()).toBe(before + 2);
  });

  it("reads a subject's heading once per run for the selected HSP's detail and the lists, and finds HSPs by rank", async () => {
    const { results, rangeReads } = setup();
    await results.open('r1');
    await settle();
    // The detail of the first HSP read its subject's heading and its section.
    expect(rangeReads()).toBe(2);
    results.requestHeadings([1]);
    await settle();
    expect([...results.state.get().headings]).toEqual([[1, '> s1 subject number 1\nLength=500\n\n']]);
    expect(rangeReads()).toBe(2);
    // Another HSP of the subject reads only its section.
    results.selectHsp({ runId: 'r1', qIdx: 0, round: 0, rank: 1 });
    await settle();
    expect(results.state.get().detail).toMatchObject({ state: 'ready', heading: '> s1 subject number 1\nLength=500\n\n' });
    expect(rangeReads()).toBe(3);
    // An HSP of another subject: its query's rank finds its row.
    results.selectHsp({ runId: 'r1', qIdx: 0, round: 0, rank: 2 });
    await settle();
    expect(results.state.get()).toMatchObject({ sIdx: 0, detail: { state: 'ready', heading: '> s0 subject number 0\nLength=500\n\n' } });
    // A rank that the query does not have selects nothing.
    results.selectHsp({ runId: 'r1', qIdx: 0, round: 0, rank: 9 });
    results.selectHsp({ runId: 'r1', qIdx: 1, round: 0, rank: 0 });
    expect(results.state.get().hsp).toEqual({ runId: 'r1', qIdx: 0, round: 0, rank: 2 });
  });

  it('separates multi-round PSI-BLAST HSPs by round, defaults to the last round, and switches rounds cleanly', async () => {
    const multiRoundSpecs: readonly Spec[] = [
      // Round 1: s0 is top hit (e=1.35e-19), s1 is second (e=2.76e-18)
      { q: 0, s: 0, round: 1, bits: 63.9, e: 1.35e-19, coords: [1, 30, 1, 30], text: { e: '1.35e-19', bits: '63.9' }, out0: { section: ' Score = 63.9 bits (R1 s0)\n' } },
      { q: 0, s: 1, round: 1, bits: 60.5, e: 2.76e-18, coords: [1, 30, 1, 30], text: { e: '2.76e-18', bits: '60.5' }, out0: { section: ' Score = 60.5 bits (R1 s1)\n' } },
      // Round 2: s1 becomes top hit (e=5.59e-18), s0 is second (e=8.24e-18)
      { q: 0, s: 1, round: 2, bits: 59.7, e: 5.59e-18, coords: [1, 30, 1, 30], text: { e: '5.59e-18', bits: '59.7' }, out0: { section: ' Score = 59.7 bits (R2 s1)\n' } },
      { q: 0, s: 0, round: 2, bits: 59.3, e: 8.24e-18, coords: [1, 30, 1, 30], text: { e: '8.24e-18', bits: '59.3' }, out0: { section: ' Score = 59.3 bits (R2 s0)\n' } },
    ];
    const index = buildResultIndex(hspTable(makeRun(multiRoundSpecs).records));
    const q0 = index.queries.get(0)!;
    expect(q0.rounds.map((r) => [r.round, r.subjects.map((s) => s.sIdx), r.hspCount])).toEqual([
      [1, [0, 1], 2],
      [2, [1, 0], 2],
    ]);
    expect(q0.subjects.map((s) => s.sIdx)).toEqual([1, 0]);
    expect(q0.hspCount).toBe(2);

    const expectRound = (
      round: number,
      subjects: [number, number, string][],
      section: string,
    ) => {
      const state = results.state.get();
      expect(state.round).toBe(round);
      expect(state.queryTotals).toEqual({ subjects: 2, hsps: 2 });
      expect(state.subjects.map((s) => [s.sIdx, s.hspCount, s.first.evalue])).toEqual(subjects);
      expect(state.hsp).toEqual({ runId: 'r1', qIdx: 0, round, rank: 0 });
      expect(state.detail?.section).toBe(section);
    };

    const { results } = setup({ specs: multiRoundSpecs, argv: ['psiblast', '-query', 'q.fa', '-subject', 's.fa', '-num_iterations', '2'] });
    await results.open('r1');
    await settle();
    expect(results.state.get().rounds).toEqual([1, 2]);
    expectRound(2, [[1, 1, '5.59e-18'], [0, 1, '8.24e-18']], ' Score = 59.7 bits (R2 s1)\n');

    results.selectRound(1);
    await settle();
    expectRound(1, [[0, 1, '1.35e-19'], [1, 1, '2.76e-18']], ' Score = 63.9 bits (R1 s0)\n');
    expect(await Promise.all([
      results.readSection({ runId: 'r1', qIdx: 0, round: 2, rank: 0 }),
      results.readSection({ runId: 'r1', qIdx: 0, round: 1, rank: 0 }),
    ])).toEqual([' Score = 59.7 bits (R2 s1)\n', ' Score = 63.9 bits (R1 s0)\n']);
  });

  describe('outfmt 0 of a run made with -html', () => {
    // NCBI's HTML: a report link and an anchor in the heading, a font tag on a masked row, and the title
    // encoded with &quot; &amp; &lt; &gt; only.
    const HEADING = '><a title="Show report for s1" href="https://www.ncbi.nlm.nih.gov/protein/s1?a=1&b=2" >s1</a><a name=s1></a> subject &lt;one&gt; &amp;lt; &quot;q&quot;\nLength=500\n\n';
    const SECTION = ' Score = 90 bits\n\nQuery  1  <font color="#000000">acgt</font>  50\n';
    const specs: readonly Spec[] = [{ q: 0, s: 1, bits: 90, e: 1e-20, coords: [1, 50, 101, 150], out0: { heading: HEADING, section: SECTION } }];
    const PLAIN_HEADING = '>s1 subject <one> &lt; "q"\nLength=500\n\n';

    it('shows the text that the HTML displays in the detail, the lists and the Range read, and keeps the stored bytes', async () => {
      const { results } = setup({ specs, argv: ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-html'] });
      await results.open('r1');
      // The first range read of such a run also waits for the `import()` of the module that reads its HTML (domain/outfmt0-html.ts).
      await expect.poll(() => results.state.get().detail?.state, { timeout: 10_000 }).toBe('ready');
      const state = results.state.get();
      expect(state.detail).toMatchObject({ state: 'ready', heading: PLAIN_HEADING });
      expect(state.detail!.section).toBe(' Score = 90 bits\n\nQuery  1  acgt  50\n');
      // The subject list's title and the readers of the Alignments: one decoding for all of them.
      expect(headingTitle(state.detail!.heading!)).toBe('s1 subject <one> &lt; "q"');
      expect(await results.readSection({ runId: 'r1', qIdx: 0, round: 0, rank: 0 })).toBe(' Score = 90 bits\n\nQuery  1  acgt  50\n');
      results.requestHeadings([1]);
      await expect.poll(() => results.state.get().headings.get(1)).toBe(PLAIN_HEADING);
    });

    it('shows a run without -html as written, a plain title with a literal &lt; included', async () => {
      const plain: readonly Spec[] = [
        { q: 0, s: 1, bits: 90, e: 1e-20, coords: [1, 50, 101, 150], out0: { heading: '> s1 a &lt;b&gt; <i>\nLength=500\n\n', section: ' Score = 90 bits\n\nQuery  1  <b>  50\n' } },
      ];
      const { results } = setup({ specs: plain });
      await results.open('r1');
      await settle();
      const state = results.state.get();
      expect(state.detail).toMatchObject({ heading: '> s1 a &lt;b&gt; <i>\nLength=500\n\n' });
      expect(state.detail!.section).toBe(' Score = 90 bits\n\nQuery  1  <b>  50\n');
    });
  });

  // WUX-3 design §5.3 (review r5 L-r5-2): the label's task is the run's, resolved once when it was queued
  // (`RunSnapshot.task`), as in the names of its files; describe at load time gives none.
  it("names the task of a run: the one its snapshot keeps (the argv's, else the engine's default when it was queued)", async () => {
    const byDefault = setup({ snapshot: { task: 'megablast' } });
    await byDefault.results.open('r1');
    expect(byDefault.results.state.get().loaded!.task).toBe('megablast');
    const given = setup({ argv: ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-task', 'blastn'], snapshot: { task: 'blastn' } });
    await given.results.open('r1');
    expect(given.results.state.get().loaded!.task).toBe('blastn');
    // A run queued while the engine could not describe its program has no task, in its names and its label alike,
    // whatever the engine's description says now.
    const none = setup();
    await none.results.open('r1');
    expect(none.results.state.get().loaded!.task).toBeUndefined();
  });

  it('reads the command of a tool run with the options that the engine describes, and asks again when it could not', async () => {
    const argv = ['windowmasker', '-mk_counts', '-in', 'genome.fa', '-unit', '5', '-sformat', 'obinary', '-out', 'c.counts'];
    const description = await new FakeEngine().describeTool('windowmasker');
    const toolRun: ToolRunView = {
      snapshot: {
        kind: 'tool',
        runId: 't1',
        number: 1,
        tool: 'windowmasker',
        stage: 'mk_counts',
        argv,
        directory: [{ name: 'genome.fa', size: 100, origin: { kind: 'pasted' } }],
        queuedAt: 0,
      },
      status: 'completed',
      record: { runtimePath: 'serial', exitStatus: 0 },
    };
    const runs = new Store<AppState>({ runs: [toolRun] });
    const data: ResultsDeps['data'] = {
      readHitTable: async () => hspTable([]),
      readSubjectTable: async () => subjectTable(new Uint8Array()),
      readOutput: async () => new Uint8Array(),
      readOutputRange: async () => new Uint8Array(),
      readDiagnostics: async () => '',
      readToolOutputRange: async () => new Uint8Array(),
    };

    let describeCalls = 0;
    const results = new ResultsBrowser({
      data,
      alignments: () => Promise.reject(new Error('no made text in this test')),
      describe: async () => DESCRIPTION,
      describeTool: async () => {
        describeCalls++;
        if (describeCalls === 1) throw new Error('engine busy');
        return description;
      },
      runs,
    });

    // The engine could not describe the tool: the options of every tool only, and the answer is not kept.
    await results.open('t1');
    await settle();
    expect(results.state.get().phase).toBe('ready');
    expect(results.state.get().takesValue?.('-logfile')).toBe(true);
    expect(results.state.get().takesValue?.('-unit')).toBe(false);

    // Opening the run again asks the engine again.
    await results.open('t1');
    await settle();
    expect(describeCalls).toBe(2);
    expect(results.state.get().takesValue?.('-unit')).toBe(true);
    expect(results.state.get().takesValue?.('-mk_counts')).toBe(false);

    const noDescribe = new ResultsBrowser({
      data,
      alignments: () => Promise.reject(new Error('no made text in this test')),
      describe: async () => DESCRIPTION,
      runs,
    });
    await noDescribe.open('t1');
    await settle();
    expect(noDescribe.state.get().takesValue?.('-logfile')).toBe(true);
  });
});

// --- the rows of NCBI's "Descriptions Table (CSV)" (application/sequence-files.ts `describe`) ----

describe('ResultsBrowser: the rows of the CSV file of the Descriptions', () => {
  /** The rows with their descriptions, each as its title or its reason. */
  const read = async ({ rows }: DescriptionsSource) => Promise.all(rows.map(async ({ title, ...row }) => ({ ...row, ...(await title()) })));

  it('are the subjects asked for in their order, with the texts of their cells, and descriptions read though no row in view asked them', async () => {
    const { results, view } = setup({ made: madeText(), specs: SPECS.map((spec) => (spec.s === 0 ? { ...spec, noValues: true } : spec)) });
    await results.open('r1');
    const source = results.descriptions([2, 0, 1]);
    expect(source.run).toEqual({ runId: 'r1', number: view.snapshot.number, program: 'blastn' });
    const text = (s: number) => subjectOf(results, s).values!.text;
    expect(results.state.get().headings.size).toBe(0);
    expect(await read(source)).toEqual([
      { id: 's2', length: subjectOf(results, 2).length, values: text(2), title: 's2 subject two, made' },
      { id: 's0', length: subjectOf(results, 0).length, values: null, title: 's0 subject number 0' },
      { id: 's1', length: subjectOf(results, 1).length, values: { ...text(1)!, max_score: '90 bits', total_score: '130 bits' }, title: 's1 subject number 1' },
    ]);
    expect(() => results.descriptions([7])).toThrow('do not list subject 7');
  });

  it("are those of a PHI-BLAST occurrence's table, with the values of that table", async () => {
    const { results } = setup({ specs: PHI, argv: PHI_ARGV });
    await results.open('r1');
    results.selectRound(1);
    const scores = (occurrence: number) => results.descriptions([2], occurrence).rows.map(({ values }) => values?.max_score);
    expect([scores(1), scores(2)]).toEqual([['3.6 bits'], ['5.8 bits']]);
    expect((await read(results.descriptions([2, 0], 2))).map((row) => 'title' in row && row.title)).toEqual(['s2 subject number 2', 's0 subject number 0']);
    expect(() => results.descriptions([1], 2)).toThrow('do not list subject 1');
  });

  it("say why a description is not shown, as its cell does, where the run's answer is that there is none", async () => {
    const { results, madeAsked } = setup({ made: new NotMadeError('blast_formatter refused') });
    await results.open('r1');
    // The first request has the answer from the tool, the second from the page.
    for (const source of [results.descriptions([2]), results.descriptions([2])]) {
      const [row] = await read(source);
      expect(row).toMatchObject({ missing: 'The description and alignments of this subject are not shown: blast_formatter refused.' });
      expect(subjectOf(results, 2).noHeading).toBe('missing' in row! ? row.missing : undefined);
    }
    expect(madeAsked).toHaveLength(1);

    const unmatched = setup({ made: madeText({ section: madeSection([7, 8], [9, 10]) }) });
    await unmatched.results.open('r1');
    const [none] = await read(unmatched.results.descriptions([2]));
    expect(none).toEqual(expect.objectContaining({ missing: subjectOf(unmatched.results, 2).noHeading }));
  });

  it.each([
    ['a failure of the page', new Error('The Data worker stopped'), 'The Data worker stopped'],
    ['a cancel of its job', new RunCancelledError('format-1'), "making blast_formatter's text from the run's archive was cancelled"],
  ])('reject where the made text ended in %s, and ask it again at the next request', async (_name, error, reason) => {
    const { results, madeAsked, setMade } = setup({ made: error });
    await results.open('r1');
    await expect(results.descriptions([2]).rows[0]!.title()).rejects.toThrow(reason);
    setMade(madeText());
    expect(await read(results.descriptions([2, 1]))).toMatchObject([{ title: 's2 subject two, made' }, { title: 's1 subject number 1' }]);
    expect(madeAsked).toHaveLength(2);
  });

  it("leave a cell's description empty also where another query's list shows that subject's", async () => {
    // Query 1's outfmt 0 holds subject 2; the made text, which query 0 needs for it, does not match the records.
    const both = SPECS.concat({ q: 1, s: 2, bits: 50, e: 1e-10, coords: [1, 10, 1, 10] });
    const { results } = setup({ specs: both, made: madeText({ section: madeSection([7, 8], [9, 10]) }) });
    await results.open('r1');
    results.selectQuery(1);
    results.requestHeadings([2]);
    await settle();
    expect(await results.descriptions([2]).rows[0]!.title()).toEqual({ title: 's2 subject number 2' });
    expect(results.state.get().headings.get(2)).toContain('s2 subject number 2');
    results.selectQuery(0);
    const [cell] = await read(results.descriptions([2]));
    expect(subjectOf(results, 2).noHeading).toContain('not shown');
    expect(cell).toMatchObject({ missing: subjectOf(results, 2).noHeading });
  });

  it("are empty where outfmt 0 holds an empty heading, which is not taken for another query's of the subject", async () => {
    const empty = SPECS.map((spec) => (spec.q === 0 && spec.s === 0 ? { ...spec, out0: { ...spec.out0, heading: '' } } : spec));
    const { results } = setup({ specs: empty.concat({ q: 1, s: 0, bits: 50, e: 1e-10, coords: [1, 10, 1, 10] }) });
    await results.open('r1');
    expect(await results.descriptions([0]).rows[0]!.title()).toEqual({ title: '' });
    results.selectQuery(1);
    expect(await results.descriptions([0]).rows[0]!.title()).toEqual({ title: 's0 subject number 0' });
  });

  it('are read from the occurrence that outfmt 0 shows, where it was cut from the one before', async () => {
    const cut = PHI.map((spec) => (spec.s === 0 || (spec.s === 2 && spec.occurrence![0] === 1) ? { ...spec, shown: false } : spec));
    const { results, madeAsked } = setup({ specs: cut, argv: PHI_ARGV, result: PHI_RESULT });
    await results.open('r1');
    results.selectRound(1);
    expect(await read(results.descriptions([2], 1))).toMatchObject([{ title: 's2 subject number 2' }]);
    // One that it shows in none has the archive's reason, which is known before anything is asked.
    expect(await read(results.descriptions([0], 2))).toMatchObject([{ missing: expect.stringContaining(PHI_WHY) as string }]);
    expect(madeAsked).toEqual([]);
  });

  it('reject where a stored description cannot be read, and read it at the next request', async () => {
    const { results, failRanges } = setup();
    await results.open('r1');
    failRanges(true);
    await expect(results.descriptions([0]).rows[0]!.title()).rejects.toThrow('the stored output is gone');
    failRanges(false);
    expect(await results.descriptions([0]).rows[0]!.title()).toEqual({ title: 's0 subject number 0' });
  });

  it('are read on while another list or another run is shown, and give that run none of their descriptions', async () => {
    const { results, runs, view, holdMade, releaseMade } = setup({ made: madeText() });
    runs.set({ runs: [view, { ...view, snapshot: snapshot('r2') }, { ...view, snapshot: snapshot('r3') }] });
    await results.open('r1');
    const source = results.descriptions([1, 2]);
    results.selectQuery(1);
    results.setSubjectSort({ key: 'e_value', descending: true });
    expect(await read(source)).toMatchObject([{ title: 's1 subject number 1' }, { title: 's2 subject two, made' }]);

    // Left before the made text is asked, and while it is made: the file goes on.
    await results.open('r1');
    const [asked, unasked] = [results.descriptions([2]), results.descriptions([1, 2, 0])];
    holdMade(true);
    const making = asked.rows[0]!.title();
    await results.open('r2');
    holdMade(false);
    releaseMade();
    expect(await making).toEqual({ title: 's2 subject two, made' });
    expect(results.state.get().made).toBeUndefined();
    expect(await read(unasked)).toMatchObject([{ title: 's1 subject number 1' }, { title: 's2 subject two, made' }, { title: 's0 subject number 0' }]);

    // What the file of the run that was left reads is not taken for the shown run's.
    await results.open('r1');
    const left = results.descriptions([0]).rows[0]!;
    await results.open('r3');
    expect(await left.title()).toEqual({ title: 's0 subject number 0' });
    expect(await results.descriptions([0]).rows[0]!.title()).toEqual({ title: 's0 SUBJECT NUMBER 0' });
  });

});

// --- NCBI's "Download" of hit sequences as FASTA (SubjectTable, AlignmentsView) ---------------

/** A file of NCBI's "Download" written for one subject (ui/fasta-files.ts). */
const SAVED: SequencesSummary = { fileName: 'run-1.sequences.fa', hsps: 2, sequences: 1, bytes: 520, notWritten: [], clipped: [] };
const LOCAL_DATABASE: DatabaseSnapshot = { name: 'nt_small', kind: 'nucleotide', fileCount: 8, totalBytes: 4096, files: [], taxdb: false, sqlite: false };

/** The FASTA files of the page as SubjectTable and AlignmentsView are given them: none written now, and `asked` the last one asked. */
function pageFiles(asked?: AskedFile): FastaFiles {
  return {
    state: shallowRef<SequenceFilesState>({}),
    asked: shallowRef(asked),
    flanks: shallowRef({ left: '100', right: '100' }),
    phase: computed(() => undefined),
    extract: () => {},
    describe: () => {},
    cancel: () => {},
    problem: () => undefined,
  };
}

/** The band of the shown subject in the Alignments: Previous, Next, and what follows them up to the subject's heading or summary. */
function alignmentsBand(html: string): string {
  const start = html.indexOf('alignments-nav');
  expect(start, 'expected the band of the shown subject').toBeGreaterThan(0);
  return html.slice(start, html.indexOf('data-testid="alignments-summary"', start));
}

describe("NCBI's Download of hit sequences as FASTA (the Descriptions and the Alignments)", () => {
  it('is in the band of the shown subject in the Alignments, after Previous and Next, for a search of a FASTA file', async () => {
    const { results } = setup();
    await results.open('r1');
    const band = alignmentsBand(await renderHtml(AlignmentsView, { results, state: results.state.get(), files: pageFiles() }));
    const buttons = [...band.matchAll(/<button\b[^>]*data-testid="([\w-]+)"[^>]*>\s*([^<]*?)\s*</g)].map((m) => [m[1], m[2]]);
    expect(buttons).toEqual([
      ['alignments-prev-subject', 'Previous'],
      ['alignments-next-subject', 'Next'],
      ['alignments-download', 'Download'],
    ]);
    // As the Descriptions' button: a closed list that it controls.
    const tag = /<button\b[^>]*data-testid="alignments-download"[^>]*>/.exec(band)![0];
    expect(tag).toContain('aria-expanded="false"');
    expect(tag).toMatch(/aria-controls="[^"]+"/);
    expect(tag).not.toContain('aria-disabled');
  });

  it('shows in the Alignments the file asked there for the shown subject, not one asked in the Descriptions or for another subject', async () => {
    const { results } = setup();
    await results.open('r1');
    const state = results.state.get();
    const shown = state.sIdx!;
    const other = state.subjects.find((subject) => subject.sIdx !== shown)!.sIdx;
    const band = async (place: string) =>
      alignmentsBand(await renderHtml(AlignmentsView, { results, state, files: pageFiles({ place, result: { ok: true, summary: SAVED } }) }));
    expect(await band(subjectPlace(state, shown))).toContain('<p data-testid="fasta-saved">Saved run-1.sequences.fa: 1\u00a0sequence, 520\u00a0bytes</p>');
    expect(await band(subjectList(state))).not.toContain('fasta-saved');
    expect(await band(subjectPlace(state, other))).not.toContain('fasta-saved');
  });

  it('has the controls in the Alignments and in the Descriptions for a search of a FASTA file and of a database (-db) alike', async () => {
    const shownControls = async (snapshot: Partial<RunSnapshot>) => {
      const { results } = setup({ snapshot });
      await results.open('r1');
      const state = results.state.get();
      const html = [
        await renderHtml(AlignmentsView, { results, state, files: pageFiles() }),
        await renderHtml(SubjectTable, { results, state, files: pageFiles(), marks: NO_MARKS }),
      ].join('');
      return [...html.matchAll(/data-testid="(alignments-download|subject-download|subject-mark-all|subject-marked|subject-mark-\d+)"|data-col="(mark)"|class="(fasta-status)"/g)].map((m) => m[1] ?? m[2] ?? m[3]);
    };
    const controls = [
      'alignments-download',
      'fasta-status',
      'subject-mark-all',
      'subject-marked',
      'subject-download',
      'fasta-status',
      'mark',
      'subject-mark-1',
      'subject-mark-0',
      'subject-mark-2',
    ];
    expect(await shownControls({})).toEqual(controls);
    expect(await shownControls({ database: LOCAL_DATABASE, argv: ['blastn', '-query', 'q.fa', '-db', 'nt_small'] })).toEqual(controls);
  });

  it("has the table's own file above the Descriptions alone, for the marked subjects in the order that the table is sorted in", async () => {
    const { results } = setup();
    await results.open('r1');
    /** What each Download of a component is given. */
    const given = async (component: Component, props: Record<string, unknown>) => {
      const found: { descriptions: unknown; sIdxs: unknown }[] = [];
      const app = createSSRApp(component, { results, state: results.state.get(), files: pageFiles(), ...props });
      app.mixin({
        created(this: ComponentPublicInstance) {
          if (this.$.type !== (FastaDownload as Component)) return;
          const { descriptions, sIdxs } = this.$props as { descriptions: unknown; sIdxs: unknown };
          found.push({ descriptions, sIdxs });
        },
      });
      await renderToString(app);
      return found;
    };
    const table = () => given(SubjectTable, { marks: { list: subjectList(results.state.get()), sIdxs: new Map([[0, new Set([1, 2])]]) } });
    expect(await table()).toEqual([{ descriptions: true, sIdxs: [1, 2] }]);
    results.setSubjectSort({ key: 'order', descending: true });
    expect(await table()).toEqual([{ descriptions: true, sIdxs: [2, 1] }]);
    expect(await given(AlignmentsView, {})).toEqual([{ descriptions: false, sIdxs: [results.state.get().sIdx] }]);
  });

  it('asks the file of the shown subject in the Alignments and of the marked subjects in the Descriptions in one way: every HSP of each, as NCBI names its files', async () => {
    vi.stubGlobal('document', { addEventListener: () => {}, removeEventListener: () => {} });
    try {
      const { results, view } = setup();
      await results.open('r1');
      const state = results.state.get();
      const asked: { readonly place: string; readonly options: ExtractOptions }[] = [];
      const files: FastaFiles = { ...pageFiles(), extract: (place, options) => void asked.push({ place, options }) };
      const choose = (place: string, sIdxs: readonly number[], item: FastaFileItem) => {
        const { state: download, stop } = runSetup<{ choose(name: string, region: ExtractionRegion): void }>(FastaDownload, () => ({ results, state, files, place, sIdxs, testid: 'download' }));
        download.choose(item.name, item.region);
        stop();
        return asked.at(-1);
      };
      const [complete, aligned] = FASTA_FILES as [FastaFileItem, FastaFileItem];
      const prefix = exportPrefix(view.snapshot);
      // The shown subject has two HSPs: both are in its file, as in the file of the Descriptions where it is marked.
      expect(results.hspIdsOfSubjects([1])).toHaveLength(2);
      expect(choose(subjectPlace(state, 1), [1], complete)).toEqual({
        place: subjectPlace(state, 1),
        options: { sources: results.hitSources(results.hspIdsOfSubjects([1])), region: { kind: 'whole' }, fileName: `${prefix}.sequences.fa` },
      });
      expect(choose(subjectPlace(state, 1), [1], aligned)).toEqual({
        place: subjectPlace(state, 1),
        options: { sources: results.hitSources(results.hspIdsOfSubjects([1])), region: { kind: 'hit' }, fileName: `${prefix}.aligned.fa` },
      });
      expect(choose(subjectList(state), [1, 0], aligned)).toEqual({
        place: subjectList(state),
        options: { sources: results.hitSources(results.hspIdsOfSubjects([1, 0])), region: { kind: 'hit' }, fileName: `${prefix}.aligned.fa` },
      });
    } finally {
      vi.unstubAllGlobals();
    }
  });

  it("marks and takes the subjects of each PHI-BLAST occurrence's table apart, with the occurrence's HSPs alone", async () => {
    // The table measures its columns (useColumnWidths) once mounted: Node has no ResizeObserver, frames or fonts.
    vi.stubGlobal('ResizeObserver', class { observe() {} disconnect() {} });
    vi.stubGlobal('requestAnimationFrame', () => 0);
    vi.stubGlobal('cancelAnimationFrame', () => {});
    vi.stubGlobal('document', { addEventListener() {}, removeEventListener() {}, fonts: { addEventListener() {}, removeEventListener() {} } });
    try {
      const { results } = setup({ specs: PHI, argv: PHI_ARGV });
      await results.open('r1');
      results.selectRound(1);
      const state = results.state.get();
      // Subject 2 has an HSP in each of the first two occurrences: the round's file has both, a table's file its own.
      // The ranks count over the round.
      const hsps = (occurrence?: number) => results.hitSources(results.hspIdsOfSubjects([2], occurrence)).map(({ id, coordinates }) => [id.rank, coordinates.s_start]);
      expect([hsps(), hsps(1), hsps(2), hsps(3)]).toEqual([[[1, 11], [2, 51]], [[1, 11]], [[2, 51]], []]);

      const marks = shallowRef<SubjectMarks>(NO_MARKS);
      interface Table { markedSIdxs: readonly number[]; place: string; allMarked: boolean; markAll(on: boolean): Promise<void>; mark(sIdxs: readonly number[], on: boolean): void }
      const tables = state.occurrences.map((occurrence) =>
        runSetup<Table>(SubjectTable, () => ({ results, state, files: pageFiles(), occurrence, marks: marks.value, 'onUpdate:marks': (next: SubjectMarks) => (marks.value = next) })),
      );
      const marked = () => tables.map(({ state: table }) => table.markedSIdxs);
      await tables[0]!.state.markAll(true);
      expect([marked(), tables.map(({ state: table }) => table.allMarked)]).toEqual([[[1, 2], [], []], [true, false, false]]);
      tables[1]!.state.mark([2], true);
      await nextTick();
      expect(marked()).toEqual([[1, 2], [2], []]);
      await tables[0]!.state.markAll(false);
      expect(marked()).toEqual([[], [2], []]);
      // Each table shows the file asked of it, and not another's.
      expect(tables.map(({ state: table }) => table.place)).toEqual(['r1/0/1/occurrence 1', 'r1/0/1/occurrence 2', 'r1/0/1/occurrence 3']);
      for (const { stop } of tables) stop();
    } finally {
      vi.unstubAllGlobals();
    }
  });

  it('takes a subject past the stored outfmt 0 without its made text, and shows its HSP, selected from another subject, with that text', async () => {
    const { results, madeAsked } = setup({ made: madeText() });
    await results.open('r1');
    await settle();
    expect(subjectOf(results, 2).text).toBe('making');
    // What the file takes is the HSP table's: no text was made for it.
    expect(results.hitSources(results.hspIdsOfSubjects([2]))).toMatchObject([{ id: S2_RANK, subject: { position: 2, id: 's2' }, coordinates: { s_start: 9, s_end: 9 } }]);
    expect(madeAsked).toEqual([]);

    results.selectSubject(1);
    await settle();
    expect(results.state.get()).toMatchObject({ sIdx: 1, hsp: { rank: 0 } });
    results.selectHsp(S2_RANK);
    await settle();
    await settle();
    expect(madeAsked).toEqual([['r1', 3]]);
    expect(results.state.get()).toMatchObject({
      sIdx: 2,
      hsp: S2_RANK,
      made: { phase: 'ready' },
      detail: { state: 'ready', id: S2_RANK, heading: madeHeading('> s2 subject two, made'), section: madeSection([7, 7], [9, 9]) },
    });
    expect(results.state.get().ranges.map((range) => [range.id, range.text])).toEqual([[S2_RANK, 'made']]);
  });

  it('closes its list while a file is written, and when another subject is shown; without subjects it does not open', async () => {
    vi.stubGlobal('document', { addEventListener: () => {}, removeEventListener: () => {} });
    try {
      const { results } = setup();
      await results.open('r1');
      const state = results.state.get();
      const files = pageFiles();
      const place = ref(subjectPlace(state, 1));
      const sIdxs = ref<readonly number[]>([1]);
      const { state: download, stop } = runSetup<{ open: boolean; downloadable: boolean }>(FastaDownload, () => ({
        results,
        state,
        files,
        place: place.value,
        sIdxs: sIdxs.value,
        testid: 'download',
      }));
      expect(download.downloadable).toBe(true);
      download.open = true;
      (files.state as ShallowRef<SequenceFilesState>).value = { busy: 'sequences' };
      await nextTick();
      expect([download.open, download.downloadable]).toEqual([false, false]);
      (files.state as ShallowRef<SequenceFilesState>).value = {};
      download.open = true;
      place.value = subjectPlace(state, 0);
      sIdxs.value = [0];
      await nextTick();
      expect([download.open, download.downloadable]).toEqual([false, true]);
      sIdxs.value = [];
      await nextTick();
      expect(download.downloadable).toBe(false);
      stop();
    } finally {
      vi.unstubAllGlobals();
    }
  });

  it("puts its list in the box that `listIn` gives, and after its buttons without one: none given, or the box's element gone (Vue sets a template ref to null when its element unmounts)", async () => {
    const { results } = setup();
    await results.open('r1');
    const state = results.state.get();
    const props = { results, state, files: pageFiles(), place: subjectPlace(state, 1), sIdxs: [1], testid: 'download' };
    // The server renderer draws the list's place after the buttons when the Teleport is disabled, and in the box's
    // buffer when it is not.
    const after = await renderHtml(FastaDownload, props);
    expect(await renderHtml(FastaDownload, { ...props, listIn: undefined })).toBe(after);
    expect(await renderHtml(FastaDownload, { ...props, listIn: null })).toBe(after);
    expect(await renderHtml(FastaDownload, { ...props, listIn: {} })).not.toBe(after);
  });

  it("marks subjects in the Descriptions' order, counts those that the table lists, and selects all of them", async () => {
    // The table measures its columns (useColumnWidths) once mounted: Node has no ResizeObserver, frames or fonts.
    vi.stubGlobal('ResizeObserver', class { observe() {} disconnect() {} });
    vi.stubGlobal('requestAnimationFrame', () => 0);
    vi.stubGlobal('cancelAnimationFrame', () => {});
    vi.stubGlobal('document', { addEventListener() {}, removeEventListener() {}, fonts: { addEventListener() {}, removeEventListener() {} } });
    try {
      const { results } = setup();
      await results.open('r1');
      const shown = shallowRef(results.state.get());
      const marks = shallowRef<SubjectMarks>(NO_MARKS);
      const { state: table, stop } = runSetup<{
        markedSIdxs: readonly number[];
        markedText: string;
        allMarked: boolean;
        mark(sIdxs: readonly number[], on: boolean): void;
        markAll(on: boolean): Promise<void>;
      }>(SubjectTable, () => ({ results, state: shown.value, files: pageFiles(), marks: marks.value, 'onUpdate:marks': (next: SubjectMarks) => (marks.value = next) }));
      expect([table.markedSIdxs, table.markedText, table.allMarked]).toEqual([[], '0 sequences selected', false]);
      // One check box at a time, as a user does: the main view gives the marks back before the next.
      table.mark([0], true);
      await nextTick();
      table.mark([1], true);
      await nextTick();
      // The table's order (subject 1 first), not the order of the marks.
      expect([table.markedSIdxs, table.markedText, table.allMarked]).toEqual([[1, 0], '2 sequences selected', false]);
      expect(marks.value.list).toBe(subjectList(shown.value));
      await table.markAll(true);
      expect([table.markedSIdxs, table.markedText, table.allMarked]).toEqual([[1, 0, 2], '3 sequences selected', true]);
      expect(told.status.value.text).toBe('3 sequences selected');
      // A filter that hides a marked subject takes it out of the count and of the file.
      results.setFilters({ subjectText: 's0' });
      shown.value = results.state.get();
      await nextTick();
      expect([table.markedSIdxs, table.markedText, table.allMarked]).toEqual([[0], '1 sequence selected', true]);
      results.setFilters({});
      shown.value = results.state.get();
      table.mark([2], false);
      await nextTick();
      expect(table.markedSIdxs).toEqual([1, 0]);
      // The marks of another list of subjects (another query or round) are none here.
      marks.value = { list: 'r1/1/0', sIdxs: new Map([[0, new Set([0, 1, 2])]]) };
      await nextTick();
      expect(table.markedSIdxs).toEqual([]);
      await table.markAll(false);
      expect([table.markedSIdxs, marks.value.list]).toEqual([[], subjectList(shown.value)]);
      stop();
    } finally {
      vi.unstubAllGlobals();
    }
  });
});
