// The FASTA files of the Descriptions and the Alignments (application/sequence-files.ts, with the code that writes them,
// application/sequence-writing.ts), and what the results browser gives them (application/results.ts: hitSources,
// hspIdsOfSubjects). Runs, HSP records and letters are made here; `read` is a fake that answers a batch of intervals of any
// runs, inputs and databases, as the reading of the runs' inputs does; it stands in for the `openRunResidues` that the
// writing opens for each file (residues.test.ts tests that one).
import { describe, expect, it, vi } from 'vitest';
import { recordIds, recordKeys, withFoundSubjects, type ProgramId, type ShownIds } from 'losat/domain';
import { UnavailableError, type HspRecord } from 'losat/ports';
import type { AppState, RunView } from '../../src/application/coordinator';
import type { ResidueSources, RunResidues } from '../../src/application/residues';
import { ResultsBrowser, type HspId } from '../../src/application/results';
import { PROGRESS_MS, SequenceFiles, type ExtractOptions, type HitSource, type SequenceFilesDeps } from '../../src/application/sequence-files';
import { FASTA_MIME } from '../../src/application/sequence-writing';
import { Store } from '../../src/application/store';
import type { ReadResidues, ResidueRequest } from '../../src/domain/extraction';
import { hspTable } from '../../src/domain/hsp-table';
import type { DatabaseSnapshot, RunStatus } from '../../src/domain/run';
import { subjectTable } from '../../src/domain/subject-values';
import { memoryDownloader, type SavedFile } from './support/memory-downloader';

const encoder = new TextEncoder();
const decoder = new TextDecoder();

// --- runs and their HSPs -----------------------------------------------------------------------------------------

type Records = ReadonlyArray<readonly [id: string, length: number]>;

interface HspSpec {
  readonly q: number;
  readonly s: number;
  /** q_start, q_end, s_start, s_end */
  readonly coords: readonly [number, number, number, number];
  readonly round?: number;
  readonly frames?: readonly [number | null, number | null];
}

interface RunSpec {
  readonly runId: string;
  readonly number: number;
  readonly status?: RunStatus;
  readonly program?: ProgramId;
  readonly queries?: Records;
  readonly subjects?: Records;
  readonly shownIds?: ShownIds;
  /** The records that the engine read, where they are not `queries` and `subjects` (`RunRecord.readRecords`). */
  readonly readRecords?: { readonly query?: Records; readonly subject?: Records };
  /** The run searches this database, whose subjects are `subjects` by their OIDs. */
  readonly database?: string;
  readonly queryFile?: '-in_pssm' | '-in_msa';
  readonly hsps?: readonly HspSpec[];
}

/** What a run shows that read these IDs and found these subjects as queries, as the Engine worker makes it. */
const foundAs = (query: readonly string[], subject: readonly string[], ...found: ReadonlyArray<readonly [index: number, id: string, length: number]>): ShownIds =>
  withFoundSubjects({ query: recordIds(query), subject: recordIds(subject) }, found.map(([index, shownId, length]) => ({ index, shownId, length })));

const QUERIES: Records = [
  ['q0', 300],
  ['q1', 200],
];
const SUBJECTS: Records = [
  ['s0', 100],
  ['', 50],
  ['s2', 400],
];
const HSPS: readonly HspSpec[] = [
  { q: 0, s: 2, coords: [1, 60, 301, 360] },
  { q: 0, s: 2, coords: [70, 100, 120, 90] },
  { q: 0, s: 0, coords: [5, 45, 1, 41] },
  { q: 0, s: 1, coords: [7, 7, 9, 9] },
  { q: 1, s: 0, coords: [10, 30, 80, 100] },
];

function runView(spec: RunSpec): RunView {
  const keys = (records: Records) => recordKeys(records.map(([id, length]) => ({ id, length })));
  const input = (name: string, records: Records) => ({
    name,
    bytes: new Uint8Array(),
    sha256: `sha-${spec.runId}-${name}`,
    revisionIds: [],
    records: keys(records),
  });
  const { query, subject } = spec.readRecords ?? {};
  const program = spec.program ?? 'blastn';
  return {
    snapshot: {
      runId: spec.runId,
      number: spec.number,
      program,
      argv: [program],
      query: input('q.fa', spec.queryFile === undefined ? (spec.queries ?? QUERIES) : []),
      ...(spec.queryFile === undefined ? {} : { queryFile: { flag: spec.queryFile, name: 'p.asn', size: 1, sha256: '' } }),
      subject: input('s.fa', spec.database === undefined ? (spec.subjects ?? SUBJECTS) : []),
      ...(spec.database === undefined ? {} : { database: { name: spec.database, kind: 'nucleotide', fileCount: 3, totalBytes: 9, files: [], taxdb: false, sqlite: false } satisfies DatabaseSnapshot }),
      requestedThreads: 1,
      queuedAt: 0,
    },
    status: spec.status ?? 'completed',
    record: {
      messages: 'diagnostics',
      ...(spec.shownIds === undefined ? {} : { shownIds: spec.shownIds }),
      ...(spec.readRecords === undefined
        ? {}
        : { readRecords: { ...(query === undefined ? {} : { query: keys(query) }), ...(subject === undefined ? {} : { subject: keys(subject) }) } }),
    },
  };
}

/** The HSP records and the outfmt 6 text of a run; ranks count the specs of a query and round, in order. */
function outputs(spec: RunSpec): { readonly records: readonly HspRecord[]; readonly out6: Uint8Array } {
  const queries = spec.queries ?? QUERIES;
  const subjects = spec.subjects ?? SUBJECTS;
  let out6 = '';
  const ranks = new Map<string, number>();
  const records = (spec.hsps ?? HSPS).map((hsp, index): HspRecord => {
    const [q_start, q_end, s_start, s_end] = hsp.coords;
    const from = out6.length;
    const [sseqid, subjectLength] = subjects[hsp.s]!;
    out6 += `${[queries[hsp.q]![0], sseqid || `Subject_${hsp.s + 1}`, '99.000', 50, 0, 0, q_start, q_end, s_start, s_end, '1e-10', '50'].join('\t')}\n`;
    const list = `${hsp.q}/${hsp.round ?? 0}`;
    const rank = ranks.get(list) ?? 0;
    ranks.set(list, rank + 1);
    return {
      index,
      q_idx: hsp.q,
      s_idx: hsp.s,
      rank,
      ...(hsp.round === undefined ? {} : { round: hsp.round }),
      raw_score: 1,
      bit_score: 50,
      e_value: 1e-10,
      q_start,
      q_end,
      s_start,
      s_end,
      query_frame: hsp.frames?.[0] ?? null,
      subject_frame: hsp.frames?.[1] ?? null,
      query_length: queries[hsp.q]![1],
      subject_length: subjectLength,
      query_aligned: null,
      subject_aligned: null,
      out6: [from, out6.length],
      out0: null,
      out0_subject: null,
    } as HspRecord;
  });
  return { records, out6: encoder.encode(out6) };
}

/** Letters that tell the run, the source and the record apart. */
function letters({ runId, source, position, length }: Pick<ResidueRequest, 'runId' | 'source' | 'position' | 'length'>): string {
  const seed = [...`${runId}/${source}/${position}`].reduce((sum, c) => (sum * 31 + c.charCodeAt(0)) % 9973, 7);
  const out = new Uint8Array(length);
  for (let i = 0; i < length; i++) out[i] = 'ACGT'.charCodeAt((i * 7 + seed + (((i % 8191) * (i % 8191)) >> 3)) % 4);
  return decoder.decode(out);
}
const cut = (request: Parameters<typeof letters>[0], from: number, to: number): string => letters(request).slice(from - 1, to);

/** Sources whose reading for one file is `open`: `openRunResidues` below gives it, with the file's signal. */
const standIn = (open: (signal: AbortSignal) => RunResidues): ResidueSources => ({ open }) as unknown as ResidueSources;
vi.mock('../../src/application/residues', async (original) => ({
  ...(await original<typeof import('../../src/application/residues')>()),
  openRunResidues: (sources: { open: (signal: AbortSignal) => RunResidues }, signal: AbortSignal) => sources.open(signal),
}));

function setup(specs: readonly RunSpec[] = [{ runId: 'r1', number: 1 }], limits: Partial<SequenceFilesDeps> & { readonly titles?: Readonly<Record<string, string>> } = {}) {
  const runs = new Store<AppState>({ runs: specs.map(runView) });
  const made = new Map(specs.map((spec) => [spec.runId, outputs(spec)]));
  const saved: SavedFile[] = [];
  const reads: Array<readonly ResidueRequest[]> = [];
  /** What the reading of the letters throws, once set: an Error with the message, or the error given. */
  const fail: { letters?: string | Error } = {};
  const read: ReadResidues = async function* (requests, onTitle) {
    reads.push(requests);
    for (const [k, request] of requests.entries()) {
      onTitle?.(k, encoder.encode(limits.titles?.[request.id] ?? ''));
      const text = letters(request);
      for (const { from, to } of request.intervals) yield encoder.encode(text.slice(from - 1, to));
      if (fail.letters !== undefined) throw typeof fail.letters === 'string' ? new Error(fail.letters) : fail.letters;
    }
  };
  /** The signal of each file's reading, and of each that was closed. */
  const signals: AbortSignal[] = [];
  const closed: AbortSignal[] = [];
  const deps: SequenceFilesDeps = {
    runs,
    residues: standIn((signal) => {
      signals.push(signal);
      return { read, close: () => void closed.push(signal) };
    }),
    downloader: memoryDownloader((file) => saved.push(file)),
    // Every count is told, but where a test is about the time between two.
    progressMs: 0,
    ...limits,
  };
  const files = new SequenceFiles(deps);
  const open = async (runId: string): Promise<ResultsBrowser> => {
    const results = new ResultsBrowser({
      data: {
        readHitTable: async (id) => hspTable(made.get(id)!.records),
        readSubjectTable: async () => subjectTable(new Uint8Array()),
        readOutput: async (id, format) => (format === 6 ? made.get(id)!.out6.slice() : new Uint8Array()),
        readOutputRange: async () => new Uint8Array(),
        readDiagnostics: async () => '',
        readToolOutputRange: async () => new Uint8Array(),
      },
      alignments: () => Promise.reject(new Error('no made text in this test')),
      describe: async (program) => ({ program, formats: [0, 6, 7], parameters: [], outfmts: [], fields: [], delimiter: false }),
      runs,
    });
    await results.open(runId);
    if (results.state.get().phase !== 'ready') throw new Error(`run ${runId} did not open: ${results.state.get().message}`);
    return results;
  };
  /** The HSPs of a run, in the order of their records. */
  const sources = async (runId: string): Promise<readonly HitSource[]> => {
    const ids = made.get(runId)!.records.map((hsp): HspId => ({ runId, qIdx: hsp.q_idx, round: hsp.round ?? 0, rank: hsp.rank }));
    return (await open(runId)).hitSources(ids);
  };
  const textOf = (i = saved.length - 1): string => decoder.decode(saved[i]!.bytes);
  return { runs, files, deps, saved, reads, fail, signals, closed, open, sources, textOf };
}

const headers = (text: string) => text.split('\n').filter((line) => line.startsWith('>'));
/** A sequence of a file: its header and its letters, 80 a line. */
const fasta = (header: string, sequence: string): string => `>${header}\n${sequence.match(/.{1,80}/g)!.join('\n')}\n`;
/** The file of the aligned sequences, as the Descriptions ask for it. */
const aligned = (sources: readonly HitSource[]): ExtractOptions => ({ sources, region: { kind: 'hit' }, fileName: 'run1.aligned.fa' });

// --- the results browser's part -------------------------------------------------------------------------------------

describe('what the results give the files', () => {
  it('gives the subject of an HSP as the results show it, and its coordinates as written', async () => {
    const { open } = setup([{ runId: 'r1', number: 4 }]);
    const results = await open('r1');
    const [first, untitled] = results.hitSources([
      { runId: 'r1', qIdx: 0, round: 0, rank: 1 },
      { runId: 'r1', qIdx: 0, round: 0, rank: 3 },
    ]);
    expect(first).toEqual({
      id: { runId: 'r1', qIdx: 0, round: 0, rank: 1 },
      run: { runId: 'r1', number: 4, program: 'blastn' },
      subject: { position: 2, id: 's2', length: 400, unit: 'nt' },
      coordinates: { s_start: 120, s_end: 90 },
    });
    expect(untitled!.subject).toEqual({ position: 1, id: 'Subject_2', length: 50, unit: 'nt' });
    expect(() => results.hitSources([{ runId: 'r1', qIdx: 0, round: 0, rank: 9 }])).toThrow('run 4 has no HSP 1.10');
    expect(() => results.hitSources([{ runId: 'r1', qIdx: 0, round: 2, rank: 0 }])).toThrow('run 4 has no HSP 1.1 in round 2');
    expect(() => results.hitSources([{ runId: 'r2', qIdx: 0, round: 0, rank: 0 }])).toThrow('run 4 has no HSP 1.1');
  });

  it('gives a database subject by its OID with the ID and length of the outputs', async () => {
    const { sources } = setup([{ runId: 'd', number: 1, program: 'tblastn', database: 'nt', queryFile: '-in_pssm', hsps: [{ q: 0, s: 2, coords: [1, 10, 31, 60], frames: [null, 1] }] }]);
    expect(await sources('d')).toEqual([
      {
        id: { runId: 'd', qIdx: 0, round: 0, rank: 0 },
        run: { runId: 'd', number: 1, program: 'tblastn', database: true },
        subject: { position: 2, id: 's2', length: 400, unit: 'nt' },
        coordinates: { s_start: 31, s_end: 60 },
      },
    ]);
  });

  it('gives a subject found as a query the ID and length that the results show, and that query', async () => {
    const shownIds = foundAs(['A.1', 'B.1'], ['s0', 'x', 's2'], [0, 'A.1', 300], [2, 'B.1', 999]);
    const { sources } = setup([{ runId: 'f', number: 1, shownIds, hsps: [{ q: 0, s: 0, coords: [1, 9, 250, 258] }, { q: 0, s: 2, coords: [1, 9, 1, 9] }, { q: 0, s: 1, coords: [1, 9, 1, 9] }] }]);
    expect((await sources('f')).map((source) => source.subject)).toEqual([
      { position: 0, id: 'A.1', length: 300, unit: 'nt', foundAs: 0 },
      { position: 2, id: 'B.1', length: 999, unit: 'nt', foundAs: null },
      { position: 1, id: 'x', length: 50, unit: 'nt' },
    ]);
  });

  it('gives the subjects as the engine read them, where it read the records otherwise than the files alone', async () => {
    const { sources } = setup([{
      ...{ runId: 'm', number: 1, queries: [['a', 200], ['b', 100], ['c', 90]], subjects: [['x', 40], ['y', 100]] },
      readRecords: { query: [['a', 300], ['c', 90]], subject: [['x', 45], ['y', 100]] },
      shownIds: foundAs(['a', 'c'], ['x', 'y'], [1, 'c', 90]),
      hsps: [{ q: 1, s: 1, coords: [1, 9, 1, 9] }, { q: 0, s: 0, coords: [250, 258, 1, 9] }],
    }]);
    expect((await sources('m')).map(({ subject }) => [subject.position, subject.id, subject.length, subject.foundAs])).toEqual([
      [1, 'c', 90, 1],
      [0, 'x', 45, undefined],
    ]);
  });

  it('lists every HSP of a subject in the round shown, whatever the filters hide', async () => {
    const { open } = setup([
      { runId: 'r1', number: 1 },
      { runId: 'psi', number: 2, program: 'psiblast', hsps: [1, 1, 2].map((round, i) => ({ q: 0, s: 2, round, coords: [1, 60, 1 + i, 60 + i] })) },
    ]);
    const results = await open('r1');
    const others = results.state.get().subjects.map((subject) => subject.sIdx).reverse();
    expect(others).toEqual([1, 0, 2]);
    results.setFilters({ minBitScore: 1000 });
    expect(results.state.get().subjects).toEqual([]);
    expect(results.hspIdsOfSubjects([2]).map((id) => id.rank)).toEqual([0, 1]);
    expect(results.hspIdsOfSubjects([9])).toEqual([]);
    // Several subjects: in the order given, the HSPs of each in the engine's order; one without HSPs gives none.
    expect(results.hspIdsOfSubjects([...others, 9]).map((id) => id.rank)).toEqual([3, 2, 0, 1]);
    const rounds = await open('psi');
    rounds.selectRound(1);
    expect(rounds.hspIdsOfSubjects([2])).toEqual([{ runId: 'psi', qIdx: 0, round: 1, rank: 0 }, { runId: 'psi', qIdx: 0, round: 1, rank: 1 }]);
    rounds.selectRound(2);
    expect(rounds.hspIdsOfSubjects([2])).toEqual([{ runId: 'psi', qIdx: 0, round: 2, rank: 0 }]);
  });
});

/** Why a subject shown as a query is not written, where its ID and length are those of several queries. */
const AMBIGUOUS = 'The results show the subject as a query of the run, but its ID and length do not tell which query, so its letters cannot be read.';

// --- the files ---------------------------------------------------------------------------------------------------------

describe('the FASTA files of hits', () => {
  it('writes the sequences with their flanks in the order given, from one read of the letters, and tells which a record end cut', async () => {
    const { files, sources, saved, reads, textOf } = setup();
    const [, minus, start, letter, end] = await sources('r1');
    const result = await files.extract({ sources: [end!, minus!, start!, letter!], region: { kind: 'flanked', flanks: { left: 5, right: 10 } }, fileName: 'run1.flanking.fa' });
    const s = (position: number, length: number) => ({ runId: 'r1', source: 'subject' as const, position, length });
    expect(textOf()).toBe(
      fasta('s0:75-100 ', cut(s(0, 100), 75, 100)) +
        fasta('s2:85-130 ', cut(s(2, 400), 85, 130)) +
        fasta('s0:1-51 ', cut(s(0, 100), 1, 51)) +
        fasta('Subject_2:4-19 ', cut(s(1, 50), 4, 19)),
    );
    expect(saved).toHaveLength(1);
    expect(saved[0]).toMatchObject({ name: 'run1.flanking.fa', mime: FASTA_MIME, blocks: 1 });
    expect(reads.map((requests) => requests.map((request) => request.position))).toEqual([[0, 1, 2]]);
    expect(result).toEqual({
      ok: true,
      summary: {
        ...{ fileName: 'run1.flanking.fa', hsps: 4, sequences: 4, bytes: saved[0]!.bytes.length, notWritten: [] },
        clipped: [
          { name: 's0', runNumber: 1, round: 0, hsps: ['2.1'], requested: { from: 75, to: 110 }, actual: { from: 75, to: 100 }, recordLength: 100, unit: 'nt' },
          { name: 's0', runNumber: 1, round: 0, hsps: ['1.3'], requested: { from: -4, to: 51 }, actual: { from: 1, to: 51 }, recordLength: 100, unit: 'nt' },
        ],
      },
    });
    expect(files.state.get()).toEqual({});
  });

  it('writes a whole record once for its HSPs, apart for each run and round, 80 letters a line', async () => {
    const psi: RunSpec = { runId: 'psi', number: 2, program: 'psiblast', hsps: [1, 1, 2].map((round, i) => ({ q: 0, s: 0, round, coords: [1 + i * 10, 9 + i * 10, 11 + i * 20, 19 + i * 20] })) };
    const { files, sources, reads, textOf } = setup([{ runId: 'r1', number: 1 }, psi]);
    const chosen = [...(await sources('r1')).slice(0, 2), ...(await sources('psi'))];
    expect(await files.extract({ sources: chosen, region: { kind: 'whole' }, fileName: 'whole.fa' })).toMatchObject({ summary: { fileName: 'whole.fa', hsps: 5, sequences: 3, clipped: [] } });
    const psiRecord = fasta('s0 ', letters({ runId: 'psi', source: 'subject', position: 0, length: 100 }));
    expect(textOf()).toBe(fasta('s2 ', letters({ runId: 'r1', source: 'subject', position: 2, length: 400 })) + psiRecord + psiRecord);
    // The record of the two rounds is read once.
    expect(reads.flat().map(({ runId, position }) => [runId, position])).toEqual([['psi', 0], ['r1', 2]]);
  });

  it('reads database subjects by OID and a subject found as a query from that query, and lists what cannot be written', async () => {
    const found: RunSpec = {
      ...{ runId: 'f', number: 1, shownIds: foundAs(['A', 'B', 'B'], ['s0', 'x', 's2'], [0, 'A', 300], [2, 'B', 200]) },
      queries: [['A', 300], ['B', 200], ['B', 200]],
      hsps: [{ q: 0, s: 0, coords: [1, 9, 250, 258] }, { q: 0, s: 2, coords: [1, 9, 1, 9] }, { q: 1, s: 2, coords: [1, 9, 1, 9] }],
    };
    const database: RunSpec = { runId: 'd', number: 2, program: 'tblastn', database: 'nt', queryFile: '-in_msa', hsps: [{ q: 0, s: 2, coords: [1, 10, 60, 31], frames: [null, -1] }] };
    const { files, sources, reads, textOf } = setup([found, database]);
    const chosen = [...(await sources('f')), ...(await sources('d'))];
    const notWritten = [{ runNumber: 1, round: 0, hsps: ['1.2', '2.1'], reason: AMBIGUOUS }];
    expect(await files.extract(aligned(chosen))).toMatchObject({ summary: { hsps: 4, sequences: 2, notWritten } });
    expect(textOf()).toBe(
      fasta('A:250-258 ', cut({ runId: 'f', source: 'query', position: 0, length: 300 }, 250, 258)) +
        // The title of a database's record comes with the space before it, and this one has none.
        fasta('s2:31-60', cut({ runId: 'd', source: 'database', position: 2, length: 400 }, 31, 60)),
    );
    expect(reads.map((requests) => requests.map(({ runId, source, position }) => [runId, source, position]))).toEqual([[['d', 'database', 2], ['f', 'query', 0]]]);
  });

  it('lists what cannot be written by run and round, and says the reason of a file with nothing to write once', async () => {
    const twice = (runId: string, number: number): RunSpec => ({
      ...{ runId, number, program: 'psiblast', queries: [['B', 200], ['B', 200]], shownIds: foundAs(['B', 'B'], ['s0', 'x', 's2'], [2, 'B', 200]) },
      hsps: [...[1, 2, 2].map((round, i) => ({ q: 0, s: 2, round, coords: [1, 9, 1 + i, 9 + i] as const })), { q: 1, s: 0, round: 2, coords: [1, 9, 1, 9] }],
    });
    const { files, sources, saved, reads } = setup([twice('p', 1), twice('q', 2)]);
    const all = [...(await sources('p')), ...(await sources('q'))];
    expect(await files.extract(aligned(all.filter((source) => source.subject.position === 2)))).toEqual({ ok: false, message: `The sequences could not be written: ${AMBIGUOUS}` });
    expect([saved, reads]).toEqual([[], []]);
    expect(await files.extract(aligned(all))).toMatchObject({
      summary: {
        ...{ hsps: 8, sequences: 2 },
        notWritten: [
          { runNumber: 1, round: 1, hsps: ['1.1'], reason: AMBIGUOUS },
          { runNumber: 1, round: 2, hsps: ['1.1', '1.2'], reason: AMBIGUOUS },
          { runNumber: 2, round: 1, hsps: ['1.1'], reason: AMBIGUOUS },
          { runNumber: 2, round: 2, hsps: ['1.1', '1.2'], reason: AMBIGUOUS },
        ],
      },
    });
  });

  it('asks for at most the letters of one read at a time, with the same bytes', async () => {
    const whole = setup();
    const some = setup(undefined, { readResidueLimit: 80 });
    for (const { files, sources } of [whole, some]) expect((await files.extract(aligned(await sources('r1')))).ok).toBe(true);
    expect(some.textOf()).toBe(whole.textOf());
    // Two HSPs of s2 (60 + 31 letters), two of s0 (41 + 21), one letter of the subject without an ID.
    expect(whole.reads.map((requests) => requests.map(({ position }) => position))).toEqual([[0, 1, 2]]);
    expect(some.reads.map((requests) => requests.map(({ position }) => position))).toEqual([[2], [0, 1]]);
  });

  it('refuses a file of no HSPs, and one of a run that has not completed or is no longer on the page', async () => {
    const { runs, files, sources, saved, reads } = setup([{ runId: 'r1', number: 1 }, { runId: 'r2', number: 2 }]);
    const all = [...(await sources('r2')), ...(await sources('r1'))];
    expect(await files.extract(aligned([]))).toEqual({ ok: false, message: 'Select one or more sequences.' });
    const completed = runView({ runId: 'r2', number: 2 });
    for (const [status, words] of [
      ['cancelled', 'Run 1 was cancelled. A cancelled run keeps no results.'],
      ['running', 'Run 1 has not finished yet. Its results appear when it completes.'],
      [undefined, 'Run 1 is not on this page.'],
    ] as const) {
      runs.set({ runs: status === undefined ? [completed] : [runView({ runId: 'r1', number: 1, status }), completed] });
      expect(await files.extract(aligned(all))).toEqual({ ok: false, message: `Only the sequences of completed runs can be written. ${words}` });
    }
    expect([saved, reads, files.state.get()]).toEqual([[], [], {}]);
    expect(await files.extract(aligned(all.slice(0, 5)))).toMatchObject({ ok: true, summary: { hsps: 5 } });
  });

  it('says how many of the records it has read, each counted once, and gives the reading back when the file has ended', async () => {
    const { files, sources, signals, closed, fail } = setup(undefined, { readResidueLimit: 80 });
    const all = await sources('r1');
    const shown: unknown[] = [];
    const stop = files.state.subscribe(() => shown.push(files.state.get().progress));
    expect((await files.extract(aligned(all))).ok).toBe(true);
    stop();
    // Five HSPs on three records.
    expect(shown).toEqual([undefined, { read: 0, records: 3 }, { read: 1, records: 3 }, { read: 2, records: 3 }, { read: 3, records: 3 }, undefined]);
    expect(files.state.get()).toEqual({});
    fail.letters = 'the file is gone';
    expect((await files.extract(aligned(all))).ok).toBe(false);
    expect(files.state.get()).toEqual({});
    expect(signals).toHaveLength(2);
    expect(closed).toEqual(signals);
  });

  it('tells how far a file of 5,000 records is at most once in PROGRESS_MS, with the last count: each time, the page draws the list', async () => {
    const count = 5_000;
    let given = 0;
    const { files, sources, textOf } = setup(
      [{ runId: 'r1', number: 1, subjects: Array.from({ length: count }, (_, s) => [`s${s}`, 50] as const), hsps: Array.from({ length: count }, (_, s) => ({ q: 0, s, coords: [1, 40, 1, 40] as const })) }],
      {
        progressMs: PROGRESS_MS,
        residues: standIn(() => ({
          read: async function* (requests) {
            for (const request of requests) {
              // A thousand records take the time of one telling.
              if (++given % 1_000 === 0) vi.advanceTimersByTime(PROGRESS_MS);
              for (const { from, to } of request.intervals) yield encoder.encode(cut(request, from, to));
            }
          },
          close: () => {},
        })),
      },
    );
    const all = await sources('r1');
    const shown: (number | undefined)[] = [];
    files.state.subscribe(() => shown.push(files.state.get().progress?.read));
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    try {
      expect(await files.extract(aligned(all))).toMatchObject({ ok: true, summary: { hsps: count } });
      // The file asked, one count for each PROGRESS_MS, the file ended.
      expect(shown).toEqual([undefined, 0, 999, 1_999, 2_999, 3_999, 4_999, undefined]);
      vi.advanceTimersByTime(10 * PROGRESS_MS);
      expect(shown).toHaveLength(8);
    } finally {
      vi.useRealTimers();
    }
    expect(headers(textOf())).toHaveLength(count);
  });

  it('writes the titles of the records, and a hit on the minus strand in the direction of its record', async () => {
    const { files, sources, textOf } = setup(undefined, { titles: { s2: 'chromosome 2' } });
    const minus = (await sources('r1')).slice(1, 2);
    const record = { runId: 'r1', source: 'subject', position: 2, length: 400 } as const;
    // The HSP is at 120 to 90 of the subject.
    await files.extract(aligned(minus));
    expect(textOf()).toBe(fasta('s2:90-120 chromosome 2', cut(record, 90, 120)));
    await files.extract({ ...aligned(minus), region: { kind: 'flanked', flanks: { left: 20, right: 0 } } });
    expect(textOf()).toBe(fasta('s2:70-120 chromosome 2', cut(record, 70, 120)));
    await files.extract({ ...aligned(minus), region: { kind: 'whole' } });
    expect(textOf()).toBe(fasta('s2 chromosome 2', letters(record)));
  });

  it('is cancelled between two readings: nothing is saved or said, and the next file is written', async () => {
    const { files, sources, saved, reads, signals, closed } = setup(undefined, { readResidueLimit: 80 });
    const all = await sources('r1');
    const stop = files.state.subscribe(() => {
      if (files.state.get().progress?.read === 1) files.cancel();
    });
    expect(await files.extract(aligned(all))).toEqual({ ok: false, cancelled: true, message: 'The sequences were not written: cancelled.' });
    stop();
    expect(reads).toHaveLength(1);
    expect(saved).toEqual([]);
    expect(files.state.get()).toEqual({});
    expect(signals[0]!.aborted).toBe(true);
    expect(closed).toEqual(signals);
    files.cancel();
    expect((await files.extract(aligned(all))).ok).toBe(true);
    expect(saved).toHaveLength(1);
  });

  it('saves nothing when a read fails, and refuses a second file while one is written', async () => {
    const { files, sources, saved, fail } = setup();
    const all = await sources('r1');
    fail.letters = 'the file is gone';
    const first = files.extract(aligned(all));
    // The file is under way from the call, and a second one is refused; `busy` comes with its writing, once its code has loaded.
    expect(files.state.get()).not.toHaveProperty('busy');
    expect(await files.extract(aligned(all))).toEqual({ ok: false, message: 'Another FASTA file is being written. Wait until it ends.' });
    expect(await first).toEqual({ ok: false, message: 'The sequences could not be written: the file is gone' });
    expect(saved).toEqual([]);
    delete fail.letters;
    const busy: unknown[] = [];
    files.state.subscribe(() => busy.push(files.state.get().busy));
    expect((await files.extract(aligned(all))).ok).toBe(true);
    expect([busy[0], busy.at(-1)]).toEqual(['sequences', undefined]);
  });

  it('says that a file failed as a part of LOSAT could not be loaded, for the remedy', async () => {
    const { files, sources, saved, fail } = setup();
    const all = await sources('r1');
    // As the Engine worker's file cannot be loaded for the letters of a database, or the Data worker ended.
    fail.letters = new UnavailableError('LOSAT could not start the part that runs searches');
    const message = 'The sequences could not be written: LOSAT could not start the part that runs searches';
    expect(await files.extract(aligned(all))).toEqual({ ok: false, message, unavailable: true });
    fail.letters = 'the file is gone';
    expect(await files.extract(aligned(all))).toEqual({ ok: false, message: 'The sequences could not be written: the file is gone' });
    expect(saved).toEqual([]);
  });

  // The code that writes the files loads on the first of them (sequence-writing.ts, its own chunk): a load that fails, as
  // when the site was updated and the old chunk is gone, is a file that could not be written, with the remedy.
  it('says that a file failed as the code that writes it could not be loaded, for the remedy', async () => {
    vi.resetModules();
    vi.doMock('../../src/application/sequence-writing', () => {
      throw new Error('Failed to fetch dynamically imported module');
    });
    try {
      const { SequenceFiles: Loading, WRITING_NOT_LOADED } = await import('../../src/application/sequence-files');
      const { deps, sources, saved, reads } = setup();
      const files = new Loading(deps);
      expect(await files.extract(aligned(await sources('r1')))).toEqual({ ok: false, message: `The sequences could not be written: ${WRITING_NOT_LOADED}`, unavailable: true });
      expect([saved, reads, files.state.get()]).toEqual([[], [], {}]);
    } finally {
      vi.doUnmock('../../src/application/sequence-writing');
      vi.resetModules();
    }
  });

  it('writes 150,000 sequences with flanks in few blocks, from one read of each record', async () => {
    const [count, length, flank] = [150_000, 1_000_100, 50];
    const runs = [0, 1, 2].map((i) => ({ runId: `r${i}`, number: i + 1 }));
    /** HSPs of 100 letters on 50 subjects of each of the 3 runs, made without a results browser. */
    const sources = Array.from({ length: count }, (_, i): HitSource => {
      const start = (i * 104_729) % 1_000_000;
      const position = (i * 7919) % 50;
      return {
        id: { runId: `r${i % 3}`, qIdx: i % 11, round: 0, rank: i },
        run: { runId: `r${i % 3}`, number: (i % 3) + 1, program: 'blastn' },
        subject: { position, id: `chr${position}`, length, unit: 'nt' },
        coordinates: { s_start: start + 1, s_end: start + 100 },
      };
    });
    const cutAtAnEnd = sources.filter(({ coordinates: { s_start, s_end } }) => s_start <= flank || s_end + flank > length).length;
    expect(cutAtAnEnd).toBeGreaterThan(0);
    const { files, saved, reads, textOf } = setup(runs);
    const result = await files.extract({ sources, region: { kind: 'flanked', flanks: { left: flank, right: flank } }, fileName: 'many.fa' });
    if (!result.ok) throw new Error(result.message);
    expect(result.summary).toMatchObject({ hsps: count, sequences: count, notWritten: [] });
    expect(result.summary.clipped).toHaveLength(cutAtAnEnd);
    expect(headers(textOf())).toHaveLength(count);
    expect(saved[0]!.blocks).toBeLessThanOrEqual(Math.ceil(saved[0]!.bytes.length / (1 << 20)));
    // Each record is read once, whatever the number of its HSPs.
    const records = reads.flat().map((request) => `${request.runId}/${request.position}`);
    expect(records).toHaveLength(150);
    expect(new Set(records).size).toBe(150);
  }, 60_000);
});
