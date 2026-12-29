// The candidates (application/candidates.ts), their files (application/sequence-files.ts, in the form of the Candidates
// tab) and what the results browser gives them (application/results.ts: candidateSources, hspIdsOfSubjects). Runs, HSP records and letters are made here; `read` is a fake that answers a batch
// of intervals of any runs, roles and databases, as the reading of the runs' inputs does; it stands in for the
// `openRunResidues` that the code writing the files (application/sequence-writing.ts) opens for each file
// (residues.test.ts tests that one).
import { describe, expect, it, vi } from 'vitest';
import { recordIds, recordKeys, withFoundSubjects, type ProgramId, type ShownIds } from 'losat/domain';
import { UnavailableError, type HspRecord } from 'losat/ports';
import { ALIGNMENTS_FILE, candidateKey, Candidates, SEQUENCES_FILE, type CandidateSource } from '../../src/application/candidates';
import type { AppState, RunView } from '../../src/application/coordinator';
import { ResultsBrowser, type HspId } from '../../src/application/results';
import { isToolRun } from '../../src/application/run-kept';
import { PROGRESS_MS, SequenceFiles, sequencesNotWritten, type SequenceFilesDeps } from '../../src/application/sequence-files';
import { FASTA_MIME } from '../../src/application/sequence-writing';
import { Store } from '../../src/application/store';
import type { ReadResidues, ResidueRequest } from '../../src/domain/extraction';
import { hspTable } from '../../src/domain/hsp-table';
import type { DatabaseSnapshot, RunStatus } from '../../src/domain/run';
import { subjectTable } from '../../src/domain/subject-values';
import type { ResidueSources, RunResidues } from '../../src/application/residues';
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
  readonly aligned?: readonly [string, string];
  /** The alignment length of outfmt 6 (50). */
  readonly letters?: number;
}

interface RunSpec {
  readonly runId: string;
  readonly number: number;
  readonly status?: RunStatus;
  readonly program?: ProgramId;
  readonly title?: string;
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
  { q: 0, s: 2, coords: [1, 60, 301, 360], aligned: ['ACGT-A', 'ACGTTA'] },
  { q: 0, s: 2, coords: [70, 100, 120, 90], aligned: ['acg', 'ACG'] },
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
      ...(spec.title === undefined ? {} : { title: spec.title }),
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
    out6 += `${[queries[hsp.q]![0], sseqid || `Subject_${hsp.s + 1}`, '99.000', hsp.letters ?? 50, 0, 0, q_start, q_end, s_start, s_end, '1e-10', '50'].join('\t')}\n`;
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
      query_aligned: hsp.aligned?.[0] ?? null,
      subject_aligned: hsp.aligned?.[1] ?? null,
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
  const hspReads: Array<readonly [runId: string, indices: readonly number[]]> = [];
  /** What the readings throw, once set: an Error with the message, or the error given. */
  const fail: { letters?: string | Error; records: Map<string, string | Error> } = { records: new Map() };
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
  let clock = 5000;
  const deps: SequenceFilesDeps = {
    runs,
    residues: standIn((signal) => {
      signals.push(signal);
      return { read, close: () => void closed.push(signal) };
    }),
    data: {
      readHspRecords: async (runId, indices) => {
        hspReads.push([runId, indices]);
        const failure = fail.records.get(runId);
        if (failure !== undefined) throw typeof failure === 'string' ? new Error(failure) : failure;
        return indices.map((index) => made.get(runId)!.records[index]!);
      },
    },
    downloader: memoryDownloader((file) => saved.push(file)),
    // Every count is told, but where a test is about the time between two.
    progressMs: 0,
    ...limits,
  };
  const files = new SequenceFiles(deps);
  const now = () => clock++;
  const candidates = new Candidates({ runs, files, now });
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
  const sources = async (runId: string): Promise<readonly CandidateSource[]> => {
    const ids = made.get(runId)!.records.map((hsp): HspId => ({ runId, qIdx: hsp.q_idx, round: hsp.round ?? 0, rank: hsp.rank }));
    return (await open(runId)).candidateSources(ids);
  };
  const textOf = (i = saved.length - 1): string => decoder.decode(saved[i]!.bytes);
  return { runs, made, candidates, files, deps, now, saved, reads, hspReads, fail, signals, closed, open, sources, textOf };
}

const keys = (candidates: Candidates) => candidates.state.get().candidates.map((candidate) => candidate.key);
const headers = (text: string) => text.split('\n').filter((line) => line.startsWith('>'));

// --- the results browser's part -------------------------------------------------------------------------------------

describe('what the results give the candidates', () => {
  it('gives the records, the coordinates and the outfmt 6 row of an HSP as the results show them', async () => {
    const { open } = setup([{ runId: 'r1', number: 4, title: 'mito' }]);
    const results = await open('r1');
    const [first, untitled] = results.candidateSources([
      { runId: 'r1', qIdx: 0, round: 0, rank: 1 },
      { runId: 'r1', qIdx: 0, round: 0, rank: 3 },
    ]);
    expect(first).toEqual({
      id: { runId: 'r1', qIdx: 0, round: 0, rank: 1 },
      index: 1,
      alignmentLength: 50,
      run: { runId: 'r1', number: 4, title: 'mito', program: 'blastn' },
      query: { position: 0, id: 'q0', length: 300, unit: 'nt' },
      subject: { position: 2, id: 's2', length: 400, unit: 'nt' },
      coordinates: { q_start: 70, q_end: 100, s_start: 120, s_end: 90, query_frame: null, subject_frame: null },
      row: { qseqid: 'q0', sseqid: 's2', pident: '99.000', length: '50', mismatch: '0', gapopen: '0', qstart: '70', qend: '100', sstart: '120', send: '90', evalue: '1e-10', bitscore: '50' },
    });
    expect(untitled!.subject).toEqual({ position: 1, id: 'Subject_2', length: 50, unit: 'nt' });
    expect(() => results.candidateSources([{ runId: 'r1', qIdx: 0, round: 0, rank: 9 }])).toThrow('run 4 has no HSP 1.10');
    expect(() => results.candidateSources([{ runId: 'r1', qIdx: 0, round: 2, rank: 0 }])).toThrow('run 4 has no HSP 1.1 in round 2');
    expect(() => results.candidateSources([{ runId: 'r2', qIdx: 0, round: 0, rank: 0 }])).toThrow('run 4 has no HSP 1.1');
  });

  it('gives a database subject by its OID with the ID and length of the outputs, and a PSSM query as the outputs name it', async () => {
    const { sources } = setup([{ runId: 'd', number: 1, program: 'tblastn', database: 'nt', queryFile: '-in_pssm', hsps: [{ q: 0, s: 2, coords: [1, 10, 31, 60], frames: [null, 1] }] }]);
    expect((await sources('d'))[0]).toMatchObject({
      run: { program: 'tblastn', database: true, queryFile: '-in_pssm' },
      query: { position: 0, id: 'q0', length: 300, unit: 'aa' },
      subject: { position: 2, id: 's2', length: 400, unit: 'nt' },
      coordinates: { query_frame: null, subject_frame: 1 },
    });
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

  it('gives the records as the engine read them, where it read them otherwise than the files alone', async () => {
    const { sources } = setup([{
      ...{ runId: 'm', number: 1, queries: [['a', 200], ['b', 100], ['c', 90]], subjects: [['x', 40], ['y', 100]] },
      readRecords: { query: [['a', 300], ['c', 90]], subject: [['x', 45], ['y', 100]] },
      shownIds: foundAs(['a', 'c'], ['x', 'y'], [1, 'c', 90]),
      hsps: [{ q: 1, s: 1, coords: [1, 9, 1, 9] }, { q: 0, s: 0, coords: [250, 258, 1, 9] }],
    }]);
    expect((await sources('m')).map(({ query, subject }) => [query.position, query.id, query.length, subject.id, subject.length, subject.foundAs])).toEqual([
      [1, 'c', 90, 'c', 90, 1],
      [0, 'a', 300, 'x', 45, undefined],
    ]);
  });

  it('lists every HSP of a subject in the round shown, whatever the filters hide', async () => {
    const { open } = setup([
      { runId: 'r1', number: 1 },
      { runId: 'psi', number: 2, program: 'psiblast', hsps: [1, 1, 2].map((round, i) => ({ q: 0, s: 2, round, coords: [1, 60, 1 + i, 60 + i] })) },
    ]);
    const results = await open('r1');
    results.setFilters({ minBitScore: 1000 });
    expect(results.state.get().subjects).toEqual([]);
    expect(results.hspIdsOfSubjects([2]).map((id) => id.rank)).toEqual([0, 1]);
    expect(results.hspIdsOfSubjects([9])).toEqual([]);
    // Several subjects: in the order given, the HSPs of each in the engine's order; one without HSPs gives none.
    const others = results.state.get().subjects.map((subject) => subject.sIdx).reverse();
    expect(results.hspIdsOfSubjects([...others, 9])).toEqual(others.flatMap((sIdx) => results.hspIdsOfSubjects([sIdx])));
    const rounds = await open('psi');
    rounds.selectRound(1);
    expect(rounds.hspIdsOfSubjects([2])).toEqual([{ runId: 'psi', qIdx: 0, round: 1, rank: 0 }, { runId: 'psi', qIdx: 0, round: 1, rank: 1 }]);
    rounds.selectRound(2);
    expect(rounds.hspIdsOfSubjects([2])).toEqual([{ runId: 'psi', qIdx: 0, round: 2, rank: 0 }]);
  });
});

// --- the list --------------------------------------------------------------------------------------------------------

describe('the list of candidates', () => {
  it('adds HSPs once each, in order, selected, and only of completed runs', async () => {
    const { runs, candidates, sources } = setup([{ runId: 'r1', number: 1 }]);
    const all = await sources('r1');
    expect(candidates.add([all[2]!, all[0]!, all[2]!])).toEqual({ ok: true, added: 2, already: 1 });
    candidates.setNote('r1/0/0/0', 'keep');
    expect(candidates.add(all.slice(0, 2))).toEqual({ ok: true, added: 1, already: 1 });
    expect(candidates.state.get().candidates.map(({ key, note, addedAt, serial }) => [key, note, addedAt, serial])).toEqual([
      ['r1/0/0/2', '', 5000, 0],
      ['r1/0/0/0', 'keep', 5000, 1],
      ['r1/0/0/1', '', 5001, 2],
    ]);
    expect(candidates.state.get().selected.size).toBe(3);
    const before = keys(candidates);
    for (const [status, words] of [['cancelled', 'Run 1 was cancelled. A cancelled run keeps no results.'], ['running', 'Run 1 has not finished yet. Its results appear when it completes.']] as const) {
      runs.set({ runs: [runView({ runId: 'r1', number: 1, status })] });
      const message = `Only HSPs of completed runs can be candidates. ${words}`;
      expect(candidates.add(all)).toEqual({ ok: false, message });
      const refused = `Only the sequences of completed runs can be written. ${words}`;
      expect(await candidates.extract()).toEqual({ ok: false, message: refused });
    }
    runs.set({ runs: [] });
    expect(candidates.add(all)).toEqual({ ok: false, message: 'Only HSPs of completed runs can be candidates. Run 1 is not on this page.' });
    expect(keys(candidates)).toEqual(before);
  });

  it('keeps the HSPs of two rounds with the same rank apart', async () => {
    const { candidates, sources } = setup([{ runId: 'psi', number: 1, program: 'psiblast', hsps: [1, 2, 0].map((round) => ({ q: 0, s: 2, round, coords: [1, 60, 1, 60] })) }]);
    expect(candidates.add(await sources('psi'))).toMatchObject({ added: 3, already: 0 });
    expect(keys(candidates)).toEqual(['psi/0/1/0', 'psi/0/2/0', 'psi/0/0/0']);
  });

  it('removes, moves, notes and selects', async () => {
    const { candidates, sources } = setup();
    const all = await sources('r1');
    const k = all.map((source) => candidateKey(source.id));
    candidates.add(all);
    candidates.move(k[0]!, 3);
    expect(keys(candidates)).toEqual([k[1], k[2], k[3], k[0], k[4]]);
    candidates.move(k[4]!, -1);
    candidates.move(k[2]!, 99);
    const moved = candidates.state.get();
    candidates.move('nothing', 0);
    candidates.move(k[2]!, 4);
    expect(candidates.state.get()).toBe(moved);
    expect(keys(candidates)).toEqual([k[4], k[1], k[3], k[0], k[2]]);
    candidates.setNote(k[3]!, 'check the repeat');
    candidates.setNote('nothing', 'x');
    expect(candidates.state.get().candidates.map((c) => c.note)).toEqual(['', '', 'check the repeat', '', '']);
    candidates.select([k[1]!, k[3]!, 'nothing'], false);
    expect(candidates.state.get().selected).toEqual(new Set([k[0], k[2], k[4]]));
    candidates.remove([k[0]!, k[1]!]);
    expect(keys(candidates)).toEqual([k[4], k[3], k[2]]);
    expect(candidates.state.get().selected).toEqual(new Set([k[2], k[4]]));
    candidates.selectAll(false);
    candidates.select(['nothing', k[3]!], true);
    expect(candidates.state.get().selected).toEqual(new Set([k[3]]));
    candidates.selectAll(true);
    expect(candidates.state.get().selected.size).toBe(3);
    // An HSP removed and added again comes back at the end, without its note.
    candidates.remove([k[3]!]);
    candidates.add([all[3]!]);
    expect(candidates.state.get().candidates.map((c) => [c.key, c.note])).toEqual([[k[4], ''], [k[2], ''], [k[3], '']]);
    candidates.selectAll(false);
    expect(await candidates.extract()).toEqual({ ok: false, message: 'Select one or more candidates.' });
    candidates.remove(keys(candidates));
    expect(candidates.state.get()).toEqual({ candidates: [], selected: new Set(), lost: new Map() });
  });

  it('sorts by addition, by run and engine order, and by subject and position; later moves start from the new order', async () => {
    const { candidates, sources } = setup([
      { runId: 'r1', number: 1 },
      { runId: 'r2', number: 2 },
    ]);
    const one = await sources('r1');
    const two = await sources('r2');
    candidates.add([two[4]!, one[3]!, two[0]!]);
    candidates.add([one[0]!, two[2]!, one[1]!]);
    const added = ['r2/1/0/0', 'r1/0/0/3', 'r2/0/0/0', 'r1/0/0/0', 'r2/0/0/2', 'r1/0/0/1'];
    expect(keys(candidates)).toEqual(added);
    candidates.sortBy('run');
    expect(keys(candidates)).toEqual(['r1/0/0/0', 'r1/0/0/1', 'r1/0/0/3', 'r2/0/0/0', 'r2/0/0/2', 'r2/1/0/0']);
    // "Subject_2" (no ID) < "s0" < "s2"; on s0, 1-41 before 80-100; on s2, 90-120 before 301-360.
    candidates.sortBy('subject');
    expect(keys(candidates)).toEqual(['r1/0/0/3', 'r2/0/0/2', 'r2/1/0/0', 'r1/0/0/1', 'r1/0/0/0', 'r2/0/0/0']);
    candidates.move('r2/0/0/0', 0);
    expect(keys(candidates)[0]).toBe('r2/0/0/0');
    candidates.sortBy('added');
    expect(keys(candidates)).toEqual(added);
  });

  it('sorts the HSPs of a subject by their smaller, then larger coordinate, then the run, the record and the engine order', async () => {
    const twice: Pick<RunSpec, 'subjects'> = { subjects: [['s', 400], ['t', 400], ['s', 400]] };
    const at = (s: number, from: number, to: number): HspSpec => ({ q: 0, s, coords: [1, 9, from, to] });
    const { candidates, sources } = setup([
      { runId: 'r1', number: 1, ...twice, hsps: [at(0, 300, 50), at(0, 60, 200), at(0, 100, 50), at(0, 50, 70), at(2, 7, 9), at(0, 7, 9), at(0, 7, 9), at(1, 1, 9)] },
      { runId: 'r2', number: 2, ...twice, hsps: [at(0, 7, 9)] },
    ]);
    candidates.add([...(await sources('r2')), ...[...(await sources('r1'))].reverse()]);
    candidates.sortBy('subject');
    expect(keys(candidates)).toEqual(['r1/0/0/5', 'r1/0/0/6', 'r1/0/0/4', 'r2/0/0/0', 'r1/0/0/3', 'r1/0/0/2', 'r1/0/0/0', 'r1/0/0/1', 'r1/0/0/7']);
  });

  it('lists the runs that the candidates come from, by their number', async () => {
    const { runs, candidates, sources } = setup([
      { runId: 'r3', number: 3 },
      { runId: 'r2', number: 2 },
      { runId: 'r1', number: 1 },
    ]);
    candidates.add((await sources('r3')).slice(0, 1));
    candidates.add((await sources('r1')).slice(0, 3));
    const views = runs.get().runs.filter((run) => !isToolRun(run));
    expect(candidates.origins()).toEqual([
      { run: views[2], candidates: 3 },
      { run: views[0], candidates: 1 },
    ]);
  });
});

// --- the files ---------------------------------------------------------------------------------------------------------

describe('the sequences of the candidates', () => {
  it('writes the selected candidates in their order, one read of the letters, and tells the cut ends and unknown strands', async () => {
    const { candidates, files, sources, saved, reads, textOf } = setup();
    candidates.add(await sources('r1'));
    candidates.move('r1/1/0/0', 0);
    candidates.select(['r1/0/0/0'], false);
    const result = await candidates.extract({ region: { kind: 'flanked', flanks: { left: 5, right: 10 } } });
    const s = (position: number, length: number) => ({ runId: 'r1', source: 'subject' as const, position, length });
    expect(textOf()).toBe(
      [
        `>s0:75-100 run=1 subject_record=1 length=100 unit=nt hsps=2.1 hit_strand=plus requested=75-110\n${cut(s(0, 100), 75, 100)}`,
        `>s2:85-130 run=1 subject_record=3 length=400 unit=nt hsps=1.2 hit_strand=minus\n${cut(s(2, 400), 85, 130)}`,
        `>s0:1-51 run=1 subject_record=1 length=100 unit=nt hsps=1.3 hit_strand=plus requested=-4-51\n${cut(s(0, 100), 1, 51)}`,
        `>Subject_2:4-19 run=1 subject_record=2 length=50 unit=nt hsps=1.4 hit_strand=unknown\n${cut(s(1, 50), 4, 19)}\n`,
      ].join('\n'),
    );
    expect(saved[0]).toMatchObject({ name: SEQUENCES_FILE, mime: FASTA_MIME, blocks: 1 });
    expect(reads.map((requests) => requests.map((request) => request.position))).toEqual([[0, 1, 2]]);
    expect(result).toMatchObject({
      ok: true,
      summary: {
        ...{ output: 'sequences', role: 'subject', fileName: SEQUENCES_FILE, hsps: 4, sequences: 4, bytes: saved[0]!.bytes.length, notWritten: [] },
        clipped: [
          { name: 's0', runNumber: 1, round: 0, role: 'subject', position: 0, source: 'subject', hsps: ['2.1'], requested: { from: 75, to: 110 }, actual: { from: 75, to: 100 }, recordLength: 100, unit: 'nt' },
          { name: 's0', hsps: ['1.3'], requested: { from: -4, to: 51 }, actual: { from: 1, to: 51 } },
        ],
        notes: [expect.stringMatching(/^HSP 1\.4 of run 1 covers one letter of subject record 2/)],
      },
    });
    expect(files.state.get()).toEqual({});
  });

  it('writes one region spanning the HSPs of a record, apart for each run and round, and whole records', async () => {
    const psi: RunSpec = { runId: 'psi', number: 2, program: 'psiblast', hsps: [1, 1, 2].map((round, i) => ({ q: 0, s: 0, round, coords: [1 + i * 10, 9 + i * 10, 11 + i * 20, 19 + i * 20] })) };
    const { candidates, sources, textOf } = setup([{ runId: 'r1', number: 1 }, psi]);
    candidates.add([...(await sources('r1')).slice(0, 2), ...(await sources('psi'))]);
    expect(await candidates.extract({ join: 'spanning' })).toMatchObject({ summary: { hsps: 5, sequences: 3 } });
    expect(headers(textOf())).toEqual([
      '>s2:90-360 run=1 subject_record=3 length=400 unit=nt hsps=1.1,1.2 hit_strand=mixed',
      expect.stringMatching(/^>s0:11-39 run=2 round=1 subject_record=1 length=100 unit=aa hsps=1\.1,1\.2 /),
      expect.stringMatching(/^>s0:51-59 run=2 round=2 subject_record=1 length=100 unit=aa hsps=1\.1 /),
    ]);
    expect(await candidates.extract({ region: { kind: 'whole' }, role: 'query' })).toMatchObject({ summary: { role: 'query', sequences: 3 } });
    expect(headers(textOf())[0]).toBe('>q0:1-300 run=1 query_record=1 length=300 unit=nt hsps=1.1,1.2 hit_strand=plus');
  });

  it('reads database subjects by OID and a subject found as a query from that query, and lists what cannot be written', async () => {
    const found: RunSpec = {
      ...{ runId: 'f', number: 1, shownIds: foundAs(['A', 'B', 'B'], ['s0', 'x', 's2'], [0, 'A', 300], [2, 'B', 200]) },
      queries: [['A', 300], ['B', 200], ['B', 200]],
      hsps: [{ q: 0, s: 0, coords: [1, 9, 250, 258] }, { q: 0, s: 2, coords: [1, 9, 1, 9] }, { q: 1, s: 2, coords: [1, 9, 1, 9] }],
    };
    const database: RunSpec = { runId: 'd', number: 2, program: 'tblastn', database: 'nt', queryFile: '-in_msa', hsps: [{ q: 0, s: 2, coords: [1, 10, 60, 31], frames: [null, -1] }] };
    const { candidates, sources, reads, textOf } = setup([found, database]);
    candidates.add([...(await sources('f')), ...(await sources('d'))]);
    const ambiguous = { runNumber: 1, round: 0, hsps: ['1.2', '2.1'], reason: expect.stringContaining('do not tell which query') as string };
    expect(sequencesNotWritten(candidates.state.get().candidates, 'subject')).toEqual([ambiguous]);
    expect(await candidates.extract()).toMatchObject({ summary: { hsps: 4, sequences: 2, notWritten: [ambiguous] } });
    expect(headers(textOf())).toEqual([
      '>A:250-258 run=1 subject_record=1 found_as=query_record_1 length=300 unit=nt hsps=1.1 hit_strand=plus',
      '>s2:31-60 run=2 subject_oid=2 length=400 unit=nt hsps=1.1 hit_strand=minus',
    ]);
    expect(reads.at(-1)!.map(({ runId, source, position }) => [runId, source, position])).toEqual([['d', 'database', 2], ['f', 'query', 0]]);
    // The query of -in_msa is no FASTA sequence; the other run's queries are written.
    const file = { runNumber: 2, round: 0, hsps: ['1.1'], reason: 'The query of the run is the file of -in_msa, not a FASTA sequence.' };
    expect(await candidates.extract({ role: 'query' })).toMatchObject({ summary: { sequences: 3, notWritten: [file] } });
    candidates.select(['f/0/0/0', 'f/0/0/1', 'f/1/0/0'], false);
    expect(await candidates.extract({ role: 'query' })).toEqual({ ok: false, message: `The sequences could not be written: ${file.reason}` });
  });

  it('lists what cannot be written by run and round, and says a reason once', async () => {
    const pssm = (runId: string, number: number): RunSpec => ({
      ...{ runId, number, program: 'psiblast', queryFile: '-in_msa' },
      hsps: [1, 2, 2].map((round, i) => ({ q: 0, s: 2, round, coords: [1, 9, 1 + i, 9 + i] })),
    });
    const { candidates, sources } = setup([pssm('p', 1), pssm('q', 2)]);
    candidates.add([...(await sources('p')), ...(await sources('q'))]);
    const reason = 'The query of the run is the file of -in_msa, not a FASTA sequence.';
    expect(sequencesNotWritten(candidates.state.get().candidates, 'query')).toEqual([
      { runNumber: 1, round: 1, hsps: ['1.1'], reason },
      { runNumber: 1, round: 2, hsps: ['1.1', '1.2'], reason },
      { runNumber: 2, round: 1, hsps: ['1.1'], reason },
      { runNumber: 2, round: 2, hsps: ['1.1', '1.2'], reason },
    ]);
    expect(await candidates.extract({ role: 'query' })).toEqual({ ok: false, message: `The sequences could not be written: ${reason}` });
  });

  it('asks for at most the letters of one read at a time, with the same bytes', async () => {
    const whole = setup();
    const some = setup(undefined, { readResidueLimit: 60 });
    for (const { candidates, sources } of [whole, some]) {
      candidates.add(await sources('r1'));
      expect((await candidates.extract()).ok).toBe(true);
    }
    expect(some.textOf()).toBe(whole.textOf());
    // Two HSPs of s2 (60 + 31 letters), two of s0 (41 + 21), one letter of the subject without an ID.
    expect(whole.reads.map((requests) => requests.map(({ position }) => position))).toEqual([[0, 1, 2]]);
    expect(some.reads.map((requests) => requests.map(({ position }) => position))).toEqual([[2], [0], [1]]);
  });

  it('writes HSPs given to it under a name given, without the list', async () => {
    const { candidates, files, sources, saved, textOf } = setup();
    expect(await files.extract({ form: 'candidates', sources: (await sources('r1')).slice(2, 3), region: { kind: 'whole' }, fileName: 'run1-sequences.fa' })).toMatchObject({ ok: true, summary: { hsps: 1 } });
    expect(await files.extract({ form: 'candidates', sources: [], fileName: 'none.fa' })).toEqual({ ok: false, message: 'Select one or more sequences.' });
    expect(saved[0]!.name).toBe('run1-sequences.fa');
    expect(headers(textOf())).toEqual(['>s0:1-100 run=1 subject_record=1 length=100 unit=nt hsps=1.3 hit_strand=plus']);
    expect(candidates.state.get().candidates).toEqual([]);
  });

  it('says how many of the records it has read, each counted once, and gives the reading back when the file has ended', async () => {
    const { candidates, files, sources, signals, closed, fail } = setup(undefined, { readResidueLimit: 60 });
    candidates.add(await sources('r1'));
    const shown: unknown[] = [];
    const stop = files.state.subscribe(() => shown.push(files.state.get().progress));
    expect((await candidates.extract()).ok).toBe(true);
    stop();
    // Five HSPs on three records.
    expect(shown).toEqual([undefined, { read: 0, records: 3 }, { read: 1, records: 3 }, { read: 2, records: 3 }, { read: 3, records: 3 }, undefined]);
    expect(files.state.get()).not.toHaveProperty('progress');
    fail.letters = 'the file is gone';
    expect((await candidates.extract()).ok).toBe(false);
    expect(files.state.get()).not.toHaveProperty('progress');
    expect(signals).toHaveLength(2);
    expect(closed).toEqual(signals);
  });

  it('tells how far a file of 5,000 records is at most once in PROGRESS_MS, with the last count: each time, the page draws the list', async () => {
    const count = 5_000;
    let given = 0;
    const { candidates, files, sources, textOf } = setup(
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
    candidates.add(await sources('r1'));
    const shown: (number | undefined)[] = [];
    files.state.subscribe(() => shown.push(files.state.get().progress?.read));
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    try {
      expect(await candidates.extract()).toMatchObject({ ok: true, summary: { hsps: count } });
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
    const { candidates, sources, textOf } = setup(undefined, { titles: { q0: 'the query', s2: 'chromosome 2' } });
    candidates.add(await sources('r1'));
    candidates.select(keys(candidates).filter((_, i) => i !== 1), false);
    const record = { runId: 'r1', source: 'subject', position: 2, length: 400 } as const;
    const line = (range: string) => `>s2:${range} run=1 subject_record=3 length=400 unit=nt hsps=1.2 hit_strand=minus chromosome 2`;
    // The HSP is at 120 to 90 of the subject.
    await candidates.extract();
    expect(textOf()).toBe(`${line('90-120')}\n${cut(record, 90, 120)}\n`);
    await candidates.extract({ role: 'query' });
    expect(headers(textOf())).toEqual(['>q0:70-100 run=1 query_record=1 length=300 unit=nt hsps=1.2 hit_strand=plus the query']);
  });

  it('is cancelled between two readings: nothing is saved or said, and the next file is written', async () => {
    const { candidates, files, sources, saved, reads, signals, closed } = setup(undefined, { readResidueLimit: 60 });
    candidates.add(await sources('r1'));
    const before = candidates.state.get();
    const stop = files.state.subscribe(() => {
      if (files.state.get().progress?.read === 1) files.cancel();
    });
    expect(await candidates.extract()).toEqual({ ok: false, cancelled: true, message: 'The sequences were not written: cancelled.' });
    stop();
    expect(reads).toHaveLength(1);
    expect(saved).toEqual([]);
    expect(candidates.state.get()).toEqual(before);
    expect(signals[0]!.aborted).toBe(true);
    expect(closed).toEqual(signals);
    files.cancel();
    expect((await candidates.extract()).ok).toBe(true);
    expect(saved).toHaveLength(1);
  });

  it('saves nothing and keeps the candidates when a read fails, and refuses without a selection or while a file is written', async () => {
    const { candidates, files, sources, saved, fail } = setup();
    expect(await candidates.extract()).toEqual({ ok: false, message: 'Select one or more candidates.' });
    candidates.add(await sources('r1'));
    candidates.setNote('r1/0/0/0', 'n');
    const before = candidates.state.get().candidates;
    fail.letters = 'the file is gone';
    const first = candidates.extract();
    // The file is under way from the call, and a second one is refused; `busy` comes with its writing, once its code has loaded.
    expect(files.state.get()).not.toHaveProperty('busy');
    expect(await candidates.exportAlignments()).toEqual({ ok: false, message: 'Another FASTA file is being written. Wait until it ends.' });
    expect(await first).toEqual({ ok: false, message: 'The sequences could not be written: the file is gone' });
    expect(saved).toEqual([]);
    expect(candidates.state.get().candidates).toBe(before);
    delete fail.letters;
    expect((await candidates.extract()).ok).toBe(true);
  });

  it('says that a file failed as a part of LOSAT could not be loaded, for the remedy, and keeps the candidates and notes', async () => {
    const { candidates, sources, saved, fail } = setup();
    candidates.add(await sources('r1'));
    candidates.setNote('r1/0/0/0', 'n');
    const before = candidates.state.get().candidates;
    // As the Engine worker's file cannot be loaded for the letters of a database, or the Data worker ended.
    fail.letters = new UnavailableError('LOSAT could not start the part that runs searches');
    const message = 'The sequences could not be written: LOSAT could not start the part that runs searches';
    expect(await candidates.extract()).toEqual({ ok: false, message, unavailable: true });
    fail.letters = 'the file is gone';
    expect(await candidates.extract()).toEqual({ ok: false, message: 'The sequences could not be written: the file is gone' });
    expect(saved).toEqual([]);
    expect(candidates.state.get().candidates).toEqual(before);
  });

  // The code that writes the files loads on the first of them (sequence-writing.ts, its own chunk): a load that fails, as
  // when the site was updated and the old chunk is gone, is a file that could not be written, with the remedy.
  it('says that a file failed as the code that writes it could not be loaded, for the remedy, and keeps the candidates', async () => {
    vi.resetModules();
    vi.doMock('../../src/application/sequence-writing', () => {
      throw new Error('Failed to fetch dynamically imported module');
    });
    try {
      const { SequenceFiles: Loading, WRITING_NOT_LOADED } = await import('../../src/application/sequence-files');
      const { deps, now, sources, saved, reads } = setup();
      const files = new Loading(deps);
      const candidates = new Candidates({ runs: deps.runs, files, now });
      candidates.add(await sources('r1'));
      const before = candidates.state.get().candidates;
      expect(await candidates.extract()).toEqual({ ok: false, message: `The sequences could not be written: ${WRITING_NOT_LOADED}`, unavailable: true });
      expect(await candidates.exportAlignments()).toEqual({ ok: false, message: `The alignments could not be written: ${WRITING_NOT_LOADED}`, unavailable: true });
      expect([saved, reads, files.state.get().busy, candidates.state.get().candidates]).toEqual([[], [], undefined, before]);
    } finally {
      vi.doUnmock('../../src/application/sequence-writing');
      vi.resetModules();
    }
  });
});

describe('the gapped alignments of the candidates', () => {
  const TWO: readonly RunSpec[] = [
    { runId: 'r1', number: 1 },
    { runId: 'r2', number: 2, shownIds: foundAs(['q0', 'q1'], ['s0', 'x', 's2'], [2, 'q0', 300]), hsps: [{ q: 1, s: 2, coords: [50, 41, 200, 209], aligned: ['GGTTAACCAA', 'GGTTAACCTA'] }] },
  ];

  it('writes the aligned rows as the engine wrote them, and lists the HSPs whose records have none', async () => {
    const { candidates, sources, hspReads, textOf } = setup(TWO);
    candidates.add([...(await sources('r1')), ...(await sources('r2'))]);
    candidates.move('r2/1/0/0', 1);
    expect(await candidates.exportAlignments()).toMatchObject({
      ok: true,
      summary: {
        ...{ output: 'alignments', fileName: ALIGNMENTS_FILE, hsps: 6, alignments: 3 },
        notWritten: [{ runNumber: 1, round: 0, hsps: ['1.3', '1.4', '2.1'], reason: 'The HSP record has no aligned sequences.' }],
      },
    });
    expect(textOf()).toBe(
      '>q0:1-60 run=1 query_record=1 hsp=1.1 aligned\nACGT-A\n>s2:301-360 run=1 subject_record=3 hsp=1.1 aligned\nACGTTA\n' +
        '>q1:50-41 run=2 query_record=2 hsp=2.1 aligned\nGGTTAACCAA\n>q0:200-209 run=2 subject_record=3 found_as=query_record_1 hsp=2.1 aligned\nGGTTAACCTA\n' +
        '>q0:70-100 run=1 query_record=1 hsp=1.2 aligned\nacg\n>s2:120-90 run=1 subject_record=3 hsp=1.2 aligned\nACG\n',
    );
    expect(hspReads).toEqual([['r1', [0, 1, 2, 3, 4]], ['r2', [0]]]);
  });

  it('says how many HSPs it has read, and is cancelled between two readings', async () => {
    const { candidates, files, sources, saved, hspReads } = setup(TWO, { hspRecordBatch: 2 });
    candidates.add(await sources('r1'));
    const shown: unknown[] = [];
    let cancelAt = -1;
    files.state.subscribe(() => {
      const { progress } = files.state.get();
      shown.push(progress);
      if (progress?.read === cancelAt) files.cancel();
    });
    expect((await candidates.exportAlignments()).ok).toBe(true);
    expect(shown).toEqual([undefined, { read: 0, records: 5 }, { read: 2, records: 5 }, { read: 4, records: 5 }, undefined]);
    cancelAt = 2;
    hspReads.length = 0;
    expect(await candidates.exportAlignments()).toEqual({ ok: false, cancelled: true, message: 'The alignments were not written: cancelled.' });
    expect(hspReads).toHaveLength(1);
    expect(saved).toHaveLength(1);
    expect(files.state.get()).not.toHaveProperty('busy');
  });

  it('reads the HSP records some at a time, by their number and their aligned letters, with the same bytes', async () => {
    const whole = setup(TWO);
    const batched = setup(TWO, { hspRecordBatch: 2 });
    const byLetters = setup([{ runId: 'r1', number: 1, hsps: [10, 20, 10, 900, 10, 10].map((letters, i) => ({ q: 0, s: 2, coords: [1, 9, 1 + i, 9 + i], letters, aligned: ['A', 'A'] })) }], { hspRecordLetters: 60 });
    for (const each of [whole, batched]) {
      each.candidates.add([...(await each.sources('r1')), ...(await each.sources('r2'))]);
      each.candidates.move('r2/1/0/0', 1);
    }
    expect(await batched.candidates.exportAlignments()).toEqual(await whole.candidates.exportAlignments());
    expect(batched.textOf()).toBe(whole.textOf());
    expect(batched.hspReads).toEqual([['r1', [0]], ['r2', [0]], ['r1', [1, 2]], ['r1', [3, 4]]]);
    // 2 x (10 + 20) letters fit in 60, and no more; the HSP of 900 is read alone.
    byLetters.candidates.add(await byLetters.sources('r1'));
    expect(await byLetters.candidates.exportAlignments()).toMatchObject({ summary: { alignments: 6 } });
    expect(byLetters.hspReads.map(([, indices]) => indices)).toEqual([[0, 1], [2], [3], [4, 5]]);
  });

  it('keeps the candidates and notes of a run whose stored results are gone, writes its sequences, and lists its alignments', async () => {
    const { candidates, sources, fail, hspReads, textOf } = setup(TWO, { hspRecordBatch: 2 });
    candidates.add([...(await sources('r1')), ...(await sources('r2'))]);
    candidates.setNote('r1/0/0/0', 'repeat');
    candidates.resultsLost({ removed: ['r1'], unreadable: ['r9'] });
    expect(candidates.state.get().lost).toEqual(new Map([['r1', 'removed'], ['r9', 'unreadable']]));
    expect(candidates.state.get().candidates[0]).toMatchObject({ key: 'r1/0/0/0', note: 'repeat' });
    expect(candidates.state.get().candidates).toHaveLength(6);
    fail.records.set('r1', 'not found');
    expect(await candidates.extract()).toMatchObject({ ok: true, summary: { sequences: 6 } });
    const reason = 'The results of run 1 could not be read: not found';
    expect(await candidates.exportAlignments()).toMatchObject({ ok: true, summary: { alignments: 1, notWritten: [{ runNumber: 1, round: 0, hsps: ['1.1', '1.2', '1.3', '1.4', '2.1'], reason }] } });
    expect(headers(textOf())).toHaveLength(2);
    // A run that cannot be read is not read again.
    expect(hspReads).toEqual([['r1', [0, 1]], ['r2', [0]]]);
    candidates.select(['r2/1/0/0'], false);
    expect(await candidates.exportAlignments()).toEqual({ ok: false, message: `The alignments could not be written: ${reason}` });
    candidates.resultsLost({ removed: [], unreadable: [] });
    expect(candidates.state.get().lost.size).toBe(0);
  });

  it('says that a part of LOSAT ended while it read the HSP records, which is not a fault of the run', async () => {
    const { candidates, sources, fail, saved } = setup();
    candidates.add(await sources('r1'));
    fail.records.set('r1', new UnavailableError('The part of LOSAT that keeps the results stopped'));
    expect(await candidates.exportAlignments()).toEqual({
      ...{ ok: false, unavailable: true },
      message: 'The alignments could not be written: The part of LOSAT that keeps the results stopped',
    });
    expect(saved).toEqual([]);
  });

  it('is cancelled at once while the HSP records are read', async () => {
    let asked!: () => void;
    const reading = new Promise<void>((resolve) => (asked = resolve));
    // A reading that never answers.
    const data = { readHspRecords: () => (asked(), new Promise<never>(() => undefined)) };
    const { candidates, files, sources, saved } = setup([{ runId: 'r1', number: 1 }], { data });
    candidates.add(await sources('r1'));
    const written = candidates.exportAlignments();
    await reading;
    files.cancel();
    expect(await written).toEqual({ ok: false, cancelled: true, message: 'The alignments were not written: cancelled.' });
    expect(files.state.get()).not.toHaveProperty('busy');
    expect(saved).toEqual([]);
  });

  it('does not write an HSP record that is not the HSP of the candidate', async () => {
    const { made, candidates, sources, saved } = setup();
    candidates.add((await sources('r1')).slice(0, 1));
    const { records, out6 } = made.get('r1')!;
    for (const change of [{ rank: 9 }, { q_idx: 1 }, { round: 2 }]) {
      made.set('r1', { records: [{ ...records[0]!, ...change }], out6 });
      expect(await candidates.exportAlignments()).toEqual({ ok: false, message: 'The alignments could not be written: The results of run 1 could not be read: HSP record 0 is not HSP 1.1' });
    }
    expect(saved).toEqual([]);
  });
});

// --- size ----------------------------------------------------------------------------------------------------------------

describe('candidates in the number of a large run', () => {
  /** `n` HSPs on 50 subjects of 3 runs, made without a results browser. */
  const many = (n: number): CandidateSource[] =>
    Array.from({ length: n }, (_, i) => {
      const start = (i * 104_729) % 1_000_000;
      const position = (i * 7919) % 50;
      return {
        id: { runId: `r${i % 3}`, qIdx: i % 11, round: 0, rank: i },
        index: i,
        alignmentLength: 100,
        run: { runId: `r${i % 3}`, number: (i % 3) + 1, program: 'blastn' },
        query: { position: i % 11, id: `q${i % 11}`, length: 5000, unit: 'nt' },
        subject: { position, id: `chr${position}`, length: 1_000_100, unit: 'nt' },
        coordinates: { q_start: 1, q_end: 100, s_start: start + 1, s_end: start + 100, query_frame: null, subject_frame: null },
        row: { qseqid: 'q', sseqid: 's', pident: '100.000', length: '100', mismatch: '0', gapopen: '0', qstart: '1', qend: '100', sstart: '1', send: '100', evalue: '1e-50', bitscore: '185' },
      };
    });
  const runs = [0, 1, 2].map((i) => ({ runId: `r${i}`, number: i + 1 }));

  it('plans and writes 150,000 sequences, or one region of each record, in few blocks and one read for each batch of records', async () => {
    const { candidates, saved, reads, textOf } = setup(runs);
    candidates.add(many(150_000));
    expect(await candidates.extract()).toMatchObject({ ok: true, summary: { sequences: 150_000 } });
    expect(headers(textOf())).toHaveLength(150_000);
    expect(saved[0]!.blocks).toBeLessThanOrEqual(Math.ceil(saved[0]!.bytes.length / (1 << 20)));
    // Each record is read once, whatever the number of its candidates.
    const records = reads.flat().map((request) => `${request.runId}/${request.position}`);
    expect(new Set(records).size).toBe(records.length);
    expect(await candidates.extract({ join: 'spanning', region: { kind: 'hit' } })).toMatchObject({ ok: true, summary: { hsps: 150_000, sequences: 150 } });
  }, 60_000);

  function exercise(n: number): number {
    const { candidates } = setup(runs);
    const sources = many(n);
    const started = performance.now();
    candidates.add(sources);
    candidates.add(sources.slice(0, n / 2));
    candidates.sortBy('subject');
    candidates.sortBy('run');
    for (let i = 0; i < 20; i++) candidates.move(candidates.state.get().candidates[(i * 997) % n]!.key, (i * 7) % n);
    candidates.setNote(candidates.state.get().candidates[n - 1]!.key, 'last');
    candidates.select(sources.slice(0, n / 4).map((source) => candidateKey(source.id)), false);
    candidates.selectAll(true);
    candidates.origins();
    sequencesNotWritten(sources, 'subject');
    candidates.sortBy('added');
    candidates.remove(sources.filter((_, i) => i % 2 === 0).map((source) => candidateKey(source.id)));
    const elapsed = performance.now() - started;
    expect(candidates.state.get().candidates).toHaveLength(n / 2);
    return elapsed;
  }

  it('adds, sorts, moves, notes, selects and removes 40,000 candidates in time linear in their number', () => {
    const best = (n: number) => Math.min(exercise(n), exercise(n), exercise(n));
    const small = best(5000);
    // Eight times the candidates: linear work takes about 8 times as long, quadratic work 64 times. A busy machine moves
    // a linear ratio to 10 or 12; the bound is between.
    expect(best(40_000) / Math.max(small, 1)).toBeLessThan(24);
  });
});
