// The letters and titles of the records of this session's runs (application/residues.ts): of an input, from the FASTA that
// the run keeps, read by the engine's reader (here the fake's) in the Data worker, and of a database's subjects, through the
// coordinator's queue and blastdbcmd (`Coordinator.lettersTurn`). The engine is the fake: its database has two sequences,
// whose letters `fakeDatabaseLetters` gives.
import { effectScope, shallowRef, watch } from 'vue';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { sha256Hex } from 'losat';
import { recordKeyAt, recordKeys, type DirectoryFile } from 'losat/domain';
import { RunCancelledError, type EnginePhase, type EngineRunRequest, type LettersRequest, type RecordLetterReader, type RecordLetters, type RunOutputSink, type ToolRunOptions, type ToolRunResult } from 'losat/ports';
import { Coordinator, type SearchRequest, type SearchRunView } from '../../src/application/coordinator';
import { openRunResidues, type RunResidues } from '../../src/application/residues';
import { SequenceFiles } from '../../src/application/sequence-files';
import { DATABASE_RUN_LETTERS, oidList } from '../../src/domain/database-letters';
import { extractionFasta, extractionTarget, planExtraction, type ReadResidues, type RecordTitle, type ResidueRequest } from '../../src/domain/extraction';
import type { DatabaseSnapshot, RunSnapshot, RunStatus } from '../../src/domain/run';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine, fakeDatabaseLetters, fakeDatabaseTitle } from '../../src/infra/fake/fake-engine';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { told } from '../../src/ui/announcer';
import { fastaFiles } from '../../src/ui/fasta-files';
import { FastaWriter, randomLetters, seeded, type LineEnd } from './support/fasta-writer';
import { memoryDownloader, type SavedFile } from './support/memory-downloader';
import { NodeInflater } from './support/node-inflater';
import { until } from './support/wait';

/** The -outfmt of blastdbcmd that gives the titles of a database's sequences (domain/database-letters.ts, `titles`, `titlesByIds`). */
const TITLES = '%o %a %t';
/** The -outfmt of blastdbcmd that gives their letters and titles together (`linesTitles`). */
const LINES_TITLES = '%o %l %a %t %s';

/** The FakeEngine with its searches and tool runs recorded, each held until the test releases it where `hold` says so. */
class Engine extends FakeEngine {
  readonly tools: Array<{ readonly argv: readonly string[]; readonly files: readonly string[]; readonly aliases: Readonly<Record<string, string>>; readonly blastdb?: string }> = [];
  /** What took the engine, in order. */
  readonly order: string[] = [];
  holdSearches = false;
  holdTools = false;
  /** What blastdbcmd writes in place of the fake's lines, but for the titles (`%o %a %t`) and the volumes (-info), which the fake's blastdbcmd gives. */
  output?: { readonly stdout: string; readonly stderr: string; readonly status: number };
  /** What blastdbcmd writes for the titles by IDs (`-entry_batch` without `-target_only`), which the fake's refuses, its database having no IDs. */
  titlesByIds?: string;
  private held: Array<() => void> = [];

  release(): void {
    for (const go of this.held.splice(0)) go();
  }

  override async run(request: EngineRunRequest, output: RunOutputSink, onPhase: (phase: EnginePhase) => void) {
    this.order.push(request.runId);
    if (this.holdSearches) await new Promise<void>((resolve) => this.held.push(resolve));
    return super.run(request, output, onPhase);
  }

  override async runTool(argv: readonly string[], options: ToolRunOptions = {}): Promise<ToolRunResult> {
    const files = options.directory ?? [];
    const aliases = files.filter((file) => /\.[np]al$/.test(file.name));
    this.order.push(argv[0]!);
    this.tools.push({
      argv,
      files: files.map((file) => file.name),
      aliases: Object.fromEntries(await Promise.all(aliases.map(async ({ name, file }) => [name, await file.text()]))),
      ...(options.blastdb === undefined ? {} : { blastdb: options.blastdb }),
    });
    if (this.holdTools) {
      await new Promise<void>((resolve, reject) => {
        this.held.push(resolve);
        options.signal?.addEventListener('abort', () => reject(new RunCancelledError('tool')));
      });
    }
    const byIds = argv.includes('-entry_batch') && !argv.includes('-target_only') ? this.titlesByIds : undefined;
    if (byIds === undefined && (this.output === undefined || argv.includes(TITLES) || argv.includes('-info'))) return super.runTool(argv, options);
    const { stdout, stderr, status } = byIds === undefined ? this.output! : { stdout: byIds, stderr: '', status: 0 };
    if (stdout !== '') await options.sinks?.onStdout?.(new TextEncoder().encode(stdout));
    if (stderr !== '') await options.sinks?.onStderr?.(new TextEncoder().encode(stderr));
    return { status, stdout: new Blob(), stderr: new Blob(), files: [] };
  }
}

/** Which records a reading was asked for. */
const recordsOf = ({ records }: LettersRequest) => records.map(({ record }) => record);
/** The bytes of a title after an ID: the records here have IDs of their own, so none is a line alone (`TitleAlone`). */
const bytesOf = (title: RecordTitle): Uint8Array => {
  if (!(title instanceof Uint8Array)) throw new Error(`a line alone: ${new TextDecoder().decode(title.alone)}`);
  return title;
};

/** The fake's letters, with what each reading was given. */
class RecordingReader implements RecordLetterReader {
  readonly given: Array<{ readonly request: LettersRequest; readonly bytes: number }> = [];
  private readonly fake = new FakeLetterReader(700);

  async *letters(request: LettersRequest, chunks: AsyncIterable<Uint8Array>): AsyncGenerator<RecordLetters, void, void> {
    const parts: Uint8Array[] = [];
    for await (const chunk of chunks) parts.push(chunk);
    this.given.push({ request, bytes: parts.reduce((sum, part) => sum + part.length, 0) });
    yield* this.fake.letters(request, (async function* () { yield* parts; })());
  }
}

function setup() {
  const engine = new Engine();
  const reader = new RecordingReader();
  let token = 0;
  let id = 0;
  const data = new DataService({
    session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker: new FakeInputChecker(),
    letters: reader,
    digest: sha256Hex,
    newToken: () => `token-${++token}`,
  });
  const coordinator = new Coordinator({
    engine,
    data,
    downloader: { save: () => undefined } as never,
    now: () => 1000,
    newRunId: () => `run-${++id}`,
    digest: sha256Hex,
  });
  const open = (signal?: AbortSignal) =>
    openRunResidues({ run: (runId) => find(coordinator, runId), lettersTurn: (...args) => coordinator.lettersTurn(...args), data }, signal);
  /** The reading of a file that asks once, with its end. */
  const read = (signal?: AbortSignal): ReadResidues =>
    async function* (requests, onTitle) {
      const file = open(signal);
      try {
        yield* file.read(requests, onTitle);
      } finally {
        file.close();
      }
    };
  return { engine, reader, data, coordinator, open, read };
}

const find = (coordinator: Coordinator, runId: string) =>
  coordinator.state.get().runs.find((run) => run.snapshot.runId === runId) as SearchRunView | undefined;

/** Gives a run another snapshot, as a run of a session file has one. */
function withSnapshot(coordinator: Coordinator, runId: string, change: (snapshot: RunSnapshot) => RunSnapshot): void {
  const state = coordinator.state.get();
  coordinator.state.set({ ...state, runs: state.runs.map((run) => (run.snapshot.runId === runId ? { ...(run as SearchRunView), snapshot: change((run as SearchRunView).snapshot) } : run)) });
}

async function reached(coordinator: Coordinator, runId: string, status: RunStatus): Promise<SearchRunView> {
  await until(() => find(coordinator, runId)?.status === status, 20_000);
  return find(coordinator, runId)!;
}

async function search(coordinator: Coordinator, request: SearchRequest, status: RunStatus = 'completed'): Promise<string> {
  const queued = await coordinator.enqueue(request);
  expect(queued.ok).toBe(true);
  await reached(coordinator, queued.runId!, status);
  return queued.runId!;
}

async function text(chunks: AsyncIterable<Uint8Array>): Promise<string> {
  let out = '';
  for await (const chunk of chunks) out += new TextDecoder('latin1').decode(chunk);
  return out;
}

/** The input of a search made of several files, as the page adds them. */
async function joined(data: DataService, texts: readonly string[]) {
  const revisionIds: string[] = [];
  for (const text of texts) {
    const { sourceId } = await data.addSource(new File([text], 'part.fa'));
    revisionIds.push((await data.indexSource(sourceId, { program: 'blastn', role: 'query', dataLoaders: true, parseDeflines: false })).revisionId);
  }
  return { dataset: { revisionIds, from: texts.map(() => ({ name: 'part.fa', records: 1, leftOut: [], leftOutCount: 0 })) } };
}

const QUERY = '>q1\nMKVLAAGIVG\n>q2\nMKKK\n';
const DATABASE: DatabaseSnapshot = { name: 'my dbs/nr', folder: 'my dbs', kind: 'protein', fileCount: 3, totalBytes: 9, files: [], taxdb: true, sqlite: false, blastdbEnv: 'my dbs' };
/** The files of a database made without -parse_seqids, which has no file of IDs (domain/blast-db.ts, `databaseFilesHaveIds`). */
const FILES: readonly DirectoryFile[] = ['pin', 'phr', 'psq'].map((ext) => ({ name: `my dbs/nr.${ext}`, file: new File([ext], `nr.${ext}`) }));
const databaseSearch: SearchRequest = { program: 'blastp', query: { text: QUERY }, database: DATABASE, files: FILES, parameters: [], requestedThreads: 'auto' };
/** The search of `databaseSearch` on the database made with -parse_seqids (version 5): its IDs of each OID too. */
const idsSearch: SearchRequest = { ...databaseSearch, files: [...FILES, { name: 'my dbs/nr.pos', file: new File(['pos'], 'nr.pos') }] };
const proteinSearch: SearchRequest = { program: 'blastp', query: { text: QUERY }, subject: { text: '>s1\nMKVLAAGIVG\n' }, parameters: [], requestedThreads: 'auto' };
const PROTEIN = [fakeDatabaseLetters(0, true), fakeDatabaseLetters(1, true)] as const;
const subject = (runId: string, oid: number, ...intervals: Array<readonly [number, number]>): ResidueRequest => ({
  runId, source: 'database', position: oid, id: '', length: PROTEIN[oid]!.length, intervals: intervals.map(([from, to]) => ({ from, to })),
});
const query = (runId: string, position: number, length: number, from: number, to: number): ResidueRequest => ({ runId, source: 'query', position, id: '', length, intervals: [{ from, to }] });
/** The tool runs that the Data worker holds. */
const toolRuns = (data: DataService) => (data as unknown as { toolRuns: Map<string, unknown> }).toolRuns;

afterEach(() => vi.restoreAllMocks());

describe('the letters of the records of a run\'s inputs', () => {
  it.each<LineEnd>(['\n', '\r\n', '\r'])('reads each record from its own bytes, for lines ended by %j', async (eol) => {
    const { coordinator, read, reader } = setup();
    const random = seeded(3);
    const inputs = [1, 2].map(() => {
      const writer = new FastaWriter(random, 1);
      for (let i = 0; i < 4; i++) writer.record(`s${i}`, randomLetters(random, 1500 + i, 'ACGTN', 0.3), { width: 61, eol });
      return writer;
    });
    const runId = await search(coordinator, {
      program: 'blastn', query: { text: inputs[0]!.toString() }, subject: { text: inputs[1]!.toString() }, parameters: [], requestedThreads: 'auto',
    });
    const records = inputs.map((input) => input.records);
    const requests = [3, 0, 2].flatMap((position) => (['query', 'subject'] as const).map((source): ResidueRequest => ({
      runId, source, position, id: '', length: records[source === 'query' ? 0 : 1]![position]!.letters.length, intervals: [{ from: 2, to: 70 }, { from: 900, to: 1500 }],
    })));
    const wanted = requests.map(({ source, position }) => {
      const { letters } = records[source === 'query' ? 0 : 1]![position]!;
      return letters.slice(1, 70) + letters.slice(899, 1500);
    });
    expect(await text(read()(requests))).toBe(wanted.join(''));
    expect(reader.given.map(({ request, bytes }) => [request.reader.role, recordsOf(request), bytes])).toEqual(
      requests.map(({ source, position }) => {
        const { start, end } = records[source === 'query' ? 0 : 1]![position]!;
        return [source, [0], end - start];
      }),
    );
  });

  it('reads the records of an input that mixes a lone CR with LF in one pass over the whole input', async () => {
    const { coordinator, read, reader, data } = setup();
    const fasta = '>a\nACGT\n>b\rGGGG\n>c\nTTTT\n';
    const runId = await search(coordinator, { program: 'blastn', query: { text: '>q\nACGT\n' }, subject: { text: fasta }, parameters: [], requestedThreads: 'auto' });
    const { records } = find(coordinator, runId)!.snapshot.subject;
    const open = vi.spyOn(data, 'openResidues');
    const requests = Array.from(records.lengths, (length, position): ResidueRequest => ({ runId, source: 'subject', position, id: '', length, intervals: [{ from: 1, to: length }] }));
    await text(read()(requests));
    expect(reader.given.map(({ request, bytes }) => [recordsOf(request), bytes])).toEqual([[[0, 1, 2], fasta.length]]);
    // A step back starts another pass, over the same Blob: the caller's order is what makes it one (`extractionFasta`).
    reader.given.length = 0;
    await text(read()([requests[2]!, requests[0]!, requests[1]!]));
    expect(reader.given.map(({ request }) => recordsOf(request))).toEqual([[2], [0, 1]]);
    const [whole, reads] = open.mock.calls[1]!;
    expect([whole.size, reads.map(({ start, end }) => [start, end])]).toEqual([fasta.length, [[0, fasta.length], [0, fasta.length]]]);
  });

  it('counts the records of an input as the engine read them, where it read them otherwise than the files alone', async () => {
    const { coordinator, read, reader, data } = setup();
    const scan = vi.spyOn(data, 'indexInput');
    // A file without a definition line goes on with the record before it; alone it is a record.
    const texts = { query: ['>a\nAC\n', 'GGGG\n', '>c\nTTTT\n', '>d\nCCCC\n'], subject: ['>x\nTT\n', 'AAA\n', '>y\nGGG\n'] };
    const runId = await search(coordinator, { program: 'blastn', query: await joined(data, texts.query), subject: await joined(data, texts.subject), parameters: [], requestedThreads: 'auto' });
    const { snapshot, record } = find(coordinator, runId)!;
    expect([snapshot.query, snapshot.subject].map(({ records }) => [...records.lengths])).toEqual([[2, 4, 4, 4], [2, 3, 3]]);
    const engineRead = {
      query: [{ id: 'a', length: 6 }, { id: 'c', length: 4 }, { id: 'd', length: 4 }],
      subject: [{ id: 'x', length: 5 }, { id: 'y', length: 3 }],
    };
    expect(record.readRecords).toEqual({ query: recordKeys(engineRead.query), subject: recordKeys(engineRead.subject) });
    const letters = { query: ['ACGGGG', 'TTTT', 'CCCC'], subject: ['TTAAA', 'GGG'] };
    /** The bytes of the engine's records: `>a\nAC\nGGGG\n`, … */
    const sizes = { query: [11, 8, 8], subject: [10, 7] };
    for (const source of ['query', 'subject'] as const) {
      reader.given.length = 0;
      const request = (position: number, length: number): ResidueRequest => ({ runId, source, position, id: '', length, intervals: [{ from: 1, to: length }] });
      const { length } = letters[source];
      // The table's second record is the file without a definition line, as long as the engine's second record.
      expect(await text(read()([request(1, letters[source][1]!.length)]))).toBe(letters[source][1]);
      expect(await text(read()(engineRead[source].map((key, position) => request(position, key.length))))).toBe(letters[source].join(''));
      expect(reader.given.map(({ request, bytes }) => [recordsOf(request), bytes])).toEqual([sizes[source][1], ...sizes[source]].map((bytes) => [[0], bytes]));
      await expect(text(read()([request(length, 3)]))).rejects.toThrow(`the ${source} of run 1 has no FASTA record ${length + 1}`);
    }
    // One index scan of each input gives the places of its records, over all of these files.
    expect(scan.mock.calls.map(([{ role }, bytes]) => [role, bytes.size])).toEqual([['query', texts.query.join('').length], ['subject', texts.subject.join('').length]]);
  });

  it('finds the records of an input whose snapshot does not say where they are, in one index scan', async () => {
    const { coordinator, read, data } = setup();
    const scan = vi.spyOn(data, 'indexInput');
    const runId = await search(coordinator, { program: 'blastn', query: { text: '>a\nAC\n>b\nGGGG\n' }, subject: { text: '>x\nTT\n' }, parameters: [], requestedThreads: 'auto' });
    withSnapshot(coordinator, runId, ({ query, ...rest }) => {
      const { recordStarts, recordEnds, ...input } = query;
      expect([recordStarts, recordEnds]).toEqual([Float64Array.of(0, 6), Float64Array.of(6, 14)]);
      return { ...rest, query: input };
    });
    const request = (position: number, length: number): ResidueRequest => ({ runId, source: 'query', position, id: '', length, intervals: [{ from: 1, to: length }] });
    expect(await text(read()([request(1, 4)]))).toBe('GGGG');
    expect(await text(read()([request(0, 2), request(1, 4)]))).toBe('ACGGGG');
    expect(scan).toHaveBeenCalledTimes(1);
  });

  it('says what a run of a session file is without: the sequences of an input, or its database', async () => {
    const { coordinator, engine, read } = setup();
    const runId = await search(coordinator, { program: 'blastn', query: { text: '>a\nAC\n' }, subject: { text: '>x\nTT\n' }, parameters: [], requestedThreads: 'auto' });
    withSnapshot(coordinator, runId, (snapshot) => ({ ...snapshot, query: { ...snapshot.query, bytes: new Uint8Array(), notHeld: { size: 6 } } }));
    const letters = text(read()([{ runId, source: 'query', position: 0, id: '', length: 2, intervals: [{ from: 1, to: 2 }] }]));
    await expect(letters).rejects.toThrow('run 1 was opened from a session file, which does not have the sequences of its query');
    await expect(coordinator.exportInput(runId, 'query')).rejects.toThrow('run 1 was opened from a session file, which does not have the sequences of its query');
    const ofDatabase = await search(coordinator, databaseSearch);
    withSnapshot(coordinator, ofDatabase, (snapshot) => ({ ...snapshot, database: { ...snapshot.database!, notHeld: true } }));
    engine.tools.length = 0;
    // It does not wait for the engine to say so.
    await expect(coordinator.lettersTurn(ofDatabase)).rejects.toThrow(`run 2 was opened from a session file, which does not have the files of its database ${databaseSearch.database!.name}`);
    await expect(coordinator.format(ofDatabase, '5')).rejects.toThrow('blast_formatter needs the files of the database');
    expect(engine.tools).toEqual([]);
  });

  it('reads an input as the program that searched, which a search strategy file can name', async () => {
    const { coordinator, data, reader } = setup();
    const runId = await search(coordinator, { program: 'blastx', query: { text: '>q\nACGTACGT\n' }, subject: { text: '>s\nACGT\n' }, parameters: [], requestedThreads: 'auto' });
    const { snapshot, record } = find(coordinator, runId)!;
    const run = { ...find(coordinator, runId)!, snapshot: { ...snapshot, strategy: { name: 's.asn', fileName: 'my.ss', size: 1, sha256: '0' } }, record: { ...record, program: 'tblastx' as const } };
    const file = openRunResidues({ run: () => run, lettersTurn: (...args) => coordinator.lettersTurn(...args), data });
    await text(file.read([{ runId, source: 'subject', position: 0, id: '', length: 4, intervals: [{ from: 1, to: 4 }] }]));
    file.close();
    expect(reader.given.map(({ request }) => request.reader.program)).toEqual(['tblastx']);
  });

  it('reads the records of the engine from the whole input where that mixes a lone CR with LF', async () => {
    const { coordinator, read, reader, data } = setup();
    const texts = ['>a\nAC\n', 'GG\rGG\n', '>c\nTTT\n'];
    const runId = await search(coordinator, { program: 'blastn', query: { text: '>q\nACGT\n' }, subject: await joined(data, texts), parameters: [], requestedThreads: 'auto' });
    const lengths = find(coordinator, runId)!.record.readRecords!.subject!.lengths;
    expect([...lengths]).toEqual([6, 3]);
    expect(await text(read()([0, 1].map((position) => ({ runId, source: 'subject', position, id: '', length: lengths[position]!, intervals: [{ from: 1, to: lengths[position]! }] }))))).toBe('ACGGGGTTT');
    expect(reader.given.map(({ request, bytes }) => [recordsOf(request), bytes])).toEqual([[[0, 1], texts.join('').length]]);
  });

  it('finds the records of the engine again after a scan that failed, and gives no letters where a scan finds others', async () => {
    const { coordinator, read, data } = setup();
    const runId = await search(coordinator, { program: 'blastn', query: { text: '>q\nACGT\n' }, subject: await joined(data, ['>a\nAC\n', 'GG\n', '>c\nTTT\n']), parameters: [], requestedThreads: 'auto' });
    const request: ResidueRequest = { runId, source: 'subject', position: 1, id: '', length: 3, intervals: [{ from: 1, to: 3 }] };
    const scan = vi.spyOn(data, 'indexInput');
    scan.mockRejectedValueOnce(new Error('the worker is gone'));
    await expect(text(read()([request]))).rejects.toThrow('the worker is gone');
    scan.mockResolvedValueOnce({ records: recordKeys([{ id: 'a', length: 4 }, { id: 'c', length: 2 }]), recordStarts: Float64Array.of(0, 9), recordEnds: Float64Array.of(9, 16) });
    await expect(text(read()([request]))).rejects.toThrow('the input of a sequence to extract is not read as the run read it: record 2 is "c" (length 3)');
    expect(await text(read()([request, request]))).toBe('TTTTTT');
    expect(scan).toHaveBeenCalledTimes(3);
  });

  it('ends at once when its signal is aborted during the index scan, whose places the next file takes', async () => {
    const { coordinator, read, data } = setup();
    const runId = await search(coordinator, { program: 'blastn', query: { text: '>q\nACGT\n' }, subject: await joined(data, ['>a\nAC\n', 'GG\n', '>c\nTTT\n']), parameters: [], requestedThreads: 'auto' });
    const request: ResidueRequest = { runId, source: 'subject', position: 0, id: '', length: 4, intervals: [{ from: 2, to: 4 }] };
    const scan = vi.spyOn(data, 'indexInput');
    const indexInput = scan.getMockImplementation() ?? DataService.prototype.indexInput.bind(data);
    let go!: () => void;
    scan.mockImplementationOnce(async (...args) => {
      await new Promise<void>((resolve) => (go = resolve));
      return indexInput(...args);
    });
    const stop = new AbortController();
    const first = text(read(stop.signal)([request]));
    await until(() => scan.mock.calls.length === 1);
    stop.abort(new Error('stopped'));
    await expect(first).rejects.toThrow('stopped');
    const second = text(read()([request]));
    go();
    expect(await second).toBe('CGG');
    expect(scan).toHaveBeenCalledTimes(1);
  });

  it('passes once over an input that is read whole for each reading together, given as one Blob to all of them', async () => {
    const { coordinator, open, data } = setup();
    const runId = await search(coordinator, {
      program: 'blastn', query: { text: '>q\nACGT\n' }, subject: { text: `>a\nAC\n>b\r${'A'.repeat((8 << 20) + 1)}\n>c\nGG\n` }, parameters: [], requestedThreads: 'auto',
    });
    const { records } = find(coordinator, runId)!.snapshot.subject;
    const opened = vi.spyOn(data, 'openResidues');
    const run = { runId, number: 1, program: 'blastn' } as const;
    const targets = [2, 0, 1, 0].map((s, rank) =>
      extractionTarget(run, { q_idx: 0, s_idx: s, rank, s_start: 1, s_end: 2 }, recordKeyAt(records, s)),
    );
    // The third HSP is of the second record; with a bound of two records the last two HSPs are read together.
    for (const [maxRecords, passes] of [[undefined, [[0, 1, 2]]], [2, [[0, 2], [1]]]] as const) {
      opened.mockClear();
      const file = open();
      const made = extractionFasta(planExtraction(targets, { kind: 'hit' }), file.read, undefined, maxRecords);
      expect((await text(made)).split('\n').filter((line) => /^[A-Z]/.test(line))).toEqual(['GG', 'AC', 'AA', 'AC']);
      const readings = opened.mock.calls.flatMap(([, reads]) => reads);
      expect(readings.map(({ records: wanted }) => wanted.map(({ record }) => record))).toEqual(passes);
      // Each call's Blob is the input once, which each of its readings reads whole.
      const { size } = opened.mock.calls[0]![0];
      expect(opened.mock.calls.map(([bytes, reads]) => [bytes.size, ...new Set(reads.map(({ start, end }) => `${start}-${end}`))])).toEqual(passes.map(() => [size, `0-${size}`]));
    }
  }, 40_000);

  it('gives the Data worker records of up to 8 MiB together, and a longer one alone', async () => {
    const { coordinator, read, data } = setup();
    const long = 'A'.repeat(9 << 20);
    const runId = await search(coordinator, {
      program: 'blastn', query: { text: '>q\nACGT\n' }, subject: { text: `>a\nAC\n>b\n${long}\n>c\nGT\n>d\nTT\n` }, parameters: [], requestedThreads: 'auto',
    });
    const open = vi.spyOn(data, 'openResidues');
    const requests = [2, long.length, 2, 2].map((length, position): ResidueRequest => ({ runId, source: 'subject', position, id: '', length, intervals: [{ from: 1, to: 2 }] }));
    expect(await text(read()(requests))).toBe('ACAAGTTT');
    expect(open.mock.calls.map(([, reads]) => reads.length)).toEqual([2, 2]);
  }, 20_000);

  // Line WPUB-SEQDL, step I3C: a Blob for each record kept 4,807 to 6,895 of them in the browser after a file of 5,000
  // subjects (+46 to +54 MiB there, 3.0 to 5.2 s against 0.5 to 0.8 s).
  it('gives the Data worker the bytes of the records read together as one Blob, each reading a range of it', async () => {
    const { coordinator, read, data } = setup();
    const fasta = '>a\nAC\n>b\nGTT\n>c\nTTTT\n';
    const runId = await search(coordinator, { program: 'blastn', query: { text: '>q\nACGT\n' }, subject: { text: fasta }, parameters: [], requestedThreads: 'auto' });
    const { records } = find(coordinator, runId)!.snapshot.subject;
    const open = vi.spyOn(data, 'openResidues');
    const requests = [0, 2].map((position): ResidueRequest => ({ runId, source: 'subject', position, id: '', length: records.lengths[position]!, intervals: [{ from: 1, to: 2 }] }));
    expect(await text(read()(requests))).toBe('ACTT');
    expect(open).toHaveBeenCalledTimes(1);
    const [bytes, reads] = open.mock.calls[0]!;
    expect(bytes).toBeInstanceOf(Blob);
    expect(await bytes.text()).toBe('>a\nAC\n>c\nTTTT\n');
    expect(reads.map(({ start, end }) => [start, end])).toEqual([[0, 6], [6, 14]]);
  });

  it('gives the Data worker 1,000 short records together at most', async () => {
    const { coordinator, read, data } = setup();
    const count = 2_100;
    const runId = await search(coordinator, {
      program: 'blastn', query: { text: '>q\nACGT\n' }, subject: { text: Array.from({ length: count }, (_, i) => `>${i}\n${'ACGT'[i % 4]}\n`).join('') }, parameters: [], requestedThreads: 'auto',
    });
    const open = vi.spyOn(data, 'openResidues');
    const requests = Array.from({ length: count }, (_, position): ResidueRequest => ({ runId, source: 'subject', position, id: '', length: 1, intervals: [{ from: 1, to: 1 }] }));
    expect(await text(read()(requests))).toBe('ACGT'.repeat(count / 4));
    expect(open.mock.calls.map(([, reads]) => reads.length)).toEqual([1_000, 1_000, 100]);
  }, 20_000);

  it('names what it cannot read: no such run, no FASTA record', async () => {
    const { coordinator, read } = setup();
    const runId = await search(coordinator, proteinSearch);
    await expect(text(read()([query('gone', 0, 10, 1, 2)]))).rejects.toThrow('not in this session');
    await expect(text(read()([query(runId, 2, 10, 1, 2)]))).rejects.toThrow('the query of run 1 has no FASTA record 3');
    await expect(text(read()([{ ...query(runId, 1, 10, 1, 2), source: 'subject' }]))).rejects.toThrow('the subject of run 1 has no FASTA record 2');
  });

  it('reads nothing once its signal is aborted, and ends with its reason', async () => {
    const { coordinator, read, data } = setup();
    const runId = await search(coordinator, proteinSearch);
    const stop = new AbortController();
    const open = vi.spyOn(data, 'openResidues');
    const reading = read(stop.signal)([query(runId, 0, 10, 1, 5), query(runId, 1, 4, 1, 4)])[Symbol.asyncIterator]();
    stop.abort(new Error('stopped'));
    await expect(reading.next()).rejects.toThrow('stopped');
    expect(open).not.toHaveBeenCalled();
  });

  it('ends once its signal is aborted between two parts, of an input and of a database', async () => {
    const { coordinator, read } = setup();
    const length = 3 << 20;
    const long = await search(coordinator, { program: 'blastn', query: { text: '>q\nACGT\n' }, subject: { text: `>s\n${'A'.repeat(length)}\n` }, parameters: [], requestedThreads: 'auto' });
    const database = await search(coordinator, databaseSearch);
    // One blastdbcmd gives the letters of a sequence once, so the second reading of it is another blastdbcmd.
    const twice = [subject(database, 0, [1, 500]), subject(database, 0, [1, 500])];
    for (const requests of [[{ runId: long, source: 'subject', position: 0, id: '', length, intervals: [{ from: 1, to: length }] } as const], twice]) {
      const { source } = requests[0]!;
      const stop = new AbortController();
      let letters = 0;
      const reading = (async () => {
        for await (const chunk of read(stop.signal)(requests)) {
          letters += chunk.length;
          stop.abort(new Error(`stopped in the ${source}`));
        }
      })();
      await expect(reading).rejects.toThrow(`stopped in the ${source}`);
      expect(letters).toBeGreaterThan(0);
      expect(letters).toBeLessThan(requests.flatMap(({ intervals }) => intervals).reduce((sum, { from, to }) => sum + to - from + 1, 0));
    }
  });
});

describe('the letters of the subjects of a -db run', () => {
  /** The alias file of the sequences of OIDs `first` to `last` of the database of `databaseSearch`, of one volume, with their OID list. */
  const alias = (first: number, last: number) => ({ 'sequence_0.pal': `TITLE sequence_0\nDBLIST "my dbs/nr"\nOIDLIST sequence_0.msk\nFIRST_OID ${first + 1}\nLAST_OID ${last + 1}\n` });
  /** The run of blastdbcmd that names the volumes of the database (-info), once a turn, before the first that reads its sequences. */
  const info = (files: readonly string[]) => ({ argv: ['blastdbcmd', '-db', '"my dbs/nr"', '-dbtype', 'prot', '-info'], files, aliases: {}, blastdb: 'my dbs' });
  const made = ['sequence_0.pal', 'sequence_0.msk'];

  it('asks one blastdbcmd for their letters and titles on the run\'s files and an alias file for each where the database has no file of IDs, and where it has one first one for their titles by their IDs on those, between the letters of an input', async () => {
    const { coordinator, engine, read, data } = setup();
    const runId = await search(coordinator, databaseSearch);
    const letters = await text(read()([query(runId, 0, 10, 2, 4), subject(runId, 1, [5, 9], [300, 320]), subject(runId, 0, [1, 500]), query(runId, 1, 4, 1, 2)]));
    expect(letters).toBe('KVL' + PROTEIN[1].slice(4, 9) + PROTEIN[1].slice(299, 320) + PROTEIN[0] + 'MK');
    const files = ['my dbs/nr.pin', 'my dbs/nr.phr', 'my dbs/nr.psq'];
    // Not by IDs, which blastdbcmd would refuse with a line for each; after the volumes of the database, here one, which has
    // all of them: one alias file and its OID list.
    expect(engine.tools).toEqual([
      info(files),
      { argv: ['blastdbcmd', '-db', 'sequence_0', '-dbtype', 'prot', '-entry', 'all', '-outfmt', LINES_TITLES], files: [...files, ...made], aliases: alias(0, 1), blastdb: 'my dbs' },
    ]);
    // Where it has IDs, one for the titles of all of them and one for the letters of each run.
    engine.tools.length = 0;
    engine.titlesByIds = `0 A1.1 one\n1 A2.1 two\n`;
    const withIds = await search(coordinator, idsSearch);
    expect(await text(read()([subject(withIds, 1, [5, 9]), subject(withIds, 0, [1, 500])]))).toBe(PROTEIN[1].slice(4, 9) + PROTEIN[0]);
    expect(engine.tools).toEqual([
      {
        argv: ['blastdbcmd', '-db', '"my dbs/nr"', '-dbtype', 'prot', '-entry_batch', 'sequence_shown.txt', '-outfmt', TITLES],
        files: [...files, 'my dbs/nr.pos', 'sequence_shown.txt'],
        aliases: {},
        blastdb: 'my dbs',
      },
      info([...files, 'my dbs/nr.pos']),
      {
        argv: ['blastdbcmd', '-db', 'sequence_0', '-dbtype', 'prot', '-entry', 'all', '-outfmt', '%f', '-ctrl_a', '-line_length', '500'],
        files: [...files, 'my dbs/nr.pos', ...made],
        aliases: alias(0, 1),
        blastdb: 'my dbs',
      },
    ]);
    // A database with a file of IDs that refuses them reads as one without (the fake's refuses them).
    engine.tools.length = 0;
    delete engine.titlesByIds;
    expect(await text(read()([subject(withIds, 1, [5, 9])]))).toBe(PROTEIN[1].slice(4, 9));
    expect(engine.tools.map(({ argv }) => argv.slice(-2).join(' '))).toEqual([`-outfmt ${TITLES}`, 'prot -info', `-outfmt ${LINES_TITLES}`]);
    await vi.waitFor(() => expect(toolRuns(data).size).toBe(0));
    await vi.waitFor(() => expect(coordinator.state.get().letters).toEqual([]));
  });

  it('reads the database of each run together, in one turn of the engine', async () => {
    const { coordinator, engine, read } = setup();
    const runs = [await search(coordinator, databaseSearch), await search(coordinator, databaseSearch)] as const;
    const shown: unknown[] = [];
    coordinator.state.subscribe(() => shown.push(coordinator.state.get().letters));
    engine.order.length = 0;
    const letters = await text(read()([subject(runs[0], 0, [1, 500]), subject(runs[0], 1, [7, 9]), subject(runs[1], 0, [2, 3]), subject(runs[1], 1, [1, 4])]));
    expect(letters).toBe(PROTEIN[0] + PROTEIN[1].slice(6, 9) + PROTEIN[0].slice(1, 3) + PROTEIN[1].slice(0, 4));
    // The volumes of the database of each run, then their letters and titles in one blastdbcmd: the database has no file of IDs.
    expect(engine.order).toEqual(['blastdbcmd', 'blastdbcmd', 'blastdbcmd', 'blastdbcmd']);
    await vi.waitFor(() => expect(coordinator.state.get().letters).toEqual([]));
    const turns = [...new Set(shown.map((each) => JSON.stringify(each)))];
    expect(turns).toEqual([[{ runId: runs[0], runNumber: 1 }], [{ runId: runs[0], runNumber: 1, startedAt: 1000 }], [{ runId: runs[1], runNumber: 2, startedAt: 1000 }], []].map((each) => JSON.stringify(each)));
  });

  it('keeps the engine from one reading of a file to the next, and gives it back at the end of the file', async () => {
    const { coordinator, engine, open } = setup();
    const runId = await search(coordinator, databaseSearch);
    engine.order.length = 0;
    const file = open();
    expect(await text(file.read([subject(runId, 0, [1, 4])]))).toBe('FAKE');
    const next = await search(coordinator, databaseSearch, 'queued');
    expect(await text(file.read([subject(runId, 1, [1, 4])]))).toBe('AKEF');
    // The volumes once in the turn, then one for each reading.
    expect(engine.order).toEqual(['blastdbcmd', 'blastdbcmd', 'blastdbcmd']);
    expect(coordinator.state.get().letters).toEqual([{ runId, runNumber: 1, startedAt: 1000 }]);
    file.close();
    file.close();
    await reached(coordinator, next, 'completed');
    expect(coordinator.state.get().letters).toEqual([]);
    await expect(text(file.read([subject(runId, 1, [1, 4])]))).rejects.toThrow('the turn of the engine has ended');
    expect(engine.order).toEqual(['blastdbcmd', 'blastdbcmd', 'blastdbcmd', next]);
  });

  it('shows that LOSAT works from the start of its first blastdbcmd to the end of the file', async () => {
    const { coordinator, engine, open } = setup();
    const runId = await search(coordinator, databaseSearch);
    engine.holdTools = true;
    const file = open();
    const reading = text(file.read([subject(runId, 0, [1, 4])]));
    await vi.waitFor(() => expect(engine.tools).toHaveLength(1));
    // The engine has not started it: its file may still not download.
    expect([coordinator.isBusy(), coordinator.hasStarted()]).toEqual([true, false]);
    engine.holdTools = false;
    engine.release();
    expect(await reading).toBe('FAKE');
    expect([coordinator.isBusy(), coordinator.hasStarted()]).toEqual([true, true]);
    file.close();
    await vi.waitFor(() => expect([coordinator.isBusy(), coordinator.hasStarted()]).toEqual([false, false]));
  });

  it('takes no turn of the engine for a file that reads no database', async () => {
    const { coordinator, open } = setup();
    const runId = await search(coordinator, databaseSearch);
    const turn = vi.spyOn(coordinator, 'lettersTurn');
    const file = open();
    expect(await text(file.read([query(runId, 1, 4, 1, 4)]))).toBe('MKKK');
    file.close();
    expect(turn).not.toHaveBeenCalled();
  });

  it('writes the FASTA of a plan on a database', async () => {
    const { coordinator, read, data } = setup();
    const runId = await search(coordinator, databaseSearch);
    const { snapshot } = find(coordinator, runId)!;
    const hits = await data.readHits(runId);
    const run = { runId, number: snapshot.number, program: snapshot.program, database: true } as const;
    const targets = hits.map((hit) => extractionTarget(run, { ...hit, round: 0 }, { id: `s${hit.s_idx}`, length: hit.subject_length! }));
    const plan = planExtraction(targets, { kind: 'hit' });
    const lines = (await text(extractionFasta(plan, read()))).split('\n').filter((line) => line !== '' && !line.startsWith('>')).join('');
    expect(plan.pieces.length).toBeGreaterThan(1);
    expect(lines).toBe(plan.pieces.map(({ position, interval }) => PROTEIN[position]!.slice(interval.actual.from - 1, interval.actual.to)).join(''));
  });

  it('waits for the run that has the engine, and goes before the runs that wait', async () => {
    const { coordinator, engine, read } = setup();
    const runId = await search(coordinator, databaseSearch);
    engine.holdSearches = true;
    const running = await search(coordinator, databaseSearch, 'preparing');
    const waiting = await search(coordinator, databaseSearch, 'queued');
    const letters = text(read()([subject(runId, 0, [1, 4])]));
    await vi.waitFor(() => expect(coordinator.state.get().letters).toEqual([{ runId, runNumber: 1 }]));
    engine.holdSearches = false;
    engine.release();
    expect(await letters).toBe('FAKE');
    await reached(coordinator, waiting, 'completed');
    expect(engine.order).toEqual([runId, running, 'blastdbcmd', 'blastdbcmd', waiting]);
  });

  it('is told to a screen reader as "Waiting for run N" first, while a run has the engine, then as read, then as saved', async () => {
    const { coordinator, engine, data } = setup();
    const runId = await search(coordinator, databaseSearch);
    engine.holdSearches = true;
    const running = await search(coordinator, databaseSearch, 'preparing');
    const saved: SavedFile[] = [];
    const files = new SequenceFiles({
      runs: coordinator.state,
      residues: { run: (id) => find(coordinator, id), lettersTurn: (...args) => coordinator.lettersTurn(...args), data },
      downloader: memoryDownloader((file) => saved.push(file)),
    });
    // The page's state, as useStore gives it, and what the status region is told, each telling once.
    const state = shallowRef(files.state.get());
    const app = shallowRef(coordinator.state.get());
    const unsubscribe = [files.state.subscribe((now) => (state.value = now)), coordinator.state.subscribe((now) => (app.value = now))];
    const toldTexts: string[] = [];
    const scope = effectScope();
    const page = scope.run(() => {
      watch(told.status, ({ text }) => text !== '' && toldTexts.push(text), { flush: 'sync' });
      return fastaFiles(files, state, app);
    })!;
    try {
      const source = {
        id: { runId, qIdx: 0, round: 0, rank: 1 },
        run: { runId, number: 1, program: 'blastp', database: true },
        subject: { position: 0, id: 's0', length: PROTEIN[0].length, unit: 'aa' },
        coordinates: { s_start: 1, s_end: 4 },
      } as const;
      page.extract('list', { sources: [source], fileName: 'run-1.aligned.fa', region: { kind: 'hit' } });
      // The file is under way from the call, and a second one is refused; `busy` comes with its writing, once its code has loaded.
      expect(files.state.get()).not.toHaveProperty('busy');
      expect(await files.extract({ sources: [source], fileName: 'run-1.sequences.fa', region: { kind: 'whole' } })).toEqual({ ok: false, message: 'Another FASTA file is being written. Wait until it ends.' });
      await vi.waitFor(() => expect(coordinator.state.get().letters).toEqual([{ runId, runNumber: 1 }]));
      const waiting = `Waiting for run ${find(coordinator, running)!.snapshot.number}`;
      await vi.waitFor(() => expect(toldTexts).toEqual([waiting]));
      engine.holdSearches = false;
      engine.release();
      await vi.waitFor(() => expect(page.asked.value?.result?.ok).toBe(true));
      await vi.waitFor(() => expect(toldTexts.at(-1)).toMatch(/^Saved run-1\.aligned\.fa: 1 sequence, /));
      expect(toldTexts.slice(0, -1)).toEqual([waiting, 'Reading the sequences…']);
      expect(new TextDecoder().decode(saved[0]!.bytes).split('\n')[1]).toBe('FAKE');
    } finally {
      scope.stop();
      for (const stop of unsubscribe) stop();
    }
  });

  it('is ended by its signal while it waits, and while it runs; the queue goes on', async () => {
    const { coordinator, engine, read, data } = setup();
    const runId = await search(coordinator, databaseSearch);
    engine.holdSearches = true;
    const running = await search(coordinator, databaseSearch, 'preparing');
    const first = new AbortController();
    const queued = text(read(first.signal)([subject(runId, 0, [1, 4])]));
    await vi.waitFor(() => expect(coordinator.state.get().letters).toHaveLength(1));
    first.abort(new Error('not wanted'));
    await expect(queued).rejects.toThrow('not wanted');
    expect(coordinator.state.get().letters).toEqual([]);
    engine.holdSearches = false;
    engine.release();
    await reached(coordinator, running, 'completed');
    expect(engine.tools).toEqual([]);

    engine.holdTools = true;
    const second = new AbortController();
    const reading = text(read(second.signal)([subject(runId, 0, [1, 4])]));
    await vi.waitFor(() => expect(engine.tools).toHaveLength(1));
    expect(coordinator.state.get().letters).toEqual([{ runId, runNumber: 1, startedAt: 1000 }]);
    second.abort(new Error('nor this'));
    await expect(reading).rejects.toThrow('nor this');
    engine.holdTools = false;
    await vi.waitFor(() => expect(toolRuns(data).size).toBe(0));
    expect(await text(read()([subject(runId, 1, [1, 4])]))).toBe('AKEF');
    await expect(text(read(AbortSignal.abort(new Error('before')))([subject(runId, 0, [1, 4])]))).rejects.toThrow('before');
  });

  it('is ended by its signal between two readings', async () => {
    const { coordinator, open } = setup();
    const runId = await search(coordinator, databaseSearch);
    const stop = new AbortController();
    const file = open(stop.signal);
    expect(await text(file.read([subject(runId, 0, [1, 4])]))).toBe('FAKE');
    const next = await search(coordinator, databaseSearch, 'queued');
    stop.abort(new Error('not wanted'));
    await reached(coordinator, next, 'completed');
    await expect(text(file.read([subject(runId, 0, [1, 4])]))).rejects.toThrow('not wanted');
  });

  it('gives the engine to the next run only when its stopped blastdbcmd has ended, so that this run can be cancelled', async () => {
    const { coordinator, engine, read } = setup();
    const runId = await search(coordinator, databaseSearch);
    engine.holdTools = true;
    const stop = new AbortController();
    const reading = text(read(stop.signal)([subject(runId, 0, [1, 4])]));
    await vi.waitFor(() => expect(engine.tools).toHaveLength(1));
    engine.holdSearches = true;
    const next = await search(coordinator, databaseSearch, 'queued');
    stop.abort(new Error('not wanted'));
    await expect(reading).rejects.toThrow('not wanted');
    await reached(coordinator, next, 'preparing');
    await coordinator.cancel(next);
    await reached(coordinator, next, 'cancelled');
    expect(coordinator.state.get().letters).toEqual([]);
  });

  it('lets the output go where the reading is left early', async () => {
    const { coordinator, engine, read, data } = setup();
    const runId = await search(coordinator, databaseSearch);
    for await (const chunk of read()([subject(runId, 0, [1, 500]), subject(runId, 1, [1, 320]), subject(runId, 0, [1, 4])])) {
      // The letters of one blastdbcmd come together; the third request needs others, which are not run.
      expect(chunk.length).toBe(820);
      break;
    }
    expect(engine.tools.map(({ argv }) => argv.at(-1))).toEqual(['-info', LINES_TITLES]);
    await vi.waitFor(() => expect(coordinator.state.get().letters).toEqual([]));
    await vi.waitFor(() => expect(toolRuns(data).size).toBe(0));
  });

  it('reads the database of a completed run whose archive and results are gone; a failed run keeps no files', async () => {
    const { coordinator, read, data } = setup();
    const commit = data.commitRun.bind(data);
    vi.spyOn(data, 'commitRun').mockImplementation(async (id) => ({ ...(await commit(id)), archiveLost: { reason: 'failed', error: 'no space' } }) as never);
    const runId = await search(coordinator, databaseSearch);
    await expect(coordinator.format(runId, '5')).rejects.toThrow('is not stored');
    await data.deleteRun(runId);
    expect(await text(read()([subject(runId, 0, [1, 4])]))).toBe('FAKE');
    vi.spyOn(data, 'commitRun').mockRejectedValue(new Error('no space'));
    const failed = await search(coordinator, databaseSearch, 'failed');
    await expect(text(read()([subject(failed, 0, [1, 4])]))).rejects.toThrow('the files of the database that the run searched are not kept');
  });

  it('asks blastdbcmd for the length of a sequence that is read by ranges before each of them and for its titles with the first only, but for no letters once the reading has ended', async () => {
    const { coordinator, engine, read, data } = setup();
    const runId = await search(coordinator, idsSearch);
    const length = DATABASE_RUN_LETTERS + 1;
    const long: ResidueRequest = { ...subject(runId, 0, [1, 2], [length - 1, length]), length };
    const asked: string[] = [];
    let says = `0 ${length}\n`;
    const fake = engine.runTool.bind(engine);
    vi.spyOn(engine, 'runTool').mockImplementation(async (argv, options) => {
      if (argv.includes('-info')) {
        asked.push('-info');
        return fake(argv, options);
      }
      const range = argv.includes('-range') ? argv[argv.indexOf('-range') + 1] : undefined;
      asked.push(`${range ?? 'whole'} ${argv[argv.indexOf('-outfmt') + 1]}`);
      const whole = argv.includes(TITLES) ? '0 A1.1 a long\n' : says;
      await options?.sinks?.onStdout?.(new TextEncoder().encode(range === undefined ? whole : `>a:${range} long\n${range === '1-2' ? 'M*' : '-K'}\n`));
      return { status: 0, stdout: new Blob(), stderr: new Blob(), files: [] };
    });
    const titles: (readonly [number, string])[] = [];
    let letters = '';
    for await (const chunk of read()([long], (k, title) => titles.push([k, `${letters.length}: ${new TextDecoder().decode(bytesOf(title))}`]))) letters += new TextDecoder().decode(chunk);
    expect(letters).toBe('M*-K');
    // Once, though the sequence has two ranges, and before its letters.
    expect(titles).toEqual([[0, '0:  a long']]);
    // %t once, for the first range; the volumes once.
    expect(asked.splice(0)).toEqual([`whole ${TITLES}`, '-info', 'whole %o %l', '1-2 %f', 'whole %o %l', `${length - 1}-${length} %f`]);
    says = `0 ${length - 1}\n`;
    await expect(text(read()([long]))).rejects.toThrow('blastdbcmd gave another length of the sequence: the database is not the one that was searched');
    expect(asked.splice(0)).toEqual([`whole ${TITLES}`, '-info', 'whole %o %l']);
    await vi.waitFor(() => expect(toolRuns(data).size).toBe(0));

    says = `0 ${length}\n`;
    const stop = new AbortController();
    const range = data.readToolOutputRange.bind(data);
    let reads = 0;
    vi.spyOn(data, 'readToolOutputRange').mockImplementation(async (...args) => {
      const output = await range(...args);
      // The reading ends with the output of the length, which comes after those of the titles and of the volumes.
      if (++reads === 3) stop.abort(new Error('not wanted'));
      return output;
    });
    await expect(text(read(stop.signal)([long]))).rejects.toThrow('not wanted');
    await vi.waitFor(() => expect(coordinator.state.get().letters).toEqual([]));
    expect(asked).toEqual([`whole ${TITLES}`, '-info', 'whole %o %l']);
  });

  it('gives no letters, but the reason, where blastdbcmd does not give what was asked for', async () => {
    const { coordinator, engine, read, data } = setup();
    const runId = await search(coordinator, idsSearch);
    const other = 'the database is not the one that was searched';
    // Of a database with IDs, whose titles come by them, before the FASTA.
    engine.titlesByIds = '0 A1.1 one\n';
    await expect(text(read()([{ ...subject(runId, 0, [1, 4]), length: 501 }]))).rejects.toThrow(`blastdbcmd gave 500 letters, not the 501 asked for, of the sequence of OID 0: ${other}`);
    const output = async (stdout: string, stderr = '', status = 0) => {
      engine.output = { stdout, stderr, status };
      return text(read()([subject(runId, 0, [1, 4])]));
    };
    await expect(output(`>a\n${PROTEIN[0]}\n>b\nA\n`)).rejects.toThrow(`blastdbcmd gave more than the sequences asked for: ${other}`);
    await expect(output('')).rejects.toThrow(`blastdbcmd did not give the sequence of OID 0 with its 500 letters: ${other}`);
    await expect(output(`>a\n${PROTEIN[0]}\n`, 'Error: [blastdbcmd] a word\n', 1)).rejects.toThrow(/^Error: \[blastdbcmd\] a word$/);
    await expect(output('', '', 3)).rejects.toThrow('blastdbcmd ended with exit status 3');
    expect(await output(`>a\n${PROTEIN[0]}\n`)).toBe('FAKE');
    // An output of more bytes than the sequences and their definition lines are read of is not read.
    const reads = vi.spyOn(data, 'readToolOutputRange');
    const most = 501 + (256 << 20);
    const answer = data.toolOutput.bind(data);
    vi.spyOn(data, 'toolOutput').mockImplementation(async (...args) => {
      const given = await answer(...args);
      // Of the blastdbcmd of the sequences, not of the one before it that names the volumes.
      const volumes = engine.tools.at(-1)?.argv.includes('-info') === true;
      return given.ok && given.summary !== undefined && !volumes ? { ...given, summary: { ...given.summary, stdoutSize: most + 1 } } : given;
    });
    await expect(output(`>a\n${PROTEIN[0]}\n`)).rejects.toThrow(`blastdbcmd gave ${most + 1} bytes for these sequences, more than the ${most} that are read at once: choose fewer sequences`);
    // Only the output that names the volumes.
    expect(reads).toHaveBeenCalledTimes(1);
    await vi.waitFor(() => expect(toolRuns(data).size).toBe(0));
  });
});

describe('the titles of the records of a run', () => {
  const titled = (request: ResidueRequest, id: string): ResidueRequest => ({ ...request, id });
  /**
   * The titles that a reading gives, by the place of their requests, each before the first of its request's letters: what
   * follows the ID, or `{ alone }`, the definition line of a sequence of a database without IDs of its own (`TitleAlone`).
   */
  async function titlesOf(file: RunResidues, requests: readonly ResidueRequest[]): Promise<readonly (string | { readonly alone: string })[]> {
    const titles: (string | { readonly alone: string })[] = [];
    const starts = requests.map((_, k) => requests.slice(0, k).flatMap(({ intervals }) => intervals).reduce((sum, { from, to }) => sum + to - from + 1, 0));
    let letters = 0;
    const onTitle = (k: number, title: RecordTitle): void => {
      expect(titles).toHaveLength(k);
      expect(letters).toBeLessThanOrEqual(starts[k]!);
      const text = (bytes: Uint8Array): string => new TextDecoder('latin1').decode(bytes);
      titles.push(title instanceof Uint8Array ? text(title) : { alone: text(title.alone) });
    };
    for await (const chunk of file.read(requests, onTitle)) {
      letters += chunk.length;
      // The titles of the requests whose letters have begun.
      expect(titles.length).toBeGreaterThanOrEqual(starts.filter((start) => start < letters).length);
    }
    return titles;
  }

  it.each<LineEnd>(['\n', '\r\n', '\r'])('are the definition lines of an input without their IDs, for lines ended by %j', async (eol) => {
    const { coordinator, open } = setup();
    // The definitions after ^A are of other records with the same letters.
    const lines = ['>q1 first  title ', '>q2', '> q3\ttab', '>q4 one\x01q5 two', '>  q6   three', '>q7   '];
    const fasta = lines.flatMap((line) => [line, 'MKVLAA']).join(eol) + eol;
    const runId = await search(coordinator, { program: 'blastp', query: { text: fasta }, subject: { text: '>s1 of the subject\nMKVLAA\n' }, parameters: [], requestedThreads: 'auto' });
    const file = open();
    const requests = lines.map((_, position) => query(runId, position, 6, 1, 6));
    expect(await titlesOf(file, [...requests, { ...query(runId, 0, 6, 1, 6), source: 'subject' }])).toEqual(['first  title', '', '', 'one', '  three', '', 'of the subject']);
    // As a file of some of them asks.
    expect(await titlesOf(file, [requests[0]!, requests[4]!])).toEqual(['first  title', '  three']);
    file.close();
  });

  it("are the titles that NCBI's reader keeps of a -subject record, after the ID and its space", async () => {
    // BLAST+ 2.17.0 `blastn -query q.fa -subject s.fa -outfmt 11` (2026-12-22): the `title` of each subject Bioseq, which
    // begins with the ID that the results show (outfmt 6 sseqid). The spaces around the line go; those in it stay; a TAB
    // ends the line that the reader keeps.
    const ncbi: ReadonlyArray<readonly [defline: string, title: string]> = [
      ['>s1   spaced   title  ', 's1   spaced   title'],
      ['>s2\ttabbed\ttitle\t', 's2'],
      ['> s3 after a space', 's3 after a space'],
      ['>s4', 's4'],
      ['>s5 plain title', 's5 plain title'],
      ['>s6  ', 's6'],
    ];
    const { coordinator, open } = setup();
    const subject = ncbi.map(([defline]) => `${defline}\nACGTACGTAC\n`).join('');
    const runId = await search(coordinator, { program: 'blastn', query: { text: '>q1\nACGTACGTAC\n' }, subject: { text: subject }, parameters: [], requestedThreads: 'auto' });
    const requests = ncbi.map((_, position) => ({ ...query(runId, position, 10, 1, 10), source: 'subject' as const }));
    // The file's header is `>{id} {title}` (DECISIONS 69): NCBI's title without its first word and the space after it.
    expect(await titlesOf(open(), requests)).toEqual(ncbi.map(([, title]) => title.slice(title.split(' ')[0]!.length + 1)));
  });

  it('are none for a record without a definition line', async () => {
    const { coordinator, open } = setup();
    const runId = await search(coordinator, { program: 'blastp', query: { text: 'MKVLAA\n' }, subject: { text: '>s1\nMKVLAA\n' }, parameters: [], requestedThreads: 'auto' });
    expect(await titlesOf(open(), [query(runId, 0, 6, 1, 6)])).toEqual(['']);
  });

  it('of the subjects of a database come from a blastdbcmd of their titles by their IDs before that of their letters, of the line with the ID that the results show', async () => {
    const { coordinator, engine, open } = setup();
    const runId = await search(coordinator, databaseSearch);
    const withIds = await search(coordinator, idsSearch);
    const file = open();
    // Of a sequence of a database without IDs of its own, the definition line as the database keeps it (blastdbcmd -entry
    // writes `>` and the line), whatever ID the results show.
    expect(await titlesOf(file, [query(runId, 1, 4, 1, 2), subject(runId, 0, [1, 4], [6, 9]), subject(runId, 1, [1, 4]), query(runId, 0, 10, 1, 2)])).toEqual([
      '',
      { alone: fakeDatabaseTitle(0) },
      { alone: fakeDatabaseTitle(1) },
      '',
    ]);
    // Its database has no file of IDs: they come with the letters, after its volumes.
    expect(engine.tools.map(({ argv }) => argv.slice(1, 3))).toEqual([['-db', '"my dbs/nr"'], ['-db', 'sequence_0']]);
    const asked: string[] = [];
    const fake = engine.runTool.bind(engine);
    vi.spyOn(engine, 'runTool').mockImplementation(async (argv, options) => {
      if (argv.includes('-info')) return fake(argv, options);
      const format = argv[argv.indexOf('-outfmt') + 1];
      asked.push(`${argv[argv.indexOf('-db') + 1]}: ${format}`);
      const stdout = format === '%f' ? `>A1.1 one\x01B1.1 two\n${PROTEIN[0]}\n>A2.1 three\n${PROTEIN[1]}\n` : '0 A1.1 one\n0 B1.1 two\n1 A2.1 three\n';
      await options?.sinks?.onStdout?.(new TextEncoder().encode(stdout));
      return { status: 0, stdout: new Blob(), stderr: new Blob(), files: [] };
    });
    expect(await titlesOf(file, [titled(subject(withIds, 0, [1, 4]), 'B1.1'), titled(subject(withIds, 1, [1, 4]), 'A2.1')])).toEqual([' two', ' three']);
    expect(asked).toEqual([`"my dbs/nr": ${TITLES}`, 'sequence_0: %f']);
    file.close();
  });
});

describe('the fake\'s blastdbcmd, as NCBI\'s answers', () => {
  const file = (name: string, text = '') => ({ name, file: new File([text], name) });
  const one = (oid: number, extra = 0) => file(`a${oid}.nal`, `TITLE a\nDBLIST "my dbs/nt"\nFIRST_OID ${oid + 1 + extra}\nLAST_OID ${oid + 1 + extra}\n`);
  const DNA = [fakeDatabaseLetters(0, false), fakeDatabaseLetters(1, false)] as const;
  const run = async (argv: readonly string[], files = [file('my dbs/nt.nin'), one(0), one(1)]) => {
    let stdout = '';
    let stderr = '';
    const add = (bytes: Uint8Array) => new TextDecoder().decode(bytes);
    const { status } = await new FakeEngine().runTool(['blastdbcmd', '-dbtype', 'nucl', ...argv], {
      directory: files, sinks: { onStdout: async (bytes) => void (stdout += add(bytes)), onStderr: async (bytes) => void (stderr += add(bytes)) },
    } as ToolRunOptions);
    return { stdout, stderr, status };
  };
  const all = ['-entry', 'all', '-outfmt', '%o %l %s'];

  it('gives one line for each sequence of the alias files, by ascending OID', async () => {
    expect(await run(['-db', 'a1 a0 a1', ...all])).toEqual({ stdout: `0 500 ${DNA[0]}\n1 320 ${DNA[1]}\n`, stderr: '', status: 0 });
    expect(await run(['-db', '"my dbs/nt"', ...all])).toEqual({ stdout: `0 500 ${DNA[0]}\n1 320 ${DNA[1]}\n`, stderr: '', status: 0 });
    // A FIRST_OID and LAST_OID counted from 0 would give the sequence before.
    expect((await run(['-db', 'a1', ...all], [file('my dbs/nt.nin'), one(1, -1)])).stdout).toBe(`0 500 ${DNA[0]}\n`);
  });

  it('keeps the OIDs of an OID list, counted from the first OID of its one volume, and names that volume with -info', async () => {
    const listed = (bytes: Uint8Array<ArrayBuffer>) => [file('my dbs/nt.nin'), file('b.nal', 'TITLE b\nDBLIST "my dbs/nt"\nOIDLIST b.msk\n'), { name: 'b.msk', file: new File([bytes], 'b.msk') }];
    expect((await run(['-db', 'b', ...all], listed(oidList([1])))).stdout).toBe(`1 320 ${DNA[1]}\n`);
    expect((await run(['-db', 'b', ...all], listed(oidList([0, 1])))).stdout).toBe(`0 500 ${DNA[0]}\n1 320 ${DNA[1]}\n`);
    // The header gives the last OID of the list: a bit after it keeps nothing.
    expect((await run(['-db', 'b', ...all], listed(new Uint8Array([0, 0, 0, 0, 0xc0, 0, 0, 0])))).stdout).toBe(`0 500 ${DNA[0]}\n`);
    const { stdout, stderr, status } = await run(['-db', '"my dbs/nt" a0', '-info']);
    expect([stdout.slice(stdout.indexOf('\nVolumes:\n')), stderr, status]).toEqual(['\nVolumes:\n\tmy dbs/nt\n', '', 0]);
    expect(await run(['-db', 'b', '-info'])).toEqual({ stdout: '', stderr: 'LOSAT database error: No alias or index file found for nucleotide database [b]\n', status: 2 });
  });

  it('gives the FASTA of a database without IDs, a range before the definition line', async () => {
    const [first, second] = [0, 1].map(fakeDatabaseTitle);
    expect((await run(['-db', 'a1 a0', '-entry', 'all', '-outfmt', '%f'])).stdout).toBe(`>${first}\n${DNA[0]}\n>${second}\n${DNA[1]}\n`);
    expect((await run(['-db', 'a0', '-range', '3-5', '-entry', 'all', '-outfmt', '%f'])).stdout).toBe(`>:3-5 ${first}\n${DNA[0].slice(2, 5)}\n`);
  });

  it('cuts a range at the end of a sequence, and gives the whole of one that ends before it', async () => {
    expect((await run(['-db', 'a0 a1', '-range', '310-330', ...all])).stdout).toBe(`0 500 ${DNA[0].slice(309, 330)}\n1 320 ${DNA[1].slice(309)}\n`);
    expect((await run(['-db', 'a0 a1', '-range', '321-322', ...all])).stdout).toBe(`0 500 ${DNA[0].slice(320, 322)}\n1 320 ${DNA[1]}\n`);
  });

  it('finds no gnl|BL_ORD_ID in an -entry_batch, and no database whose files are not there', async () => {
    const batch = file('b.txt', 'gnl|BL_ORD_ID|1 1-1\ngnl|BL_ORD_ID|0\n');
    expect(await run(['-db', '"my dbs/nt"', '-entry_batch', 'b.txt', '-outfmt', '%l %s'], [file('my dbs/nt.nin'), batch])).toEqual({
      stdout: '', stderr: 'Error: [blastdbcmd] Skipped BL_ORD_ID:1\nError: [blastdbcmd] Skipped BL_ORD_ID:0\n', status: 1,
    });
    for (const files of [[one(0)], [file('my dbs/nt.nin')], [file('my dbs/nt.pin'), one(0)]]) {
      const { stdout, stderr, status } = await run(['-db', 'a0', ...all], files);
      expect([stdout, status]).toEqual(['', 2]);
      expect(stderr).toContain('No alias or index file found for nucleotide database [a0]');
    }
  });
});
