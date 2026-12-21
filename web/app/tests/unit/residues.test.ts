// The letters of the records of this session's runs (application/residues.ts): of an input, from the FASTA that the run
// keeps, and of a database's subjects, through the coordinator's queue and blastdbcmd (`Coordinator.databaseLetters`).
// The engine is the fake: its database has two sequences, whose letters `fakeDatabaseLetters` gives.
import { afterEach, describe, expect, it, vi } from 'vitest';
import { sha256Hex } from 'losat';
import type { DirectoryFile } from 'losat/domain';
import { RunCancelledError, type EnginePhase, type EngineRunRequest, type RunOutputSink, type ToolRunOptions, type ToolRunResult } from 'losat/ports';
import { Coordinator, type SearchRequest, type SearchRunView } from '../../src/application/coordinator';
import { readRunResidues } from '../../src/application/residues';
import { extractionFasta, extractionTarget, planExtraction, type ResidueRequest } from '../../src/domain/extraction';
import type { DatabaseSnapshot, RunStatus } from '../../src/domain/run';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine, fakeDatabaseLetters } from '../../src/infra/fake/fake-engine';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import type { LettersRequest, RecordLetterReader } from '../../src/ports/letters';
import { FastaWriter, randomLetters, seeded, type LineEnd } from './support/fasta-writer';
import { NodeInflater } from './support/node-inflater';
import { until } from './support/wait';

/** The FakeEngine with its searches and tool runs recorded, each held until the test releases it where `hold` says so. */
class Engine extends FakeEngine {
  readonly tools: Array<{ readonly argv: readonly string[]; readonly files: readonly string[]; readonly batch: string; readonly blastdb?: string }> = [];
  /** What took the engine, in order. */
  readonly order: string[] = [];
  holdSearches = false;
  holdTools = false;
  /** What blastdbcmd writes in place of the fake's lines. */
  output?: { readonly stdout: string; readonly stderr: string; readonly status: number };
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
    const batch = argv[argv.indexOf('-entry_batch') + 1];
    this.order.push(argv[0]!);
    this.tools.push({
      argv,
      files: files.map((file) => file.name),
      batch: (await files.find((file) => file.name === batch)?.file.text()) ?? '',
      ...(options.blastdb === undefined ? {} : { blastdb: options.blastdb }),
    });
    if (this.holdTools) {
      await new Promise<void>((resolve, reject) => {
        this.held.push(resolve);
        options.signal?.addEventListener('abort', () => reject(new RunCancelledError('tool')));
      });
    }
    if (this.output === undefined) return super.runTool(argv, options);
    const { stdout, stderr, status } = this.output;
    if (stdout !== '') await options.sinks?.onStdout?.(new TextEncoder().encode(stdout));
    if (stderr !== '') await options.sinks?.onStderr?.(new TextEncoder().encode(stderr));
    return { status, stdout: new Blob(), stderr: new Blob(), files: [] };
  }
}

/** The fake's letters, with what each reading was given. */
class RecordingReader implements RecordLetterReader {
  readonly given: Array<{ readonly request: LettersRequest; readonly bytes: number }> = [];
  private readonly fake = new FakeLetterReader(700);

  async *letters(request: LettersRequest, chunks: AsyncIterable<Uint8Array>): AsyncGenerator<Uint8Array, void, void> {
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
  const read = (signal?: AbortSignal) =>
    readRunResidues({ run: (runId) => find(coordinator, runId), databaseLetters: (...args) => coordinator.databaseLetters(...args), data }, signal);
  return { engine, reader, data, coordinator, read };
}

const find = (coordinator: Coordinator, runId: string) =>
  coordinator.state.get().runs.find((run) => run.snapshot.runId === runId) as SearchRunView | undefined;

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

const QUERY = '>q1\nMKVLAAGIVG\n>q2\nMKKK\n';
const DATABASE: DatabaseSnapshot = { name: 'my dbs/nr', folder: 'my dbs', kind: 'protein', fileCount: 3, totalBytes: 9, taxdb: true, sqlite: false, blastdbEnv: 'my dbs' };
const FILES: readonly DirectoryFile[] = ['pin', 'phr', 'psq'].map((ext) => ({ name: `my dbs/nr.${ext}`, file: new File([ext], `nr.${ext}`) }));
const databaseSearch: SearchRequest = { program: 'blastp', query: { text: QUERY }, database: DATABASE, files: FILES, parameters: [], requestedThreads: 'auto' };
const PROTEIN = [fakeDatabaseLetters(0, true), fakeDatabaseLetters(1, true)] as const;
const subject = (runId: string, oid: number, ...intervals: Array<readonly [number, number]>): ResidueRequest => ({
  runId, source: 'database', position: oid, length: PROTEIN[oid]!.length, intervals: intervals.map(([from, to]) => ({ from, to })),
});
const query = (runId: string, position: number, length: number, from: number, to: number): ResidueRequest => ({ runId, source: 'query', position, length, intervals: [{ from, to }] });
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
      runId, source, position, length: records[source === 'query' ? 0 : 1]![position]!.letters.length, intervals: [{ from: 2, to: 70 }, { from: 900, to: 1500 }],
    })));
    const wanted = requests.map(({ source, position }) => {
      const { letters } = records[source === 'query' ? 0 : 1]![position]!;
      return letters.slice(1, 70) + letters.slice(899, 1500);
    });
    expect(await text(read()(requests))).toBe(wanted.join(''));
    expect(reader.given.map(({ request, bytes }) => [request.reader.role, request.record, bytes])).toEqual(
      requests.map(({ source, position }) => {
        const { start, end } = records[source === 'query' ? 0 : 1]![position]!;
        return [source, 0, end - start];
      }),
    );
  });

  it('reads a record of an input that mixes a lone CR with LF from the whole input, given once', async () => {
    const { coordinator, read, reader, data } = setup();
    const fasta = '>a\nACGT\n>b\rGGGG\n>c\nTTTT\n';
    const runId = await search(coordinator, { program: 'blastn', query: { text: '>q\nACGT\n' }, subject: { text: fasta }, parameters: [], requestedThreads: 'auto' });
    const { records } = find(coordinator, runId)!.snapshot.subject;
    const open = vi.spyOn(data, 'openResidues');
    const requests = records.map(({ length }, position): ResidueRequest => ({ runId, source: 'subject', position, length, intervals: [{ from: 1, to: length }] }));
    await text(read()(requests));
    expect(reader.given.map(({ request, bytes }) => [request.record, bytes])).toEqual(records.map((_, index) => [index, fasta.length]));
    expect(new Set(open.mock.calls[0]![0].map(({ bytes }) => bytes)).size).toBe(1);
  });

  it('counts the records of an input as the engine read them, where it read them otherwise than the files alone', async () => {
    const { coordinator, read, reader, data } = setup();
    const joined = async (texts: readonly string[]) => {
      const revisionIds: string[] = [];
      for (const text of texts) {
        const { sourceId } = await data.addSource(new File([text], 'part.fa'));
        revisionIds.push((await data.indexSource(sourceId, { program: 'blastn', role: 'query', dataLoaders: true, parseDeflines: false })).revisionId);
      }
      return { dataset: { revisionIds, from: texts.map(() => ({ name: 'part.fa', records: 1, leftOut: [], leftOutCount: 0 })) } };
    };
    // A file without a definition line goes on with the record before it; alone it is a record.
    const texts = { query: ['>a\nAC\n', 'GGGG\n', '>c\nTTTT\n', '>d\nCCCC\n'], subject: ['>x\nTT\n', 'AAA\n', '>y\nGGG\n'] };
    const runId = await search(coordinator, { program: 'blastn', query: await joined(texts.query), subject: await joined(texts.subject), parameters: [], requestedThreads: 'auto' });
    const { snapshot, record } = find(coordinator, runId)!;
    expect([snapshot.query, snapshot.subject].map(({ records }) => records.map(({ length }) => length))).toEqual([[2, 4, 4, 4], [2, 3, 3]]);
    const engineRead = {
      query: [{ id: 'a', length: 6 }, { id: 'c', length: 4 }, { id: 'd', length: 4 }],
      subject: [{ id: 'x', length: 5 }, { id: 'y', length: 3 }],
    };
    expect(record.readRecords).toEqual(engineRead);
    const letters = { query: ['ACGGGG', 'TTTT', 'CCCC'], subject: ['TTAAA', 'GGG'] };
    for (const source of ['query', 'subject'] as const) {
      reader.given.length = 0;
      const request = (position: number, length: number): ResidueRequest => ({ runId, source, position, length, intervals: [{ from: 1, to: length }] });
      const { length } = letters[source];
      // The table's second record is the file without a definition line, as long as the engine's second record.
      expect(await text(read()([request(1, letters[source][1]!.length)]))).toBe(letters[source][1]);
      expect(await text(read()(engineRead[source].map((key, position) => request(position, key.length))))).toBe(letters[source].join(''));
      const bytes = texts[source].join('').length;
      expect(reader.given.map(({ request: { record: index }, bytes: given }) => [index, given])).toEqual([1, ...letters[source].keys()].map((index) => [index, bytes]));
      await expect(text(read()([request(length, 3)]))).rejects.toThrow(`the ${source} of run 1 has no FASTA record ${length + 1}`);
    }
  });

  it('gives an input that is read whole as one Blob, also where its records are read one at a time', async () => {
    const { coordinator, read, data } = setup();
    const runId = await search(coordinator, {
      program: 'blastn', query: { text: '>q\nACGT\n' }, subject: { text: `>a\nAC\n>b\r${'A'.repeat((8 << 20) + 1)}\n` }, parameters: [], requestedThreads: 'auto',
    });
    const { records } = find(coordinator, runId)!.snapshot.subject;
    const open = vi.spyOn(data, 'openResidues');
    await text(read()(records.map(({ length }, position): ResidueRequest => ({ runId, source: 'subject', position, length, intervals: [{ from: 1, to: 2 }] }))));
    expect(open.mock.calls.map(([reads]) => reads.length)).toEqual(records.map(() => 1));
    expect(new Set(open.mock.calls.map(([reads]) => reads[0]!.bytes)).size).toBe(1);
  }, 20_000);

  it('gives the Data worker records of up to 8 MiB together, and a longer one alone', async () => {
    const { coordinator, read, data } = setup();
    const long = 'A'.repeat(9 << 20);
    const runId = await search(coordinator, {
      program: 'blastn', query: { text: '>q\nACGT\n' }, subject: { text: `>a\nAC\n>b\n${long}\n>c\nGT\n>d\nTT\n` }, parameters: [], requestedThreads: 'auto',
    });
    const open = vi.spyOn(data, 'openResidues');
    const requests = [2, long.length, 2, 2].map((length, position): ResidueRequest => ({ runId, source: 'subject', position, length, intervals: [{ from: 1, to: 2 }] }));
    expect(await text(read()(requests))).toBe('ACAAGTTT');
    expect(open.mock.calls.map(([reads]) => reads.length)).toEqual([2, 2]);
  }, 20_000);

  it('names what it cannot read: no such run, no FASTA record', async () => {
    const { coordinator, read } = setup();
    const runId = await search(coordinator, databaseSearch);
    await expect(text(read()([query('gone', 0, 10, 1, 2)]))).rejects.toThrow('not in this session');
    await expect(text(read()([query(runId, 2, 10, 1, 2)]))).rejects.toThrow('the query of run 1 has no FASTA record 3');
    await expect(text(read()([{ ...query(runId, 0, 10, 1, 2), source: 'subject' }]))).rejects.toThrow('the subject of run 1 has no FASTA record 1');
  });

  it('reads nothing once its signal is aborted, and ends with its reason', async () => {
    const { coordinator, read, data } = setup();
    const runId = await search(coordinator, databaseSearch);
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
    const many = Array.from({ length: 2500 }, () => [1, 500] as const);
    for (const request of [{ runId: long, source: 'subject', position: 0, length, intervals: [{ from: 1, to: length }] } as const, subject(database, 0, ...many)]) {
      const stop = new AbortController();
      let letters = 0;
      const reading = (async () => {
        for await (const chunk of read(stop.signal)([request])) {
          letters += chunk.length;
          stop.abort(new Error(`stopped in the ${request.source}`));
        }
      })();
      await expect(reading).rejects.toThrow(`stopped in the ${request.source}`);
      expect(letters).toBeGreaterThan(0);
      expect(letters).toBeLessThan(request.intervals.reduce((sum, { from, to }) => sum + to - from + 1, 0));
    }
  });
});

describe('the letters of the subjects of a -db run', () => {
  it('asks one blastdbcmd for all of them, on the run\'s files, and gives them in the order of the requests', async () => {
    const { coordinator, engine, read, data } = setup();
    const runId = await search(coordinator, databaseSearch);
    const letters = await text(read()([subject(runId, 1, [5, 9], [300, 320]), query(runId, 0, 10, 2, 4), subject(runId, 0, [1, 500])]));
    expect(letters).toBe(PROTEIN[1].slice(4, 9) + PROTEIN[1].slice(299, 320) + 'KVL' + PROTEIN[0]);
    expect(engine.tools).toEqual([{
      argv: ['blastdbcmd', '-db', '"my dbs/nr"', '-dbtype', 'prot', '-entry_batch', 'entries.txt', '-outfmt', '%l %s'],
      files: ['my dbs/nr.pin', 'my dbs/nr.phr', 'my dbs/nr.psq', 'entries.txt'],
      batch: 'gnl|BL_ORD_ID|1 5-9\ngnl|BL_ORD_ID|1 300-320\ngnl|BL_ORD_ID|0 1-500\n',
      blastdb: 'my dbs',
    }]);
    await vi.waitFor(() => expect(toolRuns(data).size).toBe(0));
    expect(coordinator.state.get().letters).toEqual([]);
  });

  it('reads each run\'s database once, in parts of its output, where the requests go from one run to another', async () => {
    const { coordinator, engine, read, data } = setup();
    const runs = [await search(coordinator, databaseSearch), await search(coordinator, databaseSearch)] as const;
    const parts = vi.spyOn(data, 'readToolOutputRange');
    const many = Array.from({ length: 2500 }, () => [1, 500] as const);
    const letters = await text(read()([subject(runs[0], 0, ...many), subject(runs[0], 1, [2, 5]), subject(runs[1], 0, [2, 3]), subject(runs[0], 1, [7, 9]), subject(runs[1], 1, [1, 4])]));
    expect(letters).toBe(PROTEIN[0].repeat(2500) + PROTEIN[1].slice(1, 5) + PROTEIN[0].slice(1, 3) + PROTEIN[1].slice(6, 9) + PROTEIN[1].slice(0, 4));
    expect(engine.tools.map(({ batch }) => batch.split('\n').slice(-3, -1))).toEqual([
      ['gnl|BL_ORD_ID|1 2-5', 'gnl|BL_ORD_ID|1 7-9'],
      ['gnl|BL_ORD_ID|0 2-3', 'gnl|BL_ORD_ID|1 1-4'],
    ]);
    // 2,500 lines of 505 bytes are two parts of 1 MiB at most; each other stretch of one run's requests is one part.
    const sizes = parts.mock.calls.filter(([, key]) => key === 'stdout').map(([, , from, to]) => to - from);
    expect(sizes).toEqual([1 << 20, 2500 * 505 + 9 - (1 << 20), 7, 8, 9]);
  });

  it('writes the FASTA of a plan on a database', async () => {
    const { coordinator, read, data } = setup();
    const runId = await search(coordinator, databaseSearch);
    const { snapshot } = find(coordinator, runId)!;
    const hits = await data.readHits(runId);
    const run = { runId, number: snapshot.number, program: snapshot.program, database: true } as const;
    const targets = hits.map((hit) => extractionTarget(run, { ...hit, round: 0 } as never, 'subject', { id: `s${hit.s_idx}`, length: hit.subject_length! }));
    const plan = planExtraction(targets, { region: { kind: 'hit' }, join: 'separate' });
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
    expect(engine.order).toEqual([runId, running, 'blastdbcmd', waiting]);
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

  it('lets the output go where the reading is left early', async () => {
    const { coordinator, read, data } = setup();
    const runId = await search(coordinator, databaseSearch);
    for await (const chunk of read()([subject(runId, 0, [1, 500]), subject(runId, 1, [1, 320])])) {
      expect(chunk.length).toBeGreaterThan(0);
      expect(toolRuns(data).size).toBe(1);
      break;
    }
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

  it('gives blastdbcmd\'s words for a sequence that it does not find, and refuses another length', async () => {
    const { coordinator, engine, read, data } = setup();
    const runId = await search(coordinator, databaseSearch);
    await expect(text(read()([{ ...subject(runId, 0, [1, 4]), position: 9 }]))).rejects.toThrow('Error: [blastdbcmd] Skipped gnl|BL_ORD_ID|9');
    // Of as many digits, so that the output has the size expected.
    await expect(text(read()([{ ...subject(runId, 0, [1, 4]), length: 501 }]))).rejects.toThrow('the database is not the one that was searched');
    engine.output = { stdout: '500 FAKEF\n', stderr: '', status: 0 };
    await expect(text(read()([subject(runId, 0, [1, 4])]))).rejects.toThrow('blastdbcmd gave 10 bytes, not the 9 of the sequences asked for');
    engine.output = { stdout: '', stderr: '', status: 3 };
    await expect(text(read()([subject(runId, 0, [1, 4])]))).rejects.toThrow('blastdbcmd ended with exit status 3');
    await vi.waitFor(() => expect(toolRuns(data).size).toBe(0));
  });
});
