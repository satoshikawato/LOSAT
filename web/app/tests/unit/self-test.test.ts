// The self-test (application/self-test.ts, self-test-run.ts) against the FakeEngine and the Data service in memory: what it
// asks of the engine, how it compares, that it takes the engine as a run does and leaves nothing behind, and its words for
// what fails. The real engine's outputs are compared in self-test-engine.test.ts.
import { describe, expect, it } from 'vitest';
import type { OutputFormat, ProgramId } from 'losat/domain';
import { RunCancelledError, UnavailableError, type EngineGateway, type EngineRunRequest, type RunOutputSink, type RuntimeInfo } from 'losat/ports';
import { sha256Hex } from 'losat';
import { Coordinator, type SearchRequest, type ToolRequest } from '../../src/application/coordinator';
import { SelfTest, type SelfTestCase, type SelfTestRun } from '../../src/application/self-test';
import { FAKE_ENGINE, selfTestRun, withNcbiVersion, type SelfTestParts } from '../../src/application/self-test-run';
import { adviceSentence, problemSentence } from '../../src/application/self-test-words';
import type { RunStatus } from '../../src/domain/run';
import { SMALL_EXAMPLE_DIGESTS } from '../../src/domain/small-example-digests';
import { smallExampleSearches } from '../../src/domain/small-examples';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { NodeInflater } from './support/node-inflater';
import { servedBlockDigests } from './support/hashing';

const MODES: readonly ProgramId[] = smallExampleSearches().map((search) => search.program);
const encode = (text: string) => new TextEncoder().encode(text);
const decode = (bytes: Uint8Array) => new TextDecoder().decode(bytes);

/** The text that stands for the program's output of a format here, with the version line `version`. */
const outputText = (program: string, format: OutputFormat, version: string): string =>
  `${format === 6 ? '' : `${format === 7 ? '# ' : ''}${program.toUpperCase()} ${version}\n`}${program} ${format}\n`;

/** The SHA-256 of the table for an output that is `outputText` with NCBI's version; the real one for any other bytes. */
async function digest(bytes: Uint8Array): Promise<string> {
  for (const program of MODES) {
    for (const format of [0, 6, 7] as const) {
      if (decode(bytes) === outputText(program, format, '2.17.0+')) return SMALL_EXAMPLE_DIGESTS[program].sha256[format];
    }
  }
  return sha256Hex(bytes);
}

/** An engine that writes `outputText` for the self-test's runs, and waits before each run while `hold` is set. */
class TestEngine extends FakeEngine {
  readonly requests: EngineRunRequest[] = [];
  readonly cancels: string[] = [];
  hold = false;
  /** What a run of the self-test does in place of writing its outputs in two pieces. */
  answer: ((request: EngineRunRequest, output: RunOutputSink) => Partial<RuntimeInfo> | undefined) | undefined;
  private waits = new Map<string, { go: () => void; stop: (error: Error) => void }>();

  override async run(request: EngineRunRequest, output: RunOutputSink, onPhase: Parameters<EngineGateway['run']>[2]): Promise<RuntimeInfo> {
    this.requests.push(request);
    if (this.hold) await new Promise<void>((go, stop) => this.waits.set(request.runId, { go, stop }));
    if (!request.runId.startsWith('self-test-')) return super.run(request, output, onPhase);
    const info = this.answer?.(request, output);
    onPhase('running');
    if (info === undefined) writeOutputs(request.argv[0]!, output);
    return { path: 'threaded', threads: request.requestedThreads as number, engineBuild: 'test', messages: 'diagnostics', ...info };
  }

  override cancel(runId: string): void {
    this.cancels.push(runId);
    this.waits.get(runId)?.stop(new RunCancelledError(runId));
    this.waits.delete(runId);
    super.cancel(runId);
  }

  get waiting(): readonly string[] {
    return [...this.waits.keys()];
  }

  release(): void {
    for (const { go } of this.waits.values()) go();
    this.waits.clear();
  }
}

function writeOutputs(program: string, output: RunOutputSink, change: (format: OutputFormat, text: string) => string = (_, text) => text): void {
  for (const format of [0, 6, 7] as const) {
    const bytes = encode(change(format, outputText(program, format, '(LOSAT 9.9.9)')));
    // In two pieces, with a stream that is no output of the comparison between them.
    output.postMessage({ type: 'chunk', stream: format, bytes: bytes.slice(0, 5) }, []);
    output.postMessage({ type: 'chunk', stream: 3, bytes: encode('Warning: \n') }, []);
    output.postMessage({ type: 'chunk', stream: format, bytes: bytes.slice(5) }, []);
  }
}

function setup(options: { threads?: readonly number[]; unavailable?: string; load?: () => Promise<SelfTestRun>; dataWorkerEnded?: Promise<Error> } = {}) {
  let token = 0;
  const store = new MemoryBlockStore();
  const data = new DataService({
    session: { store, cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker: new FakeInputChecker(),
    letters: new FakeLetterReader(),
    digest: sha256Hex,
    blockDigests: servedBlockDigests,
    newToken: () => `token-${++token}`,
  });
  const sources = { added: [] as string[], dropped: [] as string[] };
  const [addSource, dropSource] = [data.addSource.bind(data), data.dropSource.bind(data)];
  data.addSource = async (file) => {
    const source = await addSource(file);
    sources.added.push(source.sourceId);
    return source;
  };
  data.dropSource = async (sourceId) => {
    sources.dropped.push(sourceId);
    return dropSource(sourceId);
  };
  const engine = new TestEngine();
  let [runs, selfTestRuns] = [0, 0];
  const coordinator = new Coordinator({
    engine,
    data,
    downloader: { save: () => undefined },
    now: () => 0,
    newRunId: () => `run-${++runs}`,
    digest: sha256Hex,
    ...(options.dataWorkerEnded === undefined ? {} : { dataWorkerEnded: options.dataWorkerEnded }),
  });
  let clock = 0;
  const parts: SelfTestParts = {
    coordinator,
    engine,
    data,
    threads: options.threads ?? [4, 1],
    digest,
    newRunId: () => `self-test-${++selfTestRuns}`,
    now: () => (clock += 5),
    ...(options.unavailable === undefined ? {} : { unavailable: options.unavailable }),
  };
  const selfTest = new SelfTest(options.load ?? (async () => selfTestRun(parts)));
  return { data, store, engine, coordinator, selfTest, sources };
}

const request: SearchRequest = {
  program: 'blastn',
  query: { text: '>q\nACGT\n' },
  subject: { text: '>s\nACGT\n' },
  parameters: [],
  requestedThreads: 'auto',
};
const toolRequest: ToolRequest = {
  tool: 'windowmasker',
  stage: 'mk_counts',
  argv: ['windowmasker', '-mk_counts', '-in', 'a.fa', '-out', 'wmasker.ascii'],
  directory: [{ name: 'a.fa', file: new Blob(['>a\nACGT\n']), origin: { kind: 'picked' } }],
};
const statusOf = (coordinator: Coordinator, runId: string): RunStatus | undefined =>
  coordinator.state.get().runs.find((run) => run.snapshot.runId === runId)?.status;
const states = (selfTest: SelfTest): readonly SelfTestCase['state'][] => selfTest.state.get().cases.map((entry) => entry.state);

describe('the self-test', () => {
  it('runs the small example of each mode on both thread counts, as the form would, and compares outfmt 0, 6 and 7', async () => {
    const { selfTest, engine, coordinator } = setup();
    const seen: string[] = [];
    selfTest.state.subscribe(({ status }) => status !== seen.at(-1) && seen.push(status));
    await selfTest.start();
    expect(seen).toEqual(['loading', 'running', 'finished']);
    const { cases, summary, problem } = selfTest.state.get();
    expect(MODES).toHaveLength(6);
    expect(cases).toEqual(
      MODES.flatMap((program) =>
        [4, 1].map((threads) => ({
          program,
          threads,
          state: 'done',
          outcome: { kind: 'same' },
          runtime: { path: 'threaded', threads, engineBuild: 'test' },
          ms: 5,
        })),
      ),
    );
    expect(summary).toBe('All 12 searches gave the outputs of NCBI BLAST+ 2.17.0.');
    expect(problem).toBeUndefined();
    expect(engine.requests.map((entry) => [entry.argv, entry.requestedThreads])).toEqual(
      smallExampleSearches().flatMap(({ argv }) => [4, 1].map((threads) => [argv, threads])),
    );
    const { query, subject } = smallExampleSearches()[0]!;
    expect([engine.requests[0]!.query, engine.requests[0]!.subject].map((input) => decode(input!.bytes))).toEqual([query.text, subject.text]);
    expect(engine.requests[0]!.subject!.records.count).toBeGreaterThan(1);
    expect(coordinator.isBusy()).toBe(false);
  });

  it('leaves nothing in the runs or in the Data worker', async () => {
    const { selfTest, coordinator, data, store, sources } = setup();
    const views: number[] = [];
    coordinator.state.subscribe(({ runs }) => views.push(runs.length));
    const before = await data.storageInfo();
    await selfTest.start();
    expect(views.filter((length) => length > 0)).toEqual([]);
    expect(await data.storageInfo()).toEqual(before);
    expect(store).toEqual(new MemoryBlockStore());
    expect(sources.added).toHaveLength(2 * 12);
    await expect.poll(() => [...sources.dropped].sort()).toEqual([...sources.added].sort());
  });

  it('says which outputs are others, and with which SHA-256', async () => {
    const { selfTest, engine } = setup({ threads: [1] });
    engine.answer = ({ argv }, output) => {
      if (argv[0] === 'blastn') writeOutputs('blastn', output, (format, text) => (format === 0 ? text.replace('blastn 0', 'blastn O') : text));
      // Another program's name in the first line, and a version line that is not LOSAT's.
      else if (argv[0] === 'blastp') writeOutputs('blastp', output, (format, text) => (format === 7 ? text.replace('BLASTP', 'BLASTX') : text));
      else if (argv[0] === 'tblastn') writeOutputs('tblastn', output, (format, text) => (format === 0 ? text.replace('(LOSAT 9.9.9)', '9.9.9') : text));
      // The engine could not write an output, and what came of it is dropped.
      else if (argv[0] === 'tblastx') {
        writeOutputs('tblastx', output);
        output.postMessage({ type: 'discard', stream: 6, error: 'run' }, []);
      } else return undefined;
      return {};
    };
    await selfTest.start();
    const outcomes = Object.fromEntries(selfTest.state.get().cases.map((entry) => [entry.program, entry.outcome]));
    const different = async (program: ProgramId, format: OutputFormat, got: string) => ({
      kind: 'different',
      formats: [{ format, expected: SMALL_EXAMPLE_DIGESTS[program].sha256[format], got: await sha256Hex(encode(got)) }],
    });
    expect(outcomes).toEqual({
      blastn: await different('blastn', 0, 'BLASTN 2.17.0+\nblastn O\n'),
      blastp: await different('blastp', 7, '# BLASTX (LOSAT 9.9.9)\nblastp 7\n'),
      tblastn: await different('tblastn', 0, 'TBLASTN 9.9.9\ntblastn 0\n'),
      tblastx: await different('tblastx', 6, ''),
      blastx: { kind: 'same' },
      psiblast: { kind: 'same' },
    });
    expect(selfTest.state.get().summary).toBe('2 of 6 searches gave the outputs of NCBI BLAST+ 2.17.0; 4 gave other outputs.');
  });

  it('gives a search that fails its words, goes on with the next, and says why searches ran on one thread', async () => {
    const { selfTest, engine, data } = setup();
    engine.answer = ({ argv }) => {
      if (argv[0] === 'blastx') throw new Error('out of memory');
      return undefined;
    };
    const indexSource = data.indexSource.bind(data);
    data.indexSource = async (sourceId, reader, onRead) => {
      if (reader.program === 'tblastx') throw new UnavailableError('LOSAT could not start the part that reads files');
      return indexSource(sourceId, reader, onRead);
    };
    const run = engine.run.bind(engine);
    engine.run = async (...args) => {
      const info = await run(...args);
      return args[0].requestedThreads === 1
        ? { ...info, path: 'serial' }
        : { ...info, path: 'serial', threads: 1, fallbackReason: 'the threaded engine could not start: no shared memory.' };
    };
    await selfTest.start();
    const { cases, summary } = selfTest.state.get();
    expect(states(selfTest)).toEqual(Array.from({ length: 12 }, () => 'done'));
    for (const threads of [4, 1]) {
      const outcome = (program: ProgramId) => cases.find((entry) => entry.program === program && entry.threads === threads)!.outcome;
      expect(outcome('blastx')).toEqual({ kind: 'failed', message: 'out of memory' });
      expect(outcome('tblastx')).toEqual({ kind: 'failed', message: expect.stringContaining('LOSAT could not start the part that reads files') });
      expect(outcome('blastn')).toEqual({ kind: 'same' });
    }
    expect(cases[0]!.runtime).toEqual({
      path: 'serial',
      threads: 1,
      engineBuild: 'test',
      fallbackReason: 'the threaded engine could not start: no shared memory.',
    });
    expect(summary).toBe(
      '8 of 12 searches gave the outputs of NCBI BLAST+ 2.17.0; 4 failed. ' +
        'Searches for 4 threads ran on 1, because the threaded engine could not start: no shared memory.',
    );
  });

  it('does not start while a search, a tool run or a format has the engine, or a run waits, and keeps its outcomes', async () => {
    const { selfTest, coordinator, engine } = setup({ threads: [1] });
    await selfTest.start();
    const before = selfTest.state.get();
    const selfTestSearches = engine.requests.length;
    engine.hold = true;
    const first = await coordinator.enqueue(request);
    const second = await coordinator.enqueue(request);
    await expect.poll(() => engine.waiting).toEqual([first.runId]);
    const refused = async () => {
      await selfTest.start();
      expect(selfTest.state.get()).toEqual({ ...before, problem: 'in-use' });
    };
    await refused();
    engine.release();
    await expect.poll(() => engine.waiting).toEqual([second.runId]);
    await refused();
    engine.release();
    await expect.poll(() => statusOf(coordinator, second.runId!)).toBe('completed');

    let toolGo!: () => void;
    const runTool = engine.runTool.bind(engine);
    engine.runTool = async (...args) => {
      await new Promise<void>((go) => (toolGo = go));
      return runTool(...args);
    };
    const tool = await coordinator.enqueueTool(toolRequest);
    if (!tool.ok) throw new Error(tool.message);
    await expect.poll(() => toolGo).toBeDefined();
    await refused();
    toolGo();
    await expect.poll(() => statusOf(coordinator, tool.runId!)).toBe('completed');
    expect(engine.requests).toHaveLength(selfTestSearches + 2);

    engine.hold = false;
    await selfTest.start();
    expect(selfTest.state.get().problem).toBeUndefined();
    expect(selfTest.state.get().summary).toBe(before.summary);
    expect(problemSentence('in-use', { resultsHeld: true, candidatesHeld: false })).toContain('LOSAT is running or waiting for something else');
  });

  it('holds what is asked meanwhile in the queue until it ends, and ignores a second start', async () => {
    const { selfTest, coordinator, engine } = setup({ threads: [1] });
    engine.hold = true;
    const running = selfTest.start();
    await expect.poll(() => engine.waiting).toEqual(['self-test-1']);
    expect(coordinator.isBusy()).toBe(true);
    // What the page says that a run waits for (ui/run-phase.ts).
    expect(coordinator.state.get().selfTest).toBe('preparing');
    expect(states(selfTest)).toEqual(['running', 'waiting', 'waiting', 'waiting', 'waiting', 'waiting']);
    const search = await coordinator.enqueue(request);
    const tool = await coordinator.enqueueTool(toolRequest);
    if (!search.ok || !tool.ok) throw new Error('not queued');
    await selfTest.start();
    for (let i = 1; i <= 6; i++) {
      await expect.poll(() => engine.waiting).toEqual([`self-test-${i}`]);
      expect([statusOf(coordinator, search.runId!), statusOf(coordinator, tool.runId!)]).toEqual(['queued', 'queued']);
      engine.release();
    }
    await running;
    expect(selfTest.state.get().status).toBe('finished');
    expect(coordinator.state.get().selfTest).toBeUndefined();
    await expect.poll(() => engine.waiting).toEqual([search.runId]);
    engine.release();
    await expect.poll(() => [statusOf(coordinator, search.runId!), statusOf(coordinator, tool.runId!)]).toEqual(['completed', 'completed']);
  });

  // What Availability and the tools' forms read: a search of the self-test shows that LOSAT works, as a run does.
  it('is told as started once the engine has started a search of it, and not by one whose engine file does not download', async () => {
    const { selfTest, coordinator, engine } = setup({ threads: [1] });
    const now = () => [coordinator.state.get().selfTest, coordinator.hasStarted()];
    engine.hold = true;
    engine.answer = () => {
      throw new UnavailableError('LOSAT could not download its engine file');
    };
    const running = selfTest.start();
    await expect.poll(() => engine.waiting).toEqual(['self-test-1']);
    expect(now()).toEqual(['preparing', false]);
    engine.release();
    await expect.poll(() => engine.waiting).toEqual(['self-test-2']);
    expect(now()).toEqual(['preparing', false]);
    engine.answer = undefined;
    engine.release();
    await expect.poll(() => engine.waiting).toEqual(['self-test-3']);
    expect(now()).toEqual(['running', true]);
    selfTest.cancel();
    await running;
    expect(now()).toEqual([undefined, false]);
  });

  it('ends at Cancel, with the outcomes that it has, and gives the engine to the next run', async () => {
    const { selfTest, coordinator, engine, sources } = setup();
    engine.hold = true;
    const running = selfTest.start();
    await expect.poll(() => engine.waiting).toEqual(['self-test-1']);
    engine.release();
    await expect.poll(() => engine.waiting).toEqual(['self-test-2']);
    const next = await coordinator.enqueue(request);
    selfTest.cancel();
    await running;
    expect(engine.cancels).toContain('self-test-2');
    expect(states(selfTest)).toEqual(['done', ...Array.from({ length: 11 }, () => 'cancelled')]);
    expect(selfTest.state.get().cases[1]).toEqual({ program: 'blastn', threads: 1, state: 'cancelled' });
    expect(selfTest.state.get().summary).toBe(
      'The self-test was cancelled after 1 of 12 searches. 1 of 1 search gave the outputs of NCBI BLAST+ 2.17.0.',
    );
    await expect.poll(() => engine.waiting).toEqual([next.runId]);
    engine.release();
    await expect.poll(() => statusOf(coordinator, next.runId!)).toBe('completed');
    await expect.poll(() => sources.dropped.length).toBeGreaterThanOrEqual(4);
    // A Cancel of what has ended does nothing.
    selfTest.cancel();
    expect(selfTest.state.get().status).toBe('finished');
  });

  it('ends at Cancel while the Data worker does not answer, and drops a source that comes later', async () => {
    const { selfTest, data, engine, sources, coordinator } = setup();
    let come!: () => void;
    const addSource = data.addSource;
    data.addSource = async (file) => {
      await new Promise<void>((resolve) => (come = resolve));
      return addSource(file);
    };
    const running = selfTest.start();
    await expect.poll(() => come).toBeDefined();
    selfTest.cancel();
    await running;
    expect(states(selfTest)).toEqual(Array.from({ length: 12 }, () => 'cancelled'));
    expect(selfTest.state.get().summary).toBe('The self-test was cancelled after 0 of 12 searches.');
    expect(engine.requests).toEqual([]);
    expect(coordinator.isBusy()).toBe(false);
    come();
    await expect.poll(() => sources).toEqual({ added: ['token-1'], dropped: ['token-1'] });
  });

  it('a Cancel while its part loads ends it at once, and what loads later runs only when it is started again', async () => {
    const loads: Array<(run: SelfTestRun) => void> = [];
    const { selfTest, coordinator } = setup({ load: () => new Promise((resolve) => loads.push(resolve)) });
    const inner = setup();
    const run = selfTestRun({ coordinator: inner.coordinator, engine: inner.engine, data: inner.data, threads: [1], digest, newRunId: () => 'self-test-x', now: () => 0 });
    const running = selfTest.start();
    expect(selfTest.state.get().status).toBe('loading');
    // It has not taken the engine: a search runs meanwhile.
    expect(coordinator.isBusy()).toBe(false);
    selfTest.cancel();
    // Its part has not come, and may never come.
    await running;
    const cancelled = { status: 'finished', cases: [], summary: 'The self-test was cancelled before its first search.' };
    expect(selfTest.state.get()).toEqual(cancelled);
    loads[0]!(run);
    await new Promise((resolve) => setTimeout(resolve));
    expect(selfTest.state.get()).toEqual(cancelled);
    expect(inner.engine.requests).toEqual([]);
    expect(inner.sources.added).toEqual([]);
    const again = selfTest.start();
    loads[1]!(run);
    await again;
    expect(selfTest.state.get().summary).toBe('All 6 searches gave the outputs of NCBI BLAST+ 2.17.0.');
  });

  it('ends with the words of the Data worker when that ends', async () => {
    let end!: (error: Error) => void;
    const { selfTest, engine, coordinator } = setup({ threads: [1], dataWorkerEnded: new Promise((resolve) => (end = resolve)) });
    engine.hold = true;
    const running = selfTest.start();
    await expect.poll(() => engine.waiting).toEqual(['self-test-1']);
    end(new Error('the worker stopped'));
    await running;
    expect(engine.cancels).toContain('self-test-1');
    expect(engine.requests).toHaveLength(1);
    expect(selfTest.state.get().cases.map((entry) => entry.outcome)).toEqual(
      Array.from({ length: 6 }, () => ({ kind: 'failed', message: 'the worker stopped' })),
    );
    expect(selfTest.state.get().summary).toBe('0 of 6 searches gave the outputs of NCBI BLAST+ 2.17.0; 6 failed.');
    expect(coordinator.isBusy()).toBe(false);
  });

  it('says that its part could not be loaded, and runs when Start is pressed again after a break in the network', async () => {
    let network = false;
    const inner = setup();
    const { selfTest, coordinator } = setup({
      load: async () => {
        if (!network) throw new TypeError('Failed to fetch dynamically imported module');
        return selfTestRun({ coordinator: inner.coordinator, engine: inner.engine, data: inner.data, threads: [1], digest, newRunId: () => 'self-test-x', now: () => 0 });
      },
    });
    await selfTest.start();
    expect(selfTest.state.get()).toEqual({ status: 'idle', cases: [], problem: 'not-loaded' });
    expect(coordinator.isBusy()).toBe(false);
    network = true;
    await selfTest.start();
    expect(selfTest.state.get()).toMatchObject({ status: 'finished', summary: 'All 6 searches gave the outputs of NCBI BLAST+ 2.17.0.' });
    expect(selfTest.state.get().problem).toBeUndefined();
  });

  it('names Start before a reload, and what a reload loses while runs hold results', () => {
    expect(problemSentence('not-loaded', { resultsHeld: false, candidatesHeld: false })).toBe('The self-test could not be loaded. Press Start again. If that does not help, reload the page.');
    expect(problemSentence('not-loaded', { resultsHeld: true, candidatesHeld: false })).toBe(
      'The self-test could not be loaded. Press Start again. If that does not help, reload the page; the results of this session are then lost.',
    );
    expect(problemSentence('in-use', { resultsHeld: true, candidatesHeld: false })).not.toMatch(/reload/i);
    // Candidates and their notes are lost by a reload too.
    expect(problemSentence('not-loaded', { resultsHeld: false, candidatesHeld: true })).toContain('candidates');
    expect(adviceSentence(true, { resultsHeld: true, candidatesHeld: true })).toContain('candidates');
    expect(adviceSentence(false, { resultsHeld: false, candidatesHeld: false })).toBe('In this browser, your own searches can fail too. Reload the page. After that, start the self-test again.');
    expect(adviceSentence(true, { resultsHeld: true, candidatesHeld: false })).toBe(
      'In this browser, the results of your own searches can differ from those of NCBI BLAST+ too. Reload the page; the results of this session are then lost. After that, start the self-test again.',
    );
  });

  it('says that a build without the engine cannot run it', async () => {
    const { selfTest, engine } = setup({ unavailable: FAKE_ENGINE });
    await selfTest.start();
    expect(selfTest.state.get()).toEqual({ status: 'finished', cases: [], summary: FAKE_ENGINE });
    expect(engine.requests).toEqual([]);
  });
});

describe('withNcbiVersion', () => {
  const changed = (program: ProgramId, format: OutputFormat, text: string) => decode(withNcbiVersion(program, format, encode(text)));

  it('changes the version in the first line and nothing else', () => {
    expect(changed('blastn', 0, 'BLASTN (LOSAT 0.2.0)\n\nBLASTN (LOSAT 0.2.0)\n')).toBe('BLASTN 2.17.0+\n\nBLASTN (LOSAT 0.2.0)\n');
    expect(changed('psiblast', 7, '# PSIBLAST (LOSAT 0.2.0)\n# Query: q\n')).toBe('# PSIBLAST 2.17.0+\n# Query: q\n');
    const bytes = new Uint8Array([...encode('BLASTN (LOSAT 1)\n'), 0xff, 0x00, 0x0d]);
    expect([...withNcbiVersion('blastn', 0, bytes)]).toEqual([...encode('BLASTN 2.17.0+\n'), 0xff, 0x00, 0x0d]);
  });

  it('leaves an output with a byte order mark before the version as it is', () => {
    for (const [format, line] of [[0, 'BLASTN (LOSAT 0.2.0)\n'], [7, '# BLASTN (LOSAT 0.2.0)\n']] as const) {
      const bytes = new Uint8Array([0xef, 0xbb, 0xbf, ...encode(line)]);
      expect([...withNcbiVersion('blastn', format, bytes)]).toEqual([...bytes]);
    }
  });

  it.each<[ProgramId, OutputFormat, string]>([
    ['blastn', 6, 'BLASTN (LOSAT 0.2.0)\n'],
    ['blastn', 7, 'BLASTN (LOSAT 0.2.0)\n'],
    ['blastn', 0, '# BLASTN (LOSAT 0.2.0)\n'],
    ['blastn', 0, 'BLASTP (LOSAT 0.2.0)\n'],
    ['blastn', 0, 'BLASTN  (LOSAT 0.2.0)\n'],
    ['blastn', 0, 'BLASTN (LOSAT 0.2.0) \n'],
    ['blastn', 0, 'BLASTN (LOSAT 0.2.0)\r\n'],
    ['blastn', 0, 'BLASTN 2.16.0+\n'],
    ['blastn', 0, 'BLASTN (LOSAT 0.2.0)'],
    ['blastn', 0, ''],
  ])('leaves %s outfmt %d %j as it is', (program, format, text) => {
    expect(changed(program, format, text)).toBe(text);
  });
});
