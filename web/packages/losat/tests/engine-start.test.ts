// How the Gateway starts the engine (line NP WW4k, 2026-11-29): it loads the serial module for the first command, and the
// threaded one in the background once a worker has started on the serial one, or together with it for a first search or
// preparation of more than one thread; it starts each generation of the Engine worker on the serial module alone, and gives
// a generation the threaded module (`threads`) only before its first search or preparation of more than one thread. A
// check, a tool run and a search of one thread never wait for the threaded module. With a fake Engine worker and a loader
// that the test settles; the real worker runs in the browsers (web/app/tests/e2e).
import { describe, expect, it, vi } from 'vitest';
import { RunCancelledError, type EngineDownloadProgress, type EngineRunRequest } from '../src/ports/engine.ts';
import { WasmEngine, type EngineModule, type WasmEngineOptions } from '../src/infra/engine-worker/gateway.ts';
import type { EngineCommand, EngineEvent, EngineInit, ModuleSource, WorkerRunResult, WorkerThreads } from '../src/infra/engine-worker/protocol.ts';
import { recordKeys } from '../src/domain/dataset.ts';

class FakeWorker {
  readonly posted: EngineCommand[] = [];
  terminated = false;
  onmessage: ((event: MessageEvent<EngineEvent>) => void) | null = null;
  onerror: ((event: ErrorEvent) => void) | null = null;
  onmessageerror: (() => void) | null = null;

  constructor(private readonly refuseCompiled = false) {}

  postMessage(command: EngineCommand): void {
    // A browser that cannot post a compiled module (gateway.ts: the worker then fetches and compiles).
    const source = command.type === 'init' ? command.serial : command.type === 'threads' ? command.module : undefined;
    if (this.refuseCompiled && source !== undefined && 'module' in source) throw new DOMException('cannot clone', 'DataCloneError');
    this.posted.push(command);
  }

  terminate(): void {
    this.terminated = true;
  }

  /** The type of each command, in the order they were posted. */
  get types(): string[] {
    return this.posted.map((command) => command.type);
  }

  get init(): EngineInit {
    return this.posted.find((command): command is EngineInit => command.type === 'init')!;
  }

  get threads(): WorkerThreads[] {
    return this.posted.filter((command): command is WorkerThreads => command.type === 'threads');
  }

  /** The id of the latest command of `type` (a check's `id`, a run's `runId`). */
  last(type: 'run' | 'tool' | 'tool-validate'): string {
    const command = this.posted.filter((posted) => posted.type === type).at(-1)!;
    return 'runId' in command ? command.runId : (command as { readonly id: string }).id;
  }

  send(event: EngineEvent): void {
    this.onmessage?.({ data: event } as MessageEvent<EngineEvent>);
  }
}

const ASSETS = {
  serial: { url: '/serial.wasm', sha256: 'a'.repeat(64), size: 1, artifactSha256: 'a'.repeat(64) },
  threads: { url: '/threads.wasm', sha256: 'b'.repeat(64), size: 1, artifactSha256: 'c'.repeat(64), transform: 'shared-memory guard' },
};

/** A module as the main thread compiles it (posted to the worker). */
const COMPILED: Record<EngineModule, ModuleSource> = {
  serial: { module: { name: 'serial' } as unknown as WebAssembly.Module, artifact: {} as never },
  threads: { module: { name: 'threads' } as unknown as WebAssembly.Module, artifact: {} as never },
};

const RESULT: WorkerRunResult = {
  path: 'serial',
  threads: 1,
  engineBuild: 'losat-web-serial.wasm sha256:aaaaaaaaaaaaaaaa',
  memory: { linearBytesBefore: 1, linearBytesAfter: 2, instanceRuns: 1 },
  subjectRetained: false,
  messages: 'diagnostics',
};

/** A load of a module that the test settles. */
interface Load {
  readonly module: EngineModule;
  readonly resolve: () => void;
  readonly reject: (error: Error) => void;
  readonly progress: (progress: EngineDownloadProgress) => void;
}

function setup(extra: Partial<WasmEngineOptions> = {}, refuseCompiled = false) {
  const workers: FakeWorker[] = [];
  const loads: Load[] = [];
  const engine = new WasmEngine({
    assets: ASSETS,
    control: {
      describe: () => Promise.reject(new Error('unused')),
      start: () => Promise.reject(new Error('unused')),
      validate: () => Promise.reject(new Error('unused')),
      strategyInputs: () => Promise.reject(new Error('unused')),
    },
    hardwareConcurrency: 8,
    createWorker: () => {
      const worker = new FakeWorker(refuseCompiled);
      workers.push(worker);
      return worker as unknown as Worker;
    },
    loadModule: (module, progress) =>
      new Promise<ModuleSource>((resolve, reject) => loads.push({ module, resolve: () => resolve(COMPILED[module]), reject, progress })),
    ...extra,
  });
  /** The loads asked so far, by module. */
  const asked = () => loads.map((load) => load.module);
  /** Settles the latest load of `module`. */
  const settle = (module: EngineModule, error?: Error) => {
    const load = loads.filter((entry) => entry.module === module).at(-1)!;
    if (error === undefined) load.resolve();
    else load.reject(error);
  };
  /** Tells how much came of the latest load of `module`. */
  const progress = (module: EngineModule, bytes: number, total?: number, askedAgain?: true) =>
    loads.filter((entry) => entry.module === module).at(-1)!.progress({ bytes, ...(total === undefined ? {} : { total }), ...(askedAgain ? { askedAgain } : {}) });
  return { engine, workers, asked, settle, progress };
}

function request(runId: string, threads: number): EngineRunRequest {
  const input = { bytes: new Uint8Array([62, 115, 10, 65, 10]), sha256: 'f'.repeat(64), revisionIds: ['r1'], records: recordKeys([{ id: 's', length: 1 }]) };
  return { runId, argv: ['blastp', '-query', 'q.fa', '-subject', 's.fa'], query: input, subject: input, requestedThreads: threads };
}

/** A no-op sink for a search's output. */
function output() {
  return { postMessage: () => undefined };
}

/** Lets the promises that are due settle. */
const tick = () => new Promise((resolve) => setTimeout(resolve, 5));

/** Answers the latest check of `worker`. */
function answerCheck(worker: FakeWorker): void {
  worker.send({ type: 'tool-validated', generation: worker.init.generation, id: worker.last('tool-validate'), verdict: { ok: true } });
}

/** Ends the latest search of `worker` with `result`. */
function endSearch(worker: FakeWorker, result: WorkerRunResult = RESULT): void {
  worker.send({ type: 'done', generation: worker.init.generation, runId: worker.last('run'), ok: true, result });
}

describe('the start of the engine', () => {
  it('loads the serial module alone for a check, and both together for the first search of more than one thread', async () => {
    const { engine, asked, settle } = setup();
    void engine.validateTool(['windowmasker', '-mk_counts']);
    await tick();
    // Loaded beside the serial module, the threaded one made it ready later (line NP WW4j): it loads once the worker has
    // started on the serial one (the next test), or with it for a command that needs both.
    expect(asked()).toEqual(['serial']);
    settle('serial');
    await tick();
    expect(asked()).toEqual(['serial']);
    void engine.run(request('r1', 4), output(), () => undefined);
    await tick();
    expect(asked()).toEqual(['serial', 'threads']);
    // A first command that needs both loads them together.
    const fresh = setup();
    void fresh.engine.run(request('r1', 4), output(), () => undefined);
    await tick();
    expect(fresh.asked()).toEqual(['serial', 'threads']);
  });

  it('loads the threaded module in the background once a worker started on the serial one, and a threaded search then finds it', async () => {
    const { engine, workers, asked, settle } = setup();
    const check = engine.validateTool(['windowmasker']);
    settle('serial');
    await vi.waitFor(() => expect(workers[0]?.types).toContain('tool-validate'));
    const worker = workers[0]!;
    // The worker's start and its first check come first.
    expect(asked()).toEqual(['serial']);
    worker.send({ type: 'started', generation: 1 });
    expect(asked()).toEqual(['serial', 'threads']);
    answerCheck(worker);
    expect(await check).toEqual({ ok: true });
    settle('threads');
    await tick();
    const search = engine.run(request('r1', 4), output(), () => undefined);
    await vi.waitFor(() => expect(worker.types).toContain('run'));
    expect(worker.types).toEqual(['init', 'tool-validate', 'threads', 'run']);
    endSearch(worker, { ...RESULT, path: 'threaded', threads: 4 });
    expect((await search).threads).toBe(4);
    // Loaded once: a later start (here the same worker's message again) loads nothing more.
    worker.send({ type: 'started', generation: 1 });
    expect(asked()).toEqual(['serial', 'threads']);
  });

  it('loads the threaded module again for a threaded search when its load in the background failed', async () => {
    const { engine, workers, asked, settle } = setup();
    const check = engine.validateTool(['windowmasker']);
    settle('serial');
    await vi.waitFor(() => expect(workers[0]?.types).toContain('tool-validate'));
    const worker = workers[0]!;
    worker.send({ type: 'started', generation: 1 });
    settle('threads', new Error('The engine file /threads.wasm was not downloaded: network error'));
    answerCheck(worker);
    // The check does not see the failure.
    expect(await check).toEqual({ ok: true });
    await tick();
    const search = engine.run(request('r1', 4), output(), () => undefined);
    await vi.waitFor(() => expect(asked()).toEqual(['serial', 'threads', 'threads']));
    settle('threads');
    await vi.waitFor(() => expect(worker.types).toContain('run'));
    expect(worker.types).toEqual(['init', 'tool-validate', 'threads', 'run']);
    endSearch(worker);
    await search;
  });

  it('tells a run of the download of the modules that it waits for, both together, and that it has them', async () => {
    const { engine, settle, progress } = setup();
    const told: (EngineDownloadProgress | undefined)[] = [];
    // A check loads the serial module; its download began before the run.
    void engine.validateTool(['windowmasker', '-version']).catch(() => undefined);
    progress('serial', 3, 10);
    engine.run(request('r1', 4), output(), () => undefined, (now) => told.push(now)).catch(() => undefined);
    // How much there is in all is told once it is known of both.
    expect(told).toEqual([{ bytes: 3 }]);
    progress('serial', 5, 10, true);
    settle('serial');
    await tick();
    expect(told).toHaveLength(2);
    progress('threads', 0, undefined, true);
    progress('threads', 4, 20);
    progress('threads', 6);
    settle('threads');
    await tick();
    expect(told).toEqual([
      { bytes: 3 },
      { bytes: 5, askedAgain: true },
      { bytes: 10, askedAgain: true },
      { bytes: 14, total: 30 },
      { bytes: 16 },
      undefined,
    ]);
  });

  it('tells a run of one thread nothing of the threaded module, a cancelled one nothing more, and a tool run as a search', async () => {
    const { engine, workers, asked, settle, progress } = setup();
    const serial = vi.fn();
    engine.run(request('r1', 1), output(), () => undefined, serial).catch(() => undefined);
    settle('serial');
    await tick();
    workers[0]!.send({ type: 'started', generation: 1 });
    expect(asked()).toEqual(['serial', 'threads']);
    progress('threads', 4, 20);
    expect(serial).not.toHaveBeenCalled();
    engine.cancel('r1');

    // Nor while it still waits for the serial one itself.
    const both = setup();
    both.engine.prepare({ requestedThreads: 4, inputBytes: 10 });
    both.engine.run(request('r1', 1), output(), () => undefined, serial).catch(() => undefined);
    expect(both.asked()).toEqual(['serial', 'threads']);
    both.progress('threads', 4, 20);
    expect(serial).not.toHaveBeenCalled();
    both.progress('serial', 3, 10);
    expect(serial.mock.calls).toEqual([[{ bytes: 3, total: 10 }]]);

    const threaded = vi.fn();
    engine.run(request('r2', 4), output(), () => undefined, threaded).catch(() => undefined);
    expect(threaded.mock.calls).toEqual([[{ bytes: 4, total: 20 }]]);
    engine.cancel('r2');
    progress('threads', 6, 20);
    settle('threads');
    await tick();
    expect(threaded).toHaveBeenCalledTimes(1);

    const other = setup();
    const tool = vi.fn();
    other.engine.runTool(['windowmasker', '-version'], { onDownload: tool }).catch(() => undefined);
    other.progress('serial', 3, 10);
    other.settle('serial', new Error('network error'));
    await tick();
    expect(tool.mock.calls).toEqual([[{ bytes: 3, total: 10 }], [undefined]]);
  });

  it('counts a module that came at once no more, and one whose load failed from its new load', async () => {
    const { engine, settle, progress } = setup();
    const told: (EngineDownloadProgress | undefined)[] = [];
    const run = (id: string) => engine.run(request(id, 4), output(), () => undefined, (now) => told.push(now));
    const first = run('r1');
    progress('serial', 3, 10);
    settle('threads');
    await tick();
    progress('serial', 4, 10);
    settle('serial', new Error('network error'));
    await expect(first).rejects.toThrow('network error');
    expect(told.splice(0)).toEqual([{ bytes: 3 }, { bytes: 4, total: 10 }, undefined]);

    run('r2').catch(() => undefined);
    await tick();
    expect(told).toEqual([]);
    progress('serial', 1, 10);
    expect(told).toEqual([{ bytes: 1, total: 10 }]);
  });

  it('tells the page of the download of each module, whatever waits for it, and that it ended', async () => {
    const onDownload = vi.fn();
    const { engine, workers, asked, settle, progress } = setup({ onDownload });
    const told = () => onDownload.mock.calls.splice(0);
    const check = engine.validateTool(['windowmasker']);
    progress('serial', 3, 10);
    expect(told()).toEqual([['serial', { bytes: 3, total: 10 }]]);
    settle('serial', new Error('network error'));
    await expect(check).rejects.toThrow('network error');
    expect(told()).toEqual([['serial', undefined]]);

    // The next load, of which nothing is told: the file came at once.
    engine.validateTool(['windowmasker']).catch(() => undefined);
    settle('serial');
    await vi.waitFor(() => expect(workers[0]?.types).toContain('tool-validate'));
    expect(told()).toEqual([]);
    // The threaded module, loaded ahead.
    workers[0]!.send({ type: 'started', generation: 1 });
    expect(asked()).toEqual(['serial', 'serial', 'threads']);
    progress('threads', 0);
    settle('threads');
    await tick();
    expect(told()).toEqual([['threads', { bytes: 0 }], ['threads', undefined]]);
  });

  it('does not load the threaded module ahead where the page cannot share memory with its workers', async () => {
    vi.stubGlobal('crossOriginIsolated', false);
    try {
      const { engine, workers, asked, settle } = setup();
      const check = engine.validateTool(['windowmasker']);
      settle('serial');
      await vi.waitFor(() => expect(workers[0]?.types).toContain('tool-validate'));
      workers[0]!.send({ type: 'started', generation: 1 });
      answerCheck(workers[0]!);
      await check;
      expect(asked()).toEqual(['serial']);
    } finally {
      vi.unstubAllGlobals();
    }
  });

  it('runs a search of more than one thread on the serial module alone where the page cannot share memory with its workers', async () => {
    // Review R4 B1: the worker runs it serially with the reason (runtime.ts, threadedSupport), so the threaded module is not needed.
    vi.stubGlobal('crossOriginIsolated', false);
    try {
      const { engine, workers, asked, settle } = setup();
      engine.prepare({ requestedThreads: 4, inputBytes: 10 });
      const search = engine.run(request('r1', 4), output(), () => undefined);
      settle('serial');
      await vi.waitFor(() => expect(workers[0]?.types).toContain('run'));
      const worker = workers[0]!;
      worker.send({ type: 'started', generation: 1 });
      endSearch(worker);
      await search;
      expect(asked()).toEqual(['serial']);
      expect(worker.threads).toEqual([]);
      expect(worker.types).toEqual(['init', 'run']);
      expect(worker.posted.find((command) => command.type === 'run')).toMatchObject({ threads: 4 });
    } finally {
      vi.unstubAllGlobals();
    }
  });

  it('loads the threaded module ahead once for the page: a failed load is not tried again by the next generation', async () => {
    const { engine, workers, asked, settle } = setup();
    const first = engine.run(request('r1', 1), output(), () => undefined);
    settle('serial');
    await vi.waitFor(() => expect(workers[0]?.types).toContain('run'));
    workers[0]!.send({ type: 'started', generation: 1 });
    settle('threads', new Error('The engine file /threads.wasm is not the one of this release'));
    // A cancel ends that worker; the next generation starts without a new load in the background.
    engine.cancel('r1');
    await expect(first).rejects.toBeInstanceOf(RunCancelledError);
    const next = engine.run(request('r2', 1), output(), () => undefined);
    await vi.waitFor(() => expect(workers[1]?.types).toContain('run'));
    workers[1]!.send({ type: 'started', generation: 2 });
    endSearch(workers[1]!);
    await next;
    expect(asked()).toEqual(['serial', 'threads']);
    // A threaded command loads it again, as before.
    engine.prepare({ requestedThreads: 4, inputBytes: 10 });
    await tick();
    expect(asked()).toEqual(['serial', 'threads', 'threads']);
  });

  it('takes the preparations in the order asked: a later one of one thread is not followed by an older one of more', async () => {
    // Review R4 F1: the 4-thread preparation waits for the threaded module, the 1-thread one does not.
    const { engine, workers, settle } = setup();
    engine.prepare({ requestedThreads: 4, inputBytes: 10 });
    engine.prepare({ requestedThreads: 1, inputBytes: 10 });
    settle('serial');
    await vi.waitFor(() => expect(workers[0]?.types).toContain('prepare'));
    const worker = workers[0]!;
    settle('threads');
    await tick();
    expect(worker.types).toEqual(['init', 'prepare']);
    expect(worker.posted[1]).toEqual({ type: 'prepare', generation: 1, threads: 1 });

    // A search asked meanwhile replaces a preparation that still waits, also after it has ended.
    const fresh = setup();
    fresh.engine.prepare({ requestedThreads: 4, inputBytes: 10 });
    const search = fresh.engine.run(request('r1', 1), output(), () => undefined);
    fresh.settle('serial');
    await vi.waitFor(() => expect(fresh.workers[0]?.types).toContain('run'));
    endSearch(fresh.workers[0]!);
    await search;
    fresh.settle('threads');
    await tick();
    expect(fresh.workers[0]!.types).toEqual(['init', 'run']);
  });

  it('answers a check, a tool run and a search of one thread without the threaded module', async () => {
    const { engine, workers, asked, settle } = setup();
    const check = engine.validateTool(['windowmasker', '-mk_counts']);
    settle('serial');
    await vi.waitFor(() => expect(workers[0]?.types).toContain('tool-validate'));
    const worker = workers[0]!;
    // The generation starts on the serial module alone.
    expect(worker.init.serial).toBe(COMPILED.serial);
    expect('threads' in worker.init).toBe(false);
    answerCheck(worker);
    expect(await check).toEqual({ ok: true });

    const tool = engine.runTool(['windowmasker', '-mk_counts']);
    await vi.waitFor(() => expect(worker.types).toContain('tool'));
    worker.send({ type: 'tool-done', generation: 1, runId: worker.last('tool'), result: { status: 0, memory: RESULT.memory } });
    expect((await tool).status).toBe(0);

    const search = engine.run(request('r1', 1), output(), () => undefined);
    await vi.waitFor(() => expect(worker.types).toContain('run'));
    endSearch(worker);
    expect((await search).runtimeGeneration).toBe(1);

    // All of it without loading the threaded module, and the worker never got it.
    expect(asked()).toEqual(['serial']);
    expect(worker.threads).toEqual([]);
    expect(workers).toHaveLength(1);
  });

  it('starts a search of more than one thread once the threaded module is loaded, and gives the worker that module first', async () => {
    const { engine, workers, asked, settle } = setup();
    const check = engine.validateTool(['windowmasker']);
    settle('serial');
    await vi.waitFor(() => expect(workers[0]?.types).toContain('tool-validate'));
    const worker = workers[0]!;
    answerCheck(worker);
    await check;
    const search = engine.run(request('r1', 4), output(), () => undefined);
    await tick();
    expect(asked()).toEqual(['serial', 'threads']);
    expect(worker.types).toEqual(['init', 'tool-validate']);
    settle('threads');
    await vi.waitFor(() => expect(worker.types).toContain('run'));
    // In the generation that the check started: the threaded module, then the search.
    expect(worker.types).toEqual(['init', 'tool-validate', 'threads', 'run']);
    expect(worker.threads[0]).toEqual({ type: 'threads', generation: 1, module: COMPILED.threads });
    endSearch(worker, { ...RESULT, path: 'threaded', threads: 4 });
    expect((await search).threads).toBe(4);

    // Once per generation: the next threaded search and a threaded preparation do not post it again.
    engine.prepare({ requestedThreads: 2, inputBytes: 10 });
    await vi.waitFor(() => expect(worker.types).toContain('prepare'));
    const again = engine.run(request('r2', 4), output(), () => undefined);
    await vi.waitFor(() => expect(worker.types.filter((type) => type === 'run')).toHaveLength(2));
    endSearch(worker);
    await again;
    expect(worker.types).toEqual(['init', 'tool-validate', 'threads', 'run', 'prepare', 'run']);
    expect(workers).toHaveLength(1);
  });

  it('prepares one thread on the serial module at once, and more than one once the threaded module is there', async () => {
    const { engine, workers, settle } = setup();
    engine.prepare({ requestedThreads: 1, inputBytes: 10 });
    settle('serial');
    await vi.waitFor(() => expect(workers[0]?.types).toContain('prepare'));
    const worker = workers[0]!;
    expect(worker.types).toEqual(['init', 'prepare']);
    engine.prepare({ requestedThreads: 2, inputBytes: 10 });
    await tick();
    expect(worker.types).toEqual(['init', 'prepare']);
    settle('threads');
    await vi.waitFor(() => expect(worker.types).toHaveLength(4));
    expect(worker.posted.slice(2)).toEqual([
      { type: 'threads', generation: 1, module: COMPILED.threads },
      { type: 'prepare', generation: 1, threads: 2 },
    ]);
  });

  it('fails a search of more than one thread with the reason of a failed load of the threaded module, and goes on with the serial work', async () => {
    const { engine, workers, asked, settle } = setup();
    const threaded = engine.run(request('r1', 4), output(), () => undefined);
    await tick();
    expect(asked()).toEqual(['serial', 'threads']);
    settle('threads', new Error('The engine file /threads.wasm was not downloaded: HTTP 404'));
    await expect(threaded).rejects.toThrow('The engine file /threads.wasm was not downloaded: HTTP 404');
    settle('serial');
    // No worker was started for it, and the serial work starts one and is answered.
    expect(workers).toHaveLength(0);
    const check = engine.validateTool(['windowmasker']);
    await vi.waitFor(() => expect(workers[0]?.types).toContain('tool-validate'));
    const worker = workers[0]!;
    answerCheck(worker);
    expect(await check).toEqual({ ok: true });
    const serial = engine.run(request('r2', 1), output(), () => undefined);
    await vi.waitFor(() => expect(worker.types).toContain('run'));
    endSearch(worker);
    await serial;
    // The next search of more than one thread loads the threaded module again (the serial one stays loaded).
    const again = engine.run(request('r3', 4), output(), () => undefined);
    await vi.waitFor(() => expect(asked()).toEqual(['serial', 'threads', 'threads']));
    settle('threads');
    await vi.waitFor(() => expect(worker.types.filter((type) => type === 'run')).toHaveLength(2));
    expect(worker.types).toEqual(['init', 'tool-validate', 'run', 'threads', 'run']);
    endSearch(worker);
    await again;
  });

  it('fails what waits for a serial module that did not load, and loads it again for the next call', async () => {
    const { engine, workers, asked, settle } = setup();
    const check = engine.validateTool(['windowmasker']);
    const search = engine.run(request('r1', 4), output(), () => undefined);
    settle('serial', new Error('The engine file /serial.wasm was not downloaded: network error'));
    await expect(check).rejects.toThrow('/serial.wasm was not downloaded');
    await expect(search).rejects.toThrow('/serial.wasm was not downloaded');
    expect(asked()).toEqual(['serial', 'threads']);
    expect(workers).toHaveLength(0);
    const again = engine.validateTool(['windowmasker']);
    await vi.waitFor(() => expect(asked()).toEqual(['serial', 'threads', 'serial']));
    settle('serial');
    await vi.waitFor(() => expect(workers[0]?.types).toContain('tool-validate'));
    answerCheck(workers[0]!);
    expect(await again).toEqual({ ok: true });
  });

  it('gives a renewed generation and the one after a cancel the threaded module again before their threaded search', async () => {
    const { engine, workers, settle } = setup({ renewal: { maxRuns: 1 } });
    const first = engine.run(request('r1', 4), output(), () => undefined);
    settle('serial');
    await tick();
    settle('threads');
    await vi.waitFor(() => expect(workers[0]?.types).toContain('run'));
    expect(workers[0]!.types).toEqual(['init', 'threads', 'run']);
    endSearch(workers[0]!);
    await first;
    // The instance ran its one search: the next search renews the runtime (retire), and the new worker starts on serial.
    const renewed = engine.run(request('r2', 4), output(), () => undefined);
    await vi.waitFor(() => expect(workers[1]?.types).toContain('run'));
    expect(workers[0]!.terminated).toBe(true);
    expect(workers[1]!.types).toEqual(['init', 'threads', 'run']);
    expect(workers[1]!.init.generation).toBe(2);
    expect(workers[1]!.threads[0]).toEqual({ type: 'threads', generation: 2, module: COMPILED.threads });

    // A cancel ends that worker; a search of one thread starts the next on serial alone, and a threaded one gives it the module.
    engine.cancel('r2');
    await expect(renewed).rejects.toBeInstanceOf(RunCancelledError);
    expect(workers[1]!.terminated).toBe(true);
    const serial = engine.run(request('r3', 1), output(), () => undefined);
    await vi.waitFor(() => expect(workers[2]?.types).toContain('run'));
    expect(workers[2]!.types).toEqual(['init', 'run']);
    endSearch(workers[2]!);
    await serial;
    const threaded = engine.run(request('r4', 4), output(), () => undefined);
    // The instance of generation 3 ran its one search too: generation 4 takes this one.
    await vi.waitFor(() => expect(workers[3]?.types).toContain('run'));
    expect(workers[3]!.types).toEqual(['init', 'threads', 'run']);
    endSearch(workers[3]!);
    await threaded;
  });

  it('gives a browser that cannot post a compiled module the files of both modules, which the worker loads itself', async () => {
    const { engine, workers, settle } = setup({}, true);
    const search = engine.run(request('r1', 4), output(), () => undefined);
    settle('serial');
    await tick();
    settle('threads');
    await vi.waitFor(() => expect(workers[0]?.types).toContain('run'));
    const worker = workers[0]!;
    expect(worker.init.serial).toEqual({ asset: ASSETS.serial });
    expect(worker.threads).toEqual([{ type: 'threads', generation: 1, module: { asset: ASSETS.threads } }]);
    endSearch(worker);
    await search;
  });
});
