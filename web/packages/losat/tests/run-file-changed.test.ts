// The way of a RunFileChangedError from the Engine worker to the page (`DirectoryFile.blocks`; line WPUB, 2026-12-22): the worker posts it with the
// file's name, and says whether the engine stopped; the Gateway gives the page that error again, and ends the worker of an engine that stopped.
// For the three calls that open files: a search, a tool's run and the check of a tool's words. The Gateway and the worker's module are the package's,
// joined by messages that are cloned as a browser clones them; the runtime is a fake (tests/tool-runtime.test.ts has the real one's error).
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { recordKeys } from '../src/domain/dataset.ts';
import type { DirectoryFile } from '../src/domain/run-files.ts';
import { blockMark } from '../src/infra/block-mark.ts';
import { WasmEngine, type EngineModule } from '../src/infra/engine-worker/gateway.ts';
import type { EngineCommand, EngineEvent, ModuleSource, WorkerRunResult, WorkerToolResult } from '../src/infra/engine-worker/protocol.ts';
import { EngineStoppedError } from '../src/infra/reactor/abi.ts';
import { RunFileChangedError, type ToolValidation } from '../src/ports/engine.ts';

/** The fake runtimes: how many the worker made, the files that each call came with, and the error of the next call. */
const engine = vi.hoisted(() => ({ made: 0, files: [] as unknown[], error: undefined as Error | undefined }));

const MEMORY = { linearBytesBefore: 1, linearBytesAfter: 2, instanceRuns: 1 };
const SEARCHED: WorkerRunResult = { path: 'serial', threads: 1, engineBuild: 'serial', memory: MEMORY, subjectRetained: false, messages: 'diagnostics' };
const RAN: WorkerToolResult = { status: 0, memory: MEMORY };
const CHECKED: ToolValidation = { ok: true };

vi.mock('../src/infra/engine-worker/runtime.ts', () => {
  const answer = async <T>({ files }: { readonly files?: unknown }, result: T): Promise<T> => {
    engine.files.push(files);
    const { error } = engine;
    engine.error = undefined;
    if (error !== undefined) throw error;
    return result;
  };
  return {
    EngineRuntime: class {
      constructor() {
        engine.made++;
      }
      run = (request: { readonly files?: unknown }) => answer(request, SEARCHED);
      tool = (request: { readonly files?: unknown }) => answer(request, RAN);
      validateTool = (request: { readonly files?: unknown }) => answer(request, CHECKED);
    },
  };
});

/** What the worker's module sees as `self`: its messages go to the worker that the Gateway started last. */
const scope = {
  onmessage: null as ((event: MessageEvent<EngineCommand>) => void) | null,
  postMessage: (event: EngineEvent) => workers.at(-1)!.onmessage?.({ data: structuredClone(event) } as MessageEvent<EngineEvent>),
};
const workers: JoinedWorker[] = [];

/** A worker of the Gateway's that runs the worker's module: one module for all of them, which each `init` begins anew. */
class JoinedWorker {
  terminated = false;
  onmessage: ((event: MessageEvent<EngineEvent>) => void) | null = null;
  onerror = null;
  onmessageerror = null;

  postMessage(command: EngineCommand): void {
    const data = structuredClone(command);
    queueMicrotask(() => {
      if (!this.terminated) scope.onmessage!({ data } as MessageEvent<EngineCommand>);
    });
  }

  terminate(): void {
    this.terminated = true;
  }
}

beforeAll(async () => {
  vi.stubGlobal('self', scope);
  // No Web Locks: the worker takes its commands at once.
  vi.stubGlobal('navigator', { locks: undefined });
  vi.stubGlobal('__LOSAT_TEST_HOOKS__', false);
  await import('../src/infra/engine-worker/engine-worker.ts');
}, 60_000);
afterAll(() => vi.unstubAllGlobals());
afterEach(() => {
  workers.length = 0;
  Object.assign(engine, { made: 0, files: [], error: undefined });
});

const LETTERS = new TextEncoder().encode('>s\nACGTACGTACGT\n');
const FILE: DirectoryFile = {
  name: 'db/a.fa',
  file: new Blob([LETTERS]),
  blocks: { blockBytes: 10, marks: [blockMark(LETTERS.subarray(0, 10)), blockMark(LETTERS.subarray(10))] },
};

function gateway(): WasmEngine {
  const asset = { url: '/engine.wasm', sha256: 'a'.repeat(64), size: 1, artifactSha256: 'a'.repeat(64) };
  const unused = () => Promise.reject(new Error('unused'));
  return new WasmEngine({
    assets: { serial: asset, threads: { ...asset, transform: 'shared-memory guard' } },
    control: { describe: unused, start: unused, validate: unused, strategyInputs: unused },
    hardwareConcurrency: 1,
    createWorker: () => {
      const worker = new JoinedWorker();
      workers.push(worker);
      return worker as unknown as Worker;
    },
    loadModule: (module: EngineModule) => Promise.resolve({ module: { name: module }, artifact: {} } as unknown as ModuleSource),
  });
}

describe.each<[string, (of: WasmEngine) => Promise<unknown>, object]>([
  [
    'a search',
    (of) =>
      of.run(
        { runId: 'r', argv: ['blastn', '-db', 'db/a.fa', '-query', 'q.fa'], query: { bytes: LETTERS, sha256: 'f'.repeat(64), revisionIds: ['q'], records: recordKeys([{ id: 's', length: 12 }]) }, requestedThreads: 1, files: [FILE] },
        { postMessage: () => undefined },
        () => undefined,
      ),
    { path: 'serial', runtimeGeneration: 1 },
  ],
  ["a tool's run", (of) => of.runTool(['makeblastdb', '-in', 'db/a.fa'], { directory: [FILE] }), { status: 0 }],
  ["the check of a tool's words", (of) => of.validateTool(['makeblastdb', '-in', 'db/a.fa'], { directory: [FILE] }), { ok: true }],
])('%s on a file that is not as the page read it', (_, call, good) => {
  /** The error of a call whose runtime fails with `error`, as the page gets it. */
  const failed = async (of: WasmEngine, error: Error): Promise<unknown> => {
    engine.error = error;
    return call(of).then(
      () => 'no error',
      (thrown: unknown) => thrown,
    );
  };
  const refusal = { name: 'RunFileChangedError', fileName: 'db/a.fa', message: 'The file db/a.fa is not as the page read it: it was changed, moved or deleted' };

  it('gives the engine the marks of the file with the file', async () => {
    expect(await call(gateway())).toMatchObject(good);
    expect(engine.files).toEqual([[{ name: 'db/a.fa', file: expect.any(Blob), blocks: FILE.blocks }]]);
    const [[given]] = engine.files as [[DirectoryFile]];
    expect(new Uint8Array(await given.file.arrayBuffer())).toEqual(LETTERS);
  });

  it('is a RunFileChangedError with the name of the file on the page, and the worker goes on', async () => {
    const page = gateway();
    // The engine told the failed read as an error of its own.
    const error = await failed(page, new RunFileChangedError('db/a.fa', { cause: new Error('I/O error') }));
    expect(error).toBeInstanceOf(RunFileChangedError);
    expect(error).toMatchObject(refusal);
    expect((error as Error).cause).toMatchObject({ name: 'Error', message: 'I/O error' });
    expect(await call(page)).toMatchObject(good);
    expect(workers.map((worker) => worker.terminated)).toEqual([false]);
    expect(engine.made).toBe(1);
  });

  it('is that error also when the engine stopped on it, and the next call starts another worker', async () => {
    const page = gateway();
    const error = await failed(page, new RunFileChangedError('db/a.fa', { cause: new EngineStoppedError('stopped') }));
    expect(error).toBeInstanceOf(RunFileChangedError);
    expect(error).toMatchObject(refusal);
    expect(workers.map((worker) => worker.terminated)).toEqual([true]);
    expect(await call(page)).toMatchObject({ ...good, ...('runtimeGeneration' in good ? { runtimeGeneration: 2 } : {}) });
    expect(workers.map((worker) => worker.terminated)).toEqual([true, false]);
    expect(engine.made).toBe(2);
  });
});
