// The order in which the Engine worker (web/packages/losat/src/infra/engine-worker/engine-worker.ts) answers `init` and
// takes the searches that come with it, with a fake runtime and fake Web Locks. Line WQA's sweep, D2, its review, H1 and
// M1 (2026-11-19): the worker said that it started only once the browser granted its lock, and a search posted together
// with `init` (the first search of a new worker: after a cancel, before the warm-up, after a renewal) reached its
// synchronous call into the engine before that. The page therefore did not wait for the lock during that search, so a
// worker ended then left the run "Searching" for good, and an error then read as a worker that could not start. The
// worker's searches run in the browsers in tests/e2e/unavailable.spec.ts and tests/e2e/engine.spec.ts.
import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import type { LifeLocks } from 'losat';
import type { ReactorArtifact } from '../../../packages/losat/src/infra/reactor/artifact';
import type { EngineCommand, EngineEvent, EngineInit, WorkerPrepare, WorkerRun } from '../../../packages/losat/src/infra/engine-worker/protocol';

/** What the worker did, in order: the type of each message that it posted, and each call into its runtime. */
const done = vi.hoisted(() => [] as string[]);
/** The options of the latest runtime that the worker made. */
const made = vi.hoisted(() => ({ options: undefined as unknown }));

vi.mock('../../../packages/losat/src/infra/engine-worker/runtime', () => ({
  EngineRuntime: class {
    constructor(options: unknown) {
      made.options = options;
    }
    run(request: { readonly runId: string }, output?: { postMessage(message: unknown, transfer: Transferable[]): void }): Promise<unknown> {
      done.push(`search ${request.runId}`);
      output?.postMessage({ type: 'end', chunks: 0, bytes: 0, discards: 0 }, []);
      return Promise.resolve({ path: 'serial', threads: 1, engineBuild: 'serial', memory: {}, subjectRetained: false });
    }
    prepare(): Promise<void> {
      done.push('prepare');
      return Promise.resolve();
    }
  },
}));

/** Web Locks whose requests are granted only when the test says so, as a browser grants them a moment later. */
class LateLocks implements LifeLocks {
  private readonly waiting: Array<() => void> = [];

  request(_name: string, _options: { readonly signal?: AbortSignal }, callback: () => unknown): Promise<unknown> {
    return new Promise((resolve) => this.waiting.push(() => resolve(callback())));
  }

  grant(): void {
    for (const grant of this.waiting.splice(0)) grant();
  }
}

const INIT: EngineInit = {
  type: 'init',
  generation: 1,
  serial: { asset: { url: '/engine/serial.wasm', sha256: '' } },
  builds: { serial: 'serial', threads: 'threads' },
  lifeLock: 'losat-web:engine-life:1',
} as unknown as EngineInit;

const PREPARE: WorkerPrepare = { type: 'prepare', generation: 1, threads: 1 };

function run(runId: string): WorkerRun {
  return { type: 'run', generation: 1, runId } as unknown as WorkerRun;
}

/** Starts the worker's module with `locks` as its Web Locks; returns how to post a command to it. */
async function startWorker(
  locks: LifeLocks | undefined,
): Promise<{ post: (command: EngineCommand) => void; unreadable: () => void; events: EngineEvent[]; transfers: Array<Transferable[] | undefined> }> {
  const events: EngineEvent[] = [];
  const transfers: Array<Transferable[] | undefined> = [];
  const scope = {
    onmessage: null as ((event: MessageEvent<EngineCommand>) => void) | null,
    onmessageerror: null as (() => void) | null,
    postMessage(event: EngineEvent, transfer?: Transferable[]) {
      events.push(event);
      transfers.push(transfer);
      done.push(event.type);
    },
  };
  vi.stubGlobal('self', scope);
  vi.stubGlobal('navigator', { locks });
  vi.resetModules();
  await import('../../../packages/losat/src/infra/engine-worker/engine-worker');
  return {
    post: (command) => scope.onmessage?.({ data: command } as MessageEvent<EngineCommand>),
    unreadable: () => scope.onmessageerror?.(),
    events,
    transfers,
  };
}

/** Lets every promise and timer that is due settle. */
async function settle(): Promise<void> {
  for (let i = 0; i < 5; i++) await new Promise((resolve) => setTimeout(resolve, 0));
}

afterEach(() => {
  done.length = 0;
  vi.unstubAllGlobals();
});

// The first import transforms the worker's module graph, which took 5 s once under load (line NP WW4k R5): it is done here,
// with a timeout of its own, so that no test's timeout counts it.
beforeAll(async () => {
  await startWorker(undefined);
  done.length = 0;
  vi.unstubAllGlobals();
}, 60_000);

describe('Engine worker', () => {
  it('loads its module again after a load that failed, and once for the calls that wait', async () => {
    const { post } = await startWorker(undefined);
    const fetched = vi.fn(() => Promise.resolve(new Response('gone', { status: 404 })));
    vi.stubGlobal('fetch', fetched);
    post({ ...INIT, serial: { asset: { url: 'http://localhost/engine/serial.wasm', sha256: '' } } } as unknown as EngineInit);
    const { serial } = made.options as { serial: () => Promise<unknown> };
    await Promise.all([expect(serial()).rejects.toThrow(), expect(serial()).rejects.toThrow()]);
    // A load asks twice for a file that the site refuses: once more past the browser's HTTP cache (download.ts).
    expect(fetched).toHaveBeenCalledTimes(2);
    await expect(serial()).rejects.toThrow();
    expect(fetched).toHaveBeenCalledTimes(4);
  });

  it('says at once that it started, and starts no search before it holds its lock and has said so', async () => {
    const locks = new LateLocks();
    const { post, events } = await startWorker(locks);
    post(INIT);
    post(run('r1'));
    await settle();
    // Before, the search ran here, and the worker said nothing until the browser granted its lock.
    expect(done).toEqual(['started']);
    locks.grant();
    await settle();
    expect(done).toEqual(['started', 'life', 'search r1', 'output', 'done']);
    expect(events.find((event) => event.type === 'life')).toEqual({ type: 'life', generation: 1, held: true });
  });

  it('starts no preparation before it holds its lock and has said so', async () => {
    const locks = new LateLocks();
    const { post } = await startWorker(locks);
    post(INIT);
    post(PREPARE);
    await settle();
    expect(done).toEqual(['started']);
    locks.grant();
    await settle();
    expect(done).toEqual(['started', 'life', 'prepare']);
  });

  it('without Web Locks, says that it holds no lock, and then searches', async () => {
    const { post, events } = await startWorker(undefined);
    post(INIT);
    post(run('r1'));
    await settle();
    expect(done).toEqual(['started', 'life', 'search r1', 'output', 'done']);
    expect(events.find((event) => event.type === 'life')).toEqual({ type: 'life', generation: 1, held: false });
  });

  // Item WPUB-DBREAD-MSGERR (2026-12-27): a search whose command the worker could not read waited for good.
  it('tells the page of a command that it cannot read, also of its first', async () => {
    const { post, unreadable, events } = await startWorker(undefined);
    unreadable();
    // Chromium gives it as a message without data.
    post(null as unknown as EngineCommand);
    expect(events).toEqual([{ type: 'unread' }, { type: 'unread' }]);
  });

  it('posts run output messages with generation and runId and transfers chunk buffers', async () => {
    const { post, events, transfers } = await startWorker(undefined);
    post({ ...INIT, generation: 3 });
    post({ ...run('r-out'), generation: 3 });
    await settle();
    const outIdx = events.findIndex((event) => event.type === 'output');
    expect(outIdx).toBeGreaterThanOrEqual(0);
    expect(events[outIdx]).toEqual({ type: 'output', generation: 3, runId: 'r-out', message: { type: 'end', chunks: 0, bytes: 0, discards: 0 } });
    expect(transfers[outIdx]).toEqual([]);
  });

  // Line NP WW4k (2026-11-29): `init` carries the serial module only; the Gateway posts the threaded one (`threads`) before
  // the first search or preparation of more than one thread. Its runtime's loader of the threaded module takes that one.
  it("gives its runtime the threaded module that `threads` brought, and none before it came", async () => {
    const { post } = await startWorker(undefined);
    post(INIT);
    const { threads } = made.options as { threads: () => Promise<{ readonly module: WebAssembly.Module; readonly artifact: ReactorArtifact }> };
    // Without it the runtime runs serially and says why (runtime.ts, run: the reason of a fallback).
    await expect(threads()).rejects.toThrow('the Engine worker was not given the threaded module');
    const compiled = { module: {} as WebAssembly.Module, artifact: { memory: {} } as unknown as ReactorArtifact };
    post({ type: 'threads', generation: 1, module: compiled });
    // A second one changes nothing: a generation gets it once (posted before the runtime asks, so the first is kept, not cached).
    post({ type: 'threads', generation: 1, module: { module: {} as WebAssembly.Module, artifact: compiled.artifact } });
    expect(await threads()).toBe(compiled);
    expect(await threads()).toBe(compiled);
  });
});
