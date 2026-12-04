// A thread worker (web/packages/losat/src/infra/engine-worker/thread-worker.ts) with a fake instance of the threaded
// module: it becomes ready once its instance is ready and reports a thread that stops on the generation's shared buffer
// (signals.ts). The browser here refuses BroadcastChannel. The real thread workers run in the browsers
// (tests/e2e/engine.spec.ts, tests/e2e/private-window.spec.ts).
import { afterEach, describe, expect, it, vi } from 'vitest';
import { InstanceUse } from '../../../packages/losat/src/infra/engine-worker/instance-use';
import { EngineSignals } from '../../../packages/losat/src/infra/engine-worker/signals';
import { KeptStore, makeStore } from '../../../packages/losat/src/infra/reactor/kept-store';
import { TABLE_BYTES } from '../../../packages/losat/src/infra/reactor/run-directory';
import {
  SLOT_FAILED,
  SLOT_READY,
  SLOT_RUNNING,
  type ThreadCommand,
} from '../../../packages/losat/src/infra/engine-worker/protocol';

vi.mock('../../../packages/losat/src/infra/reactor/instance', () => ({
  instantiateThread: () =>
    Promise.resolve({
      start: () => {
        throw new Error('unreachable');
      },
    }),
}));

/** Waits until `condition` holds. */
async function until(condition: () => boolean): Promise<void> {
  for (let i = 0; i < 1000 && !condition(); i++) await new Promise((resolve) => setTimeout(resolve, 1));
  expect(condition()).toBe(true);
}

afterEach(() => {
  vi.unstubAllGlobals();
});

describe("a thread worker where the site's data is blocked", () => {
  it('becomes ready and reports a thread that stops on the shared signal buffer', async () => {
    vi.stubGlobal(
      'BroadcastChannel',
      class {
        constructor() {
          throw new DOMException('The operation is insecure.', 'SecurityError');
        }
      },
    );
    const scope = { onmessage: null as ((event: MessageEvent<ThreadCommand>) => void) | null, postMessage: vi.fn() };
    vi.stubGlobal('self', scope);
    vi.resetModules();
    await import('../../../packages/losat/src/infra/engine-worker/thread-worker');

    const slot = new Int32Array(new SharedArrayBuffer(4));
    const use = InstanceUse.create();
    const signals = new EngineSignals(use.buffer);
    const faultPromise = signals.nextFault();
    const prepare: ThreadCommand = {
      type: 'prepare',
      module: {} as WebAssembly.Module,
      memory: {} as WebAssembly.Memory,
      slot: slot.buffer as SharedArrayBuffer,
      use: use.buffer,
      directory: new SharedArrayBuffer(TABLE_BYTES),
    };
    scope.onmessage?.({ data: prepare } as MessageEvent<ThreadCommand>);
    await until(() => Atomics.load(slot, 0) === SLOT_READY);

    // As ThreadHost.spawn claims the slot, counts the thread and starts it.
    Atomics.store(slot, 0, SLOT_RUNNING);
    use.startThread();
    const started = new Int32Array(new SharedArrayBuffer(4));
    const kept = makeStore(2, true) as SharedArrayBuffer;
    const start: ThreadCommand = { type: 'start', tid: 3, startArg: 0, started: started.buffer as SharedArrayBuffer, files: [], kept };
    scope.onmessage?.({ data: start } as MessageEvent<ThreadCommand>);
    expect(await faultPromise).toEqual({ type: 'fault', tid: 3, message: 'The engine stopped: unreachable' });
    signals.close();
    expect(Atomics.load(slot, 0)).toBe(SLOT_FAILED);
    expect(use.uses()).toBe(0);
    expect(scope.postMessage).not.toHaveBeenCalled();
    // The thread gave back its place in the run's kept bytes (review of WW4m R3, nit 5): the run's two threads have one
    // each, so the second takes the first's read-ahead from the run's store and reads nothing.
    const reads: number[] = [];
    const read = (at: number, stop: number) => (reads.push(at), new Uint8Array(stop - at));
    for (const thread of [new KeptStore(kept), new KeptStore(kept)]) thread.read(0, 1_000_000, 0, 10, read, () => {});
    expect(reads).toEqual([0]);
  });
});
