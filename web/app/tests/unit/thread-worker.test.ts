// A thread worker (web/packages/losat/src/infra/engine-worker/thread-worker.ts) with a fake instance of the threaded
// module: it becomes ready once its instance is ready and reports a thread that stops on the generation's shared buffer
// (signals.ts). The browser here refuses BroadcastChannel. The real thread workers run in the browsers
// (tests/e2e/engine.spec.ts, tests/e2e/private-window.spec.ts).
import { afterEach, describe, expect, it, vi } from 'vitest';
import { InstanceUse } from '../../../packages/losat/src/infra/engine-worker/instance-use';
import { EngineSignals } from '../../../packages/losat/src/infra/engine-worker/signals';
import { makeStore } from '../../../packages/losat/src/infra/reactor/kept-store';
import { TABLE_BYTES } from '../../../packages/losat/src/infra/reactor/run-directory';
import {
  SLOT_FAILED,
  SLOT_READY,
  SLOT_RUNNING,
  type ThreadCommand,
} from '../../../packages/losat/src/infra/engine-worker/protocol';

/** What the fake thread throws when it starts: a Wasm trap, unless a test gives another reason. */
const thrown = vi.hoisted(() => ({ reason: (): unknown => new Error('unreachable') }));

vi.mock('../../../packages/losat/src/infra/reactor/instance', () => ({
  instantiateThread: () =>
    Promise.resolve({
      start: () => {
        const reason = thrown.reason();
        if (reason !== undefined) throw reason;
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
  vi.restoreAllMocks();
  thrown.reason = () => new Error('unreachable');
});

/**
 * Starts a thread, as ThreadHost.spawn does, in a thread worker where the site's data is blocked: its start throws
 * `thrown.reason()`. Gives the thread's fault, its slot, the instance's use count, the worker's scope and
 * the calls that gave its directory a run's files and store.
 */
async function startThread() {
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
  const take = vi.spyOn((await import('../../../packages/losat/src/infra/reactor/run-directory')).RunDirectory.prototype, 'take');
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
  const kept = makeStore([], 2, true) as SharedArrayBuffer;
  const start: ThreadCommand = { type: 'start', tid: 3, startArg: 0, started: started.buffer as SharedArrayBuffer, files: [], kept };
  scope.onmessage?.({ data: start } as MessageEvent<ThreadCommand>);
  return { faultPromise, signals, slot, use, scope, take };
}

async function startFailingThread() {
  const { faultPromise, ...rest } = await startThread();
  return { fault: await faultPromise, ...rest };
}

describe("a thread worker where the site's data is blocked", () => {
  it('becomes ready and reports a thread that stops on the shared signal buffer', async () => {
    const { fault, signals, slot, use, scope, take } = await startFailingThread();
    expect(fault).toEqual({ type: 'fault', tid: 3, message: 'The engine stopped: unreachable' });
    // The worker keeps no file of the run, nor its store.
    expect(take).toHaveBeenLastCalledWith([], undefined);
    signals.close();
    expect(Atomics.load(slot, 0)).toBe(SLOT_FAILED);
    expect(use.uses()).toBe(0);
    expect(scope.postMessage).not.toHaveBeenCalled();
  });

  it('keeps no file of the run, nor its store, once the thread has returned', async () => {
    thrown.reason = () => undefined;
    const { signals, slot, use, take } = await startThread();
    await until(() => Atomics.load(slot, 0) === SLOT_READY);
    signals.close();
    expect(use.uses()).toBe(0);
    expect(take.mock.calls.at(-2)).toEqual([[], expect.any(SharedArrayBuffer)]);
    expect(take).toHaveBeenLastCalledWith([], undefined);
  });

  // Review r2 of line WQA's D49b, L-b (2026-12-04): a reason whose message cannot be read (a revoked Proxy, a message
  // getter that throws) no longer throws out of the worker's catch, where the fault went untold and the slot stayed.
  it('reports a thread that stops with a reason whose message cannot be read, and ends its slot failed', async () => {
    const revoked = Proxy.revocable({}, {});
    revoked.revoke();
    const unreadable = new Error('kept');
    Object.defineProperty(unreadable, 'message', {
      get() {
        throw new Error('no message');
      },
    });
    for (const reason of [revoked.proxy, unreadable]) {
      thrown.reason = () => reason;
      const { fault, signals, slot, use, scope } = await startFailingThread();
      expect(fault).toEqual({ type: 'fault', tid: 3, message: 'The engine stopped: an error without a message' });
      signals.close();
      expect(Atomics.load(slot, 0)).toBe(SLOT_FAILED);
      expect(use.uses()).toBe(0);
      expect(scope.postMessage).not.toHaveBeenCalled();
    }
  });
});
