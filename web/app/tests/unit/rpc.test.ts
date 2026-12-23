import { describe, expect, it } from 'vitest';
import { rpcClient, serveRpc, type RpcEndpoint } from '../../src/infra/data-worker/rpc';

interface Service {
  add(a: number, b: number): Promise<number>;
  fail(): Promise<never>;
  bytes(): Promise<{ readonly data: Uint8Array }>;
  hidden(): Promise<string>;
  count(bytes: Uint8Array, onStep: (step: number, of: number) => void): Promise<string>;
  take(command: { readonly op: string; readonly bytes: Uint8Array }, whole: Uint8Array, part: Uint8Array): Promise<number[]>;
  wait(signal: AbortSignal): Promise<void>;
}

class Impl implements Service {
  async add(a: number, b: number) {
    return a + b;
  }
  async fail(): Promise<never> {
    const error = new Error('Not enough temporary storage');
    error.name = 'StorageFullError';
    throw error;
  }
  async bytes() {
    return { data: new Uint8Array([1, 2, 3]) };
  }
  async hidden() {
    return 'secret';
  }
  /** The function that the last `count` was given, kept to call it after the call has settled. */
  told?: (step: number, of: number) => void;
  /** The signal that the last `wait` was given. */
  given?: AbortSignal;
  async wait(signal: AbortSignal) {
    this.given = signal;
    if (!signal.aborted) await new Promise((resolve) => signal.addEventListener('abort', resolve));
    signal.throwIfAborted();
  }
  async count(bytes: Uint8Array, onStep: (step: number, of: number) => void) {
    this.told = onStep;
    for (let step = 1; step <= bytes.length; step++) onStep(step, bytes.length);
    return `counted ${bytes.length}`;
  }
  async take(command: { readonly op: string; readonly bytes: Uint8Array }, whole: Uint8Array, part: Uint8Array) {
    return [command.bytes.length, whole.length, part.length];
  }
}

/** Two in-memory endpoints wired asynchronously with structuredClone and transfer. */
function pair(): [RpcEndpoint, RpcEndpoint] {
  const left = new EventTarget();
  const right = new EventTarget();
  const make = (self: EventTarget, peer: EventTarget): RpcEndpoint => ({
    postMessage: (message, transfer) => {
      const cloned = structuredClone(message, { transfer });
      queueMicrotask(() => peer.dispatchEvent(new MessageEvent('message', { data: cloned })));
    },
    addEventListener: (type, listener) => self.addEventListener(type, listener),
  });
  return [make(left, right), make(right, left)];
}

function connect(service: Service | Promise<Service> = new Impl()) {
  const [clientEnd, serverEnd] = pair();
  serveRpc(serverEnd, service, ['add', 'fail', 'bytes', 'count', 'take', 'wait']);
  return rpcClient<Service>(clientEnd, ['add', 'fail', 'bytes', 'hidden', 'count', 'take', 'wait']);
}

describe('rpc', () => {
  it('calls the served methods and returns their results', async () => {
    const client = connect();
    expect(await client.add(2, 3)).toBe(5);
    expect(await client.bytes()).toEqual({ data: new Uint8Array([1, 2, 3]) });
  });

  it('keeps the name and message of an error', async () => {
    const error = await connect()
      .fail()
      .catch((e: unknown) => e as Error);
    expect(error.name).toBe('StorageFullError');
    expect(error.message).toBe('Not enough temporary storage');
  });

  // Review r2 of line WQA's D49b, L-c (2026-12-04): a reason whose name or message cannot be read (a revoked Proxy, a
  // message getter that throws) is answered with fixed words, where the call waited until the worker ended.
  it('answers a call whose method rejects with a reason that cannot be read', async () => {
    const revoked = Proxy.revocable({}, {});
    revoked.revoke();
    const unreadable = new Error('kept');
    Object.defineProperty(unreadable, 'message', {
      get() {
        throw new Error('no message');
      },
    });
    for (const reason of [revoked.proxy, unreadable]) {
      const service = new Impl();
      service.fail = () => Promise.reject(reason);
      const error = await connect(service)
        .fail()
        .catch((e: unknown) => e as Error);
      expect([error.name, error.message]).toEqual(['Error', 'an error without a message']);
    }
  });

  // Line WUX (2026-12-01): DataGateway.indexSource tells the page how much of a source it has read while the call runs.
  it("calls a call's function with each update before the result, and no more once the call has settled", async () => {
    const impl = new Impl();
    const client = connect(impl);
    const steps: Array<readonly [number, number]> = [];
    const bytes = new Uint8Array([1, 2, 3]);
    expect(await client.count(bytes, (step, of) => steps.push([step, of]))).toBe('counted 3');
    expect(steps).toEqual([
      [1, 3],
      [2, 3],
      [3, 3],
    ]);
    // The bytes own their buffer, which moved to the served side (the transfer rule of rpc.ts).
    expect(bytes.byteLength).toBe(0);
    // An update after the result: a later answer on the same channel comes after it, and the function was not called.
    impl.told!(4, 3);
    expect(await client.add(1, 1)).toBe(2);
    expect(steps).toHaveLength(3);
  });

  it("aborts the served method's signal once the caller's is aborted, before or after the call, and not of another call", async () => {
    const impl = new Impl();
    const client = connect(impl);
    const stop = new AbortController();
    const waiting = client.wait(stop.signal);
    const other = new AbortController();
    const waitingToo = client.wait(other.signal);
    expect(await client.add(1, 1)).toBe(2);
    expect(impl.given!.aborted).toBe(false);
    stop.abort();
    await expect(waiting).rejects.toMatchObject({ name: 'AbortError' });
    expect(impl.given!.aborted).toBe(false);
    other.abort();
    await expect(waitingToo).rejects.toMatchObject({ name: 'AbortError' });
    await expect(client.wait(AbortSignal.abort())).rejects.toMatchObject({ name: 'AbortError' });
  });

  // Line WQA, D49b (2026-12-04): a chunk of a tool run's output reaches the Data worker moved (DataGateway.toolOutput); since
  // #1899 the call copied it, where the MessagePort before had moved it.
  it('moves the buffer that an argument, or a property of one, owns whole, and copies a view of part of a buffer', async () => {
    const command = { op: 'write', bytes: new Uint8Array([1, 2, 3, 4]) };
    const whole = new Uint8Array([5, 6]);
    const backing = new Uint8Array([7, 8, 9]);
    expect(await connect().take(command, whole, backing.subarray(1))).toEqual([4, 2, 2]);
    // Moved: the caller's arrays are empty, their buffers are the served side's.
    expect(command.bytes.byteLength).toBe(0);
    expect(whole.byteLength).toBe(0);
    // Copied: the rest of that buffer may still be the caller's.
    expect(backing).toEqual(new Uint8Array([7, 8, 9]));
  });

  it('serves only the listed methods', async () => {
    await expect(connect().hidden()).rejects.toThrow('unknown method hidden');
  });

  it('ignores a message that is not a call and does not answer it', async () => {
    const [clientEnd, serverEnd] = pair();
    const replies: unknown[] = [];
    clientEnd.addEventListener('message', (event) => replies.push((event as MessageEvent).data));
    serveRpc(serverEnd, new Impl(), ['add']);
    clientEnd.postMessage({ type: 'run-output', runId: 'r1', message: { type: 'end', totals: {} } }, []);
    await new Promise((resolve) => setTimeout(resolve, 20));
    expect(replies).toEqual([]);
  });

  it('rejects every call when the service fails to start', async () => {
    const client = connect(Promise.reject(new Error('no storage')));
    await expect(client.add(1, 1)).rejects.toThrow('no storage');
  });

  it('keeps working after an error event of a worker that has answered', async () => {
    const target = new EventTarget();
    const endpoint: RpcEndpoint = {
      postMessage: (message) => {
        const { id } = message as { id: number };
        queueMicrotask(() => target.dispatchEvent(new MessageEvent('message', { data: { id, ok: true, value: 3 } })));
      },
      addEventListener: (type, listener) => target.addEventListener(type, listener),
    };
    const client = rpcClient<Service>(endpoint, ['add']);
    expect(await client.add(1, 2)).toBe(3);
    target.dispatchEvent(new Event('error'));
    expect(await client.add(1, 2)).toBe(3);
  });

  it('rejects pending and later calls when the worker fails to start', async () => {
    const target = new EventTarget();
    const endpoint: RpcEndpoint = {
      postMessage: () => undefined,
      addEventListener: (type, listener) => target.addEventListener(type, listener),
    };
    const client = rpcClient<Service>(endpoint, ['add']);
    const pending = client.add(1, 2);
    target.dispatchEvent(new Event('error'));
    await expect(pending).rejects.toThrow('the worker stopped');
    await expect(client.add(1, 2)).rejects.toThrow('the worker stopped');
  });

  it('names what could not start, and tells it once', async () => {
    const target = new EventTarget();
    const endpoint: RpcEndpoint = {
      postMessage: () => undefined,
      addEventListener: (type, listener) => target.addEventListener(type, listener),
    };
    const told: Error[] = [];
    const client = rpcClient<Service>(endpoint, ['add'], { notStarted: () => new Error('the part could not start'), onEnd: (error) => told.push(error) });
    const pending = client.add(1, 2);
    target.dispatchEvent(new Event('error'));
    target.dispatchEvent(new Event('error'));
    await expect(pending).rejects.toThrow('the part could not start');
    expect(told.map((error) => error.message)).toEqual(['the part could not start']);
  });

  // Line WQA's sweep, D2 (2026-11-19): a worker that ends without an error event (the browser ended it) never answered,
  // and its calls waited for good: a run stayed "Organizing results", a pasted text "Reading the records…".
  it('rejects pending and later calls once the worker has ended without an error event', async () => {
    const target = new EventTarget();
    const endpoint: RpcEndpoint = {
      postMessage: (message) => {
        const { id } = message as { id: number };
        // The first call is answered; the worker then ends, and answers nothing.
        if (id === 1) queueMicrotask(() => target.dispatchEvent(new MessageEvent('message', { data: { id, ok: true, value: 3 } })));
      },
      addEventListener: (type, listener) => target.addEventListener(type, listener),
    };
    let end: (error: Error) => void = () => undefined;
    const told: Error[] = [];
    const client = rpcClient<Service>(endpoint, ['add'], { ended: new Promise((resolve) => (end = resolve)), onEnd: (error) => told.push(error) });
    expect(await client.add(1, 2)).toBe(3);
    const pending = client.add(1, 2);
    end(new Error('the part stopped'));
    await expect(pending).rejects.toThrow('the part stopped');
    await expect(client.add(1, 2)).rejects.toThrow('the part stopped');
    expect(told.map((error) => error.message)).toEqual(['the part stopped']);
  });
});
