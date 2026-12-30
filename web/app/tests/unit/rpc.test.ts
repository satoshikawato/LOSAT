import { describe, expect, it } from 'vitest';
import { isMemoryFailure } from '../../src/infra/memory-failure';
import { rpcClient, serveRpc, UNREAD_LIMIT, type RpcEndpoint, type RpcServing } from '../../src/infra/data-worker/rpc';

interface Service {
  add(a: number, b: number): Promise<number>;
  fail(): Promise<never>;
  bytes(): Promise<{ readonly data: Uint8Array }>;
  hidden(): Promise<string>;
  count(bytes: Uint8Array, onStep: (step: number, of: number) => void): Promise<string>;
  take(command: { readonly op: string; readonly bytes: Uint8Array }, whole: Uint8Array, part: Uint8Array): Promise<number[]>;
  wait(signal: AbortSignal): Promise<void>;
  answer(value: unknown): Promise<unknown>;
  step(value: unknown, onStep: (value: unknown) => void): Promise<string>;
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
  /** Answers `value`, or with a function when it is 'a function', which no structured clone takes. */
  async answer(value: unknown) {
    return value === 'a function' ? { read: () => value } : value;
  }
  /** Tells `onStep` of `value`, and fails with an error of its own that wraps the update's, as a method may. */
  async step(value: unknown, onStep: (value: unknown) => void) {
    try {
      onStep(value);
    } catch (error) {
      throw new Error('the step was not told', { cause: error });
    }
    return 'told';
  }
}

/** What Chromium's postMessage throws for an answer that V8's serializer has no memory for (line WPUB-DB-READ, 2026-12-22). */
const CHROMIUM_CLONE_MEMORY = () =>
  new DOMException(
    "Failed to execute 'postMessage' on 'DedicatedWorkerGlobalScope': Data cannot be cloned, out of memory.",
    'DataCloneError',
  );

/** How a browser gives a message that arrived but that it could not read. */
type UnreadAs = 'message' | 'messageerror';

/** A message that the browser could not send for want of memory, in the tests below: one that holds this mark. */
const TOO_BIG = 'too big to send';

/**
 * Two in-memory endpoints wired asynchronously with structuredClone and transfer. A message that holds TOO_BIG, as its
 * result or an update, is not sent: its postMessage throws `refuse()` (Chromium's error by default). A message that
 * `unreadable` picks arrives in its turn as an event of type `unreadAs` without data, which does not say what it was:
 * WebKit gives a `messageerror`, Chromium a `message` (both seen with a full memory, line WPUB-DB-READ, 2026-12-27).
 */
function pair(
  refuse: () => unknown = CHROMIUM_CLONE_MEMORY,
  unreadable: (message: unknown) => boolean = () => false,
  unreadAs: UnreadAs = 'messageerror',
): [RpcEndpoint, RpcEndpoint] {
  const left = new EventTarget();
  const right = new EventTarget();
  const make = (self: EventTarget, peer: EventTarget): RpcEndpoint => ({
    postMessage: (message, transfer) => {
      const answer = message as { value?: unknown; update?: readonly unknown[] };
      if (answer.value === TOO_BIG || answer.update?.includes(TOO_BIG) === true) throw refuse();
      const cloned = structuredClone(message, { transfer });
      const event = unreadable(message) ? new MessageEvent(unreadAs, { data: null }) : new MessageEvent('message', { data: cloned });
      queueMicrotask(() => peer.dispatchEvent(event));
    },
    addEventListener: (type, listener) => self.addEventListener(type, listener),
  });
  return [make(left, right), make(right, left)];
}

/** The error that `call` rejects with; a call that resolves fails the test. */
const rejection = (call: Promise<unknown>): Promise<Error> =>
  call.then(
    () => {
      throw new Error('the call was answered');
    },
    (e: unknown) => e as Error,
  );

function connect(
  service: Service | Promise<Service> = new Impl(),
  serving?: RpcServing,
  refuse?: () => unknown,
  unreadable?: (message: unknown) => boolean,
  unreadAs?: UnreadAs,
) {
  const [clientEnd, serverEnd] = pair(refuse, unreadable, unreadAs);
  serveRpc(serverEnd, service, ['add', 'fail', 'bytes', 'count', 'take', 'wait', 'answer', 'step'], serving);
  return rpcClient<Service>(clientEnd, ['add', 'fail', 'bytes', 'hidden', 'count', 'take', 'wait', 'answer', 'step']);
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

  // Line WPUB-DB-READ (2026-12-22): in Chromium the record table of 9 million reads of 150 nt could not be sent to the page,
  // whose card showed the browser's error ("This input cannot be read: Failed to execute 'postMessage' on
  // 'DedicatedWorkerGlobalScope': Data cannot be cloned, out of memory.").
  it('fails a call whose answer the browser has no memory to send with the failure of the served side, or its own', async () => {
    const failed = (call: Promise<unknown>) => call.then(
      () => 'answered',
      (e: unknown) => [(e as Error).name, (e as Error).message],
    );
    const own = ['AnswerMemoryError', 'The browser had no memory to pass this answer to the page.'];
    expect(await failed(connect().answer(TOO_BIG))).toEqual(own);
    expect(await failed(connect().step(TOO_BIG, () => undefined))).toEqual(own);
    // The served side names it for its methods, and leaves the others to the channel's words.
    const causes: unknown[] = [];
    const memory = (method: string, cause: unknown) => {
      causes.push(cause);
      return method === 'answer' ? Object.assign(new Error('This input needs more memory.'), { name: 'InputMemoryError' }) : undefined;
    };
    const named = ['InputMemoryError', 'This input needs more memory.'];
    expect(await failed(connect(new Impl(), { memory }).answer(TOO_BIG))).toEqual(named);
    expect(await failed(connect(new Impl(), { memory }).step(TOO_BIG, () => undefined))).toEqual(own);
    expect(causes.map((cause) => (cause as Error).name)).toEqual(['DataCloneError', 'DataCloneError']);
    // A RangeError, and the string that SpiderMonkey throws when its memory is full, are wants of memory as well.
    for (const refuse of [() => new RangeError('Array buffer allocation failed'), () => 'out of memory']) {
      expect(await failed(connect(new Impl(), { memory }, refuse).answer(TOO_BIG))).toEqual(named);
    }
    // An answer that can be sent is not touched; nor is the method's own failure.
    expect(await connect(new Impl(), { memory }).answer('small')).toBe('small');
    expect(await failed(connect(new Impl(), { memory }).fail())).toEqual(['StorageFullError', 'Not enough temporary storage']);
  });

  it('fails a call whose answer cannot be cloned at all with the browser\'s error, not as a want of memory', async () => {
    const memory = () => new Error('no memory');
    const error = await rejection(connect(new Impl(), { memory }).answer('a function'));
    expect(error.name).toBe('DataCloneError');
    expect(error.message).toMatch(/could not be cloned/);
    // The same failure of an update, which the method wrapped in its own.
    const refused = () => new DOMException('function () {} could not be cloned.', 'DataCloneError');
    const update = await rejection(connect(new Impl(), { memory }, refused).step(TOO_BIG, () => undefined));
    expect([update.name, update.message]).toEqual(['DataCloneError', 'function () {} could not be cloned.']);
  });

  it('fails a call that could not send several messages with the browser\'s first error', async () => {
    /** Goes on past the first update that is not told. */
    class Twice extends Impl {
      override async step(value: unknown, onStep: (value: unknown) => void) {
        try {
          onStep(value);
        } catch {
          // The second update tells the same.
        }
        onStep(value);
        return 'told';
      }
    }
    const notCloned = () => new DOMException('function () {} could not be cloned.', 'DataCloneError');
    for (const [refusals, said] of [
      [[CHROMIUM_CLONE_MEMORY(), notCloned()], ['AnswerMemoryError', 'The browser had no memory to pass this answer to the page.']],
      [[notCloned(), CHROMIUM_CLONE_MEMORY()], ['DataCloneError', 'function () {} could not be cloned.']],
    ] as const) {
      const left: unknown[] = [...refusals];
      const error = await rejection(connect(new Twice(), {}, () => left.shift()).step(TOO_BIG, () => undefined));
      expect([error.name, error.message]).toEqual(said);
      expect(left).toEqual([]);
    }
  });

  it('tells a want of memory from other failures to send', () => {
    for (const error of [CHROMIUM_CLONE_MEMORY(), new RangeError('Invalid array length'), 'out of memory', new Error('Out of memory')]) {
      expect(isMemoryFailure(error)).toBe(true);
    }
    for (const error of [
      new DOMException('function () {} could not be cloned.', 'DataCloneError'),
      new DOMException('An ArrayBuffer is detached and could not be cloned.', 'DataCloneError'),
      new DOMException('The object could not be cloned.', 'DataCloneError'),
      new TypeError('memory'),
      undefined,
    ]) {
      expect(isMemoryFailure(error)).toBe(false);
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

  // Item WPUB-DBREAD-TABLE (2026-12-26): a revision's record table, and the records of a run input, are objects of columns
  // among the properties of an answer.
  it('moves the columns of a plain object among the properties of an answer, once each, and copies those of an array', async () => {
    const ids = new Uint8Array([1, 2]);
    const lengths = new Float64Array([3, 4]);
    const listed = new Uint8Array([5]);
    const part = new Uint8Array([6, 7]).subarray(1);
    const held = { records: { count: 2, ids, lengths, again: ids, part }, whole: ids, list: [{ listed }] };
    // A buffer listed twice for the transfer would fail the post (structuredClone: DataCloneError).
    expect(await connect().answer(held)).toEqual({
      records: { count: 2, ids: new Uint8Array([1, 2]), lengths: new Float64Array([3, 4]), again: new Uint8Array([1, 2]), part: new Uint8Array([7]) },
      whole: new Uint8Array([1, 2]),
      list: [{ listed: new Uint8Array([5]) }],
    });
    // Moved: the served side's are empty.
    expect([ids.byteLength, lengths.byteLength]).toEqual([0, 0]);
    // Copied: the served side keeps them.
    expect([listed.byteLength, part.byteLength]).toEqual([1, 1]);
  });

  // Item WPUB-DBREAD-MSGERR (2026-12-27): the event of a message that arrives but cannot be read does not name its call, which
  // then waited for good.
  describe.each<UnreadAs>(['messageerror', 'message'])('when a message arrives that cannot be read, as a %s event', (unreadAs) => {
    const LOST = {
      name: 'MessageLostError',
      message: 'The browser could not pass this request or its answer, which can happen when memory runs out.',
    };
    /** Picks the messages that hold `mark` as their result, as an argument of the call or of the update. */
    const holding = (mark: unknown) => (message: unknown) => {
      const { value, args, update } = message as { value?: unknown; args?: readonly unknown[]; update?: readonly unknown[] };
      return value === mark || args?.includes(mark) === true || update?.includes(mark) === true;
    };
    /** Lets every message that is due arrive. */
    const turns = () => new Promise((resolve) => setTimeout(resolve, 20));

    it('fails the call whose answer it was, and neither a call that runs nor one answered beside it', async () => {
      const impl = new Impl();
      const client = connect(impl, undefined, undefined, holding(5), unreadAs);
      const stop = new AbortController();
      let ended = false;
      const running = client.wait(stop.signal).finally(() => (ended = true));
      // Their answers leave together: the page asks about all three calls when the first arrives, and has the others by the reply.
      const calls = [client.add(2, 3), client.add(1, 1), client.answer('kept')];
      expect(await Promise.allSettled(calls)).toMatchObject([
        { status: 'rejected', reason: LOST },
        { status: 'fulfilled', value: 2 },
        { status: 'fulfilled', value: 'kept' },
      ]);
      await turns();
      expect(ended).toBe(false);
      stop.abort();
      await expect(running).rejects.toMatchObject({ name: 'AbortError' });
      expect(await client.add(2, 2)).toBe(4);
    });

    it('fails the call whose request it was, which is not run, and tells the served side', async () => {
      const impl = new Impl();
      const asked: unknown[] = [];
      impl.answer = async (value) => {
        asked.push(value);
        return 'done';
      };
      let unread = 0;
      const client = connect(impl, { unread: () => unread++ }, undefined, holding('a large input'), unreadAs);
      const calls = [client.answer('before'), client.answer('a large input'), client.answer('after')];
      expect(await Promise.allSettled(calls)).toMatchObject([
        { status: 'fulfilled', value: 'done' },
        { status: 'rejected', reason: LOST },
        { status: 'fulfilled', value: 'done' },
      ]);
      expect(asked).toEqual(['before', 'after']);
      expect(unread).toBe(1);
    });

    it('fails no call when it was an update', async () => {
      const steps: number[] = [];
      const client = connect(undefined, undefined, undefined, holding(2), unreadAs);
      expect(await client.count(new Uint8Array([1, 2, 4]).subarray(0), (step) => steps.push(step))).toBe('counted 3');
      expect(steps).toEqual([1, 3]);
    });

    it('asks again when the reply about the lost calls cannot be read either', async () => {
      let replies = 0;
      const unreadable = (message: unknown) => holding(5)(message) || ('lost' in (message as object) && ++replies === 1);
      await expect(connect(undefined, undefined, undefined, unreadable, unreadAs).add(2, 3)).rejects.toMatchObject(LOST);
      expect(replies).toBe(2);
    });

    it('stops asking a client that can read nothing, and answers its calls again once it can', async () => {
      let replies = 0;
      let full = true;
      const unreadable = (message: unknown) => full && ('ok' in (message as object) || ('lost' in (message as object) && ++replies > 0));
      const client = connect(undefined, undefined, undefined, unreadable, unreadAs);
      await expect(client.add(2, 3)).rejects.toMatchObject(LOST);
      expect(replies).toBe(UNREAD_LIMIT);
      full = false;
      expect(await client.add(2, 3)).toBe(5);
    });

    it('stops asking a served side that can read nothing', async () => {
      let unread = 0;
      // An exchange without end would run in microtasks, where no timeout of the test acts: it can be read again after a while.
      const unreadable = (message: unknown) => unread < 2 * UNREAD_LIMIT && ('check' in (message as object) || 'method' in (message as object));
      const client = connect(undefined, { unread: () => unread++ }, undefined, unreadable, unreadAs);
      await expect(client.add(2, 3)).rejects.toMatchObject(LOST);
      // The call, then the checks.
      expect(unread).toBe(UNREAD_LIMIT + 1);
    });

    it('keeps a call that runs while many answers that cannot be read arrive together', async () => {
      const client = connect(undefined, undefined, undefined, holding(5), unreadAs);
      const stop = new AbortController();
      let ended = false;
      const running = client.wait(stop.signal).finally(() => (ended = true));
      const lost = await Promise.allSettled(Array.from({ length: 100 }, () => client.add(2, 3)));
      expect(lost.filter((call) => call.status === 'rejected' && call.reason.name === 'MessageLostError')).toHaveLength(100);
      await turns();
      expect(ended).toBe(false);
      stop.abort();
      await expect(running).rejects.toMatchObject({ name: 'AbortError' });
    });

    it('is an answer of a worker that started: a later error event does not end the client', async () => {
      const target = new EventTarget();
      const posted: unknown[] = [];
      const ends: Error[] = [];
      const client = rpcClient<Service>(
        { postMessage: (message) => posted.push(message), addEventListener: (type, listener) => target.addEventListener(type, listener) },
        ['add'],
        { onEnd: (error) => ends.push(error) },
      );
      const call = client.add(1, 2);
      target.dispatchEvent(new MessageEvent(unreadAs));
      target.dispatchEvent(new Event('error'));
      expect(ends).toEqual([]);
      expect(posted[1]).toEqual({ check: [1] });
      target.dispatchEvent(new MessageEvent('message', { data: { id: 1, ok: true, value: 3 } }));
      expect(await call).toBe(3);
    });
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

  /** A limit that the test ends: `late` as the time runs out, `open` until the client or the test ends it. */
  const limit = () => {
    const state = { late: () => undefined as void, open: false };
    const limitStart = (late: () => void) => {
      state.late = late;
      state.open = true;
      return () => void (state.open = false);
    };
    return { state, limitStart };
  };

  it('asks for a first message at once, whose coming ends the limit of the start, with no call made', async () => {
    const [clientEnd, serverEnd] = pair();
    const { state, limitStart } = limit();
    rpcClient<Service>(clientEnd, ['add'], { limitStart });
    expect(state.open).toBe(true);
    // The served object is still starting: the limit is for the script, which runs.
    serveRpc(serverEnd, new Promise<Impl>(() => undefined), ['add']);
    await expect.poll(() => state.open).toBe(false);
  });

  it('rejects pending and later calls, and says so once, when no message comes in time', async () => {
    const target = new EventTarget();
    const endpoint: RpcEndpoint = {
      postMessage: () => undefined,
      addEventListener: (type, listener) => target.addEventListener(type, listener),
    };
    const { state, limitStart } = limit();
    const told: Error[] = [];
    const client = rpcClient<Service>(endpoint, ['add'], { limitStart, notStarted: () => new Error('the part could not start'), onEnd: (error) => told.push(error) });
    const pending = client.add(1, 2);
    state.late();
    target.dispatchEvent(new Event('error'));
    await expect(pending).rejects.toThrow('the part could not start');
    await expect(client.add(1, 2)).rejects.toThrow('the part could not start');
    expect(told).toHaveLength(1);
  });

  it.each([
    ['an error event', (target: EventTarget) => void target.dispatchEvent(new Event('error'))],
    ['the end of the worker', (_: EventTarget, end: (error: Error) => void) => end(new Error('ended'))],
    ['a message that cannot be read', (target: EventTarget) => void target.dispatchEvent(new MessageEvent('messageerror'))],
  ])('ends the limit of the start with %s', async (_, happen) => {
    const target = new EventTarget();
    const { state, limitStart } = limit();
    let end!: (error: Error) => void;
    const ended = new Promise<Error>((resolve) => (end = resolve));
    rpcClient<Service>({ postMessage: () => undefined, addEventListener: (type, listener) => target.addEventListener(type, listener) }, ['add'], { limitStart, ended });
    expect(state.open).toBe(true);
    happen(target, end);
    await expect.poll(() => state.open).toBe(false);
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
