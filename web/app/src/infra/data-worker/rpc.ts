// A minimal request/response channel between the main thread and a worker. The worker
// serves the methods of one object; the main thread gets an object with the same methods,
// each of which returns a promise. Errors keep their name and message (`failureText`: fixed words for a reason that
// cannot be read).
//
// Transfer rule, one for both ways: a typed array (a Uint8Array, or a column of an HSP table or of a record table) that owns
// its whole buffer, given as an argument of a call or of an update, or as its result, or as a property of one of them or of a
// plain object among their properties (a revision's record table, a run input's records), is transferred instead of copied;
// everything else is copied. A caller therefore passes, and a served object returns, buffers that it
// does not keep: a chunk of a tool run's output (DataGateway.toolOutput), a part of a counts file
// (CountsStore.appendCounts), the bytes of a read. Until line WQA's D49b (2026-12-04) arguments were copied: a tool run's
// output, whose buffers moved over a MessagePort before #1899, was copied on its way to the Data worker.
//
// A call may pass one function among its arguments (DataGateway.indexSource's `onRead`): the
// served method gets in its place a function that sends its arguments back as an update of the
// call, and the caller's function is called with them until the call settles; updates after that
// are dropped. It may pass one AbortSignal as well (`signal`): the served method gets a signal of its
// own in its place, which aborts once the caller's does.
//
// An answer that the browser has no memory to send (its result, or an update of the call) fails the call with a failure
// that says so in LOSAT's words: the served side's own (`RpcServing.memory`: the Data worker's inputs give InputMemoryError,
// serve.ts), else AnswerMemoryError. Before line WPUB-DB-READ's fix of 2026-12-22 the caller got the browser's error: in
// Chromium a card of 9 million reads said "This input cannot be read: Failed to execute 'postMessage' on
// 'DedicatedWorkerGlobalScope': Data cannot be cloned, out of memory." An answer that cannot be sent for another reason (a
// value that cannot be cloned at all) still fails the call with the browser's error.
//
// A message that arrives but cannot be read (the receiving side has no memory for its copy, for one) gives that side an event
// that does not say which message it was: a `messageerror`, or in Chromium a `message` without data (isUnread). The client
// then sends the numbers of its pending calls (RpcCheck), and the served side answers with those that it is not running
// (RpcLost): it has answered them, or it never read them. Messages arrive in the order they were sent, so every answer sent
// before RpcLost that could be read has arrived by then: a call that RpcLost names and that is still pending has lost its
// request or its answer, and fails with MessageLostError. A message that the served side cannot read makes it ask the client
// for the same check (RpcUnread). An update that is lost fails nothing: its call still runs; so does a call whose abort is
// lost, to its end. Where one of the two sides can read no message at all, the client fails its pending calls after
// UNREAD_LIMIT messages lost in a row. Before line WPUB-DB-READ's fix of 2026-12-27 such a call waited for good.
import { failureText, isUnread } from 'losat/domain';
import { isMemoryFailure } from '../memory-failure';

export interface RpcEndpoint {
  postMessage(message: unknown, transfer: Transferable[]): void;
  addEventListener(type: string, listener: (event: Event) => void): void;
  start?(): void;
}

interface RpcRequest {
  readonly id: number;
  readonly method: string;
  /** The call's arguments; its function, if it passes one, is null here (`callback`). */
  readonly args: readonly unknown[];
  /** The index in `args` of the caller's function, whose calls come back as updates (RpcUpdate). */
  readonly callback?: number;
  /** The index in `args` of the caller's AbortSignal, null there, whose abort follows as an RpcAbort. */
  readonly signal?: number;
}

/** The caller's signal of a request was aborted. */
interface RpcAbort {
  readonly id: number;
  readonly abort: true;
}

/** A call of a request's function by the served method, before the response. */
interface RpcUpdate {
  readonly id: number;
  readonly update: readonly unknown[];
}

/** The served side could not read a message of the client. */
interface RpcUnread {
  readonly unread: true;
}

/** The client's pending calls, after a message that one of the sides could not read; none of them, the first message of a client with a limit (RpcLife.limitStart). */
interface RpcCheck {
  readonly check: readonly number[];
}

/** The calls of an RpcCheck that the served side is not running: answered before this message, or never read. */
interface RpcLost {
  readonly lost: readonly number[];
}

type RpcResponse =
  | { readonly id: number; readonly ok: true; readonly value: unknown }
  | { readonly id: number; readonly ok: false; readonly error: { readonly name: string; readonly message: string } };

type Methods<T> = { [K in keyof T]: T[K] extends (...args: never[]) => Promise<unknown> ? K : never }[keyof T] &
  string;

/** Why a call fails whose answer the browser had no memory to send, unless the served side names it (RpcServing.memory). */
export class AnswerMemoryError extends Error {
  constructor(options?: { cause?: unknown }) {
    super('The browser had no memory to pass this answer to the page.', options);
    this.name = 'AnswerMemoryError';
  }
}

/**
 * How many messages in a row, here or on the served side, may be found unreadable before a client fails its pending calls:
 * each asks the served side again. Far more than answers can arrive together while the page is busy: the replies to the first
 * checks stand behind those, and a call that still runs must not be failed for them.
 */
export const UNREAD_LIMIT = 1000;

/** Why a call fails whose request or answer arrived but could not be read. */
export class MessageLostError extends Error {
  constructor() {
    super('The browser could not pass this request or its answer, which can happen when memory runs out.');
    this.name = 'MessageLostError';
  }
}

/** How a served object's calls fail when their answers cannot be sent, and what it does about a message lost (serveRpc). */
export interface RpcServing {
  /**
   * The failure of a call of `method` whose answer the browser had no memory to send (isMemoryFailure; `cause` is the
   * browser's error), in the words its callers know; AnswerMemoryError when it gives undefined or is not given.
   */
  readonly memory?: (method: string, cause: unknown) => unknown;
  /** Told when a message to the endpoint could not be read: a call, or a message of another protocol on the same endpoint. */
  readonly unread?: () => void;
}

/** Serves `methods` of `service` (which may still be starting) on `endpoint`. */
export function serveRpc<T extends object>(
  endpoint: RpcEndpoint,
  service: T | Promise<T>,
  methods: readonly Methods<T>[],
  serving: RpcServing = {},
): void {
  const allowed = new Set<string>(methods);
  const ready = Promise.resolve(service);
  // A service that fails to start is reported to every call, not as an unhandled rejection.
  ready.catch(() => undefined);
  /** The calls that were read and not yet answered, each with its signal's controller if it was given one. */
  const running = new Map<number, AbortController | undefined>();
  const unread = () => {
    serving.unread?.();
    const message: RpcUnread = { unread: true };
    endpoint.postMessage(message, []);
  };
  endpoint.addEventListener('messageerror', unread);
  endpoint.addEventListener('message', (event) => {
    const request = (event as MessageEvent<RpcRequest | RpcAbort | RpcCheck | null>).data;
    if (isUnread(request)) {
      unread();
      return;
    }
    if ('check' in request) {
      const lost: RpcLost = { lost: request.check.filter((id) => !running.has(id)) };
      endpoint.postMessage(lost, []);
      return;
    }
    // Not a call: a message of another protocol on the same endpoint (serve.ts, the outputs of runs), not answered.
    if (typeof request.id !== 'number') return;
    if ('abort' in request) {
      running.get(request.id)?.abort();
      return;
    }
    const controller = request.signal === undefined ? undefined : new AbortController();
    running.set(request.id, controller);
    // The browser's error of the first answer of this call that it could not send. A call that then fails fails with it, as
    // the served method may have wrapped it: an update's error is thrown in the method, and a method that goes on past it
    // may still answer.
    let unsent: { readonly cause: unknown } | undefined;
    const send = (message: RpcResponse | RpcUpdate, transfer: Transferable[]) => {
      try {
        endpoint.postMessage(message, transfer);
      } catch (error) {
        unsent ??= { cause: error };
        throw error;
      }
    };
    void (async () => {
      try {
        if (!allowed.has(request.method)) throw new Error(`unknown method ${request.method}`);
        const target = await ready;
        const method = (target as Record<string, (...args: unknown[]) => unknown>)[request.method]!;
        const args = [...request.args];
        if (request.callback !== undefined) {
          args[request.callback] = (...values: unknown[]) => {
            const update: RpcUpdate = { id: request.id, update: values };
            send(update, transferables(values));
          };
        }
        if (request.signal !== undefined) args[request.signal] = controller!.signal;
        const value = await method.apply(target, args);
        const response: RpcResponse = { id: request.id, ok: true, value };
        send(response, transferables([value]));
      } catch (error) {
        const failure =
          unsent === undefined
            ? error
            : isMemoryFailure(unsent.cause)
              ? (serving.memory?.(request.method, unsent.cause) ?? new AnswerMemoryError({ cause: unsent.cause }))
              : unsent.cause;
        // Answered whatever the reason: failureText never throws (a revoked Proxy, a getter that throws).
        const response: RpcResponse = { id: request.id, ok: false, error: failureText(failure) };
        endpoint.postMessage(response, []);
      } finally {
        running.delete(request.id);
      }
    })();
  });
  endpoint.start?.();
}

/** How a client learns that its worker could not start or has ended (rpcClient). */
export interface RpcLife {
  /** The error of every call once the endpoint reported an error before its first message, or gave none in time (`limitStart`): a worker that could not start. */
  readonly notStarted?: (detail: string) => Error;
  /**
   * Limits the time to the endpoint's first message (`limitStart` of the package): the client asks for one at once, and one
   * that does not come in time is a worker that could not start. A request for its script that gets no answer gives no
   * error event, and every call waited for good.
   */
  readonly limitStart?: (late: () => void) => () => void;
  /**
   * Settles once the worker has ended without an error event (line WQA's sweep, D2, 2026-11-19): every pending and later
   * call then rejects with its error, where they waited for good.
   */
  readonly ended?: Promise<Error>;
  /** Told once, with the error of every call from then on: the worker could not start, or it ended. */
  readonly onEnd?: (error: Error) => void;
}

/**
 * Returns an object whose `methods` call the served object behind `endpoint`. If the
 * endpoint reports an error before its first answer, or gives none in time (a worker that
 * failed to start), or `life.ended` settles, every pending and later call rejects with that error.
 */
export function rpcClient<T extends object>(endpoint: RpcEndpoint, methods: readonly Methods<T>[], life: RpcLife = {}): T {
  let nextId = 0;
  let broken: Error | undefined;
  const pending = new Map<
    number,
    { resolve(value: unknown): void; reject(error: Error): void; readonly update?: (...values: unknown[]) => void }
  >();
  let answered = false;
  let inTime: (() => void) | undefined;
  const heard = () => {
    answered = true;
    inTime?.();
  };
  const notStarted = (detail: string) => end(life.notStarted?.(detail) ?? new Error(`the worker stopped${detail ? `: ${detail}` : ''}`));
  const end = (error: Error) => {
    inTime?.();
    if (broken !== undefined) return;
    broken = error;
    for (const call of pending.values()) call.reject(error);
    pending.clear();
    life.onEnd?.(error);
  };
  // A message was lost on its way here or there: asks which of the pending calls the served side does not run.
  let unreadInRow = 0;
  const check = () => {
    if (pending.size === 0) return;
    if (unreadInRow > UNREAD_LIMIT) {
      for (const call of pending.values()) call.reject(new MessageLostError());
      pending.clear();
      return;
    }
    const message: RpcCheck = { check: [...pending.keys()] };
    endpoint.postMessage(message, []);
  };
  const unread = () => {
    heard();
    unreadInRow++;
    check();
  };
  endpoint.addEventListener('messageerror', unread);
  endpoint.addEventListener('message', (event) => {
    const response = (event as MessageEvent<RpcResponse | RpcUpdate | RpcUnread | RpcLost | null>).data;
    if (isUnread(response)) {
      unread();
      return;
    }
    if ('unread' in response) {
      unread();
      return;
    }
    heard();
    unreadInRow = 0;
    if ('lost' in response) {
      for (const id of response.lost) {
        pending.get(id)?.reject(new MessageLostError());
        pending.delete(id);
      }
      return;
    }
    const call = pending.get(response.id);
    // A response or an update of a call that has settled (or of none).
    if (call === undefined) return;
    if ('update' in response) {
      call.update?.(...response.update);
      return;
    }
    pending.delete(response.id);
    if (response.ok) {
      call.resolve(response.value);
    } else {
      const error = new Error(response.error.message);
      error.name = response.error.name;
      call.reject(error);
    }
  });
  endpoint.addEventListener('error', (event) => {
    // An error before the first answer means the worker failed to start. Later errors are
    // uncaught exceptions of a running worker; the served calls report their own errors.
    if (answered) return;
    notStarted((event as ErrorEvent).message ?? '');
  });
  void life.ended?.then(end);
  endpoint.start?.();
  if (life.limitStart !== undefined) {
    inTime = life.limitStart(() => notStarted('its script did not run in time'));
    // Answered whatever the served object does (RpcLost), so the worker's first message does not wait for a call.
    const first: RpcCheck = { check: [] };
    endpoint.postMessage(first, []);
  }
  const client: Record<string, (...args: unknown[]) => Promise<unknown>> = {};
  for (const method of methods) {
    client[method] = (...args) =>
      new Promise((resolve, reject) => {
        if (broken !== undefined) {
          reject(broken);
          return;
        }
        const id = ++nextId;
        // The function among the arguments stays here; the served method's calls of it come back as updates.
        const callback = args.findIndex((arg) => typeof arg === 'function');
        const update = callback < 0 ? undefined : (args[callback] as (...values: unknown[]) => void);
        const signalAt = args.findIndex((arg) => arg instanceof AbortSignal);
        const request: RpcRequest = {
          id,
          method,
          args: args.map((arg, i) => (i === callback || i === signalAt ? null : arg)),
          ...(callback < 0 ? {} : { callback }),
          ...(signalAt < 0 ? {} : { signal: signalAt }),
        };
        // A post that throws (an argument that cannot be cloned) rejects the call, which is then not pending.
        endpoint.postMessage(request, transferables(request.args));
        pending.set(id, update === undefined ? { resolve, reject } : { resolve, reject, update });
        if (signalAt < 0) return;
        const signal = args[signalAt] as AbortSignal;
        const abort = () => {
          const message: RpcAbort = { id, abort: true };
          if (pending.has(id)) endpoint.postMessage(message, []);
        };
        if (signal.aborted) abort();
        else signal.addEventListener('abort', abort, { once: true });
      });
  }
  return client as T;
}

/**
 * The buffers of a message to transfer (the transfer rule above): those of `values`, of their properties, and of the properties
 * of plain objects among these, at any depth, that own them whole. Arrays below `values` are not looked into.
 */
function transferables(values: readonly unknown[]): Transferable[] {
  const found: Transferable[] = [];
  const add = (item: unknown) => {
    if (
      ArrayBuffer.isView(item) &&
      !(item instanceof DataView) &&
      item.buffer instanceof ArrayBuffer &&
      item.byteOffset === 0 &&
      item.byteLength === item.buffer.byteLength &&
      !found.includes(item.buffer)
    ) {
      found.push(item.buffer);
    }
  };
  const addPlain = (item: unknown) => {
    add(item);
    if (typeof item !== 'object' || item === null) return;
    const prototype = Object.getPrototypeOf(item);
    if (prototype !== Object.prototype && prototype !== null) return;
    for (const inner of Object.values(item)) addPlain(inner);
  };
  for (const value of values) {
    add(value);
    if (typeof value === 'object' && value !== null && !ArrayBuffer.isView(value)) {
      for (const item of Object.values(value)) addPlain(item);
    }
  }
  return found;
}
