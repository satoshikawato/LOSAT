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
import { failureText, isInstanceOf } from 'losat/domain';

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
 * Whether the browser refused to send a message for want of memory: a RangeError (a buffer that it could not allocate), or an
 * error that says "out of memory": Chromium's DataCloneError "Data cannot be cloned, out of memory." (V8's serializer could
 * not grow its buffer), and SpiderMonkey's exception of a full memory, the string "out of memory". Firefox and WebKit sent the
 * records of 12 million reads that Chromium could not (line WPUB-DB-READ, 2026-12-22): what their postMessage throws for
 * want of memory is unchecked. A DataCloneError of a value that cannot be cloned at all (a function, a detached buffer) is
 * none.
 */
export function isMemoryFailure(error: unknown): boolean {
  if (isInstanceOf(error, RangeError)) return true;
  return /\bout of memory\b/i.test(failureText(error).message);
}

/** How a served object's calls fail when their answers cannot be sent (serveRpc). */
export interface RpcServing {
  /**
   * The failure of a call of `method` whose answer the browser had no memory to send (isMemoryFailure; `cause` is the
   * browser's error), in the words its callers know; AnswerMemoryError when it gives undefined or is not given.
   */
  readonly memory?: (method: string, cause: unknown) => unknown;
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
  const signals = new Map<number, AbortController>();
  endpoint.addEventListener('message', (event) => {
    const request = (event as MessageEvent<RpcRequest | RpcAbort>).data;
    // Not a call: a message of another protocol on the same endpoint (serve.ts, the outputs of runs), not answered.
    if (typeof request?.id !== 'number') return;
    if ('abort' in request) {
      signals.get(request.id)?.abort();
      return;
    }
    const controller = request.signal === undefined ? undefined : new AbortController();
    if (controller !== undefined) signals.set(request.id, controller);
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
        signals.delete(request.id);
      }
    })();
  });
  endpoint.start?.();
}

/** How a client learns that its worker could not start or has ended (rpcClient). */
export interface RpcLife {
  /** The error of every call once the endpoint reported an error before its first answer: a worker that could not start. */
  readonly notStarted?: (detail: string) => Error;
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
 * endpoint reports an error before its first answer (a worker that failed to start), or
 * `life.ended` settles, every pending and later call rejects with that error.
 */
export function rpcClient<T extends object>(endpoint: RpcEndpoint, methods: readonly Methods<T>[], life: RpcLife = {}): T {
  let nextId = 0;
  let broken: Error | undefined;
  const pending = new Map<
    number,
    { resolve(value: unknown): void; reject(error: Error): void; readonly update?: (...values: unknown[]) => void }
  >();
  let answered = false;
  const end = (error: Error) => {
    if (broken !== undefined) return;
    broken = error;
    for (const call of pending.values()) call.reject(error);
    pending.clear();
    life.onEnd?.(error);
  };
  endpoint.addEventListener('message', (event) => {
    answered = true;
    const response = (event as MessageEvent<RpcResponse | RpcUpdate>).data;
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
    const detail = (event as ErrorEvent).message ?? '';
    end(life.notStarted?.(detail) ?? new Error(`the worker stopped${detail ? `: ${detail}` : ''}`));
  });
  void life.ended?.then(end);
  endpoint.start?.();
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
