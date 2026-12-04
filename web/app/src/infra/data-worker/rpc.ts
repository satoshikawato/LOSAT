// A minimal request/response channel between the main thread and a worker. The worker
// serves the methods of one object; the main thread gets an object with the same methods,
// each of which returns a promise. Errors keep their name and message.
//
// Transfer rule for results: a typed array (a Uint8Array, or a column of
// an HSP table) that owns its whole buffer
// (at the top level or as a property of the result), are transferred instead of copied.
// A served object must therefore return buffers that it does not keep.
//
// A call may pass one function among its arguments (DataGateway.indexSource's `onRead`): the
// served method gets in its place a function that sends its arguments back as an update of the
// call, and the caller's function is called with them until the call settles; updates after that
// are dropped. Arguments, of a call and of an update, are copied, never transferred.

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

/** Serves `methods` of `service` (which may still be starting) on `endpoint`. */
export function serveRpc<T extends object>(
  endpoint: RpcEndpoint,
  service: T | Promise<T>,
  methods: readonly Methods<T>[],
): void {
  const allowed = new Set<string>(methods);
  const ready = Promise.resolve(service);
  // A service that fails to start is reported to every call, not as an unhandled rejection.
  ready.catch(() => undefined);
  endpoint.addEventListener('message', (event) => {
    const request = (event as MessageEvent<RpcRequest>).data;
    // Not a call: a message of another protocol on the same endpoint (data-worker.ts, the outputs of runs), not answered.
    if (typeof request?.id !== 'number') return;
    void (async () => {
      try {
        if (!allowed.has(request.method)) throw new Error(`unknown method ${request.method}`);
        const target = await ready;
        const method = (target as Record<string, (...args: unknown[]) => unknown>)[request.method]!;
        const args = [...request.args];
        if (request.callback !== undefined) {
          args[request.callback] = (...values: unknown[]) => {
            const update: RpcUpdate = { id: request.id, update: values };
            endpoint.postMessage(update, []);
          };
        }
        const value = await method.apply(target, args);
        const response: RpcResponse = { id: request.id, ok: true, value };
        endpoint.postMessage(response, transferables(value));
      } catch (error) {
        const response: RpcResponse = {
          id: request.id,
          ok: false,
          error: {
            name: error instanceof Error ? error.name : 'Error',
            message: error instanceof Error ? error.message : String(error),
          },
        };
        endpoint.postMessage(response, []);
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
        pending.set(id, update === undefined ? { resolve, reject } : { resolve, reject, update });
        const request: RpcRequest =
          update === undefined ? { id, method, args } : { id, method, args: args.map((arg, i) => (i === callback ? null : arg)), callback };
        endpoint.postMessage(request, []);
      });
  }
  return client as T;
}

function transferables(value: unknown): Transferable[] {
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
  add(value);
  if (typeof value === 'object' && value !== null && !ArrayBuffer.isView(value)) {
    for (const item of Object.values(value)) add(item);
  }
  return found;
}
