// What the Data worker serves (methods.ts), each call once what it needs is ready (DATA_WORKER_NEEDS): a source's reading
// once the session's lock is known, the runs and the storage status once the session's storage has opened, the saved
// Example sets and counts once their stores have. data-worker.ts serves it as the worker starts, before the browser has
// opened the site's storage.
import type { EngineControl, ToolControl } from 'losat';
import type { RunOutputSink, WholeFileInflater } from 'losat/ports';
import type { CountsStore } from '../../ports/counts';
import { InputMemoryError } from '../../ports/data';
import type { ExampleStore } from '../../ports/example';
import type { DataService } from '../data/data-service';
import {
  COUNTS_STORE_METHODS,
  DATA_GATEWAY_METHODS,
  DATASET_STORE_METHODS,
  DATA_WORKER_METHODS,
  DATA_WORKER_NEEDS,
  EXAMPLE_STORE_METHODS,
  isRunOutputPost,
  type DataWorkerApi,
  type DataWorkerNeed,
} from './methods';
import { serveRpc, type RpcEndpoint } from './rpc';

/** The parts of the Data worker that answer its calls. */
export interface DataWorkerParts {
  /** The sources, their record tables and the runs of the session, whose storage opens later (`DataService.opened`). */
  readonly data: DataService;
  /**
   * The name of the session's lock (session.ts, DataSession.lock) once it is held, or undefined once the session knows
   * that it holds none: the first step of its start, before the storage (DataSessionEnv.lockKnown).
   */
  readonly lock: Promise<string | undefined>;
  /** The saved Example sets, opened once the session has reached the storage (saved-store.ts). */
  readonly examples: Promise<ExampleStore>;
  /** The saved WindowMasker counts, opened once the session has reached the storage (saved-store.ts). */
  readonly counts: Promise<CountsStore>;
  /** The inflation of a downloaded Example set. */
  readonly whole: WholeFileInflater;
  /** The engine's describe, start, validate and strategyInputs (the worker's serial reactor). */
  readonly control: EngineControl & ToolControl;
}

/**
 * Serves the Data worker's calls on `endpoint`, and gives the run-output messages that the page posts beside them
 * (gateway.ts) to their runs. A call waits for what DATA_WORKER_NEEDS names, and only for that; calls that wait for the
 * same part are served in the order they came. A part that failed to start is the answer of every call that waits for it.
 */
export function serveDataWorker(endpoint: RpcEndpoint, parts: DataWorkerParts): void {
  const { data, lock, examples, counts, whole, control } = parts;
  const served: DataWorkerApi = {
    ...delegate(data, DATA_GATEWAY_METHODS),
    // The sink stays here: the page posts the run's output messages to this worker (gateway.ts, the listener below).
    openRun: async (runId, outputs) => {
      await data.openRun(runId, outputs);
      return undefined as unknown as RunOutputSink;
    },
    ...delegateLater(examples, EXAMPLE_STORE_METHODS),
    ...delegateLater(counts, COUNTS_STORE_METHODS),
    inflateFile: (file, maxBytes) => whole.inflateFile(file, maxBytes),
    describe: (program) => control.describe(program),
    describeTool: (tool) => control.describeTool(tool),
    start: (argv) => control.start(argv),
    validate: (argv, registry, strategy) => control.validate(argv, registry, strategy),
    strategyInputs: (argv, strategy) => control.strategyInputs(argv, strategy),
    lifeLock: () => lock,
  };
  const ready: Readonly<Record<DataWorkerNeed, Promise<unknown>>> = {
    lock,
    session: data.opened,
    examples,
    counts,
  };
  // A part that failed to start is told to the calls that wait for it, not as an unhandled rejection.
  for (const part of Object.values(ready)) part.catch(() => undefined);
  const api = Object.fromEntries(
    DATA_WORKER_METHODS.map((method) => {
      const call = served[method] as (...args: unknown[]) => Promise<unknown>;
      const need = ready[DATA_WORKER_NEEDS[method]];
      return [
        method,
        async (...args: unknown[]) => {
          await need;
          return call(...args);
        },
      ];
    }),
  ) as unknown as DataWorkerApi;
  // An answer of an input's call that the browser has no memory to send (rpc.ts: in Chromium, the record table of 9 million
  // reads) is that input's want of memory, which its card shows in LOSAT's words; the others say it in rpc.ts's.
  const inputs = new Set<string>(DATASET_STORE_METHODS);
  serveRpc(endpoint, api, DATA_WORKER_METHODS, {
    memory: (method, cause) => (inputs.has(method) ? new InputMemoryError({ cause }) : undefined),
    // It may have been a message of a run's output (below), which no call's answer tells.
    unread: () => data.messageUnread(),
  });
  // The messages of runs' outputs, in the order they come: each goes to its run at once. They follow the answer of the
  // run's openRun, which waits for the session's storage; a message of a run that is not staged is dropped.
  endpoint.addEventListener('message', (event) => {
    const post = (event as MessageEvent<unknown>).data;
    if (isRunOutputPost(post)) data.postRunOutput(post.runId, post.message);
  });
}

function delegate<T extends object, K extends keyof T>(target: T, methods: readonly K[]): Pick<T, K> {
  return Object.fromEntries(
    methods.map((method) => {
      const fn = target[method] as (...args: unknown[]) => unknown;
      return [method, (...args: unknown[]) => fn.apply(target, args)];
    }),
  ) as unknown as Pick<T, K>;
}

/** `methods` of the object that `target` gives once it is ready. */
function delegateLater<T extends object, K extends keyof T>(target: Promise<T>, methods: readonly K[]): Pick<T, K> {
  return Object.fromEntries(
    methods.map((method) => [
      method,
      async (...args: unknown[]) => {
        const ready = await target;
        return (ready[method] as (...args: unknown[]) => unknown).apply(ready, args);
      },
    ]),
  ) as unknown as Pick<T, K>;
}
