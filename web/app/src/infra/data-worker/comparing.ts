// The readings that tell whether the user's files changed (DataService.unchanged), each in a worker of its own. The thread of
// the Data worker writes the outputs of a run with synchronous calls, 0.5 s for 200 MB, in which a reading there stood still. A
// worker that has ended its reading stays for the next one. One whose reading is stopped ends, as a disk that does not answer
// (a network share) answers no signal either, and another is started at once in its place, as the checker of the inputs does.
import { limitStart } from 'losat';
import type { BlocksRead, CompareFile } from '../data/source-file';
import { COMPARE_METHODS, type CompareService } from './compare-service';
import { rpcClient, type RpcEndpoint } from './rpc';

/** The most readings at once, one for each input of a run: a reading holds one block, and more wait in the order they came. */
export const MAX_COMPARES = 2;

export interface Comparing {
  readonly compare: CompareFile;
  /** The same for the first reading of a file, one at a time: it can take minutes, and `compare` does not wait for it. */
  readonly compareFirst: CompareFile;
  /** Has the workers of a run's readings ready before the first one: later the site may be gone, or hold another release. */
  readonly prepare: () => void;
}

interface CompareWorker {
  readonly service: CompareService;
  readonly end: () => void;
}

/** What starts a worker; its `terminate` ends it. */
export type CompareEndpoint = RpcEndpoint & { terminate(): void };

/** The readings over workers that `start` gives. */
export function comparingOver(start: () => CompareEndpoint): Comparing {
  const ready: CompareWorker[] = [];
  const open = (): CompareWorker => {
    const endpoint = start();
    return { service: rpcClient<CompareService>(endpoint, COMPARE_METHODS, { limitStart }), end: () => endpoint.terminate() };
  };
  const compare = async (file: File, read: BlocksRead, signal: AbortSignal | undefined): Promise<readonly string[]> => {
    let worker: CompareWorker | undefined;
    let stopped: (() => void) | undefined;
    try {
      worker = ready.pop() ?? open();
      const { service } = worker;
      const marks = await new Promise<readonly string[]>((resolve, reject) => {
        stopped = () => reject(signal!.reason);
        signal?.addEventListener('abort', stopped, { once: true });
        service.compare(file, read).then(resolve, reject);
      });
      ready.push(worker);
      return marks;
    } catch (error) {
      // It may still read, or be short of memory: the next reading gets a new one.
      worker?.end();
      if (signal?.aborted !== true) {
        // The idle ones give their memory back too.
        for (const idle of ready.splice(0)) idle.end();
      } else if (worker !== undefined && ready.length < MAX_COMPARES) ready.push(open());
      throw error;
    } finally {
      if (stopped !== undefined) signal?.removeEventListener('abort', stopped);
    }
  };
  return {
    compare: inTurn(MAX_COMPARES, compare),
    compareFirst: inTurn(1, compare),
    prepare: () => {
      while (ready.length < MAX_COMPARES) ready.push(open());
    },
  };
}

/** `compare`, at most `most` at once: more wait in the order they came, and one whose signal ends it leaves the line. */
function inTurn(most: number, compare: (file: File, read: BlocksRead, signal: AbortSignal | undefined) => Promise<readonly string[]>): CompareFile {
  const waiting: Array<() => void> = [];
  let running = 0;
  const turn = (signal: AbortSignal | undefined): Promise<void> =>
    new Promise((resolve, reject) => {
      const go = () => {
        signal?.removeEventListener('abort', leave);
        running++;
        resolve();
      };
      const leave = () => {
        waiting.splice(waiting.indexOf(go), 1);
        reject(signal!.reason);
      };
      if (running < most) return go();
      waiting.push(go);
      signal?.addEventListener('abort', leave, { once: true });
    });
  return async (file, read, signal) => {
    signal?.throwIfAborted();
    await turn(signal);
    try {
      signal?.throwIfAborted();
      return await compare(file, read, signal);
    } finally {
      running--;
      waiting.shift()?.();
    }
  };
}

export const workerComparing: Comparing = comparingOver(
  () => new Worker(new URL('./compare-worker.ts', import.meta.url), { type: 'module', name: 'losat-compare' }) as unknown as CompareEndpoint,
);
