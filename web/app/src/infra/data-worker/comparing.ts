// The readings that tell whether the user's files changed (DataService.unchanged), each in a worker of its own. The thread of
// the Data worker writes the outputs of a run with synchronous calls, 0.5 s for 200 MB, in which a reading there stood still. A
// worker that has ended its reading stays for the next one. One whose reading is stopped ends: a disk that does not answer
// (a network share) answers no signal either.
import { limitStart } from 'losat';
import type { CompareFile } from '../data/source-file';
import { COMPARE_METHODS, type CompareService } from './compare-service';
import { rpcClient, type RpcEndpoint } from './rpc';

/** The most readings at once, one for each input of a run: a reading holds one block, and more wait in the order they came. */
export const MAX_COMPARES = 2;

interface CompareWorker {
  readonly service: CompareService;
  readonly end: () => void;
}

/** What starts a worker; its `terminate` ends it. */
export type CompareEndpoint = RpcEndpoint & { terminate(): void };

/** The readings over workers that `start` gives. */
export function comparingOver(start: () => CompareEndpoint): CompareFile {
  const ready: CompareWorker[] = [];
  const waiting: Array<() => void> = [];
  let running = 0;
  const open = (): CompareWorker => {
    const endpoint = start();
    return { service: rpcClient<CompareService>(endpoint, COMPARE_METHODS, { limitStart }), end: () => endpoint.terminate() };
  };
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
      if (running < MAX_COMPARES) return go();
      waiting.push(go);
      signal?.addEventListener('abort', leave, { once: true });
    });
  return async (file, read, signal) => {
    signal?.throwIfAborted();
    await turn(signal);
    let worker: CompareWorker | undefined;
    let stopped: (() => void) | undefined;
    try {
      signal?.throwIfAborted();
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
      // It may still read, or be short of memory: the next reading gets a new one. The idle ones give their memory back too.
      worker?.end();
      for (const idle of ready.splice(0)) idle.end();
      throw error;
    } finally {
      if (stopped !== undefined) signal?.removeEventListener('abort', stopped);
      running--;
      waiting.shift()?.();
    }
  };
}

export const workerComparing: CompareFile = comparingOver(
  () => new Worker(new URL('./compare-worker.ts', import.meta.url), { type: 'module', name: 'losat-compare' }) as unknown as CompareEndpoint,
);
