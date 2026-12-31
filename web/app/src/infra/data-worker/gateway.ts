// Main-thread side of the Data worker: a DataGateway, and the engine's describe/start/validate/strategyInputs,
// whose calls run in the worker. A worker that could not start, or that ended, rejects every call
// with an UnavailableError, and the page is told (line WQA's sweep, D1 and D2, 2026-11-19): it
// ends without an error event when the browser ends it, which the release of the Web Lock of its
// session shows (worker-life.ts in the package). Before, its calls waited for good: a run stayed
// "Organizing results", a pasted text "Reading the records…" and Run LOSAT "Starting…". Where the
// browser refuses that lock (a site whose data is blocked, in Chromium and Firefox), nothing shows
// such an end, and its calls wait for good as before (worker-life.ts, holdLife).
import { limitStart, UnavailableError, watchLife, webLocks } from 'losat';
import { isUnread } from 'losat/domain';
import type { EngineDownloadProgress } from 'losat/ports';
import { DATA_WORKER_METHODS, isEngineDownloadPost, type DataWorkerApi, type RunOutputPost } from './methods';
import { rpcClient } from './rpc';

/** Why every call fails when the worker's script could not be loaded or did not run in time (line WQA's sweep, D1). */
export const DATA_NOT_STARTED = 'LOSAT could not start the part that keeps the results';
/** Why every call fails once the worker ended (line WQA's sweep, D2); the name is ResumeNotice's. */
export const DATA_ENDED = 'The part of LOSAT that keeps the results stopped';

/**
 * The limit of the Data worker's start, longer than that of the others (worker-start.ts in the package): its end is for good
 * until the page is loaded again, and its script comes together with the page's other files on a slow line.
 */
export const DATA_START_LIMIT_MS = 120_000;

/**
 * Starts a Data worker for this tab. It lives as long as the tab (plan §3.1): `onEnd` is told
 * when it could not start or ended, with the error that its calls get from then on; `onEngineDownload` how much came of
 * the engine file that it downloads for its calls, and `undefined` once it has the file or could not get it.
 */
export function startDataWorker(
  onEnd?: (error: Error) => void,
  onEngineDownload?: (progress: EngineDownloadProgress | undefined) => void,
): DataWorkerApi {
  const worker = new Worker(new URL('./data-worker.ts', import.meta.url), { type: 'module', name: 'losat-data' });
  let end: (error: Error) => void = () => undefined;
  const ended = new Promise<Error>((resolve) => (end = resolve));
  const data = rpcClient<DataWorkerApi>(worker, DATA_WORKER_METHODS, {
    notStarted: () => {
      // A script that comes after the limit must not run: the page has said that nothing keeps the results.
      worker.terminate();
      return new UnavailableError(DATA_NOT_STARTED);
    },
    limitStart: (late) => limitStart(late, DATA_START_LIMIT_MS),
    ended,
    ...(onEnd === undefined ? {} : { onEnd }),
  });
  // A message that cannot be read may be the last one of a download, whose words would then stay: they go, and the next
  // message of a download that still runs brings them back.
  const lost = () => onEngineDownload?.(undefined);
  worker.addEventListener('message', ({ data: post }: MessageEvent<unknown>) => {
    if (isUnread(post)) lost();
    else if (isEngineDownloadPost(post)) onEngineDownload?.(post.progress);
  });
  worker.addEventListener('messageerror', () => lost());
  // A run's sink posts its output messages to the worker beside the calls (serve.ts), with a chunk's bytes moved.
  const openRun = data.openRun.bind(data);
  data.openRun = async (runId, outputs) => {
    await openRun(runId, outputs);
    return {
      postMessage: (message, transfer) => {
        const post: RunOutputPost = { type: 'run-output', runId, message };
        worker.postMessage(post, transfer);
      },
    };
  };
  const locks = webLocks();
  if (locks !== undefined) {
    // Asked again if the answer was lost (rpc.ts): without the name the page never learns that the worker ended.
    data.lifeLock().catch(() => data.lifeLock()).then(
      (name) => {
        if (name !== undefined) watchLife(locks, name, undefined, () => end(new UnavailableError(DATA_ENDED)));
      },
      // A worker that could not start has said so.
      () => undefined,
    );
  }
  return data;
}
