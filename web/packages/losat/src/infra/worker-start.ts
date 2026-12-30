// The start of a worker: one after the other, for a limited time, and what an error event says.
import { DOWNLOAD_STALL_MS } from './reactor/download.js';
import { Places } from './reactor/places.js';

/** One worker of this page or worker starts at a time. */
const turn = new Places(1);

/**
 * Milliseconds from the making of a worker in which its script has to run: one request, of a script of about 50 kB at most as
 * the site sends it. A page cannot see how much of the script came, so this is the time for all of it, not that of a silence as
 * in download.ts: a script that comes at less than about 2 kB/s is given up too. No browser gave up such a request without an
 * answer within 5 minutes. A busy page does not come near it: its starts took up to 0.5 s. The end of a worker does not end
 * its script's request (measured 2026-12-30): Chromium and Firefox then hold the request of the next such worker back for
 * 20 s, which this limit lets pass; WebKit gives the next one the same request, so none starts before that ends or the page is
 * loaded again.
 */
const START_LIMIT_MS = DOWNLOAD_STALL_MS;

/** A worker whose script did not run within START_LIMIT_MS. */
export class WorkerStartTimeout extends Error {
  constructor() {
    super(`its script did not run within ${START_LIMIT_MS / 1000} seconds`);
    this.name = 'WorkerStartTimeout';
  }
}

/** A limit that ends later than this after its time was not counted by a page that ran (limitStart). */
const STOOD_STILL_MS = 1000;

/**
 * Calls `late` once if the function that it returns is not called within `limitMs`: for a worker made now, whose maker
 * calls that function when the worker's script runs, or when the worker ends before.
 *
 * Where the page stood still meanwhile (a browser stopped by the system, a computer that slept), its script may be there with
 * its message still to be taken: the time then counts again from the start.
 */
export function limitStart(late: () => void, limitMs: number = START_LIMIT_MS): () => void {
  let limit: ReturnType<typeof setTimeout>;
  const count = (): void => {
    const begun = performance.now();
    limit = setTimeout(() => (performance.now() - begun > limitMs + STOOD_STILL_MS ? count() : late()), limitMs);
  };
  count();
  return () => clearTimeout(limit);
}

/**
 * Runs `start`, which starts a worker and calls `started` once the worker's script runs, after the scripts of the workers
 * asked for before run or have failed: a `start` that ends without that call gives its turn back too. Without a worker
 * before it, `start` is called at once. One that waits when `stop` is given leaves the queue, and rejects with its reason.
 *
 * `start` ends its worker and rejects when `over` is aborted, so that a start without an end holds no other back: with a
 * WorkerStartTimeout after START_LIMIT_MS, or with the reason of `stop`. After the call of `started` it is not aborted.
 *
 * In WebKit the second of two workers that start together from one script has no service worker
 * (`navigator.serviceWorker.controller` is null in it), and its requests go to the network. LOSAT Web, kept for use without
 * one, then could not load the second of two modules asked for together: a search on several threads waited for a network that
 * did not answer (offline.spec.ts, Playwright's WebKit, 2026-12-21).
 */
export async function startInTurn<T>(start: (started: () => void, over: AbortSignal) => Promise<T>, stop?: AbortSignal): Promise<T> {
  stop?.throwIfAborted();
  const leave = turn.takeFree() ?? (await turn.take(stop));
  const over = new AbortController();
  const stopped = (): void => over.abort(stop!.reason);
  stop?.addEventListener('abort', stopped);
  const inTime = limitStart(() => over.abort(new WorkerStartTimeout()));
  const started = (): void => {
    inTime();
    stop?.removeEventListener('abort', stopped);
    leave();
  };
  try {
    return await start(started, over.signal);
  } finally {
    started();
  }
}

/**
 * What failed in a worker, from its error event. A script that does not load fires a plain Event, without a message.
 */
export function workerError(event: ErrorEvent | Event): string {
  return ('message' in event && event.message) || 'its script did not load';
}
