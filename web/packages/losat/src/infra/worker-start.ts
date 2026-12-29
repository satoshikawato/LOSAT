// The start of a worker: one after the other, and what an error event says.
import { Places } from './reactor/places.js';

/** One worker of this page or worker starts at a time. */
const turn = new Places(1);

/**
 * Runs `start`, which starts a worker and calls `started` once the worker's script runs, after the scripts of the workers
 * asked for before run or have failed: a `start` that ends without that call gives its turn back too. Without a worker
 * before it, `start` is called at once. One that waits when `stop` is given leaves the queue, and rejects with its reason.
 *
 * In WebKit the second of two workers that start together from one script has no service worker
 * (`navigator.serviceWorker.controller` is null in it), and its requests go to the network. LOSAT Web, kept for use without
 * one, then could not load the second of two modules asked for together: a search on several threads waited for a network that
 * did not answer (offline.spec.ts, Playwright's WebKit, 2026-12-21).
 */
export async function startInTurn<T>(start: (started: () => void) => Promise<T>, stop?: AbortSignal): Promise<T> {
  const started = turn.takeFree() ?? (await turn.take(stop));
  try {
    return await start(started);
  } finally {
    started();
  }
}

/**
 * What failed in a worker, from its error event. A script that does not load fires a plain Event, without a message: a
 * thread worker's then read "a thread worker failed: undefined" (the second review of line WQA's D1 and D2, L3,
 * 2026-11-19).
 */
export function workerError(event: ErrorEvent | Event): string {
  return ('message' in event && event.message) || 'its script did not load';
}
