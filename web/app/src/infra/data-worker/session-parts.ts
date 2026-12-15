// The parts of the Data worker that follow its working session (session.ts): the sources, the record tables and the
// runs (DataService), the session's lock, and the stores of the saved Example sets and counts, which open once the
// session has reached the storage (saved-store.ts). data-worker.ts composes them with the engine's parts, and the unit
// tests drive the same composition (data-worker-serve.test.ts).
import type { CountsStore } from '../../ports/counts';
import type { ExampleStore } from '../../ports/example';
import { DataService, type DataServiceDeps } from '../data/data-service';
import { savedStore } from '../data/saved-store';
import type { DataSessionStart } from '../data/session';
import { COUNTS_STORE_LOOKUPS, COUNTS_STORE_METHODS, EXAMPLE_STORE_LOOKUPS, EXAMPLE_STORE_METHODS } from './methods';
import type { DataWorkerParts } from './serve';

/** How the stores of saved copies open on the site's storage (in the worker: OPFS examples/ and windowmasker/). */
export interface SavedStoreOpeners {
  readonly examples: () => Promise<ExampleStore>;
  /**
   * `kept`: whether the session keeps its data in OPFS, once its check of the storage has ended (saved-store.ts). The
   * store must wait for it before a look-up deletes an interrupted made copy; opfsCountsStore requires it.
   */
  readonly counts: (kept: Promise<boolean>) => Promise<CountsStore>;
}

/**
 * Saved Example sets last only where the session's data does (OPFS, under Web Locks); elsewhere
 * nothing is kept and each tab downloads again.
 */
export const NO_EXAMPLES: ExampleStore = {
  readExample: async () => undefined,
  saveExample: async () => undefined,
  deleteExample: async () => undefined,
};

/** Saved WindowMasker counts last where the saved Example sets do; elsewhere each tab keeps its own download. */
export const NO_COUNTS: CountsStore = {
  readCounts: async () => undefined,
  listCounts: async () => [],
  beginCounts: async () => undefined,
  appendCounts: async () => undefined,
  finishCounts: () => Promise.reject(new Error('this browser keeps no counts')),
  closeCounts: async () => undefined,
  deleteCounts: async () => undefined,
};

/**
 * The session's parts of the Data worker, on the session's start (beginDataSession): DataService waits for the
 * session's storage, the stores of saved copies open once the session has reached it, and fall back with the session.
 */
export function sessionParts(
  start: DataSessionStart,
  service: Omit<DataServiceDeps, 'session'>,
  open: SavedStoreOpeners,
): Pick<DataWorkerParts, 'data' | 'lock' | 'examples' | 'counts'> {
  const steps = { reached: start.reached, session: start.session };
  return {
    data: new DataService({ ...service, session: start.session }),
    lock: start.lock,
    examples: savedStore(steps, open.examples, NO_EXAMPLES, EXAMPLE_STORE_METHODS, EXAMPLE_STORE_LOOKUPS),
    counts: savedStore(steps, open.counts, NO_COUNTS, COUNTS_STORE_METHODS, COUNTS_STORE_LOOKUPS),
  };
}
