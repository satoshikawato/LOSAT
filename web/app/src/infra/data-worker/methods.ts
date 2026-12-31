// The methods that the Data worker serves: the DataGateway, the saved Example sets
// (ports/example.ts), the saved WindowMasker counts (ports/counts.ts), the inflation of a downloaded Example set (losat/ports: inflate.ts), and
// `describe` / `start` / `validate` / `strategyInputs` of the engine, which its serial reactor answers
// (web/packages/losat/src/infra/reactor/control.ts), and the name of the lock by which the page learns that it ended.
// The compile-time checks below keep the lists complete.
import type { EngineControl, ToolControl } from 'losat';
import type { EngineDownloadProgress, RunOutputMessage, WholeFileInflater } from 'losat/ports';
import type { CountsStore } from '../../ports/counts';
import type { DataGateway, DatasetStore } from '../../ports/data';
import type { ExampleStore } from '../../ports/example';

/**
 * The methods of the inputs (DatasetStore). An answer of theirs that the browser has no memory to send to the page is the
 * input's want of memory, InputMemoryError, as their port says (serve.ts).
 */
export const DATASET_STORE_METHODS = [
  'addSource',
  'indexSource',
  'reviseDataset',
  'buildRunInput',
  'unchanged',
  'fileAsRead',
  'compareFile',
  'checkInput',
  'indexInput',
  'openResidues',
  'nextResidues',
  'closeResidues',
  'previewSource',
  'previewFile',
  'dropSource',
] as const satisfies readonly (keyof DatasetStore)[];

type MissingInputMethod = Exclude<keyof DatasetStore, (typeof DATASET_STORE_METHODS)[number]>;
const completeInputs: [MissingInputMethod] extends [never] ? true : MissingInputMethod = true;
void completeInputs;

export const DATA_GATEWAY_METHODS = [
  ...DATASET_STORE_METHODS,
  'openRun',
  'commitRun',
  'discardRun',
  'keepFailedRun',
  'readOutput',
  'getOutputFile',
  'readOutputRange',
  'readHits',
  'readHitTable',
  'readSubjectScores',
  'readSubjectTable',
  'readDiagnostics',
  'deleteRun',
  'savedStreams',
  'readSavedStream',
  'openSavedRuns',
  'appendSavedRun',
  'takeSavedRuns',
  'discardSavedRuns',
  'storageInfo',
  'checkStoredResults',
  'openToolRun',
  'toolOutput',
  'readToolOutputRange',
  'getToolOutputFile',
  'inflateToSessionFile',
  'dropSessionFile',
] as const satisfies readonly (keyof DataGateway)[];

export const EXAMPLE_STORE_METHODS = ['readExample', 'saveExample', 'deleteExample'] as const satisfies readonly (keyof ExampleStore)[];
/** The methods of the Example store that only read (saved-store.ts answers them before the session's check when they find nothing). */
export const EXAMPLE_STORE_LOOKUPS = ['readExample'] as const satisfies readonly (typeof EXAMPLE_STORE_METHODS)[number][];

export const COUNTS_STORE_METHODS = [
  'readCounts',
  'listCounts',
  'beginCounts',
  'appendCounts',
  'finishCounts',
  'closeCounts',
  'deleteCounts',
] as const satisfies readonly (keyof CountsStore)[];
/** The methods of the counts store that only read (saved-store.ts answers them before the session's check when they find nothing). */
export const COUNTS_STORE_LOOKUPS = ['readCounts', 'listCounts'] as const satisfies readonly (typeof COUNTS_STORE_METHODS)[number][];

export const INFLATE_METHODS = ['inflateFile'] as const satisfies readonly (keyof WholeFileInflater)[];

export const ENGINE_CONTROL_METHODS = [
  'describe',
  'describeTool',
  'start',
  'validate',
  'strategyInputs',
] as const satisfies readonly (keyof (EngineControl & ToolControl))[];

/** How the page learns that the Data worker ended (gateway.ts; line WQA's sweep, D2). */
export interface DataWorkerLife {
  /** The name of the Web Lock that the worker holds for as long as it lives (its session's, session.ts), or undefined when it holds none. */
  lifeLock(): Promise<string | undefined>;
}

export const LIFE_METHODS = ['lifeLock'] as const satisfies readonly (keyof DataWorkerLife)[];

/** Everything the Data worker serves. */
export type DataWorkerApi = DataGateway &
  ExampleStore &
  CountsStore &
  WholeFileInflater &
  EngineControl &
  ToolControl &
  DataWorkerLife;
export const DATA_WORKER_METHODS = [
  ...DATA_GATEWAY_METHODS,
  ...EXAMPLE_STORE_METHODS,
  ...COUNTS_STORE_METHODS,
  ...INFLATE_METHODS,
  ...ENGINE_CONTROL_METHODS,
  ...LIFE_METHODS,
] as const;

type Missing = Exclude<keyof DataWorkerApi, (typeof DATA_WORKER_METHODS)[number]>;
const complete: [Missing] extends [never] ? true : Missing = true;
void complete;

/**
 * What a call of the Data worker waits for before the worker serves it (serve.ts), one entry per method:
 * - `lock`: the session's lock (session.ts, the first step of its start, before the storage): held, or known not to be.
 *   The page learns from that lock's release that the worker ended (gateway.ts, lifeLock), so no call is answered before
 *   it is known. A source's reading needs nothing else: the Data worker keeps a source as the File it was given and its
 *   record tables in memory (DataService). Nor do the engine's calls and the inflation of a downloaded Example set.
 * - `session`: the rest of the session's start: the storage that the runs, the tool runs, the session files and the
 *   storage status use (DataService.opened). It settles once, with the storage in OPFS or in memory.
 * - `examples`, `counts`: the saved Example sets (examples/ in OPFS) and the saved WindowMasker counts (windowmasker/),
 *   each opened once the session has reached the storage (its lock and tmp/), before the check of its own directory, or
 *   none where the session keeps its data in memory (saved-store.ts: a look-up that finds a copy, and every change, still
 *   wait for that check).
 *
 * Until line WUX's fix of 2026-12-06 every call waited for all of them: a pasted query, read from the File in memory,
 * stayed "Reading the records…" while the browser opened the site's storage (3-21 s in Firefox on a busy disk).
 */
export type DataWorkerNeed = 'lock' | 'session' | 'examples' | 'counts';

export const DATA_WORKER_NEEDS = {
  addSource: 'lock',
  indexSource: 'lock',
  reviseDataset: 'lock',
  buildRunInput: 'lock',
  unchanged: 'lock',
  fileAsRead: 'lock',
  compareFile: 'lock',
  checkInput: 'lock',
  indexInput: 'lock',
  openResidues: 'lock',
  nextResidues: 'lock',
  closeResidues: 'lock',
  previewSource: 'lock',
  previewFile: 'lock',
  dropSource: 'lock',
  openRun: 'session',
  commitRun: 'session',
  discardRun: 'session',
  keepFailedRun: 'session',
  readOutput: 'session',
  getOutputFile: 'session',
  readOutputRange: 'session',
  readHits: 'session',
  readHitTable: 'session',
  readSubjectScores: 'session',
  readSubjectTable: 'session',
  readDiagnostics: 'session',
  deleteRun: 'session',
  savedStreams: 'session',
  readSavedStream: 'session',
  openSavedRuns: 'session',
  appendSavedRun: 'session',
  takeSavedRuns: 'session',
  discardSavedRuns: 'session',
  storageInfo: 'session',
  checkStoredResults: 'session',
  openToolRun: 'session',
  toolOutput: 'session',
  readToolOutputRange: 'session',
  getToolOutputFile: 'session',
  inflateToSessionFile: 'session',
  dropSessionFile: 'session',
  readExample: 'examples',
  saveExample: 'examples',
  deleteExample: 'examples',
  readCounts: 'counts',
  listCounts: 'counts',
  beginCounts: 'counts',
  appendCounts: 'counts',
  finishCounts: 'counts',
  closeCounts: 'counts',
  deleteCounts: 'counts',
  inflateFile: 'lock',
  describe: 'lock',
  describeTool: 'lock',
  start: 'lock',
  validate: 'lock',
  strategyInputs: 'lock',
  lifeLock: 'lock',
} as const satisfies Record<(typeof DATA_WORKER_METHODS)[number], DataWorkerNeed>;

/**
 * A message of a run's output that the page posts to the Data worker beside the calls (gateway.ts, the sink of `openRun`;
 * losat/ports: run-output.ts), with a chunk's bytes moved: the Data worker gives it to the run (DataService.postRunOutput).
 */
export interface RunOutputPost {
  readonly type: 'run-output';
  readonly runId: string;
  readonly message: RunOutputMessage;
}

export function isRunOutputPost(data: unknown): data is RunOutputPost {
  const post = data as Partial<RunOutputPost> | null;
  return post?.type === 'run-output' && typeof post.runId === 'string';
}

/**
 * A message of the Data worker to the page beside its answers (gateway.ts): how much came of the engine file that it
 * downloads for the calls that need the engine (`LoadOptions.onProgress`), and no `progress` once the load has ended.
 */
export interface EngineDownloadPost {
  readonly type: 'engine-download';
  readonly progress: EngineDownloadProgress | undefined;
}

export function isEngineDownloadPost(data: unknown): data is EngineDownloadPost {
  return (data as Partial<EngineDownloadPost> | null)?.type === 'engine-download';
}
