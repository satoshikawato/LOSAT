// Messages between the harness page and its workers.
import type { RunOutputMessage } from 'losat/ports';
import type { CaseResult, Need } from '../../contract/contract';

/**
 * What the harness page cannot give the contract cases, with the reason: the origin's quota when the spec did not
 * expose `setStorageQuota` (it can set the quota in Chromium only, through the DevTools Protocol: support/browser.ts
 * setQuota, used by contracts.spec.ts). The cases that need it do not run there and say so (`skip`).
 */
export function pageUnavailable(): Partial<Record<Need, string>> {
  return window.setStorageQuota === undefined
    ? { quota: 'this spec gives the page no way to set its origin\'s storage quota (contracts.spec.ts sets it in Chromium through the DevTools Protocol and runs this case there)' }
    : {};
}

/**
 * A quota (bytes) under which Chromium refuses a write that needs more room in the origin's storage: less than the origin
 * ever holds. It is not zero, which Chromium 160 (Playwright 1.66) no longer applies to a write of a synchronous access
 * handle, and not the current usage, because `navigator.storage.estimate()` can lag behind the usage that Chromium
 * checks, which would leave room for more data. A file that holds something can take a little more under it, and a new
 * file is refused, so a case creates its blocks before and writes nothing to them until then.
 */
export const FULL_QUOTA = 1;

export type BlockStoreWorkerMessage =
  | { readonly type: 'exhaust' | 'restore'; readonly id: number }
  | { readonly type: 'quota'; readonly id: number; readonly bytes: number }
  | { readonly type: 'progress'; readonly result: CaseResult }
  | { readonly type: 'results'; readonly results: CaseResult[] };

export type BlockStorePageMessage =
  | { readonly type: 'start'; readonly backend: 'opfs' | 'memory'; readonly unavailable: Partial<Record<Need, string>> }
  | { readonly type: 'done'; readonly id: number };

export type EngineDoubleCommand =
  | { readonly id: number; readonly type: 'open' }
  | { readonly id: number; readonly type: 'write'; readonly writer: number; readonly stream: number; readonly bytes: Uint8Array }
  | { readonly id: number; readonly type: 'end'; readonly writer: number }
  | { readonly id: number; readonly type: 'post'; readonly writer: number; readonly message: unknown };

export type EngineDoubleReply =
  | { readonly id: number; readonly ok: true; readonly value?: number }
  | { readonly id: number; readonly ok: false; readonly name: string; readonly message: string }
  | { readonly type: 'output'; readonly writer: number; readonly message: RunOutputMessage };

/** One search of the high-memory worker: the engine's argv without -num_threads, and its inputs. */
export interface HighMemorySearch {
  readonly program: string;
  readonly argv: readonly string[];
  readonly query: Uint8Array;
  readonly subject: Uint8Array;
}

export interface HighMemoryRequest {
  readonly threads: number;
  readonly cases: readonly HighMemorySearch[];
}

/**
 * From the high-memory worker to the page: the result, an error, the shared signal buffer for thread faults
 * (signals.ts), and each step it begins, a search or a wait (`id`), for the watch of the tests (watch.ts).
 */
export type HighMemoryEvent =
  | { readonly type: 'result'; readonly result: HighMemoryResult }
  | { readonly type: 'step'; readonly id: string; readonly search: boolean }
  | { readonly type: 'error'; readonly message: string }
  | { readonly type: 'signals'; readonly buffer: SharedArrayBuffer };

/** SHA-256 and length of every stream that a search emitted (0, 6, 7, 1 and 3). */
export interface HighMemoryCase {
  readonly program: string;
  readonly sha256: Readonly<Record<number, string>>;
  readonly bytes: Readonly<Record<number, number>>;
}

export interface HighMemoryMode {
  /** The maximum of the shared memory that the browser provided, in pages. */
  readonly maximumPages: number;
  /** Linear memory when the instance started and after the searches, in bytes. */
  readonly initialBytes: number;
  readonly linearBytes: number;
  /** The first allocation above 2 GiB after the memory below was used up; 0 in the normal mode. */
  readonly firstHighPointer: number;
  readonly outputs: readonly HighMemoryCase[];
}

export interface HighMemoryResult {
  /** The maximum that the threaded module declares, in pages. */
  readonly declaredPages: number;
  readonly normal: HighMemoryMode;
  readonly high: HighMemoryMode;
}

/** A search strategy file run by the serial reactor (strategy-worker.ts): the program, the file's name and bytes, and the argv's other options. */
export interface StrategySearch {
  readonly program: string;
  readonly name: string;
  readonly strategy: Uint8Array;
  readonly options: readonly string[];
}

/** What the run of a strategy did: the file's kind, the argv, and SHA-256 and length of every stream, or the engine's error. */
export interface StrategySearchResult {
  readonly kind: string;
  readonly argv: readonly string[];
  readonly registerInputs?: boolean;
  readonly queryRecords?: number;
  readonly subjectRecords?: number;
  readonly sha256?: Readonly<Record<number, string>>;
  readonly bytes?: Readonly<Record<number, number>>;
  readonly error?: string;
}

export type StrategySearchEvent =
  | { readonly type: 'result'; readonly result: StrategySearchResult }
  | { readonly type: 'error'; readonly message: string };
