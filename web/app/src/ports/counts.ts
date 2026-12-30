// WindowMasker counts ports (line WW2, docs/web/fetch_design.md §10). The download runs on the page,
// only when the user asks, and its request carries only the file's URL (web/AGENTS.md rule 4):
// src/infra/browser/counts-downloader.ts. The body goes to the Data worker as it arrives, in parts
// of about 8 MiB, and is written at the end of the saved file (OPFS windowmasker/<taxid>/,
// src/infra/data/counts-store.ts): the file of a human is 724 MB, and is never held in memory.
// A download that stops (Cancel, a cut connection, a closed tab) leaves the bytes saved so far, and
// "Continue" asks for the rest with a Range. Tests use src/infra/fake/fake-counts.ts.
import type { CountsCopy, CountsMadeMeta, SavedCountsEntry, SavedCountsOrigin } from '../domain/counts';
import type { DownloadProgress } from './example';

export type { CountsCopy, SavedCountsEntry, SavedCountsOrigin };

export interface SavedCounts {
  readonly copy: CountsCopy;
  readonly origin: SavedCountsOrigin;
  /** The kept file, read from the browser's storage, not from memory; only when the copy is complete. */
  readonly file?: File;
}

/** What a part is appended to: a new or continued download, or a copy made in this browser written whole. */
export type CountsStart =
  | {
      readonly url: string;
      readonly lastModified: string;
      readonly size: number;
      /** 0 begins the file again; otherwise the bytes already saved (the saved part is checked against it). */
      readonly from: number;
      readonly made?: undefined;
    }
  | {
      readonly made: CountsMadeMeta;
      readonly size: number;
      /** A made copy is always written whole from byte 0. */
      readonly from: 0;
      /** When false, refuses with COUNTS_EXISTS if a complete or partial copy is already stored for the ID. */
      readonly replace?: boolean;
    };

/** The name of the error that `beginCounts` or `deleteCounts` rejects with when another writer holds the same file. */
export const COUNTS_BUSY = 'CountsBusyError';
/** The name of the error that `beginCounts` or `deleteCounts` rejects with when a queued or running search uses the same file. */
export const COUNTS_IN_USE = 'CountsInUseError';
/** The name of the error that `beginCounts` rejects with when the saved part is not the one asked to continue. */
export const COUNTS_CHANGED = 'CountsChangedError';
/** The name of the error that `beginCounts` rejects with when `replace` is false and a copy is already stored. */
export const COUNTS_EXISTS = 'CountsExistsError';

/**
 * Counts kept across sessions and tabs, so that a file is downloaded or made once. A file is written
 * by one tab at a time (a Web Lock held from `beginCounts` to `finishCounts` or `closeCounts`, or
 * until the tab ends). Without storage that lasts (no OPFS or no Web Locks), nothing is kept.
 */
export interface CountsStore {
  /**
   * The saved copy of the taxonomy ID (complete or partial download, or complete made copy) and its
   * origin. An interrupted made copy (`complete: false`) is removed when read.
   */
  readCounts(taxid: number): Promise<SavedCounts | undefined>;
  /** Every complete copy kept in this browser, ordered by taxonomy ID. */
  listCounts(): Promise<readonly SavedCountsEntry[]>;
  /**
   * Begins writing the file and returns the token of the writing; undefined when this browser
   * keeps nothing across sessions. Rejects with COUNTS_BUSY, COUNTS_CHANGED or COUNTS_EXISTS, or
   * with the storage's refusal. `token` is the token to use (`beginWriting`).
   */
  beginCounts(taxid: number, start: CountsStart, token?: string): Promise<string | undefined>;
  /**
   * Appends the next bytes of the file to the writing; rejects when the storage refuses (it is then full). `bytes` are the
   * store's from the call on: the Data worker's client moves their buffer to the worker (infra/data-worker/rpc.ts). The store
   * takes the SHA-256 of the file as it writes it, and keeps its state with the saved part (`CountsCopy.hashState`). The
   * bytes are in the file when it resolves; the saved part may take them in later (with their SHA-256's state), at the
   * latest by the end of the next call, `finishCounts` or `closeCounts`.
   */
  appendCounts(token: string, bytes: Uint8Array<ArrayBuffer>): Promise<void>;
  /** Ends the writing with the whole file kept, and returns the kept copy, with its SHA-256 where it is known (`CountsCopy.sha256`). */
  finishCounts(token: string): Promise<SavedCounts>;
  /** Ends the writing and keeps what was saved so far, every part appended; does nothing for a token that names no writing. */
  closeCounts(token: string): Promise<void>;
  /**
   * Removes the saved copy of the taxonomy ID, if there is one. `onHeld` is called once the store holds the copy to
   * remove it (its Web Lock and the removal's own lock, both exclusive), before anything is removed; a store that keeps
   * nothing never calls it.
   */
  deleteCounts(taxid: number, onHeld?: () => void): Promise<void>;
}

export interface CountsRequest {
  readonly taxid: number;
  readonly url: string;
  /** The partial copy to continue (a Range from `savedBytes`), when there is one. */
  readonly resume?: CountsCopy;
}

export type CountsResult =
  /** `kept` is false when this browser keeps nothing: `file` is then held by this tab only. */
  | { readonly ok: true; readonly copy: CountsCopy; readonly file: File; readonly kept: boolean }
  /** No answer, or the connection ended early: offline, blocked, timed out. */
  | { readonly ok: false; readonly reason: 'unreachable'; readonly detail: string }
  /** An HTTP status other than 200 or 206 (such as 404, or a 500 that may pass on another try). */
  | { readonly ok: false; readonly reason: 'refused'; readonly status: number }
  /** Another writer is saving or downloading the same file. */
  | { readonly ok: false; readonly reason: 'busy' }
  /** A queued or running search uses the saved counts for this taxonomy ID. */
  | { readonly ok: false; readonly reason: 'in-use' }
  /** Another tab changed the saved part between its look-up and the download. */
  | { readonly ok: false; readonly reason: 'changed' }
  /** The storage refused the bytes (it is full), or could not be written. */
  | { readonly ok: false; readonly reason: 'not-kept'; readonly detail: string };

export interface CountsDownloader {
  /** Rejects only when `signal` aborts (the bytes saved so far stay). */
  download(request: CountsRequest, onProgress: (progress: DownloadProgress) => void, signal: AbortSignal): Promise<CountsResult>;
}

/**
 * Holds a shared Web Lock on a taxonomy ID's saved counts while a queued or running run reads
 * them, so Replace, Delete and download refuse in place until the run ends.
 */
export interface CountsLocks {
  /**
   * Acquires the taxonomy ID's lock in shared mode (`ifAvailable: true`) and returns a release
   * function that lets it go once. Returns `undefined` when an exclusive writer holds the lock.
   */
  holdShared(taxid: number): Promise<(() => void) | undefined>;
}

/**
 * What a tab tells the others of a taxonomy ID's saved counts: `deleting` once its Delete holds the copy (the store's
 * `onHeld`), `changed` once it saved, replaced or deleted the file.
 */
export interface CountsChangeMessage {
  readonly kind: 'deleting' | 'changed';
  readonly taxid: number;
}

/**
 * Changes to saved counts between the tabs of the site: a tab whose Delete holds a copy says so, and the others
 * neither open nor offer it until it is settled; a tab that saves, replaces or deletes a file says so (the message
 * carries only the taxonomy ID), and the others read that ID again.
 */
export interface CountsChanges {
  announce(taxid: number): void;
  /** Tells the other tabs that this tab's Delete holds the copy of the taxonomy ID and removes it. */
  deleting(taxid: number): void;
  /** Calls `listener` with each message of another tab; returns the function that stops it. */
  subscribe(listener: (message: CountsChangeMessage) => void): () => void;
  /**
   * Resolves once no tab's Delete removes the copy of the taxonomy ID (the one that said `deleting` removed it or
   * failed, or its tab closed: it holds the copy, so it is never refused after it said so); at once where the browser
   * has no Web Locks. The wait holds no lock that a run, a download, a save or a Delete is refused for.
   */
  settled(taxid: number): Promise<void>;
}

/**
 * `store.beginCounts` with a token of the caller's: a call whose answer was lost on the way (infra/data-worker/rpc.ts) has
 * begun the writing, which held the taxonomy ID's lock until the tab ended; the failed call closes it first.
 */
export function beginWriting(
  store: Pick<CountsStore, 'beginCounts' | 'closeCounts'>,
  taxid: number,
  start: CountsStart,
): Promise<string | undefined> {
  const token = crypto.randomUUID();
  return store.beginCounts(taxid, start, token).catch(async (error: unknown) => {
    await store.closeCounts(token).catch(() => undefined);
    throw error;
  });
}
