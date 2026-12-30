// Example set ports (line WF-2, docs/web/fetch_design.md §9), of the sets that are downloaded. The download runs on the page,
// only when the user asks ("Example"), and its request carries only the file's URL
// (web/AGENTS.md rule 4): src/infra/browser/example-downloader.ts. The copies kept across
// sessions live in the Data worker (OPFS examples/): src/infra/data/example-store.ts. Tests use
// src/infra/fake/fake-examples.ts.
import type { DownloadId } from '../domain/examples';

export interface DownloadRequest {
  readonly url: string;
  /** The download stops ('too-large') once the decompressed bytes pass this. */
  readonly maxBytes: number;
  /**
   * The name of the file decompressed (the set's `fileName`); a gzip body is inflated as the file
   * `<fileName>.gz`, which names it in the engine's sentence when its data is damaged.
   */
  readonly fileName: string;
}

/** Bytes downloaded so far, and the whole download when the site says it (Content-Length). */
export interface DownloadProgress {
  readonly bytes: number;
  readonly total?: number;
  /**
   * The body is downloaded and the engine's decoders inflate it, which first loads their part of LOSAT: the line said
   * "Downloading 43 bytes of 43 bytes…" while the engine file was on its way (the sixth review of line WQA's D1 and D2,
   * 2026-11-20).
   */
  readonly inflating?: true;
}

export type DownloadResult =
  /** `data` is the file decompressed; `version` names the release when the site says it. */
  | { readonly ok: true; readonly data: Blob; readonly downloadedBytes: number; readonly version?: string }
  /** No answer: offline, blocked, or timed out. */
  | { readonly ok: false; readonly reason: 'unreachable'; readonly detail: string }
  /** An HTTP status other than 200 (such as 404, or a 500 that may pass on another try). */
  | { readonly ok: false; readonly reason: 'refused'; readonly status: number }
  /** The gzip data could not be decompressed (cut short or damaged): the engine's sentence. */
  | { readonly ok: false; readonly reason: 'corrupt'; readonly detail: string }
  /**
   * A part of LOSAT that the decompression needs could not be loaded or stopped (an UnavailableError's message): no
   * fault of the file (line WQA's sweep, D1; its review, M2, 2026-11-19).
   */
  | { readonly ok: false; readonly reason: 'unavailable'; readonly detail: string }
  | { readonly ok: false; readonly reason: 'too-large' };

export interface FileDownloader {
  /** Rejects only when `signal` aborts. */
  download(request: DownloadRequest, onProgress: (progress: DownloadProgress) => void, signal: AbortSignal): Promise<DownloadResult>;
}

/** What a saved copy of an Example set records about its download. */
export interface ExampleCopy {
  readonly id: DownloadId;
  /** The URL that it was downloaded from; a copy of another URL is not the set's. */
  readonly url: string;
  /** The release that the site named (a date from Last-Modified, or UniProt's release), if any. */
  readonly version?: string;
  readonly downloadedBytes: number;
  /** Bytes kept: the file decompressed. */
  readonly bytes: number;
  /** When it was saved, in milliseconds since the epoch. */
  readonly savedAt: number;
}

export interface SavedExample {
  readonly copy: ExampleCopy;
  /** The kept file; it reads from the browser's storage, not from memory. */
  readonly file: File;
}

/**
 * Copies of Example sets kept across sessions and tabs, so that a set is downloaded once.
 * A copy is complete or absent; two tabs never write one copy at the same time. Without
 * storage that lasts (no OPFS or no Web Locks), nothing is kept.
 */
export interface ExampleStore {
  /** The saved copy of the set, if one was downloaded from `url`. */
  readExample(id: DownloadId, url: string): Promise<SavedExample | undefined>;
  /**
   * Keeps a downloaded set and returns the kept copy. A copy of the same URL that another tab
   * saved meanwhile is kept instead and returned. Resolves undefined when this browser keeps
   * nothing across sessions; rejects when the storage refused the data (it is then full).
   */
  saveExample(copy: Omit<ExampleCopy, 'bytes' | 'savedAt'>, data: Blob): Promise<SavedExample | undefined>;
  /**
   * Removes the saved copy of the set, if there is one. `onHeld` is called once the store holds the copy to remove it
   * (its Web Lock and the removal's own lock), before anything is removed; a store that keeps nothing never calls it.
   */
  deleteExample(id: DownloadId, onHeld?: () => void): Promise<void>;
}

/**
 * What a tab tells the others of a saved copy: `deleting` once its Delete holds the copy (the store's `onHeld`),
 * `deleted` once the copy is removed. `id` is as it came: the set's id from the table, or anything an older or a
 * newer release sends.
 */
export interface ExampleDeletionMessage {
  readonly kind: 'deleting' | 'deleted';
  readonly id: string;
}

/**
 * Deletions of saved copies between the tabs of the site: a tab whose Delete holds a copy says so, and the others
 * neither open nor offer it until it is settled; a tab that deleted a copy says so, and the others drop the sources
 * made from it (their File can no longer be read).
 */
export interface ExampleDeletions {
  announce(id: DownloadId): void;
  /** Tells the other tabs that this tab's Delete holds the copy of the set and removes it. */
  deleting(id: DownloadId): void;
  /** Calls `listener` with each message of another tab; returns the function that stops it. */
  subscribe(listener: (message: ExampleDeletionMessage) => void): () => void;
  /**
   * Resolves once no tab's Delete removes the copy of the set (the one that said `deleting` removed it or failed, or its
   * tab closed); at once where the browser has no Web Locks. The wait holds no lock that a save waits for.
   */
  settled(id: DownloadId): Promise<void>;
}
