// Block storage of the Data worker (plan §5.6): a block is appended to, sealed, and then
// only read. Two implementations pass the same contract
// (tests/contract/block-store.contract.ts): OPFS (opfs-block-store.ts), used when the
// browser supports it, and memory (memory-block-store.ts).
import { failureName, isInstanceOf } from 'losat/domain';
import { MEMORY_RESULTS_CAPACITY, type StorageBackend } from '../../ports/data';

export interface BlockWriter {
  /**
   * Appends a copy of `bytes`. Throws StorageFullError when the storage is full, and the block is then as it was
   * before the call, and open: once space is given back (another block's `discard`), the same append can succeed (the
   * data layer drops a run's archive to keep its other outputs: data-service.ts `dropArchive`). Where the store cannot
   * undo the write (the browser refuses to truncate the file back), the block can then only be discarded.
   */
  append(bytes: Uint8Array): void;
  /**
   * Writes a copy of `bytes` at byte `offset` (POSIX semantics: a write past the end leaves
   * zero bytes between). Throws StorageFullError when the storage is full; the block can then only be
   * discarded (a failed write may have overwritten bytes, so it is not undone), also at the block's end.
   */
  writeAt(offset: number, bytes: Uint8Array): void;
  /**
   * Sets the block's length to `length`, truncating or zero-extending it. Throws StorageFullError
   * when extending beyond capacity; the block can then only be discarded.
   */
  truncate(length: number): void;
  /**
   * Drops every byte appended so far: the block stays open and empty (a run output that the engine discards,
   * docs/web/abi_v2.md §5). It promises no space back to other blocks: OPFS keeps the file's space with its open
   * access handle until the block closes (`discard`, `seal`; Chromium, line WUX's W3 notes, 2026-12-09).
   */
  clear(): void;
  /** Seals the block: it takes no more bytes and becomes readable. Resolves to its length. */
  seal(): Promise<number>;
  /**
   * Drops the block, sealed or not. An open block's space is given back before this returns (memory: the bytes are
   * dropped; OPFS: the access handle closes before the first await), so that another block's append can use it at
   * once (data-service.ts `dropArchive`); the promise settles when the block's entry is removed.
   */
  discard(): Promise<void>;
}

/** Bytes `offset` to `offset + length` of a block. */
export interface BlockRange {
  readonly offset: number;
  readonly length: number;
}

export interface BlockStore {
  readonly backend: StorageBackend;
  /** Starts a new, empty block. `path` is `/`-separated names; it must not exist yet. */
  create(path: string): Promise<BlockWriter>;
  /** Reads `length` bytes at `offset` of a sealed block, as a new buffer. */
  read(path: string, offset: number, length: number): Promise<Uint8Array>;
  /**
   * Returns a `File` of a sealed block, or of `range` of it. OPFS: backed by the stored file, without copying its bytes into
   * the JS heap. Memory: a copy of the bytes asked for, and of no others.
   */
  readFile(path: string, name: string, type?: string, range?: BlockRange): Promise<File>;
  /** The length of a sealed block. */
  size(path: string): Promise<number>;
  /** Removes every block under the directory `prefix`, sealed or not. */
  removeAll(prefix: string): Promise<void>;
  /** Bytes held in blocks, sealed or not. */
  usage(): number;
  /** The most bytes that the blocks may hold together; absent where the browser decides (OPFS). */
  capacityBytes?(): number;
}

export const STORAGE_FULL_MESSAGE =
  'Not enough temporary storage for the results of this run: the browser refused to store more data. ' +
  'Earlier results are kept.';

export class StorageFullError extends Error {
  /** `cause`: the browser's error (QuotaExceededError), kept for developers (session.ts). */
  constructor(message = STORAGE_FULL_MESSAGE, cause?: unknown) {
    super(message, cause === undefined ? undefined : { cause });
    this.name = 'StorageFullError';
  }
}

/*
 * The browser can remove the site's storage under an open tab. Clearing the site data does, and so did Chromium by
 * itself in an off-the-record context after about half an hour (WA2-SC-05): the two messages below name no cause.
 */

/** The browser took the storage of the tab away and it could not be made again. */
export const STORAGE_REMOVED_MESSAGE = "The browser removed this tab's storage. Reload the page.";

/** A stored block is gone: the browser removed the storage that held it. */
export const RESULTS_REMOVED_MESSAGE = 'The browser removed the stored results of this run. Run it again.';

export class StorageRemovedError extends Error {
  constructor(message = STORAGE_REMOVED_MESSAGE, cause?: unknown) {
    super(message, cause === undefined ? undefined : { cause });
    this.name = 'StorageRemovedError';
  }
}

/** True for the browser's NotFoundError (and StorageRemovedError): a file or directory that is not there. */
export function isStorageRemoved(error: unknown): boolean {
  return isInstanceOf(error, StorageRemovedError) || failureName(error) === 'NotFoundError';
}

/**
 * True for the errors that a browser gives when it creates an entry in a directory that was removed:
 * NotFoundError (Chromium) and UnknownError (Firefox). UnknownError is also what a real fault looks like,
 * so this only says that the directory should be looked at.
 */
export function mayBeStorageRemoved(error: unknown): boolean {
  return isStorageRemoved(error) || failureName(error) === 'UnknownError';
}


/** When results kept in memory reach MEMORY_RESULTS_CAPACITY_BYTES (ports/data.ts, which the storage note names too). */
export const MEMORY_FULL_MESSAGE =
  'Not enough temporary storage for the results of this run: this browser keeps results in memory, ' +
  `at most ${MEMORY_RESULTS_CAPACITY} in a tab. Earlier results are kept.`;

/** The StorageFullError of a storage-full error, keeping its message (memory or browser storage), or the browser's error as its cause. */
export function asStorageFull(error: unknown): StorageFullError {
  return isInstanceOf(error, StorageFullError) ? error : new StorageFullError(undefined, error);
}

/** True for StorageFullError and for the browser's QuotaExceededError. */
export function isStorageFull(error: unknown): boolean {
  return isInstanceOf(error, StorageFullError) || failureName(error) === 'QuotaExceededError';
}

/** Splits a block path into its names; rejects empty and relative names. */
export function pathNames(path: string): string[] {
  const names = path.split('/');
  if (names.some((name) => name === '' || name === '.' || name === '..')) {
    throw new Error(`invalid block path "${path}"`);
  }
  return names;
}

/** Checks a read range against a block length. */
export function checkRange(path: string, offset: number, length: number, size: number): void {
  if (!Number.isSafeInteger(offset) || !Number.isSafeInteger(length) || offset < 0 || length < 0) {
    throw new RangeError(`invalid range ${offset}+${length} of block ${path}`);
  }
  if (offset + length > size) {
    throw new RangeError(`range ${offset}+${length} is beyond the end of block ${path} (${size} bytes)`);
  }
}
