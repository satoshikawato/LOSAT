// OPFS implementation of the CountsStore port (line WW2, docs/web/fetch_design.md §10): the
// WindowMasker counts of the taxonomy IDs that were downloaded, kept across sessions under
// windowmasker/<taxid>/, beside examples/ and the working sessions' tmp/ (session.ts), which
// start-up cleanups never touch. The path is the one the search reads the file under
// (windowmasker/<taxid>/wmasker.obinary, docs/web/abi_v2.md §4). A directory holds the file
// `wmasker.obinary` and `meta.json`; the body is appended to the file part by part (the file of a
// human is 724 MB: it is never held in memory), and the meta file is rewritten after each part
// with the bytes that are saved, which is where "Continue" starts. The store takes the SHA-256 of the
// bytes as it writes them, in a worker of its own beside the writing (`StartHashing`; line WPUB DECISIONS 58): a part
// goes there once it is in the file, and the next part is written while it is hashed, so a download takes the longer
// of the two, not their sum. The meta file keeps the state of a part's bytes (`hashState`), from which a Continue goes
// on, and a whole file keeps its SHA-256 (`sha256`). A part's place in the meta file comes with its state, so it may
// come after the next part is written (the file then holds more than the meta file says, which `readCounts` allows);
// `appendCounts` waits for the part before it, `finishCounts` and `closeCounts` for all. Both files stay open from
// `beginCounts` to the writing's end: each is opened once per writing, not once per part (in a
// loaded Firefox an open and a close took up to 2.6 s and 1.8 s). A writing holds the Web Lock
// `losat-web:windowmasker:<taxid>` from `beginCounts` to its end (or the tab's), so two tabs never
// write one file; a Delete holds it too, and beside it, while it removes the copy, the removal's own
// lock `losat-web:windowmasker:<taxid>:removal`, which the other tabs wait for (opfs-files.ts
// removeHeld). It writes with synchronous access handles, which exist only in dedicated
// workers: it runs in the Data worker.
import { failureName } from 'losat/domain';
import { COUNTS_FILE, COUNTS_LOCK_PREFIX, countsEntryOf, countsLockName, hashOfSavedPart, parseTaxid, type CountsMadeMeta } from '../../domain/counts';
import { Sha256 } from '../../domain/sha256';
import {
  COUNTS_BUSY,
  COUNTS_CHANGED,
  COUNTS_EXISTS,
  COUNTS_IN_USE,
  type CountsCopy,
  type CountsStart,
  type CountsStore,
  type SavedCounts,
  type SavedCountsEntry,
  type SavedCountsOrigin,
} from '../../ports/counts';
import { isStorageFull, StorageFullError } from './block-store';
import { ignoreNotFound, openSyncHandle, readText, removeEntry, removeHeld, writeAt, type SyncAccessHandle } from './opfs-files';
import type { SessionLocks } from './session';

/** The OPFS directory of the saved counts. Shared by every release. */
export const COUNTS_DIRECTORY = 'windowmasker';
export { COUNTS_LOCK_PREFIX };

const DATA_NAME = COUNTS_FILE;
const META_NAME = 'meta.json';

type IterableDirectoryHandle = FileSystemDirectoryHandle & {
  entries?: () => AsyncIterableIterator<[string, FileSystemHandle]>;
};

/**
 * The SHA-256 of one file that is written part by part, taken beside the writing (in the Data worker: a worker of its
 * own, infra/data-worker/hashing.ts). Parts are hashed in the order they are handed over.
 */
export interface PartHashing {
  /** Hands over the next part, whose buffer moves to the hashing, and resolves with the state after it (`Sha256.state()`). */
  update(bytes: Uint8Array<ArrayBuffer>): Promise<string>;
  /** Ends the hashing: a part still in it rejects. */
  close(): void;
}

/** Starts the SHA-256 of a file at a state (`Sha256.state()`: of no bytes for a file from its start). */
export type StartHashing = (state: string) => PartHashing;

/** A file being written: its handle and the meta file's, the next byte, its SHA-256, and the lock to let go. */
interface Writing {
  readonly taxid: number;
  readonly handle: SyncAccessHandle;
  readonly meta: SyncAccessHandle;
  readonly start: CountsStart;
  readonly release: () => void;
  /** The bytes in the file. */
  offset: number;
  /** Undefined where the saved part has no state for its bytes (`hashOfSavedPart`), or the hashing could not start. */
  readonly hashing: PartHashing | undefined;
  /**
   * Settles once the last part written has its place in the meta file, with the state of the bytes up to its end, or
   * undefined where that is not known. Rejects with a refusal of the meta file, which the next call gets.
   */
  saved: Promise<string | undefined>;
}

export class OpfsCountsStore implements CountsStore {
  private readonly writings = new Map<string, Writing>();

  constructor(
    private readonly root: FileSystemDirectoryHandle,
    private readonly locks: SessionLocks,
    /** The SHA-256 beside a writing (infra/data-worker/hashing.ts, `workerHashing`). */
    private readonly startHashing: StartHashing,
    private readonly newToken: () => string = () => crypto.randomUUID(),
    private readonly now: () => number = () => Date.now(),
    /** The browser's estimate for the site (`navigator.storage.estimate`), read before a made copy is written. */
    private readonly estimate?: () => Promise<{ readonly usage: number; readonly quota: number } | undefined>,
    /**
     * Whether the working session keeps its data here (saved-store.ts, `kept`): a look-up can come before the session's
     * check of the storage, and deletes an interrupted made copy only once this is true.
     */
    private readonly kept: Promise<boolean> = Promise.resolve(true),
  ) {}

  async readCounts(taxid: number): Promise<SavedCounts | undefined> {
    let directory: FileSystemDirectoryHandle;
    try {
      directory = await this.root.getDirectoryHandle(String(taxid));
    } catch (error) {
      ignoreNotFound(error);
      return undefined;
    }
    let copy = await readCopy(directory, taxid);
    if (copy === undefined) return undefined;
    // An interrupted made copy cannot be continued: delete it once no writer holds the ID's lock, and once the session
    // keeps its data here: a session that falls back to memory deletes nothing (saved-store.ts).
    const incompleteMade = (entry: CountsCopy): boolean => entry.made !== undefined && !entry.complete;
    if (incompleteMade(copy)) {
      if (!(await this.kept)) return undefined;
      let release: (() => void) | undefined;
      try {
        release = await this.acquire(taxid, true);
      } catch (error) {
        const name = failureName(error);
        if (name === COUNTS_BUSY || name === COUNTS_IN_USE) return undefined;
        throw error;
      }
      try {
        try {
          directory = await this.root.getDirectoryHandle(String(taxid));
        } catch (error) {
          ignoreNotFound(error);
          return undefined;
        }
        const locked = await readCopy(directory, taxid);
        if (locked === undefined) return undefined;
        if (incompleteMade(locked)) {
          await removeEntry(this.root, String(taxid));
          return undefined;
        }
        copy = locked;
      } finally {
        release();
      }
    }
    let file: File;
    try {
      file = await (await directory.getFileHandle(DATA_NAME)).getFile();
    } catch (error) {
      ignoreNotFound(error);
      return undefined;
    }
    // The file may hold more than the meta file says (a part written, the meta not yet): the
    // meta file's bytes count. It never holds less.
    if (file.size < copy.savedBytes) return undefined;
    const origin: SavedCountsOrigin = copy.made === undefined ? 'downloaded' : 'made';
    return copy.complete ? (file.size === copy.size ? { copy, origin, file } : undefined) : { copy, origin };
  }

  async listCounts(): Promise<readonly SavedCountsEntry[]> {
    const iterable = this.root as IterableDirectoryHandle;
    if (typeof iterable.entries !== 'function') return [];
    const taxids: number[] = [];
    for await (const [name, handle] of iterable.entries()) {
      if (handle.kind !== 'directory') continue;
      const taxid = parseTaxid(name);
      if (taxid !== undefined && String(taxid) === name) taxids.push(taxid);
    }
    taxids.sort((a, b) => a - b);
    const entries: SavedCountsEntry[] = [];
    for (const taxid of taxids) {
      const saved = await this.readCounts(taxid);
      if (saved?.file === undefined) continue;
      entries.push(countsEntryOf(saved.copy));
    }
    return entries;
  }

  async beginCounts(taxid: number, start: CountsStart, token = this.newToken()): Promise<string> {
    const release = await this.acquire(taxid);
    let handle: SyncAccessHandle | undefined;
    let meta: SyncAccessHandle | undefined;
    try {
      let directory: FileSystemDirectoryHandle;
      let hash: Sha256 | undefined = new Sha256();
      if (start.made !== undefined) {
        if (start.from !== 0) throw named(COUNTS_CHANGED, 'a made copy cannot be continued');
        let existingDir: FileSystemDirectoryHandle | undefined;
        try {
          existingDir = await this.root.getDirectoryHandle(String(taxid));
        } catch (error) {
          ignoreNotFound(error);
        }
        if (start.replace === false && existingDir !== undefined) {
          const existing = await readCopy(existingDir, taxid);
          if (existing !== undefined && (existing.complete || (existing.made === undefined && existing.savedBytes > 0))) {
            throw named(COUNTS_EXISTS, 'counts are already saved for this taxonomy ID');
          }
        }
        await this.checkRoom(existingDir, start.size);
        directory = existingDir ?? (await this.root.getDirectoryHandle(String(taxid), { create: true }));
      } else {
        directory = await this.root.getDirectoryHandle(String(taxid), { create: true });
        if (start.from > 0) {
          const copy = await readCopy(directory, taxid);
          if (
            copy === undefined ||
            copy.complete ||
            copy.made !== undefined ||
            copy.url !== start.url ||
            copy.lastModified !== start.lastModified ||
            copy.size !== start.size ||
            copy.savedBytes < start.from
          ) {
            throw named(COUNTS_CHANGED, 'the saved part is not the one to continue');
          }
          hash = hashOfSavedPart(copy, start.from);
        }
      }
      meta = await openSyncHandle(directory, META_NAME);
      if (start.made !== undefined || start.from === 0) {
        // Meta first: a copy that is begun again is never read as the whole file of before.
        writeMeta(meta, metaOf(taxid, start, 0, false, this.now()));
      }
      handle = await openSyncHandle(directory, DATA_NAME);
      handle.truncate(start.from);
      const state = hash?.state();
      this.writings.set(token, {
        taxid,
        handle,
        meta,
        start,
        release,
        offset: start.from,
        hashing: state === undefined ? undefined : this.hashingFrom(state),
        saved: Promise.resolve(state),
      });
      return token;
    } catch (error) {
      closeAndRelease([handle, meta], release);
      throw refusal(error);
    }
  }

  async appendCounts(token: string, bytes: Uint8Array<ArrayBuffer>): Promise<void> {
    const writing = this.writing(token);
    const before = writing.saved;
    try {
      writeAt(writing.handle, bytes, writing.offset);
      writing.handle.flush();
    } catch (error) {
      throw refusal(error);
    }
    writing.offset += bytes.length;
    const savedBytes = writing.offset;
    // The part goes to the SHA-256 once it is in the file (its buffer moves there); the next part is written while it is
    // hashed. A hashing that failed leaves the copy without a SHA-256.
    const state = writing.hashing?.update(bytes).catch(() => undefined);
    writing.saved = Promise.all([before, state]).then(([previous, next]) => {
      // The state of the bytes up to this part's end: not known once that of a part before it is not.
      const hashState = previous === undefined ? undefined : next;
      const copy = metaOf(writing.taxid, writing.start, savedBytes, false, this.now());
      writeMeta(writing.meta, hashState === undefined ? copy : { ...copy, hashState });
      return hashState;
    });
    // A refusal of the meta file is taken by the next call; until then it is not unhandled.
    writing.saved.catch(() => undefined);
    // At most two parts are with the SHA-256: this one, and the one before it, which this call waits for.
    try {
      await before;
    } catch (error) {
      throw refusal(error);
    }
  }

  async finishCounts(token: string): Promise<SavedCounts> {
    const writing = this.writing(token);
    try {
      if (writing.offset !== writing.start.size) throw new Error('the file is not whole');
      const state = await writing.saved;
      const copy = metaOf(writing.taxid, writing.start, writing.offset, true, this.now());
      // The SHA-256 of the whole file where the state of all its bytes is known.
      const hash = state === undefined ? undefined : hashOfSavedPart({ ...copy, hashState: state }, writing.offset);
      writeMeta(writing.meta, hash === undefined ? copy : { ...copy, sha256: hash.digest() });
    } catch (error) {
      throw refusal(error);
    }
    this.end(token, writing);
    const saved = await this.readCounts(writing.taxid);
    if (saved?.file === undefined) throw new Error('the saved file cannot be read');
    return saved;
  }

  async closeCounts(token: string): Promise<void> {
    const writing = this.writings.get(token);
    if (writing === undefined) return;
    // The parts written take their place in the meta file first: Continue goes on after them.
    await writing.saved.catch(() => undefined);
    if (this.writings.get(token) === writing) this.end(token, writing);
  }

  async deleteCounts(taxid: number, onHeld?: () => void): Promise<void> {
    // A queued or running run that reads the copy refuses the deletion (COUNTS_IN_USE); a writing (a download or a
    // save, here or in another tab) is waited for, as before, and its copy deleted after it.
    let release: () => void;
    try {
      release = await this.acquire(taxid, true);
    } catch (error) {
      if (failureName(error) !== COUNTS_BUSY) throw error;
      release = await this.acquire(taxid, false);
    }
    try {
      // The other tabs are told while this holds the lock, and wait for the removal's own lock (removeHeld).
      await removeHeld(this.locks, countsLockName(taxid), onHeld, () => removeEntry(this.root, String(taxid)));
    } finally {
      release();
    }
  }

  /**
   * Refuses a made copy that the storage has no room for, before anything is changed: the site's free bytes
   * (quota − usage, the browser's estimate) and the bytes of the copy it replaces must hold the new file. Where the
   * browser gives no estimate, the writing goes on and a full storage refuses it part by part, as before.
   */
  private async checkRoom(directory: FileSystemDirectoryHandle | undefined, size: number): Promise<void> {
    const estimate = await this.estimate?.().catch(() => undefined);
    if (estimate === undefined) return;
    let before = 0;
    if (directory !== undefined) {
      try {
        before = (await (await directory.getFileHandle(DATA_NAME)).getFile()).size;
      } catch (error) {
        ignoreNotFound(error);
      }
    }
    if (estimate.quota - estimate.usage + before < size) {
      throw new Error("The browser's storage has no room for these counts: nothing was changed.");
    }
  }

  private writing(token: string): Writing {
    const writing = this.writings.get(token);
    if (writing === undefined) throw new Error('the counts are no longer being saved');
    return writing;
  }

  /** The SHA-256 of a writing from `state`; none where it cannot start (a browser whose workers cannot start a worker). */
  private hashingFrom(state: string): PartHashing | undefined {
    try {
      return this.startHashing(state);
    } catch {
      return undefined;
    }
  }

  /** Ends the SHA-256, closes the file and the meta file, and lets the lock go. */
  private end(token: string, writing: Writing): void {
    this.writings.delete(token);
    writing.hashing?.close();
    closeAndRelease([writing.handle, writing.meta], writing.release);
  }

  /**
   * Takes the taxonomy ID's lock in exclusive mode and keeps it until the returned function is
   * called. With `ifAvailable`, rejects with COUNTS_IN_USE when a queued or running run holds
   * the lock in shared mode, or COUNTS_BUSY when another writer holds it exclusively.
   */
  private async acquire(taxid: number, ifAvailable = true): Promise<() => void> {
    const name = countsLockName(taxid);
    for (let attempt = 0; attempt < 2; attempt++) {
      const release = await new Promise<(() => void) | null>((resolve, reject) => {
        this.locks
          .request(name, { mode: 'exclusive', ifAvailable }, (lock) => {
            if (lock === null) {
              resolve(null);
              return Promise.resolve();
            }
            return new Promise<void>((held) => resolve(() => held()));
          })
          .catch(reject);
      });
      if (release !== null) return release;
      const snapshot = await this.locks.query?.().catch(() => undefined);
      const holders = (snapshot?.held ?? []).filter((entry) => entry.name === name);
      if (holders.some((entry) => entry.mode === 'shared')) {
        throw named(COUNTS_IN_USE, 'a run that reads the counts is queued or running');
      }
      if (holders.some((entry) => entry.mode === 'exclusive') || snapshot === undefined || attempt === 1) {
        break;
      }
    }
    throw named(COUNTS_BUSY, 'counts are being written');
  }
}

/**
 * The saved counts in this origin's OPFS (windowmasker/). Rejects when this browser has no usable OPFS. `kept` is the
 * session's verdict (saved-store.ts) and has no default here, so that a store opened without it is a type error: the
 * constructor's default (true) would let a look-up delete an interrupted made copy before the session's check.
 */
export async function opfsCountsStore(
  locks: SessionLocks,
  kept: Promise<boolean>,
  startHashing: StartHashing,
  estimate?: () => Promise<{ readonly usage: number; readonly quota: number } | undefined>,
): Promise<OpfsCountsStore> {
  const storage = (globalThis.navigator as Navigator | undefined)?.storage;
  if (typeof storage?.getDirectory !== 'function') throw new Error('this browser has no Origin Private File System');
  const root = await (await storage.getDirectory()).getDirectoryHandle(COUNTS_DIRECTORY, { create: true });
  return new OpfsCountsStore(root, locks, startHashing, undefined, undefined, estimate, kept);
}

function metaOf(taxid: number, start: CountsStart, savedBytes: number, complete: boolean, savedAt: number): CountsCopy {
  if (start.made !== undefined) {
    return { taxid, url: '', lastModified: '', size: start.size, savedBytes, complete, savedAt, made: start.made };
  }
  return { taxid, url: start.url, lastModified: start.lastModified, size: start.size, savedBytes, complete, savedAt };
}

/** Closes the handles, then lets the lock go, also when a close throws: its error comes once the rest are done. */
function closeAndRelease(handles: readonly (SyncAccessHandle | undefined)[], release: () => void): void {
  const [first, ...rest] = handles;
  try {
    first?.close();
  } finally {
    if (rest.length > 0) closeAndRelease(rest, release);
    else release();
  }
}

/** Replaces meta.json's content through the writing's handle (open from `beginCounts` to the end). */
function writeMeta(handle: SyncAccessHandle, copy: CountsCopy): void {
  handle.truncate(0);
  writeAt(handle, new TextEncoder().encode(JSON.stringify(copy)), 0);
  handle.flush();
}

const whole = (value: unknown): value is number => typeof value === 'number' && Number.isSafeInteger(value) && value >= 0;

function isMadeMeta(value: unknown): value is CountsMadeMeta {
  if (value === null || typeof value !== 'object') return false;
  const made = value as Partial<CountsMadeMeta>;
  return (
    whole(made.run) &&
    Array.isArray(made.argv) &&
    made.argv.every((word) => typeof word === 'string') &&
    Array.isArray(made.inputs) &&
    made.inputs.every(
      (input) =>
        input !== null &&
        typeof input === 'object' &&
        typeof (input as { name?: unknown }).name === 'string' &&
        whole((input as { size?: unknown }).size),
    ) &&
    typeof made.engineBuild === 'string' &&
    whole(made.madeAt)
  );
}

async function readCopy(directory: FileSystemDirectoryHandle, taxid: number): Promise<CountsCopy | undefined> {
  const text = await readText(directory, META_NAME);
  if (text === undefined) return undefined;
  try {
    const copy = JSON.parse(text) as CountsCopy;
    if (
      copy.taxid !== taxid ||
      typeof copy.url !== 'string' ||
      typeof copy.lastModified !== 'string' ||
      !whole(copy.size) ||
      !whole(copy.savedBytes) ||
      copy.savedBytes > copy.size ||
      typeof copy.complete !== 'boolean' ||
      (copy.complete && copy.savedBytes !== copy.size)
    ) {
      return undefined;
    }
    if ('made' in copy && copy.made !== undefined) {
      if (!isMadeMeta(copy.made) || copy.url !== '' || copy.lastModified !== '') return undefined;
    }
    // A digest that is not one is not known.
    const { sha256, hashState, ...rest } = copy;
    return {
      ...rest,
      ...(copy.complete && typeof sha256 === 'string' && /^[0-9a-f]{64}$/.test(sha256) ? { sha256 } : {}),
      ...(!copy.complete && typeof hashState === 'string' ? { hashState } : {}),
    };
  } catch {
    return undefined;
  }
}

function named(name: string, message: string): Error {
  const error = new Error(message);
  error.name = name;
  return error;
}

/** A full storage in the words of the line ("Not kept: ..."); any other error as it is. */
function refusal(error: unknown): unknown {
  return isStorageFull(error) ? new StorageFullError('The browser refused to keep the counts: its storage is full.') : error;
}
