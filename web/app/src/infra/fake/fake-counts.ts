// WindowMasker counts doubles for the tests (ports/counts.ts): a store that keeps the files in
// memory (or keeps nothing, as a browser without OPFS does) with the real store's rules (one
// writing at a time, a continued part must be the saved one), a downloader that answers from a
// table by taxonomy ID and keeps the requests, and the deletions between tabs (which wait for the
// Deletes that the store holds, as the Web Lock of a copy).
import { COUNTS_FILE, countsEntryOf, hashOfSavedPart } from '../../domain/counts';
import { Sha256 } from '../../domain/sha256';
import type {
  CountsChangeMessage,
  CountsChanges,
  CountsCopy,
  CountsDownloader,
  CountsRequest,
  CountsResult,
  CountsStart,
  CountsStore,
  SavedCounts,
  SavedCountsEntry,
  SavedCountsOrigin,
} from '../../ports/counts';
import { COUNTS_BUSY, COUNTS_CHANGED, COUNTS_EXISTS, COUNTS_IN_USE } from '../../ports/counts';
import type { DownloadProgress } from '../../ports/example';
import { HeldDeletes } from './fake-examples';

interface Entry {
  copy: CountsCopy;
  bytes: Uint8Array<ArrayBuffer>;
}

function named(name: string, message: string): Error {
  const error = new Error(message);
  error.name = name;
  return error;
}

export class MemoryCountsStore implements CountsStore {
  readonly entries = new Map<number, Entry>();
  /** The SHA-256 of a writing, as the browser's store takes it: undefined where the saved part has no state for its bytes. */
  private readonly writings = new Map<string, { readonly taxid: number; readonly start: CountsStart; readonly hash: Sha256 | undefined }>();
  private tokens = 0;
  /** The error that the next appends reject with (a full storage). */
  appendError: Error | undefined;
  /** The taxonomy IDs whose copy a queued or running search reads (the real store sees their shared lock). */
  readonly inUse = new Set<number>();

  /** `persistent: false` keeps nothing, as a browser without OPFS or Web Locks. */
  constructor(private readonly options: { readonly persistent: boolean; readonly now?: () => number } = { persistent: true }) {}

  async readCounts(taxid: number): Promise<SavedCounts | undefined> {
    const entry = this.entries.get(taxid);
    if (entry === undefined) return undefined;
    if (entry.copy.made !== undefined && !entry.copy.complete) {
      if (this.isLocked(taxid)) return undefined;
      this.entries.delete(taxid);
      return undefined;
    }
    const origin: SavedCountsOrigin = entry.copy.made === undefined ? 'downloaded' : 'made';
    return entry.copy.complete ? { copy: entry.copy, origin, file: new File([entry.bytes], COUNTS_FILE) } : { copy: entry.copy, origin };
  }

  async listCounts(): Promise<readonly SavedCountsEntry[]> {
    const taxids = [...this.entries.keys()].sort((a, b) => a - b);
    const list: SavedCountsEntry[] = [];
    for (const taxid of taxids) {
      const saved = await this.readCounts(taxid);
      if (saved?.file === undefined) continue;
      list.push(countsEntryOf(saved.copy));
    }
    return list;
  }

  async beginCounts(taxid: number, start: CountsStart, token = `w${++this.tokens}`): Promise<string | undefined> {
    if (!this.options.persistent) return undefined;
    if (this.inUse.has(taxid)) throw named(COUNTS_IN_USE, 'in use');
    if (this.isLocked(taxid)) throw named(COUNTS_BUSY, 'busy');
    const entry = this.entries.get(taxid);
    let hash: Sha256 | undefined = new Sha256();
    if (start.made !== undefined) {
      if (start.from !== 0) throw named(COUNTS_CHANGED, 'changed');
      if (start.replace === false) {
        const copy = entry?.copy;
        if (copy !== undefined && (copy.complete || (copy.made === undefined && copy.savedBytes > 0))) {
          throw named(COUNTS_EXISTS, 'exists');
        }
      }
      this.entries.set(taxid, { copy: this.copyOf(taxid, start, 0, false), bytes: new Uint8Array(0) });
    } else if (start.from > 0) {
      const copy = entry?.copy;
      if (
        copy === undefined ||
        copy.complete ||
        copy.made !== undefined ||
        copy.url !== start.url ||
        copy.lastModified !== start.lastModified ||
        copy.size !== start.size ||
        copy.savedBytes < start.from
      ) {
        throw named(COUNTS_CHANGED, 'changed');
      }
      // A copy is continued at its byte or before it (its last byte again, when all came but it was not finished).
      hash = hashOfSavedPart(copy, start.from);
      this.entries.set(taxid, { copy: { ...copy, savedBytes: start.from }, bytes: entry!.bytes.slice(0, start.from) });
    } else {
      this.entries.set(taxid, { copy: this.copyOf(taxid, start, 0, false), bytes: new Uint8Array(0) });
    }
    this.writings.set(token, { taxid, start, hash });
    return token;
  }

  async appendCounts(token: string, bytes: Uint8Array<ArrayBuffer>): Promise<void> {
    if (this.appendError !== undefined) throw this.appendError;
    const writing = this.writings.get(token)!;
    const entry = this.entries.get(writing.taxid)!;
    const next = new Uint8Array(entry.bytes.length + bytes.length);
    next.set(entry.bytes);
    next.set(bytes, entry.bytes.length);
    const copy = this.copyOf(writing.taxid, writing.start, next.length, false);
    const hash = writing.hash === undefined ? {} : { hashState: writing.hash.update(bytes).state() };
    this.entries.set(writing.taxid, { copy: { ...copy, ...hash }, bytes: next });
  }

  async finishCounts(token: string): Promise<SavedCounts> {
    const writing = this.writings.get(token)!;
    this.writings.delete(token);
    const entry = this.entries.get(writing.taxid)!;
    if (entry.bytes.length !== writing.start.size) throw new Error('the file is not whole');
    const copy = this.copyOf(writing.taxid, writing.start, entry.bytes.length, true);
    const hash = writing.hash === undefined ? {} : { sha256: writing.hash.digest() };
    this.entries.set(writing.taxid, { copy: { ...copy, ...hash }, bytes: entry.bytes });
    return (await this.readCounts(writing.taxid))!;
  }

  async closeCounts(token: string): Promise<void> {
    this.writings.delete(token);
  }

  /** The Deletes that hold a copy; `deletes.gate` holds them before they remove it. */
  readonly deletes = new HeldDeletes<number>();

  async deleteCounts(taxid: number, onHeld?: () => void): Promise<void> {
    if (this.inUse.has(taxid)) throw named(COUNTS_IN_USE, 'in use');
    // A store that keeps nothing holds no lock: it never tells that it holds the copy.
    if (!this.options.persistent) this.entries.delete(taxid);
    else await this.deletes.run(taxid, onHeld, () => this.entries.delete(taxid));
  }

  private isLocked(taxid: number): boolean {
    return [...this.writings.values()].some((writing) => writing.taxid === taxid);
  }

  private copyOf(taxid: number, start: CountsStart, savedBytes: number, complete: boolean): CountsCopy {
    const savedAt = this.options.now?.() ?? 0;
    if (start.made !== undefined) {
      return { taxid, url: '', lastModified: '', size: start.size, savedBytes, complete, savedAt, made: start.made };
    }
    return { taxid, url: start.url, lastModified: start.lastModified, size: start.size, savedBytes, complete, savedAt };
  }
}

/** The file that a table answers with, and what it sends as Last-Modified. */
export interface FakeCountsFile {
  readonly bytes: Uint8Array<ArrayBuffer>;
  readonly lastModified: string;
}

/**
 * A downloader that serves the files of a table by taxonomy ID, as the site does: the whole file,
 * or the rest of it for a `resume`. `cutAfter` ends the next download early (a cut connection):
 * the bytes that came are kept, as the browser's downloader keeps them.
 */
export class FakeCountsDownloader implements CountsDownloader {
  readonly requests: CountsRequest[] = [];
  /** The result that the next download answers with, instead of the file. */
  next: CountsResult | undefined;
  /** Ends the next download after this many bytes of its body (a cut connection). */
  cutAfter: number | undefined;

  constructor(
    private readonly store: CountsStore,
    private readonly files: Readonly<Record<number, FakeCountsFile>> = {},
  ) {}

  async download(request: CountsRequest, onProgress: (progress: DownloadProgress) => void, signal: AbortSignal): Promise<CountsResult> {
    signal.throwIfAborted();
    this.requests.push(request);
    if (this.next !== undefined) {
      const result = this.next;
      this.next = undefined;
      return result;
    }
    const file = this.files[request.taxid];
    if (file === undefined) return { ok: false, reason: 'refused', status: 404 };
    const resumed = request.resume !== undefined && request.resume.lastModified === file.lastModified;
    const from = resumed ? request.resume!.savedBytes : 0;
    const start = { url: request.url, lastModified: file.lastModified, size: file.bytes.length, from };
    const cutAfter = this.cutAfter;
    this.cutAfter = undefined;
    const end = cutAfter === undefined ? file.bytes.length : Math.min(file.bytes.length, from + cutAfter);
    const cut: CountsResult = { ok: false, reason: 'unreachable', detail: 'the connection ended early' };
    const token = await this.store.beginCounts(request.taxid, start);
    onProgress({ bytes: from, total: file.bytes.length });
    if (token === undefined) {
      // Nothing is kept: a cut leaves nothing to continue.
      if (end < file.bytes.length) return cut;
      onProgress({ bytes: file.bytes.length, total: file.bytes.length });
      const copy: CountsCopy = {
        taxid: request.taxid,
        url: request.url,
        lastModified: file.lastModified,
        size: file.bytes.length,
        savedBytes: file.bytes.length,
        complete: true,
        savedAt: 0,
        // A copy held in this tab: its SHA-256 is taken in the tab, as the browser's downloader does.
        sha256: new Sha256().update(file.bytes).digest(),
      };
      return { ok: true, copy, file: new File([file.bytes], 'wmasker.obinary'), kept: false };
    }
    await this.store.appendCounts(token, file.bytes.slice(from, end));
    onProgress({ bytes: end, total: file.bytes.length });
    if (end < file.bytes.length) {
      await this.store.closeCounts(token);
      return cut;
    }
    const saved = await this.store.finishCounts(token);
    return { ok: true, copy: saved.copy, file: saved.file!, kept: true };
  }
}

export class FakeCountsChangeChannel {
  private readonly listeners = new Set<{ readonly tab: number; readonly listener: (message: CountsChangeMessage) => void }>();
  private tabs = 0;

  /** `deletes`: those of the store that the tabs share, which `settled` waits for; without it, `settled` resolves at once. */
  constructor(private readonly deletes?: Pick<HeldDeletes<number>, 'released'>) {}

  tab(): CountsChanges {
    const tab = ++this.tabs;
    const post = (message: CountsChangeMessage) => {
      for (const entry of this.listeners) if (entry.tab !== tab) entry.listener(message);
    };
    return {
      announce: (taxid) => post({ kind: 'changed', taxid }),
      deleting: (taxid) => post({ kind: 'deleting', taxid }),
      settled: async (taxid) => {
        await this.deletes?.released(taxid);
      },
      subscribe: (listener) => {
        const entry = { tab, listener };
        this.listeners.add(entry);
        return () => this.listeners.delete(entry);
      },
    };
  }
}
