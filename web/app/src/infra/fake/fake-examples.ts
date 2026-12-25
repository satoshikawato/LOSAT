// Example set doubles for the tests (ports/example.ts): a downloader that answers from a table
// of texts by URL, keeps the requests and can hold its answers until `release`, a store that
// keeps saved copies in memory (or keeps nothing, as a browser without OPFS does), and the
// deletions between tabs (each `tab()` hears the others, as a BroadcastChannel, and waits for the
// Deletes that the store holds, as the Web Lock of a copy), and a file saver whose folder picker
// picks a named folder (or is closed) and whose downloads are kept.
import type { DownloadId } from '../../domain/examples';
import type { FileSaver } from '../../ports/download';
import type {
  DownloadProgress,
  DownloadRequest,
  DownloadResult,
  ExampleCopy,
  ExampleDeletionMessage,
  ExampleDeletions,
  ExampleStore,
  FileDownloader,
  SavedExample,
} from '../../ports/example';

export class FakeFileDownloader implements FileDownloader {
  readonly requests: DownloadRequest[] = [];
  private held: Array<() => void> | undefined;

  constructor(private readonly files: Readonly<Record<string, string | DownloadResult>> = {}) {}

  /** Holds the answers from now on, until `release`; progress is reported before the hold. */
  hold(): void {
    this.held ??= [];
  }

  release(): void {
    const held = this.held ?? [];
    this.held = undefined;
    for (const resume of held) resume();
  }

  async download(
    request: DownloadRequest,
    onProgress: (progress: DownloadProgress) => void,
    signal: AbortSignal,
  ): Promise<DownloadResult> {
    this.requests.push(request);
    const file = this.files[request.url];
    if (typeof file === 'string') onProgress({ bytes: Math.floor(file.length / 2), total: file.length });
    const held = this.held;
    await (held === undefined
      ? Promise.resolve()
      : new Promise<void>((resolve) => {
          held.push(resolve);
          signal.addEventListener('abort', () => resolve(), { once: true });
        }));
    signal.throwIfAborted();
    if (file === undefined) return { ok: false, reason: 'refused', status: 404 };
    if (typeof file !== 'string') return file;
    if (file.length > request.maxBytes) return { ok: false, reason: 'too-large' };
    return { ok: true, data: new Blob([file], { type: 'text/plain' }), downloadedBytes: file.length, version: '2026-10-27' };
  }
}

export class MemoryExampleStore implements ExampleStore {
  readonly copies = new Map<DownloadId, SavedExample>();
  /** The error that the next saves reject with (a full storage). */
  saveError: Error | undefined;

  /** `persistent: false` keeps nothing, as a browser without OPFS or Web Locks. */
  constructor(private readonly options: { readonly persistent: boolean; readonly now?: () => number } = { persistent: true }) {}

  async readExample(id: DownloadId, url: string): Promise<SavedExample | undefined> {
    const saved = this.copies.get(id);
    return saved?.copy.url === url ? saved : undefined;
  }

  async saveExample(copy: Omit<ExampleCopy, 'bytes' | 'savedAt'>, data: Blob): Promise<SavedExample | undefined> {
    if (!this.options.persistent) return undefined;
    if (this.saveError !== undefined) throw this.saveError;
    const existing = await this.readExample(copy.id, copy.url);
    if (existing !== undefined) return existing;
    const saved: SavedExample = {
      copy: { ...copy, bytes: data.size, savedAt: this.options.now?.() ?? 0 },
      file: new File([data], 'data', { type: 'text/plain' }),
    };
    this.copies.set(copy.id, saved);
    return saved;
  }

  /** The Deletes that hold a copy; `deletes.gate` holds them before they remove it. */
  readonly deletes = new HeldDeletes<DownloadId>();

  async deleteExample(id: DownloadId, onHeld?: () => void): Promise<void> {
    // A store that keeps nothing holds no lock: it never tells that it holds the copy.
    if (!this.options.persistent) this.copies.delete(id);
    else await this.deletes.run(id, onHeld, () => this.copies.delete(id));
  }
}

/**
 * The Deletes that hold a stored copy, as the copy's lock and the removal's lock do (infra/data/opfs-files.ts removeHeld):
 * one at a time for a key, each calls `onHeld` once it holds the copy, and `released` (the other tabs' wait) resolves once
 * none holds it.
 */
export class HeldDeletes<K> {
  /** While set, a Delete that holds the copy waits for it before it removes the copy (a slow removal). */
  gate: Promise<void> | undefined;
  private readonly held = new Map<K, Promise<void>>();

  async run(key: K, onHeld: (() => void) | undefined, remove: () => void): Promise<void> {
    // The check and the hold come without an await between, so two Deletes of a key started together hold in turn
    // (review 1 L4 of #2197: `await this.released(key)` let both pass the check before either held).
    while (this.held.has(key)) await this.held.get(key);
    let end = () => {};
    this.held.set(key, new Promise<void>((resolve) => (end = resolve)));
    try {
      onHeld?.();
      await this.gate;
      remove();
    } finally {
      this.held.delete(key);
      end();
    }
  }

  async released(key: K): Promise<void> {
    while (this.held.has(key)) await this.held.get(key);
  }
}

export class FakeDeletionChannel {
  private readonly listeners = new Set<{ readonly tab: number; readonly listener: (message: ExampleDeletionMessage) => void }>();
  private tabs = 0;

  /** `deletes`: those of the store that the tabs share, which `settled` waits for; without it, `settled` resolves at once. */
  constructor(private readonly deletes?: Pick<HeldDeletes<DownloadId>, 'released'>) {}

  tab(): ExampleDeletions {
    const tab = ++this.tabs;
    const post = (message: ExampleDeletionMessage) => {
      for (const entry of this.listeners) if (entry.tab !== tab) entry.listener(message);
    };
    return {
      announce: (id) => post({ kind: 'deleted', id }),
      deleting: (id) => post({ kind: 'deleting', id }),
      settled: async (id) => {
        await this.deletes?.released(id);
      },
      subscribe: (listener) => {
        const entry = { tab, listener };
        this.listeners.add(entry);
        return () => this.listeners.delete(entry);
      },
    };
  }
}

export class FakeFileSaver implements FileSaver {
  readonly written: Array<{ readonly folder: string; readonly fileName: string; readonly text: string }> = [];
  readonly downloads: Array<{ readonly fileName: string; readonly file: Blob }> = [];

  /** `folder` is the folder that the picker picks; undefined closes the picker. */
  constructor(
    readonly folders: boolean,
    public folder: string | undefined = 'Examples',
  ) {}

  async saveToFolder(fileName: string, file: () => Promise<Blob>): Promise<string | undefined> {
    const folder = this.folder;
    if (folder === undefined) return undefined;
    this.written.push({ folder, fileName, text: await (await file()).text() });
    return folder;
  }

  download(fileName: string, file: Blob): void {
    this.downloads.push({ fileName, file });
  }
}
