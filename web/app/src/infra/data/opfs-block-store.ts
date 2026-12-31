// OPFS implementation of the BlockStore contract (plan §5.6, design §7.1). It writes with
// synchronous access handles, which exist only in dedicated workers, so it runs only in
// the Data worker. Blocks of one working session live under tmp/<session-token>/; their
// names are internal tokens, never input names.
import { failureName } from 'losat/domain';
import {
  asStorageFull,
  checkRange,
  isStorageFull,
  isStorageRemoved,
  mayBeStorageRemoved,
  pathNames,
  RESULTS_REMOVED_MESSAGE,
  StorageFullError,
  StorageRemovedError,
  type BlockRange,
  type BlockStore,
  type BlockWriter,
} from './block-store';
import { StorageRefusedError, StorageUnsupportedError, TMP_DIRECTORY, type OpfsAccess, type SessionSpace } from './session';

/** The part of FileSystemSyncAccessHandle that the store uses (worker-only API). */
interface SyncAccessHandle {
  write(buffer: BufferSource, options?: { at?: number }): number;
  truncate(size: number): void;
  close(): void;
}

type SyncFileHandle = FileSystemFileHandle & { createSyncAccessHandle?: () => Promise<SyncAccessHandle> };

interface OpfsBlock {
  readonly file: FileSystemFileHandle;
  readonly directory: FileSystemDirectoryHandle;
  readonly name: string;
  handle: SyncAccessHandle | undefined;
  length: number;
  state: 'open' | 'sealed' | 'full';
}

export class OpfsBlockStore implements BlockStore {
  readonly backend = 'opfs';
  private readonly blocks = new Map<string, OpfsBlock>();
  private readonly removals = new Map<string, Promise<void>>();
  private used = 0;

  /**
   * `session` is for the browser removing the directory under the store (the site's data was
   * cleared): `removed` says whether the directory is gone, and `reopen` makes it again, so that a
   * new block goes into a new directory instead of failing. Blocks that were in the removed
   * directory stay lost. Without it, an error is the error.
   */
  constructor(
    private root: FileSystemDirectoryHandle,
    private readonly session?: {
      removed(): Promise<boolean>;
      reopen(): Promise<FileSystemDirectoryHandle>;
    },
  ) {}

  async create(path: string): Promise<BlockWriter> {
    const names = pathNames(path);
    const name = names[names.length - 1]!;
    if (this.blocks.has(path)) throw new Error(`block ${path} already exists`);
    const open = async () => {
      const directory = await this.directory(names.slice(0, -1), true);
      if (await hasEntry(directory, name)) throw new Error(`block ${path} already exists`);
      const file = await directory.getFileHandle(name, { create: true });
      try {
        return { directory, file, handle: await openSyncAccessHandle(file) };
      } catch (error) {
        // The file is this call's own (it did not exist): an empty one would make a retry see a block.
        await removeEntry(directory, name, false).catch(() => undefined);
        throw error;
      }
    };
    let opened: Awaited<ReturnType<typeof open>>;
    try {
      try {
        opened = await open();
      } catch (error) {
        // Only a directory that is not there any more is made again; any other error is the error.
        if (this.session === undefined || !mayBeStorageRemoved(error) || !(await this.session.removed().catch(() => false))) {
          throw error;
        }
        try {
          this.root = await this.session.reopen();
        } catch (reopenError) {
          throw isStorageFull(reopenError) ? asStorageFull(reopenError) : new StorageRemovedError(undefined, reopenError);
        }
        try {
          opened = await open();
        } catch (again) {
          if (isStorageFull(again)) throw asStorageFull(again);
          throw mayBeStorageRemoved(again) ? new StorageRemovedError(undefined, again) : again;
        }
      }
    } catch (error) {
      throw isStorageFull(error) ? asStorageFull(error) : error;
    }
    const { directory, file, handle } = opened;
    if (this.blocks.has(path)) {
      handle.close();
      throw new Error(`block ${path} already exists`);
    }
    const block: OpfsBlock = { file, directory, name, handle, length: 0, state: 'open' };
    this.blocks.set(path, block);
    const live = () => this.blocks.get(path) === block;
    const openHandle = (): SyncAccessHandle => {
      if (!live() || block.state !== 'open' || block.handle === undefined) {
        throw new Error(`block ${path} is not open`);
      }
      return block.handle;
    };
    const writeAt = (offset: number, bytes: Uint8Array) => {
      const h = openHandle();
      if (!Number.isSafeInteger(offset) || offset < 0) {
        throw new RangeError(`invalid write offset ${offset} of block ${path}`);
      }
      if (bytes.length === 0) return;
      let written: number;
      try {
        written = h.write(bytes as BufferSource, { at: offset });
      } catch (error) {
        if (!isStorageFull(error)) throw error;
        block.state = 'full';
        throw asStorageFull(error);
      }
      const nextLength = Math.max(block.length, offset + written);
      this.used += nextLength - block.length;
      block.length = nextLength;
      if (written !== bytes.length) {
        block.state = 'full';
        throw new StorageFullError();
      }
    };
    const truncate = (length: number) => {
      const h = openHandle();
      if (!Number.isSafeInteger(length) || length < 0) {
        throw new RangeError(`invalid truncate length ${length} of block ${path}`);
      }
      try {
        h.truncate(length);
      } catch (error) {
        if (!isStorageFull(error)) throw error;
        block.state = 'full';
        throw asStorageFull(error);
      }
      this.used += length - block.length;
      block.length = length;
    };
    // BlockWriter's contract: a quota error or a short write leaves the block as it was before the call, and open (the
    // file truncated back); only where the truncate fails too is the block 'full', as after a failed writeAt.
    const append = (bytes: Uint8Array) => {
      const h = openHandle();
      if (bytes.length === 0) return;
      const start = block.length;
      const undo = (written: number, full: StorageFullError): StorageFullError => {
        try {
          h.truncate(start);
        } catch {
          // The file keeps what was written (as far as this store can tell): the block can only be discarded.
          this.used += written;
          block.length = start + written;
          block.state = 'full';
        }
        return full;
      };
      let written: number;
      try {
        written = h.write(bytes as BufferSource, { at: start });
      } catch (error) {
        if (!isStorageFull(error)) throw error;
        throw undo(0, asStorageFull(error));
      }
      if (written !== bytes.length) throw undo(written, new StorageFullError());
      this.used += written;
      block.length = start + written;
    };
    return {
      append,
      writeAt,
      truncate,
      clear: () => truncate(0),
      seal: async () => {
        if (live() && block.state === 'full') throw new StorageFullError();
        const h = openHandle();
        // Closed without flush(), which is the disk's fsync: a block lives only as long as its session, whose data the next
        // tab removes once this one has ended (session.ts), so nothing reads it back after a crash, and the closed file
        // gives what was written. On a busy disk an fsync took up to 3.6 s, and a run's blocks (five, six with a custom
        // -outfmt) kept it on "finalizing" for 5 s and more (Chromium, storage.spec.ts; line WUX's dwfix notes, 2026-12-06).
        h.close();
        block.handle = undefined;
        block.state = 'sealed';
        return block.length;
      },
      discard: async () => {
        if (!live()) return;
        this.forget(path, block);
        await removeEntry(block.directory, block.name, false);
      },
    };
  }

  async read(path: string, offset: number, length: number): Promise<Uint8Array> {
    const block = this.sealed(path);
    checkRange(path, offset, length, block.length);
    try {
      const file = await block.file.getFile();
      return new Uint8Array(await file.slice(offset, offset + length).arrayBuffer());
    } catch (error) {
      throw isStorageRemoved(error) ? new StorageRemovedError(RESULTS_REMOVED_MESSAGE) : error;
    }
  }

  async readFile(path: string, name: string, type = 'application/octet-stream', range?: BlockRange): Promise<File> {
    const block = this.sealed(path);
    if (range !== undefined) checkRange(path, range.offset, range.length, block.length);
    try {
      const file = await block.file.getFile();
      return new File([range === undefined ? file : file.slice(range.offset, range.offset + range.length)], name, { type, lastModified: file.lastModified });
    } catch (error) {
      throw isStorageRemoved(error) ? new StorageRemovedError(RESULTS_REMOVED_MESSAGE) : error;
    }
  }

  async size(path: string): Promise<number> {
    return this.sealed(path).length;
  }

  async removeAll(prefix: string): Promise<void> {
    const names = pathNames(prefix);
    for (const [path, block] of [...this.blocks]) {
      if (path.startsWith(`${prefix}/`)) this.forget(path, block);
    }
    // Removals of one directory run one after another, never at the same time.
    const removal = (this.removals.get(prefix) ?? Promise.resolve()).then(async () => {
      let parent: FileSystemDirectoryHandle;
      try {
        parent = await this.directory(names.slice(0, -1), false);
      } catch (error) {
        ignoreNotFound(error);
        return;
      }
      await removeEntry(parent, names[names.length - 1]!, true);
    });
    const settled = removal.catch(() => undefined);
    this.removals.set(prefix, settled);
    try {
      await removal;
    } finally {
      if (this.removals.get(prefix) === settled) this.removals.delete(prefix);
    }
  }

  usage(): number {
    return this.used;
  }

  private sealed(path: string): OpfsBlock {
    const block = this.blocks.get(path);
    if (block === undefined) throw new Error(`block ${path} does not exist`);
    if (block.state !== 'sealed') throw new Error(`block ${path} is not sealed`);
    return block;
  }

  private forget(path: string, block: OpfsBlock): void {
    this.blocks.delete(path);
    this.used -= block.length;
    try {
      block.handle?.close();
    } catch {
      // Already closed.
    }
    block.handle = undefined;
  }

  private async directory(names: readonly string[], create: boolean): Promise<FileSystemDirectoryHandle> {
    let directory = this.root;
    for (const name of names) directory = await directory.getDirectoryHandle(name, { create });
    return directory;
  }
}

/** OPFS for the working sessions (session.ts): tmp/ and the directory of each session. */
export const opfsAccess: OpfsAccess = {
  async space() {
    return opfsSessionSpace(await (await firstRoot(opfsStorage())).getDirectoryHandle(TMP_DIRECTORY, { create: true }));
  },
  /**
   * Opens tmp/<token>/, checked by writing, sealing, reading and removing a small block.
   * Call it only while the session's lock is held. Rejects, after removing what it
   * created, when this browser cannot use OPFS here.
   */
  async open(token) {
    const tmp = await tmpDirectory();
    const store = new OpfsBlockStore(await tmp.getDirectoryHandle(token, { create: true }), {
      removed: () => sessionRemoved(token),
      reopen: async () => (await tmpDirectory()).getDirectoryHandle(token, { create: true }),
    });
    try {
      await probe(store);
    } catch (error) {
      await tmp.removeEntry(token, { recursive: true }).catch(() => undefined);
      throw error;
    }
    return store;
  },
};

function opfsStorage(): StorageManager {
  const storage = (globalThis.navigator as Navigator | undefined)?.storage;
  if (typeof storage?.getDirectory !== 'function') {
    throw new StorageUnsupportedError('this browser has no Origin Private File System');
  }
  return storage;
}

/**
 * The root of the site's storage when a session starts (`space()`), the first thing that asks for
 * it. Only SecurityError is the browser's refusal, StorageRefusedError (session.ts): Firefox's
 * private windows, a site whose data is blocked. An UnknownError is tried once more, as a passing
 * fault would not come again; when it does, it stays the browser's error, as does anything else (a
 * full storage among them). WebKit answers the same UnknownError for its ephemeral sessions (as
 * Safari's private windows) and for a storage that fails in a normal window, and Firefox for the
 * latter, so it is no refusal (review storage-r2 of line WQA's sweep, D5, M1, 2026-11-19).
 */
async function firstRoot(storage: StorageManager): Promise<FileSystemDirectoryHandle> {
  for (let attempt = 1; ; attempt++) {
    try {
      return await storage.getDirectory();
    } catch (error) {
      const name = failureName(error);
      if (name === 'UnknownError' && attempt < 2) continue;
      throw name === 'SecurityError' ? new StorageRefusedError(error) : error;
    }
  }
}

/** tmp/ once the session has the storage (`open()` and its `reopen`): a failure there is the browser's error. */
async function tmpDirectory(): Promise<FileSystemDirectoryHandle> {
  return (await opfsStorage().getDirectory()).getDirectoryHandle(TMP_DIRECTORY, { create: true });
}

/** Whether tmp/<token>/ is not there (a lookup that does not make it). */
async function sessionRemoved(token: string): Promise<boolean> {
  try {
    const root = await (globalThis.navigator as Navigator).storage.getDirectory();
    await (await root.getDirectoryHandle(TMP_DIRECTORY)).getDirectoryHandle(token);
    return false;
  } catch (error) {
    if (failureName(error) === 'NotFoundError') return true;
    throw error;
  }
}

/** The session directories under tmp/ (session.ts). */
function opfsSessionSpace(tmp: FileSystemDirectoryHandle): SessionSpace {
  return {
    async list() {
      const names: string[] = [];
      const entries = (tmp as unknown as { entries(): AsyncIterable<[string, FileSystemHandle]> }).entries();
      for await (const [name, handle] of entries) {
        if (handle.kind === 'directory') names.push(name);
      }
      return names;
    },
    async remove(token) {
      await tmp.removeEntry(token, { recursive: true });
    },
  };
}

async function probe(store: OpfsBlockStore): Promise<void> {
  const bytes = new Uint8Array([0x4c, 0x4f, 0x53, 0x41, 0x54]);
  const writer = await store.create('probe/check');
  writer.append(bytes);
  await writer.seal();
  const back = await store.read('probe/check', 0, bytes.length);
  if (back.some((byte, i) => byte !== bytes[i])) throw new Error('OPFS returned other bytes than were written');
  await store.removeAll('probe');
}

async function openSyncAccessHandle(file: FileSystemFileHandle): Promise<SyncAccessHandle> {
  const open = (file as SyncFileHandle).createSyncAccessHandle;
  if (typeof open !== 'function') {
    throw new StorageUnsupportedError('this browser cannot write OPFS files from a worker (no createSyncAccessHandle)');
  }
  return open.call(file);
}

async function hasEntry(directory: FileSystemDirectoryHandle, name: string): Promise<boolean> {
  try {
    await directory.getFileHandle(name);
    return true;
  } catch (error) {
    if (failureName(error) === 'TypeMismatchError') return true;
    ignoreNotFound(error);
    return false;
  }
}

/**
 * Removes an entry. A synchronous access handle releases its file shortly after `close`
 * returns, so a removal right after a close can see the file still in use; it is tried
 * again for up to a second.
 */
async function removeEntry(directory: FileSystemDirectoryHandle, name: string, recursive: boolean): Promise<void> {
  for (let attempt = 0; ; attempt++) {
    try {
      await directory.removeEntry(name, { recursive });
      return;
    } catch (error) {
      const busy = failureName(error) === 'NoModificationAllowedError';
      if (!busy || attempt >= 40) {
        ignoreNotFound(error);
        return;
      }
      await new Promise((resolve) => setTimeout(resolve, 25));
    }
  }
}

function ignoreNotFound(error: unknown): void {
  if (failureName(error) !== 'NotFoundError') throw error;
}
