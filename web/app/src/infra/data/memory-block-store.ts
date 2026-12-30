// Memory implementation of the BlockStore contract, used when OPFS is not available
// (plan §5.6). It replaces the S01 MemoryDataGateway.
import { checkRange, pathNames, STORAGE_FULL_MESSAGE, StorageFullError, type BlockRange, type BlockStore, type BlockWriter } from './block-store';

interface MemoryBlock {
  readonly chunks: Uint8Array[];
  length: number;
  state: 'open' | 'sealed' | 'full';
}

export interface MemoryBlockStoreOptions {
  /** Memory budget in bytes; unlimited by default (the application sets MEMORY_RESULTS_CAPACITY_BYTES of ports/data.ts). */
  readonly capacityBytes?: number;
  /** The message of the StorageFullError beyond the budget. */
  readonly fullMessage?: string;
}

export class MemoryBlockStore implements BlockStore {
  readonly backend = 'memory';
  private readonly blocks = new Map<string, MemoryBlock>();
  private used = 0;
  private capacity: number;
  private readonly fullMessage: string;

  constructor(options: MemoryBlockStoreOptions = {}) {
    this.capacity = options.capacityBytes ?? Number.POSITIVE_INFINITY;
    this.fullMessage = options.fullMessage ?? STORAGE_FULL_MESSAGE;
  }

  /** The memory budget in bytes. */
  capacityBytes(): number {
    return this.capacity;
  }

  /** Changes the memory budget; appends beyond it fail with StorageFullError. */
  setCapacity(bytes: number): void {
    this.capacity = bytes;
  }

  async create(path: string): Promise<BlockWriter> {
    pathNames(path);
    if (this.blocks.has(path)) throw new Error(`block ${path} already exists`);
    const block: MemoryBlock = { chunks: [], length: 0, state: 'open' };
    this.blocks.set(path, block);
    const live = () => this.blocks.get(path) === block;
    const ensureOpen = () => {
      if (!live() || block.state !== 'open') throw new Error(`block ${path} is not open`);
    };
    // `full`: whether a write beyond the budget leaves the block 'full' (writeAt, truncate) or as it was, and open
    // (append: BlockWriter's contract).
    const ensureCapacity = (delta: number, full: boolean) => {
      if (this.used + delta > this.capacity) {
        if (full) block.state = 'full';
        throw new StorageFullError(this.fullMessage);
      }
    };
    const append = (bytes: Uint8Array) => {
      ensureOpen();
      ensureCapacity(bytes.length, false);
      if (bytes.length === 0) return;
      block.chunks.push(bytes.slice());
      block.length += bytes.length;
      this.used += bytes.length;
    };
    const writeAt = (offset: number, bytes: Uint8Array) => {
      ensureOpen();
      if (!Number.isSafeInteger(offset) || offset < 0) {
        throw new RangeError(`invalid write offset ${offset} of block ${path}`);
      }
      if (bytes.length === 0) return;
      const end = offset + bytes.length;
      const { length } = block;
      const nextLength = Math.max(length, end);
      ensureCapacity(nextLength - length, true);
      // Over what is there, in place (a chunk is this block's own): the table of offsets at the start of a database's
      // `.not` is written last, a megabyte at a time.
      let start = 0;
      for (const chunk of offset < length ? block.chunks : []) {
        const from = Math.max(offset, start);
        const to = Math.min(end, start + chunk.length);
        if (from < to) chunk.set(bytes.subarray(from - offset, to - offset), from - start);
        start += chunk.length;
      }
      if (offset > length) block.chunks.push(new Uint8Array(offset - length));
      if (end > length) block.chunks.push(bytes.slice(Math.max(0, length - offset)));
      block.length = nextLength;
      this.used += nextLength - length;
    };
    const clear = () => {
      ensureOpen();
      this.used -= block.length;
      block.chunks.length = 0;
      block.length = 0;
    };
    const truncate = (length: number) => {
      ensureOpen();
      if (!Number.isSafeInteger(length) || length < 0) {
        throw new RangeError(`invalid truncate length ${length} of block ${path}`);
      }
      if (length === 0) {
        clear();
        return;
      }
      if (length === block.length) return;
      if (length > block.length) {
        const delta = length - block.length;
        ensureCapacity(delta, true);
        block.chunks.push(new Uint8Array(delta));
        block.length = length;
        this.used += delta;
        return;
      }
      const kept: Uint8Array[] = [];
      let remain = length;
      for (const chunk of block.chunks) {
        if (remain <= 0) break;
        if (chunk.length <= remain) {
          kept.push(chunk);
          remain -= chunk.length;
        } else {
          kept.push(chunk.slice(0, remain));
          remain = 0;
        }
      }
      block.chunks.length = 0;
      for (const chunk of kept) block.chunks.push(chunk);
      this.used -= block.length - length;
      block.length = length;
    };
    return {
      append,
      writeAt,
      truncate,
      clear,
      seal: async () => {
        if (live() && block.state === 'full') throw new StorageFullError(this.fullMessage);
        ensureOpen();
        block.state = 'sealed';
        return block.length;
      },
      discard: async () => {
        if (live()) this.drop(path, block);
      },
    };
  }

  async read(path: string, offset: number, length: number): Promise<Uint8Array> {
    const bytes = new Uint8Array(length);
    let filled = 0;
    for (const piece of this.pieces(path, { offset, length })) {
      bytes.set(piece, filled);
      filled += piece.length;
    }
    return bytes;
  }

  async readFile(path: string, name: string, type = 'application/octet-stream', range?: BlockRange): Promise<File> {
    return new File(this.pieces(path, range) as BlobPart[], name, { type });
  }

  async size(path: string): Promise<number> {
    return this.sealed(path).length;
  }

  async removeAll(prefix: string): Promise<void> {
    pathNames(prefix);
    for (const [path, block] of [...this.blocks]) {
      if (path.startsWith(`${prefix}/`)) this.drop(path, block);
    }
  }

  usage(): number {
    return this.used;
  }

  /** The bytes of a sealed block, or of `range` of it, as they lie in its chunks: not copied. */
  private pieces(path: string, range?: BlockRange): Uint8Array[] {
    const block = this.sealed(path);
    const { offset, length } = range ?? { offset: 0, length: block.length };
    checkRange(path, offset, length, block.length);
    const pieces: Uint8Array[] = [];
    let start = 0;
    for (const chunk of block.chunks) {
      if (start >= offset + length) break;
      const from = Math.max(offset, start);
      const to = Math.min(offset + length, start + chunk.length);
      if (from < to) pieces.push(chunk.subarray(from - start, to - start));
      start += chunk.length;
    }
    return pieces;
  }

  private sealed(path: string): MemoryBlock {
    const block = this.blocks.get(path);
    if (block === undefined) throw new Error(`block ${path} does not exist`);
    if (block.state !== 'sealed') throw new Error(`block ${path} is not sealed`);
    return block;
  }

  private drop(path: string, block: MemoryBlock): void {
    this.blocks.delete(path);
    this.used -= block.length;
  }
}
