// The one reader of a source's file (DataService). The record table, the check and the run read the same file at different
// times, and a file on the disk can change between them (domain/chosen-file.ts): each block of it is told apart by the digest of
// its first reading, and a later reading that gives other bytes fails with a ChangedFileError.
import { isInstanceOf } from 'losat';
import { ChangedFileError } from '../../domain/chosen-file';
import { InputMemoryError } from '../../ports/data';
import { pageMemory } from './input-memory';

/** The digest of each block of `blockBytes` of `bytes` (the last may be shorter), in order. Takes the buffer of `bytes`. */
export type BlockDigests = (bytes: Uint8Array<ArrayBuffer>, blockBytes: number) => Promise<readonly string[]>;

/** How many digests of a file read whole are asked for at a time, each of a copy of at most `COPIED_BLOCKS` blocks. */
export const DIGESTS_AT_ONCE = 4;
const COPIED_BLOCKS = 1;

export class SourceFile {
  /** The digest of each block of `blockBytes`, from its first reading; none are kept of a file in memory (`onDisk` false). */
  private readonly digests: Array<string | undefined> = [];

  constructor(
    readonly file: File,
    private readonly blockBytes: number,
    private readonly blockDigests: BlockDigests,
    /** Whether the file is the user's own, not one that LOSAT inflated: only that one can change. */
    private readonly onDisk: boolean,
  ) {}

  get size(): number {
    return this.file.size;
  }

  /**
   * The bytes of the file in blocks, in order. `onRead` is told, once the reader has taken a block and asks for the next one
   * (or ends), how many bytes it has taken and the file's size. Ends with the reason of `signal` at the block after it was given.
   */
  async *blocks(onRead?: (read: number, size: number) => void, signal?: AbortSignal): AsyncGenerator<Uint8Array> {
    signal?.throwIfAborted();
    let read = 0;
    for await (const bytes of this.pieces([[0, this.size]], this.blockBytes)) {
      yield bytes;
      onRead?.((read += bytes.length), this.size);
      if (read < this.size) signal?.throwIfAborted();
    }
  }

  /** The bytes of the whole file, read at once. */
  async whole(): Promise<Uint8Array> {
    const bytes = await this.read(0, this.blockCount);
    const most = COPIED_BLOCKS * this.blockBytes;
    if (!this.onDisk) return bytes;
    // The bytes are the reader's to keep: the digests take copies. A digest that fails ends the others at their next copy.
    let from = 0;
    const digest = async () => {
      while (from < bytes.length) {
        const at = from;
        from += most;
        try {
          await this.same(at / this.blockBytes, await pageMemory(async () => bytes.slice(at, at + most)));
        } catch (error) {
          from = bytes.length;
          throw error;
        }
      }
    };
    await Promise.all(Array.from({ length: DIGESTS_AT_ONCE }, digest));
    return bytes;
  }

  /** The bytes of `ranges`, in order and joined, read in pieces (`pieces`). */
  async ranges(ranges: ReadonlyArray<readonly [number, number]>, pieceBytes: number): Promise<Uint8Array> {
    const joined = new Uint8Array(ranges.reduce((sum, [start, end]) => sum + end - start, 0));
    let at = 0;
    for await (const piece of this.pieces(ranges, pieceBytes)) {
      joined.set(piece, at);
      at += piece.length;
    }
    return joined;
  }

  /**
   * The bytes of `ranges`, in order, in pieces that are each read when they are asked for: whole blocks, as many as `pieceBytes`
   * holds (one at least) and no more than the range needs. Ranges in the file's order that lie in the blocks read last are given
   * from them. A piece is the reader's until it asks for the next one: its buffer then goes to the digests, which are made while
   * the next piece is read and used. Where the bytes are not those of the first reading, a later piece, or the end, is the
   * ChangedFileError.
   */
  async *pieces(ranges: ReadonlyArray<readonly [number, number]>, pieceBytes: number): AsyncGenerator<Uint8Array> {
    const { blockBytes } = this;
    const most = Math.max(1, Math.floor(pieceBytes / blockBytes));
    /** The blocks read last, and where they are in the file. */
    let held: Uint8Array<ArrayBuffer> | undefined;
    let heldFrom = 0;
    let heldTo = 0;
    let same: Promise<void> | undefined;
    /** Gives the blocks read last to the digests, once those of the blocks before are made. */
    const release = async () => {
      const bytes = held;
      held = undefined;
      await same;
      if (bytes === undefined) return;
      same = this.same(heldFrom / blockBytes, bytes);
      // It is awaited after the next piece was used.
      same.catch(() => undefined);
    };
    try {
      for (const [start, end] of ranges) {
        for (let from = start; from < end; ) {
          if (held === undefined || from < heldFrom || from >= heldTo) {
            await release();
            const first = Math.floor(from / blockBytes);
            held = await this.read(first, Math.min(first + most, Math.ceil(end / blockBytes)));
            heldFrom = first * blockBytes;
            heldTo = heldFrom + held.length;
          }
          const to = Math.min(end, heldTo);
          yield held.subarray(from - heldFrom, to - heldFrom);
          from = to;
        }
      }
    } finally {
      // Also where the reader takes no piece after this one (it stopped at an error of the file).
      await release();
      await same;
    }
  }

  /** The first bytes of the file as it is now, at most `length`: for the page to show, not to search. */
  async head(length: number): Promise<Uint8Array> {
    return pageMemory(async () => new Uint8Array(await this.file.slice(0, Math.max(0, length)).arrayBuffer()));
  }

  private get blockCount(): number {
    return Math.ceil(this.size / this.blockBytes);
  }

  /**
   * The blocks from `first` to before `last`, read at once. All blocks are read as the file itself: a browser that reads the
   * file as it is now gives the bytes after the size that the file had too, so a longer file is told apart by its length.
   * Blocks that were never read keep the browser's reason (a folder, no permission), and any an InputMemoryError: the page
   * had no memory for the bytes, which says nothing of the file.
   */
  private async read(first: number, last: number): Promise<Uint8Array<ArrayBuffer>> {
    const start = first * this.blockBytes;
    const end = Math.min(this.size, last * this.blockBytes);
    const part = start === 0 && end === this.size ? this.file : this.file.slice(start, end);
    let bytes: Uint8Array<ArrayBuffer>;
    try {
      bytes = await pageMemory(async () => new Uint8Array(await part.arrayBuffer()));
    } catch (error) {
      const readBefore = this.digests.slice(first, last).some((digest) => digest !== undefined);
      if (readBefore && !isInstanceOf(error, InputMemoryError) && !(await this.stillReads(last))) throw this.changed(error);
      throw error;
    }
    if (bytes.length !== end - start) throw this.changed();
    return bytes;
  }

  /**
   * Whether the browser still reads the last block before `last`, after a reading that ended with it failed. A file that was
   * changed, moved, deleted or cut is refused there too; one that is still read is as it was, and the reading failed for
   * another reason (Chromium gives the same error where it cannot make a large buffer).
   */
  private async stillReads(last: number): Promise<boolean> {
    const start = (last - 1) * this.blockBytes;
    const end = Math.min(this.size, last * this.blockBytes);
    try {
      return (await this.file.slice(start, end).arrayBuffer()).byteLength === end - start;
    } catch {
      return false;
    }
  }

  /**
   * Rejects unless `bytes`, from block `first` on, are those of the blocks' first readings, whose digests it keeps. Takes their
   * buffer. Digests that could not be made (no memory) are of no reading: the next reading of the blocks is their first.
   */
  private async same(first: number, bytes: Uint8Array<ArrayBuffer>): Promise<void> {
    if (!this.onDisk) return;
    const digests = await pageMemory(() => this.blockDigests(bytes, this.blockBytes));
    if (!digests.every((digest, i) => (this.digests[first + i] ??= digest) === digest)) throw this.changed();
  }

  private changed(cause?: unknown): ChangedFileError {
    return new ChangedFileError(this.file.name, cause === undefined ? undefined : { cause });
  }
}
