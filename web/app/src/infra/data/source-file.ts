// The one reader of a source's file (DataService). The record table, the check and the run read the same file at different
// times, and a file on the disk can change between them (domain/chosen-file.ts): each block of it is told apart by the digest of
// its first reading, and a later reading that gives other bytes fails with a ChangedFileError.
import { isInstanceOf } from 'losat';
import { ChangedFileError } from '../../domain/chosen-file';
import { InputMemoryError } from '../../ports/data';
import { pageMemory } from './input-memory';

/** How many blocks of one reading are digested at a time; each digest holds a copy of its block. */
const DIGESTS_AT_A_TIME = 4;

export class SourceFile {
  /** The digest of each block of `blockBytes`, from its first reading; none are kept of a file in memory (`onDisk` false). */
  private readonly digests: Array<Promise<string> | undefined> = [];

  constructor(
    readonly file: File,
    private readonly blockBytes: number,
    private readonly digest: (bytes: Uint8Array) => Promise<string>,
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
    const { bytes, same } = await this.read(0, this.blockCount);
    await same;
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
   * from them. The digests are made while the reader uses a piece and the next one is read: where the bytes are not those of the
   * first reading, the piece after it, or the end, is the ChangedFileError.
   */
  async *pieces(ranges: ReadonlyArray<readonly [number, number]>, pieceBytes: number): AsyncGenerator<Uint8Array> {
    const { blockBytes } = this;
    const most = Math.max(1, Math.floor(pieceBytes / blockBytes));
    let held: { readonly bytes: Uint8Array; readonly same: Promise<void> } | undefined;
    /** Where `held` is in the file. */
    let heldFrom = 0;
    let heldTo = 0;
    try {
      for (const [start, end] of ranges) {
        for (let from = start; from < end; ) {
          if (held === undefined || from < heldFrom || from >= heldTo) {
            const same = held?.same;
            const first = Math.floor(from / blockBytes);
            const last = Math.min(first + most, Math.ceil(end / blockBytes));
            held = undefined;
            const next = this.read(first, last);
            next.catch(() => undefined);
            // Its error comes before that of `next`.
            await same;
            held = await next;
            heldFrom = first * blockBytes;
            heldTo = heldFrom + held.bytes.length;
          }
          const to = Math.min(end, heldTo);
          yield held.bytes.subarray(from - heldFrom, to - heldFrom);
          from = to;
        }
      }
    } finally {
      // Also where the reader takes no piece after this one (it stopped at an error of the file).
      await held?.same;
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
   * The blocks from `first` to before `last`, read at once, and `same`, which settles once their bytes are known to be those of
   * the blocks' first readings. All blocks are read as the file itself: a browser that reads the file as it is now gives the
   * bytes after the size that the file had too, so a longer file is told apart by its length. Blocks that were never read keep
   * the browser's reason (a folder, no permission), and any an InputMemoryError: the page had no memory for the bytes,
   * which says nothing of the file.
   */
  private async read(first: number, last: number): Promise<{ readonly bytes: Uint8Array; readonly same: Promise<void> }> {
    const start = first * this.blockBytes;
    const end = Math.min(this.size, last * this.blockBytes);
    const part = start === 0 && end === this.size ? this.file : this.file.slice(start, end);
    let bytes: Uint8Array;
    try {
      bytes = await pageMemory(async () => new Uint8Array(await part.arrayBuffer()));
    } catch (error) {
      const readBefore = this.digests.slice(first, last).some((digest) => digest !== undefined);
      if (readBefore && !isInstanceOf(error, InputMemoryError) && !(await this.stillReads(last))) throw this.changed(error);
      throw error;
    }
    if (bytes.length !== end - start) throw this.changed();
    const same = this.same(first, bytes);
    // The caller awaits it after it has used the bytes; a caller that failed before then does not.
    same.catch(() => undefined);
    return { bytes, same };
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

  /** Rejects unless `bytes`, from block `first` on, are those of the blocks' first readings, whose digests it keeps. */
  private async same(first: number, bytes: Uint8Array): Promise<void> {
    if (!this.onDisk) return;
    const { blockBytes } = this;
    for (let start = 0; start < bytes.length; start += DIGESTS_AT_A_TIME * blockBytes) {
      const checks: Promise<boolean>[] = [];
      for (let from = start; from < Math.min(bytes.length, start + DIGESTS_AT_A_TIME * blockBytes); from += blockBytes) {
        const index = first + from / blockBytes;
        const digest = pageMemory(() => this.digest(bytes.subarray(from, from + blockBytes)));
        const known = (this.digests[index] ??= digest);
        // A digest that could not be made (no memory) is of no reading: the next reading of the block is its first.
        digest.catch(() => {
          if (this.digests[index] === digest) this.digests[index] = undefined;
        });
        checks.push(Promise.all([digest, known]).then(([now, before]) => now === before));
      }
      if (!(await Promise.all(checks)).every(Boolean)) throw this.changed();
    }
  }

  private changed(cause?: unknown): ChangedFileError {
    return new ChangedFileError(this.file.name, cause === undefined ? undefined : { cause });
  }
}
