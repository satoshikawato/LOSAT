// The one reader of a source's file (DataService). The record table, the check and the run read the same file at different
// times, and a file on the disk can change between them (domain/chosen-file.ts): each block of it is told apart by the digest of
// its first reading, and a later reading that gives other bytes fails with a ChangedFileError.
import { isInstanceOf } from 'losat';
import { ChangedFileError } from '../../domain/chosen-file';

/** How many blocks of a whole file are digested at a time (`whole`); each digest holds a copy of its block. */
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
    for (let index = 0; index * this.blockBytes < this.size; index++) {
      signal?.throwIfAborted();
      const { bytes, same } = await this.block(index);
      const end = Math.min(this.size, (index + 1) * this.blockBytes);
      try {
        yield bytes;
      } finally {
        // Also where the reader takes no block after this one (it stopped at an error of the file).
        await same;
      }
      onRead?.(end, this.size);
    }
  }

  /**
   * The bytes of the whole file, read at once. A browser that reads the file as it is now gives the bytes after the size that
   * the file had too, so a longer file is told apart by its length.
   */
  async whole(): Promise<Uint8Array> {
    const bytes = await this.read(this.file, this.digests.length > 0);
    if (bytes.length !== this.size) throw this.changed();
    for (let start = 0; start < this.size; start += DIGESTS_AT_A_TIME * this.blockBytes) {
      const checks: Promise<void>[] = [];
      for (let i = 0; i < DIGESTS_AT_A_TIME && start + i * this.blockBytes < this.size; i++) {
        const from = start + i * this.blockBytes;
        checks.push(this.same(from / this.blockBytes, bytes.subarray(from, Math.min(this.size, from + this.blockBytes))));
      }
      await Promise.all(checks);
    }
    return bytes;
  }

  /** The bytes of `ranges`, in order and joined. Each block that they touch is read once where they are in the file's order. */
  async ranges(ranges: ReadonlyArray<readonly [number, number]>): Promise<Uint8Array> {
    const joined = new Uint8Array(ranges.reduce((sum, [start, end]) => sum + end - start, 0));
    let at = 0;
    let index = -1;
    let block: { readonly bytes: Uint8Array; readonly same: Promise<void> } | undefined;
    for (const [start, end] of ranges) {
      for (let from = start; from < end; ) {
        const wanted = Math.floor(from / this.blockBytes);
        if (block === undefined || wanted !== index) {
          await block?.same;
          block = await this.block((index = wanted));
        }
        const base = index * this.blockBytes;
        const to = Math.min(end, base + this.blockBytes);
        joined.set(block.bytes.subarray(from - base, to - base), at);
        at += to - from;
        from = to;
      }
    }
    await block?.same;
    return joined;
  }

  /** The first bytes of the file as it is now, at most `length`: for the page to show, not to search. */
  async head(length: number): Promise<Uint8Array> {
    return new Uint8Array(await this.file.slice(0, Math.max(0, length)).arrayBuffer());
  }

  /**
   * Block `index`, and `same`, which settles once its bytes are known to be those of the block's first reading: the digest is
   * made while the caller uses the bytes.
   */
  private async block(index: number): Promise<{ readonly bytes: Uint8Array; readonly same: Promise<void> }> {
    const start = index * this.blockBytes;
    const end = Math.min(this.size, start + this.blockBytes);
    // A file of one block is read whole, for the reason of `whole`.
    const part = start === 0 && end === this.size ? this.file : this.file.slice(start, end);
    const bytes = await this.read(part, this.digests[index] !== undefined);
    if (bytes.length !== end - start) throw this.changed();
    const same = this.same(index, bytes);
    // The caller awaits it after it has used the bytes; a caller that failed before then does not.
    same.catch(() => undefined);
    return { bytes, same };
  }

  /**
   * The bytes of `part`. A file that was never read (`before` false) keeps the browser's reason (a folder, no permission), and
   * any file a RangeError: the page had no memory for the bytes, which says nothing of the file (DataService, pageMemory).
   */
  private async read(part: Blob, before: boolean): Promise<Uint8Array> {
    try {
      return new Uint8Array(await part.arrayBuffer());
    } catch (error) {
      throw before && !isInstanceOf(error, RangeError) ? this.changed(error) : error;
    }
  }

  /** Rejects unless `bytes` are those of the first reading of block `index`, which it keeps. The bytes are copied at the call. */
  private async same(index: number, bytes: Uint8Array): Promise<void> {
    if (!this.onDisk) return;
    const digest = this.digest(bytes);
    const known = (this.digests[index] ??= digest);
    if ((await digest) !== (await known)) throw this.changed();
  }

  private changed(cause?: unknown): ChangedFileError {
    return new ChangedFileError(this.file.name, cause === undefined ? undefined : { cause });
  }
}
