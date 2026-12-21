// The one reader of a source's file (DataService). The record table, the check and the run read the same file at different
// times, and a file on the disk can change between them (domain/chosen-file.ts): each block of it is told apart by the digest of
// its first reading, and a later reading that gives other bytes fails with a ChangedFileError.
import { blockDigest } from 'losat';
import { ChangedFileError, readFailure, type FileAsRead } from '../../domain/chosen-file';

type Ranges = ReadonlyArray<readonly [number, number]>;

/**
 * The most bytes that one read of a stream of the file takes again (`readAgain`). The stream puts them in a buffer of this size
 * that it hands back with each part, not in a new one per part, which a browser frees late: read again beside a run, a FASTA
 * file of 948 MB held about 150 MB more in Firefox, in parts of 64 KiB (FF14, 2026-12-22). WebKit, which gives parts of
 * 512 KiB, holds more with a larger buffer (8 MiB: about 550 MB more).
 */
const PART_BYTES = 512 * 1024;

export class SourceFile {
  /** The digest of each block of `blockBytes`, from its first reading; none are kept of a file in memory (`onDisk` false). */
  private readonly digests: Array<string | undefined>;

  constructor(
    readonly file: File,
    private readonly blockBytes: number,
    /** Whether the file is the user's own, not one that LOSAT inflated: only that one can change. */
    private readonly onDisk: boolean,
    digests: readonly string[] = [],
  ) {
    this.digests = [...digests];
  }

  /** The file as `asRead` gave it. */
  static of({ file, blocks }: FileAsRead): SourceFile {
    return new SourceFile(file, blocks.blockBytes, true, blocks.digests);
  }

  get size(): number {
    return this.file.size;
  }

  /**
   * The bytes of the file in blocks, in order; the next one is read while the reader takes the one before. `onRead` is told,
   * once the reader has taken a block and asks for the next one (or ends), how many bytes it has taken and the file's size.
   * Ends with the reason of `signal` at the block after it was given.
   */
  async *blocks(onRead?: (read: number, size: number) => void, signal?: AbortSignal): AsyncGenerator<Uint8Array> {
    let next: Promise<Uint8Array> | undefined;
    for (let index = 0; index * this.blockBytes < this.size; index++) {
      signal?.throwIfAborted();
      const bytes = await (next ?? this.block(index));
      const end = Math.min(this.size, (index + 1) * this.blockBytes);
      next = end < this.size ? this.block(index + 1) : undefined;
      // A reader that stopped at an error of the file takes no block after it.
      next?.catch(() => undefined);
      yield bytes;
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
    for (let index = 0; index * this.blockBytes < this.size; index++) {
      this.compare(index, bytes.subarray(index * this.blockBytes, Math.min(this.size, (index + 1) * this.blockBytes)));
    }
    return bytes;
  }

  /** The bytes of `ranges`, in order and joined. Each block that they touch is read once where they are in the file's order. */
  async ranges(ranges: Ranges): Promise<Uint8Array> {
    const joined = new Uint8Array(ranges.reduce((sum, [start, end]) => sum + end - start, 0));
    let at = 0;
    let index = -1;
    let block = new Uint8Array(0);
    for (const [start, end] of ranges) {
      for (let from = start; from < end; ) {
        const wanted = Math.floor(from / this.blockBytes);
        if (wanted !== index) block = await this.block((index = wanted));
        const base = index * this.blockBytes;
        const to = Math.min(end, base + this.blockBytes);
        joined.set(block.subarray(from - base, to - base), at);
        at += to - from;
        from = to;
      }
    }
    return joined;
  }

  /**
   * Reads the first block again, of the whole file or of `ranges`, and rejects unless it is the one that was read. Gives the file
   * for the check of the rest (`unchanged`), or undefined where that block was all of it.
   */
  async checkStart(ranges?: Ranges): Promise<FileAsRead | undefined> {
    if (!this.onDisk || ranges?.length === 0) return undefined;
    const index = ranges === undefined ? 0 : Math.floor(ranges[0]![0] / this.blockBytes);
    await this.block(index);
    const end = ranges === undefined ? this.size : ranges[ranges.length - 1]![1];
    return end <= (index + 1) * this.blockBytes ? undefined : this.asRead(ranges);
  }

  /** The user's file with the digests of all its blocks: one that nobody has read yet (after an error of the file) is read now. */
  async asRead(ranges?: Ranges): Promise<FileAsRead> {
    const digests: string[] = [];
    for (let index = 0; index * this.blockBytes < this.size; index++) {
      if (this.digests[index] === undefined) await this.block(index);
      digests.push(this.digests[index]!);
    }
    return { file: this.file, blocks: { blockBytes: this.blockBytes, digests }, ...(ranges === undefined ? {} : { ranges }) };
  }

  /**
   * Rejects unless the file still is the one that was read: read again whole, or only the blocks that hold `ranges`, one block
   * in memory at a time. A stream of the file gives, as `whole`, the bytes after the size that the file had too.
   */
  async unchanged(ranges?: Ranges): Promise<void> {
    if (ranges === undefined) return this.readAgain([[this.file, 0, this.size]]);
    const blockBytes = this.blockBytes;
    const file = this.file;
    const size = this.size;
    // Each block that the ranges touch, once, sliced when it is read.
    function* blocks(): Generator<readonly [Blob, number, number]> {
      let next = 0;
      for (const [start, end] of ranges!) {
        for (let index = Math.max(next, Math.floor(start / blockBytes)); index * blockBytes < end; index++) {
          const from = index * blockBytes;
          const to = Math.min(size, from + blockBytes);
          // A file of one block is read whole, for the reason of `whole` (`block`).
          yield [from === 0 && to === size ? file : file.slice(from, to), index, to];
          next = index + 1;
        }
      }
    }
    return this.readAgain(blocks());
  }

  /**
   * Reads each part of the file (`part`, from the start of block `first` to `end`) as a stream, and rejects unless each of its
   * blocks is the one that was read and the part ends at `end`. The parts share the buffers of the reading.
   */
  private async readAgain(parts: Iterable<readonly [part: Blob, first: number, end: number]>): Promise<void> {
    const block = new Uint8Array(Math.min(this.blockBytes, this.size));
    const into = { buffer: new ArrayBuffer(PART_BYTES) };
    for (const [part, first, end] of parts) {
      let filled = 0;
      let index = first;
      for await (const value of this.partsOf(part.stream(), into)) {
        for (let from = 0; from < value.length; ) {
          const room = Math.min(block.length, end - index * this.blockBytes) - filled;
          if (room <= 0) throw this.changed();
          const piece = value.subarray(from, from + room);
          block.set(piece, filled);
          filled += piece.length;
          from += piece.length;
          if (piece.length === room) {
            this.compare(index++, block.subarray(0, filled));
            filled = 0;
          }
        }
      }
      // The stream ended in a block or where one starts: a shorter file.
      if (index * this.blockBytes < end) throw this.changed();
    }
  }

  /**
   * The parts of `stream`, each taken before the next is read. A stream of bytes, as browsers give of a file, is read into
   * `into.buffer`, which it hands back with each part; another stream gives its own parts.
   */
  private async *partsOf(stream: ReadableStream<Uint8Array>, into: { buffer: ArrayBuffer }): AsyncGenerator<Uint8Array> {
    let bytes: ReadableStreamBYOBReader | undefined;
    try {
      bytes = stream.getReader({ mode: 'byob' });
    } catch {
      // Not a stream of bytes.
    }
    const parts = bytes === undefined ? stream.getReader() : undefined;
    const reader = bytes ?? parts!;
    const next = async (): Promise<ReadableStreamReadResult<Uint8Array>> => {
      if (bytes === undefined) return parts!.read();
      // A stream that was cancelled keeps the buffer (none of its bytes is left: byteLength 0).
      if (into.buffer.byteLength === 0) into.buffer = new ArrayBuffer(PART_BYTES);
      const read = await bytes.read(new Uint8Array(into.buffer));
      if (read.value !== undefined) into.buffer = read.value.buffer as ArrayBuffer;
      return read as ReadableStreamReadResult<Uint8Array>;
    };
    try {
      for (;;) {
        const { done, value } = await next().catch(async (error: unknown) => {
          throw await readFailure(this.file, 'card', error);
        });
        if (done) return;
        yield value;
      }
    } finally {
      await reader.cancel().catch(() => undefined);
    }
  }

  /** The first bytes of the file as it is now, at most `length`: for the page to show, not to search. */
  async head(length: number): Promise<Uint8Array> {
    return new Uint8Array(await this.file.slice(0, Math.max(0, length)).arrayBuffer());
  }

  /** The bytes of block `index`; rejects unless they are those of its first reading. */
  private async block(index: number): Promise<Uint8Array<ArrayBuffer>> {
    const start = index * this.blockBytes;
    const end = Math.min(this.size, start + this.blockBytes);
    // A file of one block is read whole, for the reason of `whole`.
    const part = start === 0 && end === this.size ? this.file : this.file.slice(start, end);
    const bytes = await this.read(part, this.digests[index] !== undefined);
    if (bytes.length !== end - start) throw this.changed();
    this.compare(index, bytes);
    return bytes;
  }

  /** The bytes of `part`. A file that was never read (`before` false) keeps the browser's reason (a folder, no permission). */
  private async read(part: Blob, before: boolean): Promise<Uint8Array<ArrayBuffer>> {
    try {
      return new Uint8Array(await part.arrayBuffer());
    } catch (error) {
      throw before ? await readFailure(this.file, 'card', error) : error;
    }
  }

  /** Throws unless `bytes` are those of the first reading of block `index`, whose digest it keeps. */
  private compare(index: number, bytes: Uint8Array): void {
    if (!this.onDisk) return;
    const digest = blockDigest(bytes);
    if ((this.digests[index] ??= digest) !== digest) throw this.changed();
  }

  private changed(): ChangedFileError {
    return new ChangedFileError(this.file.name, 'card');
  }
}
