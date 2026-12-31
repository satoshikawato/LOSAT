// The one reader of a source's file (DataService). The record table, the check and the run read the same file at different
// times, and a file on the disk can change between them (domain/chosen-file.ts): each block of it is told apart by the mark of
// its first reading (`blockMark`), and a later reading that gives other bytes fails with a ChangedFileError.
import { blockMark, failureText, isInstanceOf, type FileBlocks, type RangeReader } from 'losat';
import { ChangedFileError } from '../../domain/chosen-file';
import { untilAborted } from '../../domain/until-aborted';
import { InputMemoryError } from '../../ports/data';
import { pageMemory } from './input-memory';

/** What was read of a file so far: the marks of its blocks (`FileBlocks`), undefined for one that was not read. */
export interface BlocksRead {
  readonly blockBytes: number;
  readonly marks: readonly (string | undefined)[];
}

/** `SourceFile.unchanged` of `file`, of which `read` was read so far, wherever it runs: gives the marks of all its blocks. */
export type CompareFile = (file: File, read: BlocksRead, signal?: AbortSignal) => Promise<readonly string[]>;

/** The reading on the thread that asks for it. */
export const compareHere: CompareFile = async (file, { blockBytes, marks }, signal) =>
  new SourceFile(file, blockBytes, true, marks).unchanged(signal);

export class SourceFile {
  /** The mark of each block of `blockBytes`, from its first reading; none are kept of a file in memory (`onDisk` false). */
  private readonly marks: Array<string | undefined>;

  constructor(
    readonly file: File,
    private readonly blockBytes: number,
    /** Whether the file is the user's own, not text that the page made or LOSAT inflated: only that one can change. */
    readonly onDisk: boolean,
    marks: BlocksRead['marks'] = [],
  ) {
    this.marks = [...marks];
  }

  get size(): number {
    return this.file.size;
  }

  /**
   * The bytes of the file in blocks, in order. While the caller works on one block the next one is read, so that it waits less
   * for the disk. A block whose bytes are not those of its first reading is not given: the ChangedFileError, as any error of a
   * reading, comes in its place. `onRead` is told, once the reader has taken a block and asks for the next one (or ends), how
   * many bytes it has taken and the file's size. Ends with the reason of `signal` before the next block, also where the disk does
   * not answer: whoever reads the blocks holds a place that others wait for (a scan, an inflation).
   */
  async *blocks(onRead?: (read: number, size: number) => void, signal?: AbortSignal): AsyncGenerator<Uint8Array> {
    signal?.throwIfAborted();
    const begin = (block: number): Promise<Uint8Array> | undefined => {
      if (block * this.blockBytes >= this.size) return undefined;
      const bytes = this.read(block, block + 1);
      // The error of a block that is never asked for is nobody's.
      bytes.catch(() => undefined);
      return bytes;
    };
    let read = 0;
    let next = begin(0);
    for (let block = 1; next !== undefined; block++) {
      const bytes = await untilAborted(next, signal);
      next = begin(block);
      yield bytes;
      onRead?.((read += bytes.length), this.size);
      if (read < this.size) signal?.throwIfAborted();
    }
  }

  /**
   * The read of parts of the file for one reading of an input (BlobRange.read), each part in a buffer of its own. It reads whole
   * blocks, and keeps the last one of a part that ends inside it for the next part: parts in the file's order read each block
   * once. A part of whole blocks, as of a file read from its start in windows of them, is given as it was read.
   */
  reader(): RangeReader {
    const { blockBytes, size } = this;
    let kept: { readonly block: number; readonly bytes: Uint8Array } | undefined;
    return async (start, end) => {
      const first = Math.floor(start / blockBytes);
      const last = Math.ceil(end / blockBytes);
      const before = kept?.block === first ? kept.bytes : undefined;
      kept = undefined;
      const whole = end === Math.min(size, last * blockBytes);
      if (whole && start === first * blockBytes) return this.read(first, last);
      const from = before === undefined ? first : first + 1;
      const read = from < last ? await this.read(from, last) : new Uint8Array();
      const part = new Uint8Array(end - start);
      const given = before?.subarray(start - first * blockBytes, end - first * blockBytes) ?? new Uint8Array();
      part.set(given);
      if (from < last) part.set(read.subarray(Math.max(0, start - from * blockBytes), end - from * blockBytes), given.length);
      if (!whole) kept = { block: last - 1, bytes: from < last ? read.slice((last - 1 - from) * blockBytes) : before! };
      // The memory of the read goes now, not when the browser next looks for garbage.
      (read.buffer as { transfer?: (size: number) => ArrayBuffer }).transfer?.(0);
      return part;
    };
  }

  /**
   * Reads the whole file once more, one block in memory at a time, and rejects with a ChangedFileError unless each block is the
   * one that was read first, and the file ends at its size: a stream of the file, as a read of the whole of it, gives the bytes
   * after the size that the file had too (`read`). Gives the marks of the blocks. Ends
   * with the reason of `signal` once that is given, also where the disk does not answer.
   */
  async unchanged(signal?: AbortSignal): Promise<readonly string[]> {
    signal?.throwIfAborted();
    const { blockBytes, size } = this;
    const block = await pageMemory(async () => new Uint8Array(Math.min(blockBytes, size)));
    const parts = this.file.stream().getReader();
    // A read that waits for the disk ends with the stream.
    const stop = () => void parts.cancel().catch(() => undefined);
    signal?.addEventListener('abort', stop, { once: true });
    // Given while the block was made.
    if (signal?.aborted === true) stop();
    let index = 0;
    let filled = 0;
    try {
      for (;;) {
        const { done, value } = await parts.read().catch(async (error: unknown) => {
          throw (await this.stillReads(Math.ceil(size / blockBytes))) ? error : this.changed(error);
        });
        signal?.throwIfAborted();
        if (done) break;
        for (let from = 0; from < value.length; ) {
          const length = Math.min(blockBytes, size - index * blockBytes);
          if (length <= 0) throw this.changed();
          const piece = value.subarray(from, from + length - filled);
          block.set(piece, filled);
          filled += piece.length;
          from += piece.length;
          if (filled < length) continue;
          if (!this.same(index++, block.subarray(0, length))) throw this.changed();
          filled = 0;
        }
      }
    } finally {
      signal?.removeEventListener('abort', stop);
      stop();
    }
    if (index * blockBytes < size) throw this.changed();
    return this.marks.map((mark) => mark!);
  }

  /** The mark of each block of the file; undefined where one was not read yet. */
  get allBlocks(): FileBlocks | undefined {
    const { blockBytes } = this;
    const marks = this.blocksRead.marks.filter((mark) => mark !== undefined);
    return marks.length * blockBytes < this.size ? undefined : { blockBytes, marks };
  }

  private get blocksRead(): BlocksRead {
    return { blockBytes: this.blockBytes, marks: Array.from({ length: Math.ceil(this.size / this.blockBytes) }, (_, i) => this.marks[i]) };
  }

  /**
   * Has `compare` read the whole file once more (`unchanged`), and takes the marks of the blocks that were not read before. A
   * reading that fails while the browser still reads the file (no memory, a busy disk, a worker that does not start) says nothing
   * of the file: it is done once more, and false when that fails too, for a file that could not be checked.
   */
  async compared(compare: CompareFile, signal?: AbortSignal): Promise<boolean> {
    for (let reading = 0; reading < 2; reading++) {
      try {
        const marks = await compare(this.file, this.blocksRead, signal);
        marks.forEach((mark, i) => (this.marks[i] ??= mark));
        return true;
      } catch (error) {
        // By its name: the error of a reading in a worker comes as its name and message.
        if (failureText(error).name === 'ChangedFileError') throw error;
        signal?.throwIfAborted();
      }
    }
    return false;
  }

  /** The first bytes of the file as it is now, at most `length`: for the page to show, not to search. */
  async head(length: number): Promise<Uint8Array> {
    return pageMemory(async () => new Uint8Array(await this.file.slice(0, Math.max(0, length)).arrayBuffer()));
  }

  /**
   * The blocks from `first` to before `last`, read at once: the bytes of their first readings, or a ChangedFileError. All
   * blocks are read as the file itself: a browser that reads the file as it is now gives the bytes after the size that the
   * file had too, so a longer file is told apart by its length. Blocks that were never read keep the browser's reason (a
   * folder, no permission), and any an InputMemoryError: the page had no memory for the bytes, which says nothing of the file.
   */
  private async read(first: number, last: number): Promise<Uint8Array> {
    const start = first * this.blockBytes;
    const end = Math.min(this.size, last * this.blockBytes);
    const part = start === 0 && end === this.size ? this.file : this.file.slice(start, end);
    let bytes: Uint8Array;
    try {
      bytes = await pageMemory(async () => new Uint8Array(await part.arrayBuffer()));
    } catch (error) {
      const readBefore = this.marks.slice(first, last).some((mark) => mark !== undefined);
      if (readBefore && !isInstanceOf(error, InputMemoryError) && !(await this.stillReads(last))) throw this.changed(error);
      throw error;
    }
    if (bytes.length !== end - start || !this.same(first, bytes)) throw this.changed();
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
   * Whether `bytes`, from block `first` on, are those of the blocks' first readings. The marks of blocks that were not read
   * before are kept only then: those of a changed file are no first readings.
   */
  private same(first: number, bytes: Uint8Array): boolean {
    if (!this.onDisk) return true;
    const marks: string[] = [];
    for (let from = 0; from < bytes.length; from += this.blockBytes) {
      const mark = blockMark(bytes.subarray(from, from + this.blockBytes));
      if ((this.marks[first + marks.length] ?? mark) !== mark) return false;
      marks.push(mark);
    }
    marks.forEach((mark, i) => (this.marks[first + i] = mark));
    return true;
  }

  private changed(cause?: unknown): ChangedFileError {
    return new ChangedFileError(this.file.name, 'card', cause === undefined ? undefined : { cause });
  }
}
