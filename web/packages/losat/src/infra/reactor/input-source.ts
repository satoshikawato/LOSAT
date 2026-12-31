// Where the engine reads the bytes of an input from while it registers it (InputSource, ports/input-check.ts): an array, the
// pieces that a message moved to the Engine worker (a run's), or ranges of Blobs (a check's), which another thread reads ahead
// where it can (read-ahead.ts) and else this one reads when they are asked for.
import type { InputSource } from '../../ports/input-check.js';

/** The most bytes of a Blob that a check reads at once: 16 MiB. A BlobSource holds one such window, a SharedSource two. */
export const BLOB_WINDOW_BYTES = 16 * 1024 * 1024;

/** Reads the bytes `start` to `end` of a Blob, synchronously (on a worker: `FileReaderSync`). */
export type BlobReader = (blob: Blob, start: number, end: number) => Uint8Array;

interface FileReaderSyncLike {
  readAsArrayBuffer(blob: Blob): ArrayBuffer;
}

/**
 * The browser's synchronous read of a Blob, which dedicated workers have (a check's, the Data worker, the Engine worker and
 * the thread workers of every browser); undefined elsewhere (the main thread, Node).
 */
export function fileReaderSync(): BlobReader | undefined {
  const Reader = (globalThis as { FileReaderSync?: new () => FileReaderSyncLike }).FileReaderSync;
  if (Reader === undefined) return undefined;
  const reader = new Reader();
  return (blob, start, end) => new Uint8Array(reader.readAsArrayBuffer(blob.slice(start, end)));
}

/** The bytes given back that no array counts for yet (`giveBack`), and those that one array counts for. */
let uncounted = 0;
export const COUNTED_BYTES = 8 * 1024 * 1024;

/**
 * Frees the memory of an array that `fileReaderSync` made, now. A browser collects a worker's garbage by the bytes of its
 * arrays, and the slices of the Blobs and the store of an ended run (kept-store.ts) go only then: for every COUNTED_BYTES
 * given back this gives an array of as many bytes, for nobody to hold, which counts in their place and takes no memory, as
 * nobody writes it (Firefox writes the zeros of a small one). Without it Chromium kept the store of every run before.
 */
export function giveBack(data: Uint8Array): ArrayBuffer | undefined {
  const buffer = data.buffer as ArrayBuffer;
  const { byteLength } = buffer;
  if (typeof buffer.transfer !== 'function') return undefined;
  buffer.transfer(0);
  uncounted += byteLength;
  if (uncounted < COUNTED_BYTES) return undefined;
  const count = uncounted;
  uncounted = 0;
  try {
    return new ArrayBuffer(count);
  } catch {
    // No memory for it: the read has its bytes all the same.
    return undefined;
  }
}

/** Where each of parts of these lengths ends, when they follow each other. */
function endsOf(lengths: ArrayLike<number>): Float64Array {
  const ends = new Float64Array(lengths.length);
  let end = 0;
  for (let i = 0; i < lengths.length; i++) ends[i] = end += lengths[i]!;
  return ends;
}

/** The first part that ends after `offset`. */
function partAt(ends: Float64Array, offset: number): number {
  let low = 0;
  let high = ends.length;
  while (low < high) {
    const middle = (low + high) >>> 1;
    if (ends[middle]! > offset) high = middle;
    else low = middle + 1;
  }
  return low;
}

/** Refuses a read that is not inside the input. */
export function checkRange(size: number, offset: number, length: number): void {
  if (!(offset >= 0 && offset + length <= size)) throw new RangeError(`the bytes ${offset} to ${offset + length} are not in an input of ${size} bytes`);
}

/** An input whose bytes are here, in pieces that follow each other. */
export class PieceSource implements InputSource {
  readonly size: number;
  private readonly ends: Float64Array;

  constructor(private readonly pieces: readonly Uint8Array[]) {
    this.ends = endsOf(pieces.map((piece) => piece.length));
    this.size = this.ends.at(-1) ?? 0;
  }

  read(offset: number, into: Uint8Array): void {
    checkRange(this.size, offset, into.length);
    for (let done = 0, i = partAt(this.ends, offset); done < into.length; i++) {
      const piece = this.pieces[i]!;
      const from = offset + done - (this.ends[i]! - piece.length);
      const part = piece.subarray(from, from + into.length - done);
      into.set(part, done);
      done += part.length;
    }
  }

  /**
   * Gives the memory of the pieces back, whose buffers are this source's alone (`ArrayBuffer.transfer`; a browser without it
   * frees them with the message that brought them). Nothing reads the source after it.
   */
  free(): void {
    for (const piece of this.pieces) (piece.buffer as { transfer?: (size: number) => ArrayBuffer }).transfer?.(0);
  }
}

/** Gives the bytes `start` to `end` of a Blob in a buffer of their own, or rejects where they are not those that the input is made of. */
export type RangeReader = (start: number, end: number) => Promise<Uint8Array>;

/** The bytes `start` to `end` of a Blob. */
export interface BlobRange {
  readonly blob: Blob;
  readonly start: number;
  readonly end: number;
  /** How the thread that made the range reads it, one for all ranges of a source; the Blob's own read without it. No message carries it. */
  readonly read?: RangeReader | undefined;
}

/**
 * The most bytes between two ranges of a Blob that one read reads over, rather than read twice: 256 KiB. A read costs 0.4 to 1 ms
 * whatever its length (Chromium, Firefox and WebKit), about the time that this many bytes take.
 */
const GAP_BYTES = 256 * 1024;

/** One read of a Blob for the bytes of an input that follow each other. */
export interface BlobRead extends Omit<BlobRange, 'read'> {
  /** How many of the input's bytes are among those that it reads. */
  readonly length: number;
  /** Reads the bytes that `take` and `put` take (BlobRange.read). */
  raw(): Promise<Uint8Array>;
  /** The input's bytes among those that were read, joined in the memory of `bytes`. */
  take(bytes: Uint8Array): Uint8Array;
  /** Copies the input's bytes among those that were read to `into`, from `at` on: once, also those after left-out bytes, which `take` moves first. */
  put(bytes: Uint8Array, into: Uint8Array, at: number): void;
  /** Reads, and gives what `take` gives. */
  load(): Promise<Uint8Array>;
}

/** Ranges of Blobs as columns: a message copies the columns of a million ranges at once, and a million objects one by one. */
export interface RangeColumns {
  /** The Blobs of the ranges, each once for each `read` of its ranges. */
  readonly blobs: readonly Blob[];
  /** Which of `blobs` each range is in, and the bytes of it: from `starts` to `ends`. */
  readonly blobAt: Uint32Array;
  readonly starts: Float64Array;
  readonly ends: Float64Array;
}

/** The ranges as columns, and the `read` of each of their Blobs. */
function columnsOf(ranges: readonly BlobRange[]): { readonly columns: RangeColumns; readonly readers: ReadonlyArray<RangeReader | undefined> } {
  const numbers = new Map<Blob | RangeReader, number>();
  const blobs: Blob[] = [];
  const readers: Array<RangeReader | undefined> = [];
  const blobAt = new Uint32Array(ranges.length);
  const starts = new Float64Array(ranges.length);
  const ends = new Float64Array(ranges.length);
  for (const [i, { blob, start, end, read }] of ranges.entries()) {
    let number = numbers.get(read ?? blob);
    if (number === undefined) {
      number = blobs.push(blob) - 1;
      readers.push(read);
      numbers.set(read ?? blob, number);
    }
    blobAt[i] = number;
    starts[i] = start;
    ends[i] = end;
  }
  return { columns: { blobs, blobAt, starts, ends }, readers };
}

/** An input made of ranges of Blobs that follow each other, none empty, and the reads that give its bytes. */
export class BlobRanges {
  readonly size: number;
  /** The ranges, from which a worker that gets them in a message makes the same BlobRanges. */
  readonly columns: RangeColumns;
  /** The `read` of each Blob of `columns`; none for ranges that came in a message. */
  private readonly readers: ReadonlyArray<RangeReader | undefined>;
  /** Where each range ends in the input. */
  private readonly inputEnds: Float64Array;

  /** `windowBytes`: the most bytes of a Blob that a read of several ranges covers, and those of a window (BLOB_WINDOW_BYTES). */
  constructor(
    ranges: readonly BlobRange[] | RangeColumns,
    readonly windowBytes: number = BLOB_WINDOW_BYTES,
  ) {
    ({ columns: this.columns, readers: this.readers } = 'blobAt' in ranges ? { columns: ranges, readers: [] } : columnsOf(ranges));
    const { starts, ends } = this.columns;
    this.inputEnds = endsOf(ends.map((end, i) => end - starts[i]!));
    this.size = this.inputEnds.at(-1) ?? 0;
  }

  /**
   * The read of the bytes from `offset` of the input on, at most `most` of them: those of one range, and of the ranges after it
   * in the same Blob that are near (GAP_BYTES) and inside the window. A selection of many short records is read in few reads.
   */
  readAt(offset: number, most: number): BlobRead {
    const { blobs, blobAt, starts, ends } = this.columns;
    const first = partAt(this.inputEnds, offset);
    const end = ends[first]!;
    const start = end - (this.inputEnds[first]! - offset);
    /** The stretches of the read that are the input's, from its start on: where each begins and ends. */
    const kept: number[] = [0, Math.min(end - start, most)];
    let length = kept[1]!;
    for (let i = first + 1; i < ends.length && length < most; i++) {
      const from = starts[i]! - start;
      const gap = from - kept[kept.length - 1]!;
      if (blobAt[i] !== blobAt[first] || !(gap >= 0 && gap <= GAP_BYTES) || from >= this.windowBytes) break;
      const to = Math.min(ends[i]! - start, from + most - length, this.windowBytes);
      kept.push(from, to);
      length += to - from;
      if (start + to < ends[i]!) break;
    }
    const read = kept[kept.length - 1]!;
    const blob = blobs[blobAt[first]!]!;
    const reader = this.readers[blobAt[first]!];
    const checkLength = (bytes: Uint8Array): void => {
      if (bytes.length !== read) throw new Error('the file is shorter than when it was chosen');
    };
    const raw = async (): Promise<Uint8Array> => (reader === undefined ? new Uint8Array(await blob.slice(start, start + read).arrayBuffer()) : reader(start, start + read));
    const take = (bytes: Uint8Array): Uint8Array => {
      checkLength(bytes);
      let at = kept[1]!;
      for (let i = 2; i < kept.length; i += 2) {
        bytes.copyWithin(at, kept[i]!, kept[i + 1]!);
        at += kept[i + 1]! - kept[i]!;
      }
      return at === read ? bytes : bytes.subarray(0, at);
    };
    const put = (bytes: Uint8Array, into: Uint8Array, at: number): void => {
      checkLength(bytes);
      for (let i = 0; i < kept.length; i += 2) {
        into.set(bytes.subarray(kept[i]!, kept[i + 1]!), at);
        at += kept[i + 1]! - kept[i]!;
      }
    };
    return {
      blob,
      start,
      end: start + read,
      length,
      raw,
      take,
      put,
      load: async () => take(await raw()),
    };
  }
}

/** The bytes of BlobRanges as the engine reads them: a BlobSource, or a SharedSource (read-ahead.ts). */
export interface RangeSource extends InputSource {
  /**
   * How far the input was read by the thread that made its ranges, as `BlobRange.read` reads: where the read that failed began,
   * if one did, else the end of the bytes read so far; 0 where the engine's thread reads the Blobs itself.
   */
  readonly unread: number;
  /** Whether a read of the Blobs failed, so that the error of `read` is the source's. */
  readonly failed: boolean;
}

/**
 * The bytes of BlobRanges, read synchronously by the thread that asks. It holds the bytes it read last, at most a window of
 * them, so that an input no larger is read once, however often and in whatever windows the engine reads it. These reads are
 * the browser's own, not those of `BlobRange.read`: `unread` stays 0, unless the check ran where the caller reads ahead.
 */
export class BlobSource implements RangeSource {
  readonly size: number;
  unread = 0;
  failed = false;
  private window: Uint8Array = new Uint8Array();
  /** Where `window` is in the input. */
  private at = 0;

  /** `readBlob`: FileReaderSync, so a dedicated worker, unless another reader is given. */
  constructor(
    readonly ranges: BlobRanges,
    private readonly readBlob: BlobReader | undefined = fileReaderSync(),
  ) {
    this.size = ranges.size;
  }

  read(offset: number, into: Uint8Array): void {
    checkRange(this.size, offset, into.length);
    try {
      for (let done = 0; done < into.length; ) {
        const from = offset + done;
        if (from < this.at || from >= this.at + this.window.length) this.fill(from);
        const part = this.window.subarray(from - this.at, from - this.at + into.length - done);
        into.set(part, done);
        done += part.length;
      }
    } catch (error) {
      this.failed = true;
      throw error;
    }
  }

  /** Reads the window that starts at `offset`: of one read as the browser gives it, of several joined. */
  private fill(offset: number): void {
    // The last window goes before the next one is read.
    this.window = new Uint8Array();
    this.at = offset;
    const length = Math.min(this.ranges.windowBytes, this.size - offset);
    let joined: Uint8Array | undefined;
    for (let done = 0; done < length; ) {
      const part = this.part(offset + done, length - done);
      if (part.length === length) {
        this.window = part;
        return;
      }
      joined ??= new Uint8Array(length);
      joined.set(part, done);
      done += part.length;
    }
    this.window = joined!;
  }

  /** The bytes from `offset` of the input on that one read gives, at most `most` of them. */
  private part(offset: number, most: number): Uint8Array {
    if (this.readBlob === undefined) throw new Error('this thread cannot read a file synchronously (FileReaderSync)');
    const read = this.ranges.readAt(offset, most);
    return read.take(this.readBlob(read.blob, read.start, read.end));
  }
}
