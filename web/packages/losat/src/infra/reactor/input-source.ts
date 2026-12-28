// Where the engine reads the bytes of an input from while it registers it (InputSource, ports/input-check.ts): an array, the
// pieces that a message moved to the Engine worker (a run's), or ranges of Blobs read when they are asked for (a check's).
import type { InputSource } from '../../ports/input-check.js';

/** The most bytes of a Blob that a BlobSource reads at once, and holds: 16 MiB. */
export const BLOB_WINDOW_BYTES = 16 * 1024 * 1024;

/** Reads the bytes `start` to `end` of a Blob, synchronously (on a worker: `FileReaderSync`). */
export type BlobReader = (blob: Blob, start: number, end: number) => Uint8Array;

interface FileReaderSyncLike {
  readAsArrayBuffer(blob: Blob): ArrayBuffer;
}

/**
 * The browser's synchronous read of a Blob, which dedicated workers have (the Data worker, the Engine worker and the
 * thread workers of every browser); undefined elsewhere (the main thread, Node).
 */
export function fileReaderSync(): BlobReader | undefined {
  const Reader = (globalThis as { FileReaderSync?: new () => FileReaderSyncLike }).FileReaderSync;
  if (Reader === undefined) return undefined;
  const reader = new Reader();
  return (blob, start, end) => new Uint8Array(reader.readAsArrayBuffer(blob.slice(start, end)));
}

/** Where each of parts of these lengths ends, when they follow each other. */
function endsOf(lengths: readonly number[]): Float64Array {
  const ends = new Float64Array(lengths.length);
  let end = 0;
  for (const [i, length] of lengths.entries()) ends[i] = end += length;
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
function checkRange(size: number, offset: number, length: number): void {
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

/** The bytes `start` to `end` of a Blob. */
export interface BlobRange {
  readonly blob: Blob;
  readonly start: number;
  readonly end: number;
}

/**
 * An input made of ranges of Blobs that follow each other, none empty. It holds the bytes it read last, at most `windowBytes`,
 * so that an input no larger is read once, however often and in whatever windows the engine reads it.
 */
export class BlobSource implements InputSource {
  readonly size: number;
  /** Where the read that failed began, if one did; else the end of the bytes read so far. */
  unread = 0;
  private readonly ends: Float64Array;
  private window: Uint8Array = new Uint8Array();
  /** Where `window` is in the input. */
  private at = 0;

  /** `readBlob`: FileReaderSync, so a dedicated worker, unless another reader is given. */
  constructor(
    private readonly ranges: readonly BlobRange[],
    private readonly readBlob: BlobReader | undefined = fileReaderSync(),
    private readonly windowBytes: number = BLOB_WINDOW_BYTES,
  ) {
    this.ends = endsOf(ranges.map(({ start, end }) => end - start));
    this.size = this.ends.at(-1) ?? 0;
  }

  read(offset: number, into: Uint8Array): void {
    checkRange(this.size, offset, into.length);
    for (let done = 0; done < into.length; ) {
      const from = offset + done;
      if (from < this.at || from >= this.at + this.window.length) this.fill(from);
      const part = this.window.subarray(from - this.at, from - this.at + into.length - done);
      into.set(part, done);
      done += part.length;
    }
  }

  /** Reads the window that starts at `offset`: of one range as the browser gives it, of several joined. */
  private fill(offset: number): void {
    // The last window goes before the next one is read.
    this.window = new Uint8Array();
    this.at = offset;
    const length = Math.min(this.windowBytes, this.size - offset);
    let joined: Uint8Array | undefined;
    for (let done = 0, i = partAt(this.ends, offset); done < length; i++) {
      const part = this.part(i, offset + done, length - done);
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

  /** The bytes of range `i` from `offset` of the input on, at most `most` of them. */
  private part(i: number, offset: number, most: number): Uint8Array {
    const { blob, end } = this.ranges[i]!;
    const from = end - (this.ends[i]! - offset);
    const to = Math.min(end, from + most);
    const { unread } = this;
    this.unread = offset;
    if (this.readBlob === undefined) throw new Error('this thread cannot read a file synchronously (FileReaderSync)');
    const bytes = this.readBlob(blob, from, to);
    if (bytes.length !== to - from) throw new Error(`a file gave ${bytes.length} of the ${to - from} bytes read`);
    this.unread = Math.max(unread, offset + bytes.length);
    return bytes;
  }
}
