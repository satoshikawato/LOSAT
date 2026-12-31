import { toError } from 'losat/domain';
import { INFLATED_TOO_LARGE, type FileInflater, type Inflation } from 'losat/ports';
import { untilAborted } from '../../domain/until-aborted';
import { pageMemory } from './input-memory';
import { asStorageFull, isStorageFull, type BlockWriter } from './block-store';
// A source file named `.gz`, `.bz2` or `.zst` is inflated when it is opened (DW-45, line GZ), by the
// engine's own decoders through the FileInflater port (swebok-improve SW8 D2): the command line and
// the web app read such a file with the same code, so it inflates to the same bytes, or fails with
// the same sentence (`'x.fa.zst' is named .zst but is not zstd data (…); …`). The engine's name rule
// (makeblastdb's: the name ends in the suffix, in any case) decides; the inflated bytes are kept as
// a new File under the engine's plain name, which the card shows. The run's argv still names the file
// the user gave (`SearchDraft.nameOf`): the engine's run takes the bytes of its inputs, never a file,
// so the name is only what it writes where the command line writes a file name (the `Input:` line
// of outfmt 0 to 4 and 7, SAM's command line), and the bytes of a run equal the command line's on the
// shown command (line WQA's D21, 2026-11-23). Every member, stream or frame of a concatenated file is
// read (bgzip, pzstd, `cat`). A downloaded Example set (a gzip body) takes the same path in the Data
// worker, with its byte limit (WholeFileInflater, losat/ports: inflate.ts;
// infra/browser/example-downloader.ts).
// A `.bz2` name is read as well (Owner 2026-11-11, swebok-improve SW8 DECISIONS 51). It was refused
// from 2026-11-04 (line GZ decision 11) because the pure-JS bzip2 decoder of that time ran at
// 1.1 MB/s and held about 3x the inflated size; the engine's decoder has neither cost.

/** Bytes read from the file at once: the step of the share read. */
const SLICE_BYTES = 1024 * 1024;
/**
 * Bytes given to the engine at once where the inflated bytes are handed on or may pass a limit: gzip can hold a thousand times
 * its size, and what one call gives cannot be stopped nor handed on until it returns. `inflateToWriter` gives a whole slice:
 * its writer takes the bytes within the call.
 */
const PUSH_BYTES = 64 * 1024;
/** Inflated bytes gathered into one Blob part. */
const PART_BYTES = 8 * 1024 * 1024;

/** The inflation gave more than its limit of bytes. */
export class InflatedTooLargeError extends Error {
  constructor(maxBytes: number) {
    super(`the file inflates to more than ${maxBytes} bytes`);
    this.name = INFLATED_TOO_LARGE;
  }
}

/** Inflated chunks gathered into Blob parts of about PART_BYTES, up to a limit of bytes, and handed on as they come. */
class PartCollector {
  private readonly parts: Blob[] = [];
  private pending: Uint8Array[] = [];
  private pendingBytes = 0;
  private fresh: Uint8Array[] = [];
  private bytes = 0;
  private failure: { readonly error: unknown } | undefined;

  constructor(private readonly maxBytes: number) {}

  /** More than the limit came; the bytes past it are not kept. */
  get over(): boolean {
    return this.bytes > this.maxBytes;
  }

  /**
   * The chunk is copied: the engine's bytes are valid only during its call (ABI v2 §5). It is
   * called from within the engine's call, so it never throws (that would stop the instance): past
   * the limit it drops the chunk, and the caller ends the inflation after the call. A chunk that the
   * page has no memory for fails the next `take`.
   */
  add(chunk: Uint8Array): void {
    this.bytes += chunk.length;
    if (this.over || this.failure !== undefined) return;
    try {
      const kept = chunk.slice();
      this.fresh.push(kept);
      this.pending.push(kept);
      this.pendingBytes += kept.length;
      if (this.pendingBytes >= PART_BYTES) this.flush();
    } catch (error) {
      this.failure = { error };
    }
  }

  /** The chunks that came since the last call; throws the error of one that could not be kept. */
  take(): readonly Uint8Array[] {
    if (this.failure !== undefined) throw this.failure.error;
    const fresh = this.fresh;
    this.fresh = [];
    return fresh;
  }

  private flush(): void {
    if (this.pendingBytes === 0) return;
    this.parts.push(new Blob(this.pending as BlobPart[]));
    this.pending = [];
    this.pendingBytes = 0;
  }

  finish(): Blob[] {
    this.flush();
    return this.parts;
  }
}

export interface InflateOptions<T> {
  /** The most bytes that may come out; none when absent. */
  readonly maxBytes?: number;
  /** Takes the inflated bytes in order, as they come (`FirstRead.scanned`), and the signal, which also ends its wait for its turn. */
  readonly scan?: ((chunks: AsyncIterable<Uint8Array>, signal?: AbortSignal) => Promise<T>) | undefined;
  /** Told, after each range of the file, how many of the file's own bytes have been read, and its size. */
  readonly onRead?: ((read: number, size: number) => void) | undefined;
  /** Ends the inflation, also one that waits for the disk; the call then rejects with the signal's reason. */
  readonly signal?: AbortSignal | undefined;
}

/** What a scan came to: its answer or its error. */
export type Settled<T> = { readonly ok: true; readonly value: T } | { readonly ok: false; readonly error: unknown };

/** A file that was inflated, and what `InflateOptions.scan` found in its bytes on the way. */
export interface FirstRead<T> {
  readonly file: File;
  readonly scanned?: Settled<T>;
}

/**
 * The file inflated under its plain name, in one pass with `scan` when one is given; undefined when its name is plain. Throws
 * the engine's sentence when the data is not of the named compression (or is cut short, or empty), InflatedTooLargeError
 * once more than `maxBytes` bytes have come out, and InputMemoryError when the page has no memory for its bytes. A scan that fails does not end the inflation: the file is inflated to its
 * end, so that an error of the file is still the one reported, and the source can be read again with another reader.
 */
export async function inflateAndScan<T>(file: File, inflater: FileInflater, options: InflateOptions<T> = {}): Promise<FirstRead<T> | undefined> {
  const { maxBytes = Number.POSITIVE_INFINITY, scan, onRead, signal } = options;
  const collector = new PartCollector(maxBytes);
  const inflation = await inflater.open(file.name, (chunk) => collector.add(chunk));
  if (inflation === undefined) return undefined;
  // One that waited for its turn (FileInflater.open) may be unwanted by now: it waits for no scan.
  if (signal?.aborted === true) {
    await inflation.cancel();
    signal.throwIfAborted();
  }
  let failure: { readonly error: unknown } | undefined;
  const checkLimit = () => {
    if (collector.over) throw new InflatedTooLargeError(maxBytes);
  };
  async function* ranges(inflation: Inflation): AsyncGenerator<Uint8Array> {
    try {
      for (let start = 0; start < file.size; start += SLICE_BYTES) {
        signal?.throwIfAborted();
        const end = Math.min(start + SLICE_BYTES, file.size);
        const bytes = await untilAborted(pageMemory(async () => new Uint8Array(await file.slice(start, end).arrayBuffer())), signal);
        for (let at = 0; at < bytes.length; at += PUSH_BYTES) {
          await inflation.push(bytes.subarray(at, at + PUSH_BYTES));
          checkLimit();
          yield* await pageMemory(() => collector.take());
        }
        onRead?.(end, file.size);
      }
      signal?.throwIfAborted();
      await inflation.end();
      checkLimit();
      yield* await pageMemory(() => collector.take());
    } catch (error) {
      failure = { error };
      throw error;
    } finally {
      // An inflation that stopped early (a file that could not be read, over its limit, or no longer wanted) is freed.
      await inflation.cancel();
    }
  }
  const pass = ranges(inflation);
  // The scan gets no `return`: when it stops at an error, the pass goes on below.
  const chunks: AsyncIterable<Uint8Array> = { [Symbol.asyncIterator]: () => ({ next: () => pass.next() }) };
  // A scan that is stopped while it waits for its turn fails at once, and the pass below then cancels the inflation.
  const scanned = scan === undefined ? undefined : await settled(scan(chunks, signal));
  while (failure === undefined && (await pass.next()).done !== true);
  if (failure !== undefined) throw (failure as { readonly error: unknown }).error;
  const plain = await pageMemory(() => new File(collector.finish(), inflation.plainName, { type: 'text/plain' }));
  return scanned === undefined ? { file: plain } : { file: plain, scanned };
}

async function settled<T>(work: Promise<T>): Promise<Settled<T>> {
  try {
    return { ok: true, value: await work };
  } catch (error) {
    return { ok: false, error };
  }
}

/** The file inflated under its plain name (`inflateAndScan`), or the file itself when its name is plain. */
export async function inflateFile(file: File, inflater: FileInflater, maxBytes = Number.POSITIVE_INFINITY): Promise<File> {
  return (await inflateAndScan(file, inflater, { maxBytes }))?.file ?? file;
}

/**
 * The first `maxBytes` bytes that a compressed file inflates to, reading no more of it than they need; undefined when its name is
 * plain. `signal` ends the inflation, also one that waits for the disk.
 */
export async function inflateHead(file: File, inflater: FileInflater, maxBytes: number, signal?: AbortSignal): Promise<Uint8Array | undefined> {
  const head = new Uint8Array(maxBytes);
  let bytes = 0;
  const inflation = await inflater.open(file.name, (chunk) => {
    const taken = chunk.subarray(0, maxBytes - bytes);
    head.set(taken, bytes);
    bytes += taken.length;
  });
  if (inflation === undefined) return undefined;
  try {
    for (let start = 0; start < file.size && bytes < maxBytes; start += PUSH_BYTES) {
      await inflation.push(new Uint8Array(await untilAborted(file.slice(start, start + PUSH_BYTES).arrayBuffer(), signal)));
    }
    // The whole file was read for less than asked for: its last bytes may come at the end.
    if (bytes < maxBytes) await inflation.end();
  } finally {
    await inflation.cancel();
  }
  return head.slice(0, bytes);
}

/**
 * Inflates a compressed file directly into a `BlockWriter` (OPFS session storage) in chunks so
 * inflated bytes are never held in JS memory. Returns `undefined` when the file name is plain.
 * An inflation that `signal` ends leaves no block.
 */
export async function inflateToWriter(
  file: File,
  inflater: FileInflater,
  openWriter: () => Promise<BlockWriter>,
  { maxBytes = Number.POSITIVE_INFINITY, signal }: Pick<InflateOptions<never>, 'maxBytes' | 'signal'> = {},
): Promise<{ readonly plainName: string; readonly size: number } | undefined> {
  let writer: BlockWriter | undefined;
  let bytes = 0;
  let failure: Error | undefined;
  const inflation = await inflater.open(file.name, (chunk) => {
    if (failure !== undefined) return;
    bytes += chunk.length;
    if (bytes > maxBytes) {
      failure = new InflatedTooLargeError(maxBytes);
      return;
    }
    try {
      writer!.append(chunk);
    } catch (error) {
      failure = isStorageFull(error) ? asStorageFull(error) : toError(error);
    }
  });
  if (inflation === undefined) return undefined;
  const checkFailure = () => {
    if (failure !== undefined) throw failure;
  };
  try {
    // One that waited for its turn (FileInflater.open) may be unwanted by now.
    signal?.throwIfAborted();
    writer = await openWriter();
    for (let start = 0; start < file.size; start += SLICE_BYTES) {
      signal?.throwIfAborted();
      const end = Math.min(start + SLICE_BYTES, file.size);
      await inflation.push(new Uint8Array(await untilAborted(file.slice(start, end).arrayBuffer(), signal)));
      checkFailure();
    }
    await inflation.end();
    checkFailure();
    const size = await writer.seal();
    return { plainName: inflation.plainName, size };
  } catch (error) {
    await writer?.discard().catch(() => undefined);
    throw error;
  } finally {
    await inflation.cancel();
  }
}
