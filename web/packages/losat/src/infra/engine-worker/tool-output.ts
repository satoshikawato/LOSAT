// Where the output of a tool run goes on the main thread (D-WW3-6; line NP WW3a, 2026-11-22): the Engine worker posts the
// run's standard output, standard error and file frames as the tool writes them, and the Gateway hands each to this router,
// which gives it to the caller's sink, or, for a stream without one, keeps it as a Blob. A stream without a sink is never
// joined into one array: it is a list of chunks that become a Blob (a browser may keep a large Blob out of the page's
// memory); a stream with one keeps nothing.
//
// The calls come in order and one at a time: every chunk and frame is queued behind the one before, and a sink's call is
// awaited before the next call of the router. The chunks of a stream with a sink that queue one after another go to it in
// one call, up to `SINK_PIECE` bytes: a tool that writes a line at a time (blastdbcmd writes a line of its standard error
// for each ID of -entry_batch that it does not find) waits for one call of the sink, not for one a line, while the sink
// is behind. The engine does not wait for the router: the worker stops it while more
// than the credit's limit of the bytes that it posted wait for the sinks (tool-credit.ts, D-WW3-11), where the page can
// share memory with the worker; without that, the events queue here until the sink has taken them.
//
// A file has POSIX semantics (D-WW3-9): a frame of bytes carries the offset at which they are written, and a truncate
// frame sets the file's length. The default collection keeps the file's exact bytes for writes at any offset.
//
// The files that the run writes in its directory (makeblastdb's) come as frames of their own (`directoryFrame`), whose names
// come with their ends. They go to `ToolSinks.onDirectoryFile`; without it, each is a Blob until the run has ended, and is
// then offered to `onFile` under its name, or is one of `files`.
import type { DirectoryFrame, ToolFrame } from '../../domain/tool-frames.js';
import type { ToolDirectoryFileSink, ToolFile, ToolFileSink, ToolSinks } from '../../ports/engine.js';
import { postedBytes } from './tool-credit.js';

/** Bytes that a collected stream holds as chunks before they are folded into its Blob. */
export const BLOB_FOLD_BYTES = 32 * 1024 * 1024;
/** The most bytes of a collected file of the directory that one call of an `onFile` sink takes. */
const OFFER_PIECE = 1024 * 1024;
/** The most bytes of the chunks of a stream that one call of its sink takes together; a larger chunk goes alone. */
export const SINK_PIECE = 1024 * 1024;
/** The most zero bytes that a hole of a collected file puts in one piece. */
const ZEROS_PIECE = 1024 * 1024;
const ZEROS = new Uint8Array(ZEROS_PIECE);

/** What the router tells the page's side of the run's credit (tool-credit.ts, `ToolCreditPage`). */
export interface ToolCredit {
  /** `bytes` that the worker posted have been handled. */
  take(bytes: number): void;
}

/**
 * The bytes of a collected stream or file as a Blob. Appended chunks wait in a list and are folded into the Blob at
 * `BLOB_FOLD_BYTES` (`new Blob([blob, ...chunks])` shares the earlier Blob's data), so that a large output is not held as
 * thousands of arrays and is never joined into one array. A write before the end, a truncate and a write past the end
 * (zero bytes between) rebuild the Blob from slices of itself (`Blob.slice`), without reading its bytes into the page.
 */
class CollectedBlob {
  private blob = new Blob([]);
  private chunks: BlobPart[] = [];
  private pending = 0;
  private length = 0;

  /** The bytes at the end. */
  append(chunk: Uint8Array): void {
    this.chunks.push(chunk as BlobPart);
    this.pending += chunk.length;
    this.length += chunk.length;
    if (this.pending >= BLOB_FOLD_BYTES) this.fold();
  }

  /** `chunk` at `offset`: an append at the end, a hole of zero bytes before a write past the end, an overwrite before it. */
  write(chunk: Uint8Array, offset: number): void {
    if (offset > this.length) this.zeros(offset - this.length);
    if (offset >= this.length) {
      this.append(chunk);
      return;
    }
    this.fold();
    const end = offset + chunk.length;
    const parts: BlobPart[] = [this.blob.slice(0, offset), chunk as BlobPart];
    if (end < this.length) parts.push(this.blob.slice(end));
    this.blob = new Blob(parts);
    this.length = Math.max(this.length, end);
  }

  /** The length becomes `length`: cut, or with zero bytes added. */
  truncate(length: number): void {
    if (length > this.length) {
      this.zeros(length - this.length);
      return;
    }
    if (length === this.length) return;
    this.fold();
    this.blob = this.blob.slice(0, length);
    this.length = length;
  }

  finish(): Blob {
    this.fold();
    return this.blob;
  }

  /** `count` zero bytes at the end, in pieces of a megabyte that share one array. */
  private zeros(count: number): void {
    for (let left = count; left > 0; left -= ZEROS_PIECE) this.append(ZEROS.subarray(0, Math.min(left, ZEROS_PIECE)));
  }

  private fold(): void {
    if (this.chunks.length === 0) return;
    this.blob = new Blob([this.blob, ...this.chunks]);
    this.chunks = [];
    this.pending = 0;
  }
}

/** The bytes of a posted frame as a sink takes them: the post moved their buffer, which is never a shared one. */
const ofSink = (bytes: Uint8Array) => bytes as Uint8Array<ArrayBuffer>;

interface OpenFile {
  readonly name: string;
  readonly sink: ToolFileSink | undefined;
  readonly collected: CollectedBlob | undefined;
  ended: boolean;
}

/** A file of the run's directory whose name has not come. */
interface OpenDirectoryFile {
  readonly sink: ToolDirectoryFileSink | undefined;
  readonly collected: CollectedBlob | undefined;
}

/** What a finished run gave to no sink. */
export interface ToolCollected {
  readonly stdout: Blob;
  readonly stderr: Blob;
  readonly files: readonly ToolFile[];
}

/** The chunks of a stream that wait at the end of the queue for one call of its sink, and their bytes. */
interface WaitingChunks {
  readonly stream: 'stdout' | 'stderr';
  readonly chunks: Uint8Array[];
  bytes: number;
}

/** `chunks`, of `bytes` together, in one array: the one chunk itself, or a new array. */
function joined(chunks: readonly Uint8Array[], bytes: number): Uint8Array {
  if (chunks.length === 1) return chunks[0]!;
  const all = new Uint8Array(bytes);
  let at = 0;
  for (const chunk of chunks) {
    all.set(chunk, at);
    at += chunk.length;
  }
  return all;
}

export class ToolOutputRouter {
  private tail: Promise<void> = Promise.resolve();
  /** The chunks of a stream with a sink queued last, which a chunk of the same stream joins (`SINK_PIECE`). */
  private waiting: WaitingChunks | undefined;
  private failure: { readonly error: unknown } | undefined;
  private readonly stdoutBlob = new CollectedBlob();
  private readonly stderrBlob = new CollectedBlob();
  private readonly files = new Map<number, OpenFile>();
  private readonly directoryFiles = new Map<number, OpenDirectoryFile>();
  /** The files of the directory that went to no `onDirectoryFile`, in the order of their ends (the byte order of their names). */
  private readonly named: ToolFile[] = [];

  /**
   * `failed` is told once, with the first error of a sink or of the frames (the Gateway cancels the run). `credit` takes the
   * bytes of each chunk and frame once the router has handled it: its sink call settled, it went into a Blob, or it was
   * dropped after a failure.
   */
  constructor(
    private readonly sinks: ToolSinks | undefined,
    private readonly failed: (error: unknown) => void,
    private readonly credit?: ToolCredit,
  ) {}

  /** A chunk of the tool's standard output; the router owns it from here. */
  stdout(chunk: Uint8Array): void {
    this.chunk('stdout', chunk, this.sinks?.onStdout, this.stdoutBlob);
  }

  /** A chunk of the tool's standard error; the router owns it from here. */
  stderr(chunk: Uint8Array): void {
    this.chunk('stderr', chunk, this.sinks?.onStderr, this.stderrBlob);
  }

  /**
   * A chunk of `stream`: into its Blob without a sink; with one, with the chunks of the stream that wait at the end of the
   * queue where they stay within `SINK_PIECE` bytes, else in a call of its own.
   */
  private chunk(stream: WaitingChunks['stream'], chunk: Uint8Array, sink: ((chunk: Uint8Array) => void | Promise<void>) | undefined, blob: CollectedBlob): void {
    if (sink === undefined) {
      this.queue(() => blob.append(chunk), chunk.length);
      return;
    }
    const last = this.waiting;
    if (last?.stream === stream && last.bytes + chunk.length <= SINK_PIECE) {
      last.chunks.push(chunk);
      last.bytes += chunk.length;
      return;
    }
    const waiting: WaitingChunks = { stream, chunks: [chunk], bytes: chunk.length };
    this.queue(() => sink(joined(waiting.chunks, waiting.bytes)), () => waiting.bytes, waiting);
  }

  /** A frame of stream 12: the beginning, bytes, truncation or end of a file. */
  frame(frame: ToolFrame): void {
    this.queue(() => this.apply(frame), postedBytes(frame));
  }

  /** A frame of a file of the run's directory. */
  directoryFrame(frame: DirectoryFrame): void {
    this.queue(() => this.applyDirectory(frame), postedBytes(frame));
  }

  /**
   * Waits until every chunk and frame has been taken, and returns what went to no sink. Rejects with the first error of a sink
   * or of the frames, or when a file is still open (a run that ended in its status closed every file, ABI v2 §5).
   */
  async finish(): Promise<ToolCollected> {
    await this.tail;
    if (this.failure !== undefined) throw this.failure.error;
    const [unnamed] = this.directoryFiles.keys();
    if (unnamed !== undefined) throw new Error(`the tool run ended without the name of file ${unnamed} of its directory`);
    const open = [...this.files.entries()].find(([, file]) => !file.ended);
    if (open !== undefined) throw new Error(`the tool run ended with its file ${open[0]} (${open[1].name}) still open`);
    const collected = [...this.files.entries()]
      .sort(([a], [b]) => a - b)
      .flatMap(([, file]) => (file.collected === undefined ? [] : [{ name: file.name, file: file.collected.finish() }]))
      .concat(this.named);
    return { stdout: this.stdoutBlob.finish(), stderr: this.stderrBlob.finish(), files: collected };
  }

  /**
   * The run ended without its status (a failure, a cancel): drops what is queued behind the call in progress, and tells each
   * sink of an open file (`ToolFileSink.abort`). A sink's own error here is not reported: the run's error is.
   */
  abort(reason: unknown): Promise<void> {
    this.failure ??= { error: reason };
    this.waiting = undefined;
    this.tail = this.tail.then(() => this.abortOpen(reason));
    return this.tail;
  }

  /**
   * Queues `work` for `size` posted bytes, which the credit takes when the work is done or dropped; `waiting`: the chunks
   * that it gives to a sink, which later chunks join until it begins.
   */
  private queue(work: () => void | Promise<void>, size: number | (() => number), waiting?: WaitingChunks): void {
    this.waiting = waiting;
    this.tail = this.tail.then(async () => {
      if (this.waiting === waiting) this.waiting = undefined;
      try {
        if (this.failure !== undefined) return;
        try {
          await work();
        } catch (error) {
          this.failure = { error };
          this.failed(error);
          await this.abortOpen(error);
        }
      } finally {
        this.credit?.take(typeof size === 'number' ? size : size());
      }
    });
  }

  /** After a failure: the files that a sink holds open are told, once. */
  private async abortOpen(reason: unknown): Promise<void> {
    for (const file of this.files.values()) {
      if (file.ended || file.sink?.abort === undefined) continue;
      file.ended = true;
      try {
        await file.sink.abort(reason);
      } catch {
        // The first error is the one to report.
      }
    }
    const directoryFiles = [...this.directoryFiles.values()];
    this.directoryFiles.clear();
    for (const { sink } of directoryFiles) {
      try {
        await sink?.abort?.(reason);
      } catch {
        // As above.
      }
    }
  }

  private async applyDirectory(frame: DirectoryFrame): Promise<void> {
    if (frame.kind === 'begin') {
      if (this.directoryFiles.has(frame.number)) throw new Error(`the tool run began file ${frame.number} of its directory twice`);
      const sink = await this.sinks?.onDirectoryFile?.();
      this.directoryFiles.set(frame.number, { sink, collected: sink === undefined ? new CollectedBlob() : undefined });
      return;
    }
    const file = this.directoryFiles.get(frame.number);
    if (file === undefined) throw new Error(`the tool run sent a frame of file ${frame.number} of its directory, which is not open`);
    const { sink, collected } = file;
    if (frame.kind === 'bytes') {
      if (sink === undefined) collected!.write(frame.bytes, frame.offset);
      else await sink.write(ofSink(frame.bytes), frame.offset);
      return;
    }
    if (frame.kind === 'truncate') {
      if (sink === undefined) collected!.truncate(frame.length);
      else await sink.truncate(frame.length);
      return;
    }
    this.directoryFiles.delete(frame.number);
    if (frame.kind === 'drop') await sink?.drop();
    else if (sink === undefined) await this.offer(frame.name, collected!.finish());
    else await sink.close(frame.name);
  }

  /** Gives a collected file of the directory to the sink that `onFile` has for its name, or keeps it among the files. */
  private async offer(name: string, file: Blob): Promise<void> {
    const sink = await this.sinks?.onFile?.(name);
    if (sink === undefined) {
      this.named.push({ name, file });
      return;
    }
    try {
      for (let at = 0; at < file.size; at += OFFER_PIECE) {
        const piece = new Uint8Array(await file.slice(at, at + OFFER_PIECE).arrayBuffer());
        this.goOn();
        await sink.write(piece, at);
      }
      this.goOn();
      await sink.close();
    } catch (error) {
      await Promise.resolve(sink.abort?.(error)).catch(() => undefined);
      throw error;
    }
  }

  /** Throws the failure that came (a cancel) while a file was on its way to its sink piece by piece. */
  private goOn(): void {
    if (this.failure !== undefined) throw this.failure.error;
  }

  private async apply(frame: ToolFrame): Promise<void> {
    if (frame.kind === 'begin') {
      if (this.files.has(frame.number)) throw new Error(`the tool run began its file ${frame.number} twice`);
      const sink = await this.sinks?.onFile?.(frame.name);
      this.files.set(frame.number, {
        name: frame.name,
        sink,
        collected: sink === undefined ? new CollectedBlob() : undefined,
        ended: false,
      });
      return;
    }
    const file = this.files.get(frame.number);
    if (file === undefined) throw new Error(`the tool run sent a frame of its file ${frame.number}, which it did not begin`);
    if (file.ended) throw new Error(`the tool run sent a frame of its file ${frame.number} (${file.name}) after its end`);
    if (frame.kind === 'bytes') {
      if (file.sink === undefined) file.collected!.write(frame.bytes, frame.offset);
      else await file.sink.write(ofSink(frame.bytes), frame.offset);
      return;
    }
    if (frame.kind === 'truncate') {
      if (file.sink === undefined) file.collected!.truncate(frame.length);
      else await file.sink.truncate(frame.length);
      return;
    }
    file.ended = true;
    await file.sink?.close();
  }
}
