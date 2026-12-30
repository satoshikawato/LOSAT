// The input of a check, read ahead. The thread that gives the check reads the windows of the input into memory that it shares
// with the check's worker, the next one while the engine works on the one before, so that the engine seldom waits. A thread that
// sleeps in each read is moved from processor to processor, and on some machines each of them runs slowly at first: the check
// of a 2 GB file took 22 s so, and 13 to 17 s with its windows read ahead (measured 2026-12-30).
//
// There are two windows. The worker asks for one by a message, which leaves it during the engine's synchronous call, and waits
// on the window's word. Each window has at most one read at a time, and no other is asked for before that one has ended, so
// the bytes under READ are those of the window that was asked for last.
import { checkRange, type BlobRanges, type RangeSource } from './input-source.js';

/** The words of the two windows: 0 while one is read. */
const READ = 1;
const FAILED = 2;
const SLOTS = 2;
/** The bytes before the first window. */
const HEADER_BYTES = 64;

/** A read that failed: of the window from `window` on, at the byte `at` of the input. */
interface FailedRead {
  readonly window: number;
  readonly at: number;
  readonly error: unknown;
}

/** The memory for a check of `ranges`, no longer than the input; undefined where there is none to share. */
function sharedWindows({ windowBytes, size }: BlobRanges): SharedArrayBuffer | undefined {
  if (typeof SharedArrayBuffer !== 'function' || globalThis.crossOriginIsolated === false) return undefined;
  try {
    return new SharedArrayBuffer(HEADER_BYTES + Math.min(SLOTS * windowBytes, size));
  } catch {
    return undefined;
  }
}

/** The side that reads: one for each check that a worker is given. */
export class ReadAhead {
  /** Ends with the last read that was asked for: they run one after the other, so that one buffer is held at a time. */
  private reading: Promise<void> = Promise.resolve();
  /** The last read of each window, if it failed. */
  private readonly failures: (FailedRead | undefined)[] = [];
  private ended = false;

  private constructor(private readonly ranges: BlobRanges, readonly shared: SharedArrayBuffer) {}

  /**
   * Undefined where the threads of the page can share no memory (it is not cross-origin isolated), or the browser has none for
   * the windows: the worker then reads the Blobs itself (BlobSource). Nothing else decides which of the two reads an input.
   */
  static of(ranges: BlobRanges): ReadAhead | undefined {
    const shared = sharedWindows(ranges);
    return shared && new ReadAhead(ranges, shared);
  }

  /** Reads the first windows, with which SharedSource begins. */
  start(): void {
    const { windowBytes, size } = this.ranges;
    this.read(0, 0);
    if (windowBytes < size) this.read(1, windowBytes);
  }

  /** Reads the window from `window` on into `slot`. */
  read(slot: number, window: number): void {
    this.reading = this.reading.then(() => this.fill(slot, window));
  }

  /** The failure of the read of the window from `window` on, which the worker met. */
  failureOf(window: number): FailedRead | undefined {
    return this.failures.find((failure) => failure?.window === window);
  }

  /** Reads no more. The worker has answered its check, or has been ended. */
  end(): void {
    this.ended = true;
  }

  private async fill(slot: number, window: number): Promise<void> {
    const { ranges, shared, failures } = this;
    const length = Math.min(ranges.windowBytes, ranges.size - window);
    let done = 0;
    failures[slot] = undefined;
    try {
      const into = new Uint8Array(shared, HEADER_BYTES + slot * ranges.windowBytes, length);
      while (done < length) {
        if (this.ended) return;
        const { blob, start, end, take } = ranges.readAt(window + done, length - done);
        const bytes = new Uint8Array(await blob.slice(start, end).arrayBuffer());
        const part = take(bytes);
        into.set(part, done);
        done += part.length;
        // The memory of the read goes now, not when the browser next looks for garbage.
        (bytes.buffer as { transfer?: (size: number) => ArrayBuffer }).transfer?.(0);
      }
    } catch (error) {
      failures[slot] = { window, at: window + done, error };
    }
    const state = new Int32Array(shared, 0, SLOTS);
    Atomics.store(state, slot, failures[slot] === undefined ? READ : FAILED);
    Atomics.notify(state, slot);
  }
}

/** The engine's side, on the check's worker. It is made when the other side starts. */
export class SharedSource implements RangeSource {
  readonly size: number;
  unread = 0;
  failed = false;
  private readonly state: Int32Array;
  /** Where the window begins that each slot holds or is to get; -1 for none. */
  private readonly windows: [number, number];
  /** The slot that the engine reads. */
  private slot: 0 | 1 = 0;

  /** `ask` has the other side read a window (`ReadAhead.read`). */
  constructor(
    private readonly ranges: BlobRanges,
    private readonly shared: SharedArrayBuffer,
    private readonly ask: (slot: number, window: number) => void,
  ) {
    this.size = ranges.size;
    this.state = new Int32Array(shared, 0, SLOTS);
    this.windows = [0, ranges.windowBytes < this.size ? ranges.windowBytes : -1];
  }

  read(offset: number, into: Uint8Array): void {
    checkRange(this.size, offset, into.length);
    const { windowBytes } = this.ranges;
    for (let done = 0; done < into.length; ) {
      const from = offset + done;
      const window = from - (from % windowBytes);
      if (this.windows[this.slot] !== window) this.turnTo(window);
      const end = Math.min(window + windowBytes, this.size);
      if (this.stateOf(this.slot) !== READ) {
        this.failed = true;
        this.unread = window;
        // The other side has the error of the read, and gives it to the caller of the check.
        throw new Error('the input could not be read');
      }
      this.unread = Math.max(this.unread, end);
      const part = new Uint8Array(this.shared, HEADER_BYTES + this.slot * windowBytes + from - window, Math.min(into.length - done, end - from));
      into.set(part, done);
      done += part.length;
    }
  }

  /** Makes `window` the one that the engine reads, and has the one after it read into the other slot. */
  private turnTo(window: number): void {
    const other = this.slot === 0 ? 1 : 0;
    if (this.windows[other] === window) this.slot = other;
    else this.fill(this.slot, window);
    const next = window + this.ranges.windowBytes;
    const free = this.slot === 0 ? 1 : 0;
    if (next < this.size && this.windows[free] !== next) this.fill(free, next);
  }

  private fill(slot: 0 | 1, window: number): void {
    // A read that still ran would write over the new one. Whether it failed is nothing to the engine, which did not ask for it.
    if (this.windows[slot] >= 0) this.stateOf(slot);
    this.windows[slot] = window;
    Atomics.store(this.state, slot, 0);
    this.ask(slot, window);
  }

  /** READ or FAILED, once the read of `slot` has ended. */
  private stateOf(slot: 0 | 1): number {
    Atomics.wait(this.state, slot, 0);
    return Atomics.load(this.state, slot);
  }
}
