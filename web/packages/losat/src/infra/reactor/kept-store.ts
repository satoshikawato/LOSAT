// PROTOTYPE (line WEBREAD): the run's kept bytes as a page cache. See webread-20261231/DESIGN.md.

/** The bytes of a page of a file, and of a frame that keeps one. */
export const PAGE_BYTES = 64 * 1024;
/** The memory that a run keeps from its start on, for each of its threads. */
export const KEEP_BYTES = 8 * 1024 * 1024;
/** The most that a run keeps, once it reads again what it let go. */
export const STORE_BYTES = 1024 * 1024 * 1024;
/** The most bytes that one read of a Blob takes ahead. */
export const AHEAD_BYTES = 8 * 1024 * 1024;
export const WAIT_SLICE_MS = 100;

// The Int32 words of the store: its own first.
const THREADS = 0;
const FILES = 1;
const PAGES = 2;
const FRAMES = 3;
const HIGH = 4;
const LIMIT = 5;
const HAND = 6;
const EVICTED = 7;
const WAITING = 8;
const HEAD_INTS = 16;
// A page's word: 0 (never kept), FILLING, a frame plus 1 (kept there), or -2 less the store's count of evictions when it went.
const FILLING = -1;
const COUNT = 0x3fffffff;
// A frame's words: its page, the readers that copy from it (-1: a thread has it for itself), its uses, the read-ahead that read it (pages).
const PAGE = 0;
const PINS = 1;
const USES = 2;
const AHEAD = 3;
const FRAME_INTS = 4;
const MOST_USES = 3;

export type PieceRead = (start: number, end: number) => Uint8Array;
export type PiecePut = (bytes: Uint8Array, at: number) => void;

function layoutOf(files: number, pages: number, frames: number) {
  const pagesAt = HEAD_INTS + files + 1;
  const framesAt = pagesAt + pages;
  const ints = framesAt + frames * FRAME_INTS;
  const bytesAt = Math.ceil((4 * ints) / PAGE_BYTES) * PAGE_BYTES;
  return { pagesAt, framesAt, ints, bytesAt, bytes: bytesAt + frames * PAGE_BYTES };
}

const pagesOf = (size: number) => Math.ceil(size / PAGE_BYTES);

export function makeStore(sizes: readonly number[], threads: number, shared: boolean, most = STORE_BYTES): ArrayBuffer | SharedArrayBuffer {
  if (!Number.isInteger(threads) || threads < 1) throw new Error(`a run has 1 thread or more, not ${threads}`);
  const pages = sizes.reduce((sum, size) => sum + pagesOf(size), 0);
  let frames = Math.min(pages, Math.max(most, threads * KEEP_BYTES) / PAGE_BYTES);
  let buffer: ArrayBuffer | SharedArrayBuffer;
  for (;;) {
    const { bytes } = layoutOf(sizes.length, pages, frames);
    try {
      buffer = shared ? new SharedArrayBuffer(bytes) : new ArrayBuffer(bytes);
      break;
    } catch (error) {
      if (frames <= KEEP_BYTES / PAGE_BYTES) throw error;
      frames = Math.ceil(frames / 2);
    }
  }
  const ints = new Int32Array(buffer, 0, HEAD_INTS + sizes.length + 1);
  ints[THREADS] = threads;
  ints[FILES] = sizes.length;
  ints[PAGES] = pages;
  ints[FRAMES] = frames;
  ints[LIMIT] = Math.min(frames, (threads * KEEP_BYTES) / PAGE_BYTES);
  let page = 0;
  sizes.forEach((size, file) => {
    ints[HEAD_INTS + file] = page;
    page += pagesOf(size);
  });
  ints[HEAD_INTS + sizes.length] = page;
  return buffer;
}

export class KeptStore {
  private readonly ints: Int32Array;
  private readonly bytes: Uint8Array;
  private readonly shared: boolean;
  private readonly frames: number;
  private readonly pagesAt: number;
  private readonly framesAt: number;
  private readonly mostAhead: number;
  /** The page of each file that this thread's last read of it ended in: its use counts once. */
  private readonly last = new Map<number, number>();

  constructor(buffer: ArrayBuffer | SharedArrayBuffer) {
    const head = new Int32Array(buffer, 0, HEAD_INTS);
    this.frames = head[FRAMES]!;
    const layout = layoutOf(head[FILES]!, head[PAGES]!, this.frames);
    if (buffer.byteLength !== layout.bytes) throw new Error("a run's store is made by makeStore for its files and threads");
    this.ints = new Int32Array(buffer, 0, layout.ints);
    this.bytes = new Uint8Array(buffer, layout.bytesAt);
    this.pagesAt = layout.pagesAt;
    this.framesAt = layout.framesAt;
    this.shared = typeof SharedArrayBuffer === 'function' && buffer instanceof SharedArrayBuffer;
    this.mostAhead = Math.min(AHEAD_BYTES, (head[THREADS]! * KEEP_BYTES) / 8) / PAGE_BYTES;
  }

  get keptBytes(): number {
    return Math.min(this.frames, Atomics.load(this.ints, HIGH)) * PAGE_BYTES;
  }

  get waiting(): number {
    return Atomics.load(this.ints, WAITING);
  }

  leave(): void {}

  forget(_file: number): void {}

  read(file: number, size: number, start: number, end: number, read: PieceRead, put: PiecePut): void {
    const { ints } = this;
    const first = this.pagesAt + ints[HEAD_INTS + file]!;
    const lastPage = this.last.get(file) ?? -1;
    for (let at = start; at < end; ) {
      const page = Math.floor(at / PAGE_BYTES);
      const word = Atomics.load(ints, first + page);
      if (word > 0) {
        const until = Math.min(end, (page + 1) * PAGE_BYTES);
        if (this.take(first + page, word, at - page * PAGE_BYTES, until - at, put, at - start, page !== lastPage)) at = until;
        continue;
      }
      if (word === FILLING) {
        if (!this.fillAfter(first, page, size, read)) this.wait(first + page);
        continue;
      }
      if (Atomics.compareExchange(ints, first + page, word, FILLING) !== word) continue;
      this.missed(word);
      const ahead = this.aheadOf(first, page);
      const stop = this.claim(first, page + 1, Math.max(pagesOf(end), ahead > 0 ? page + ahead : 0), size);
      const data = this.fill(first, page, stop, ahead, size, read);
      const until = Math.min(end, page * PAGE_BYTES + data.length);
      put(data.subarray(at - page * PAGE_BYTES, until - page * PAGE_BYTES), at - start);
      release(data);
      at = until;
    }
    if (end > start) this.last.set(file, Math.floor((end - 1) / PAGE_BYTES));
  }

  /** The pages that a read from `page`, which is not kept, takes: 0 for a read elsewhere, else twice what read the page before. */
  private aheadOf(first: number, page: number): number {
    if (page === 0) return 1;
    const before = Atomics.load(this.ints, first + page - 1);
    if (before === FILLING) return this.mostAhead;
    if (before <= 0) return 0;
    const ahead = this.ints[this.framesAt + (before - 1) * FRAME_INTS + AHEAD]!;
    return Math.min(this.mostAhead, Math.max(1, 2 * ahead));
  }

  /** Claims the pages from `from` on that no thread keeps or reads, up to `until`; returns the end of the claim. */
  private claim(first: number, from: number, until: number, size: number): number {
    const { ints } = this;
    const stop = Math.min(until, pagesOf(size));
    let page = from;
    for (; page < stop; page++) {
      const word = Atomics.load(ints, first + page);
      if (word > 0 || word === FILLING || Atomics.compareExchange(ints, first + page, word, FILLING) !== word) break;
      this.missed(word);
    }
    return page;
  }

  /** A page that the store kept before is read again: it keeps a frame more, if it would have kept the page with all of its frames. */
  private missed(word: number): void {
    if (word === 0) return;
    const { ints } = this;
    const since = (Atomics.load(ints, EVICTED) - (-2 - word)) & COUNT;
    const limit = Atomics.load(ints, LIMIT);
    if (limit < this.frames && limit + since <= this.frames) Atomics.compareExchange(ints, LIMIT, limit, limit + 1);
  }

  /** A thread that would wait for `page` reads the next pages of the stream instead; false where they are all kept, being read or too far. */
  private fillAfter(first: number, page: number, size: number, read: PieceRead): boolean {
    const { ints } = this;
    const most = Math.min(pagesOf(size), page + 4 * this.mostAhead);
    if (this.mostAhead <= 1) return false;
    let from = page + 1;
    while (from < most) {
      const word = Atomics.load(ints, first + from);
      if (word <= 0 && word !== FILLING) break;
      from++;
    }
    if (from >= most) return false;
    const stop = this.claim(first, from, from + this.mostAhead, size);
    if (stop === from) return false;
    release(this.fill(first, from, stop, this.mostAhead, size, read));
    return true;
  }

  /** Reads the claimed pages `from` to `stop` from the Blob and keeps them where a frame is free. */
  private fill(first: number, from: number, stop: number, ahead: number, size: number, read: PieceRead): Uint8Array {
    const { ints } = this;
    let page = from;
    try {
      const start = from * PAGE_BYTES;
      const end = Math.min(size, stop * PAGE_BYTES);
      const data = read(start, end);
      if (data.length !== end - start) throw new Error(`a read of ${end - start} bytes of a file gave ${data.length}`);
      for (; page < stop; page++) {
        const frame = this.frame();
        if (frame < 0) break;
        this.bytes.set(data.subarray((page - from) * PAGE_BYTES, Math.min(data.length, (page - from + 1) * PAGE_BYTES)), frame * PAGE_BYTES);
        const f = this.framesAt + frame * FRAME_INTS;
        ints[f + PAGE] = first + page;
        ints[f + USES] = 1;
        ints[f + AHEAD] = ahead;
        // The page's word before the frame's: no thread may take the frame for another page while its page is not told.
        Atomics.store(ints, first + page, frame + 1);
        Atomics.store(ints, f + PINS, 0);
        this.wake(first + page);
      }
      return data;
    } finally {
      for (; page < stop; page++) {
        Atomics.store(ints, first + page, 0);
        this.wake(first + page);
      }
    }
  }

  /** A frame for this thread alone (PINS -1): one never used, else one whose page goes; -1 where threads copy from them all. */
  private frame(): number {
    const { ints, framesAt } = this;
    for (let high = Atomics.load(ints, HIGH); high < Atomics.load(ints, LIMIT); high = Atomics.load(ints, HIGH)) {
      if (Atomics.compareExchange(ints, HIGH, high, high + 1) !== high) continue;
      Atomics.store(ints, framesAt + high * FRAME_INTS + PINS, -1);
      return high;
    }
    const high = Atomics.load(ints, HIGH);
    for (let step = (MOST_USES + 2) * high; step > 0; step--) {
      const frame = (Atomics.add(ints, HAND, 1) >>> 0) % high;
      const f = framesAt + frame * FRAME_INTS;
      if (Atomics.load(ints, f + PINS) !== 0) continue;
      const uses = Atomics.load(ints, f + USES);
      if (uses > 0) {
        Atomics.compareExchange(ints, f + USES, uses, uses - 1);
        continue;
      }
      if (ints[f + PAGE] === 0 || Atomics.compareExchange(ints, f + PINS, 0, -1) !== 0) continue;
      Atomics.store(ints, ints[f + PAGE]!, -2 - (Atomics.add(ints, EVICTED, 1) & COUNT));
      return frame;
    }
    return -1;
  }

  private take(pageAt: number, word: number, from: number, length: number, put: PiecePut, at: number, counts: boolean): boolean {
    const { ints } = this;
    const f = this.framesAt + (word - 1) * FRAME_INTS;
    const pins = Atomics.load(ints, f + PINS);
    if (pins < 0 || Atomics.compareExchange(ints, f + PINS, pins, pins + 1) !== pins) return false;
    try {
      if (Atomics.load(ints, pageAt) !== word) return false;
      if (counts) {
        const uses = Atomics.load(ints, f + USES);
        if (uses < MOST_USES) Atomics.compareExchange(ints, f + USES, uses, uses + 1);
      }
      const start = (word - 1) * PAGE_BYTES + from;
      put(this.bytes.subarray(start, start + length), at);
      return true;
    } finally {
      Atomics.sub(ints, f + PINS, 1);
    }
  }

  private wait(pageAt: number): void {
    if (!this.shared) throw new Error("a read waits for bytes that another thread reads: this store is no other thread's");
    Atomics.add(this.ints, WAITING, 1);
    Atomics.wait(this.ints, pageAt, FILLING, WAIT_SLICE_MS);
    Atomics.sub(this.ints, WAITING, 1);
  }

  private wake(pageAt: number): void {
    if (this.shared) Atomics.notify(this.ints, pageAt);
  }
}

/** Frees the bytes of a Blob's read now, not when the browser next looks for garbage. */
function release(data: Uint8Array): void {
  (data.buffer as { transfer?: (size: number) => ArrayBuffer }).transfer?.(0);
}
