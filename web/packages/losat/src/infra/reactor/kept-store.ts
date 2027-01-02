// The bytes that a run's reads took from the user's files (their Blobs), kept for its next reads as an OS keeps them in its
// page cache. One store for the run, which `open` of its directory makes (run-directory.ts) and every thread of the run
// reads: a SharedArrayBuffer of the threaded instance, an ArrayBuffer of the serial one, with the same code for both.
//
// The run's files are numbered in pages of PAGE_BYTES. Each page has a word (an Int32): never kept, being read, the
// frame that keeps it, read ahead and gone unused, or when it went after a use. Each frame has PAGE_BYTES of memory and
// its own words. A page is read from its Blob once for all threads, and no lock is taken: a thread that finds a page
// kept counts itself among the frame's readers (PINS), looks at the page's word again, copies the bytes and counts
// itself off; a thread that takes a frame for another page first sets PINS from 0 to -1, which it can only while nobody
// copies. So no copy sees a frame change, and threads wait only for bytes that another thread is reading from the Blob
// at that time (and a few steps where a frame changes hands).
//
// The thread that finds a page not kept claims it (`claim`: its word becomes FILLING), reads it, and tells the threads
// that wait for it. It never waits while it holds a claim, so the waits end; when its read fails, it gives the pages up
// and each thread that needs them reads them itself, and reports its own error. Waits are in slices of WAIT_SLICE_MS:
// WebKit ends a worker only once its wait returns (thread-host.ts).
//
// Reads in order are read ahead, as an OS does: a page that follows a kept one is read with twice the pages that the
// read before took, at most MOST_AHEAD, and one that follows a page being read with the most at once. A page elsewhere
// is read alone, and so is one that was read ahead and went before its use, where a read begins at it (the index of a
// database's sequences is read far more slowly than the sequences); a thread that would wait (below) reads on over such
// pages as over others. The threads of a search take a database's blocks in turn, so the read-ahead belongs to the
// place in the file (AHEAD of the page before), not to a thread. A thread that would wait for a page of a read in order
// reads the pages after it meanwhile (`readOn`): the more threads wait, the more reads of the Blobs run side by side,
// which is what makes them fast (Chromium: one worker reads 0.3 GB/s in pieces of 1 MiB, 16 workers 1.3 GB/s). They
// read at most a quarter of what the store begins with ahead (one read for each thread), so that the letters read ahead
// are still kept when their read comes, also beside the reads of an index.
//
// Memory. A run begins with KEEP_BYTES for each of its threads, at least START_BYTES. A page that must make room is one that
// no thread used lately (`frame`, the clock algorithm). A page that was used, went and is read again shows that more memory would have
// saved the read, if the store had room for all that went since (as Linux decides from its refault distance,
// mm/workingset.c). The store takes that memory, up to STORE_BYTES, where such reads take a larger share of the threads'
// time than it is of WORTH_BYTES. All such reads count together, also those that would have needed more memory than the one
// that asks for it. So a search that reads a database for each batch of its queries keeps most or all of it where it fits
// and the batches are short, and one that computes for long between its reads, or reads the database once, keeps what it
// kept at its start. A frame's memory is taken when it is first written, and goes when the workers of the ended run next
// collect their garbage. The array of a Blob's read is given back as soon as its bytes are copied (input-source.ts
// `giveBack`): left to the collector, the arrays of 16 threads took 5 GB in Firefox.
//
// The module uses only syntax that Node can run by stripping its types (tests/support/kept-store-worker.ts).

/** The bytes of a page: a read of a Blob costs the same up to 64 KiB (1.1-1.4 ms in Chromium, 0.67 ms in Firefox). */
export const PAGE_BYTES = 64 * 1024;
/** What a run may keep from its start on, for each of its threads, and with few of them: room for eight reads ahead. */
export const KEEP_BYTES = 8 * 1024 * 1024;
export const START_BYTES = 32 * 1024 * 1024;
/** The most that a run keeps, reached only by one that reads again what went. */
export const STORE_BYTES = 1024 * 1024 * 1024;
/**
 * The most that a read takes ahead, with any number of threads. A larger read costs less for its bytes (one thread reads
 * Swiss-Prot in 0.46 s with 4 MiB and in 0.67 s with 1 MiB), and a thread that needs a page waits for the whole read that
 * takes it: with 16 threads on a database of 27 GB, Firefox was slower with 8 MiB.
 */
export const AHEAD_BYTES = 4 * 1024 * 1024;
/**
 * What all of the threads' time is worth in memory (`grow`), a choice: with one thread, which begins with 32 MiB, a database
 * of 275 MiB is kept where reading it again takes 3 % of the time. It is more than a browser takes, as each read of a Blob
 * takes about 6 KiB of Chromium's own process, which it does not give back during the search: one thread that searches
 * Swiss-Prot with 250 proteins takes 2.2 GiB there with 76,000 reads, and 1.7 GiB with 15,000, when it keeps more of what
 * it read.
 */
const WORTH_BYTES = 8 * 1024 * 1024 * 1024;
/** The longest wait before a thread looks again (thread-host.ts). */
export const WAIT_SLICE_MS = 100;

// The store's own words.
const FILES = 0;
const PAGES = 1;
const FRAMES = 2;
/** The most pages that a read takes ahead. */
const MOST_AHEAD = 3;
/** The frames used so far, and how many may be used now (at most FRAMES). */
const USED = 4;
const LIMIT = 5;
/** What LIMIT began as. */
const START = 9;
/** The frame that the clock looks at next. */
const HAND = 6;
/** The pages that went, counted modulo COUNT + 1. */
const GONE = 7;
const WAITING = 8;
/** The time of the reads that more memory would have saved, of all threads, in units of 0.1 ms. */
const AGAIN = 10;
/** The run's threads. */
const THREADS = 11;
const HEAD_INTS = 12;
// Then the first page of each file and the number of pages, then the pages' words, then the frames' words, then the bytes.

/**
 * A page's word: 0 for one never kept, or given up; FILLING while a thread reads it; the frame plus 1; UNUSED when it was
 * read ahead and went before a read used it; -3 less GONE when it went after a use.
 */
const FILLING = -1;
const UNUSED = -2;
const COUNT = 0x3fffffff;

/**
 * A frame's words: where its page's word is; the threads that copy from it, or -1 while one takes it; its uses, or
 * AHEAD_ONLY for a page read ahead that no read used yet, LOOKED once the clock passed it; the pages of its read.
 */
const PAGE = 0;
const PINS = 1;
const USES = 2;
const AHEAD = 3;
const FRAME_INTS = 4;
const MOST_USES = 3;
const AHEAD_ONLY = -1;
const LOOKED = -2;

/** Reads the bytes `start` to `end` of a file from its Blob, into an array of its own. */
export type PieceRead = (start: number, end: number) => Uint8Array;
/** Takes bytes of a read, in the order of the file: `bytes`, which it copies before it returns, are the read's from `at` on. */
export type PiecePut = (bytes: Uint8Array, at: number) => void;

const pagesOf = (size: number) => Math.ceil(size / PAGE_BYTES);

function layoutOf(files: number, pages: number, frames: number) {
  const pagesAt = HEAD_INTS + files + 1;
  const framesAt = pagesAt + pages;
  const ints = framesAt + frames * FRAME_INTS;
  const bytesAt = pagesOf(4 * ints) * PAGE_BYTES;
  return { pagesAt, framesAt, ints, bytesAt, bytes: bytesAt + frames * PAGE_BYTES };
}

/** A store of `frames` frames or, where the browser refuses it, of the first half, quarter ... that it grants, more than half of KEEP_BYTES. */
function allocate(files: number, pages: number, frames: number, shared: boolean): { buffer: ArrayBuffer | SharedArrayBuffer; frames: number } {
  for (let count = frames; ; count = Math.ceil(count / 2)) {
    const { bytes } = layoutOf(files, pages, count);
    try {
      return { buffer: shared ? new SharedArrayBuffer(bytes) : new ArrayBuffer(bytes), frames: count };
    } catch (error) {
      if (count <= KEEP_BYTES / PAGE_BYTES) throw error;
    }
  }
}

/**
 * The store of a run of `threads` threads for its files, of these sizes, in the order of the run's list; `most`: the most
 * bytes that it may keep, at least KEEP_BYTES for each thread.
 */
export function makeStore(sizes: readonly number[], threads: number, shared: boolean, most = STORE_BYTES): ArrayBuffer | SharedArrayBuffer {
  if (!Number.isInteger(threads) || threads < 1) throw new Error(`a run has 1 thread or more, not ${threads}`);
  const pages = sizes.reduce((sum, size) => sum + pagesOf(size), 0);
  const own = threads * KEEP_BYTES;
  const kept = Math.max(own, most);
  const wanted = Math.min(pages, kept / PAGE_BYTES);
  const { buffer, frames } = allocate(sizes.length, pages, wanted, shared);
  const begin = Math.max(own, Math.min(START_BYTES, kept)) / PAGE_BYTES;
  const start = frames < wanted ? Math.min(begin, frames) : begin;
  const ints = new Int32Array(buffer, 0, HEAD_INTS + sizes.length + 1);
  ints[FILES] = sizes.length;
  ints[PAGES] = pages;
  ints[FRAMES] = frames;
  ints[THREADS] = threads;
  ints[LIMIT] = ints[START] = Math.min(frames, start);
  // Eight places of the files are read in order at once at most (LOSAT/src/seqdb/file.rs `IN_ORDER_WINDOWS`).
  ints[MOST_AHEAD] = Math.min(AHEAD_BYTES / PAGE_BYTES, Math.floor(start / 8));
  let first = 0;
  sizes.forEach((size, file) => {
    ints[HEAD_INTS + file] = first;
    first += pagesOf(size);
  });
  ints[HEAD_INTS + sizes.length] = first;
  return buffer;
}

/** A run's store (`makeStore`) as one of its threads reads it. */
export class KeptStore {
  private readonly ints: Int32Array;
  private readonly bytes: Uint8Array;
  /** Whether other threads read the store: only then may this one wait. */
  private readonly shared: boolean;
  private readonly frames: number;
  private readonly mostAhead: number;
  private readonly pagesAt: number;
  private readonly framesAt: number;
  /** The page of each file where this thread's last read ended: the next read's use of it is the same use. */
  private readonly lastPages = new Map<number, number>();
  /** When this thread got the store: when the run began, or its first search, for which the run starts its threads once. */
  private readonly began = performance.now();
  /** Of the pages that this thread has claimed for a read: those that more memory would have kept, and the frames for that beside those of the start. */
  private again = 0;
  private room = 0;

  /** Takes the array of each read once its bytes are copied. */
  private readonly giveBack: ((data: Uint8Array) => unknown) | undefined;

  /** `giveBack`: for reads whose arrays nobody else has (input-source.ts `giveBack`); the others are left to the collector. */
  constructor(buffer: ArrayBuffer | SharedArrayBuffer, giveBack?: (data: Uint8Array) => unknown) {
    this.giveBack = giveBack;
    const head = new Int32Array(buffer, 0, HEAD_INTS);
    this.frames = head[FRAMES]!;
    this.mostAhead = head[MOST_AHEAD]!;
    const { pagesAt, framesAt, ints, bytesAt, bytes } = layoutOf(head[FILES]!, head[PAGES]!, this.frames);
    if (buffer.byteLength !== bytes) throw new Error("a run's store is made by makeStore for its files and threads");
    this.ints = new Int32Array(buffer, 0, ints);
    this.bytes = new Uint8Array(buffer, bytesAt);
    this.pagesAt = pagesAt;
    this.framesAt = framesAt;
    this.shared = typeof SharedArrayBuffer === 'function' && buffer instanceof SharedArrayBuffer;
  }

  /** The bytes of the frames that the run used so far. */
  get keptBytes(): number {
    return Atomics.load(this.ints, USED) * PAGE_BYTES;
  }

  /** The threads that wait for bytes that another one reads. */
  get waiting(): number {
    return Atomics.load(this.ints, WAITING);
  }

  /** Puts the bytes `start` to `end` of the file `file`, of `size` bytes, with `put`; `read` reads those that are not kept. */
  read(file: number, size: number, start: number, end: number, read: PieceRead, put: PiecePut): void {
    if (end <= start) return;
    const { ints } = this;
    if (pagesOf(size) > ints[HEAD_INTS + file + 1]! - ints[HEAD_INTS + file]!) throw new Error("a file is larger than the run's store was made for");
    const first = this.pagesAt + ints[HEAD_INTS + file]!;
    const lastPage = this.lastPages.get(file);
    for (let at = start; at < end; ) {
      const page = Math.floor(at / PAGE_BYTES);
      const from = at - page * PAGE_BYTES;
      const word = Atomics.load(ints, first + page);
      if (word > 0) {
        const length = Math.min(end - at, PAGE_BYTES - from);
        if (this.copy(first + page, word, from, length, page !== lastPage, put, at - start)) at += length;
      } else if (word === FILLING) {
        // A page elsewhere is read alone: nothing shows that the pages after it will be asked for.
        const alone = page > 0 && this.aheadOf(first, page) === 1;
        if (alone || !this.readOn(first, page + 1, size, read)) this.wait(first + page);
      } else if (this.claim(first + page)) {
        const ahead = word === UNUSED ? 1 : this.aheadOf(first, page);
        const stop = this.claimTo(first, page + 1, Math.max(pagesOf(end), Math.min(pagesOf(size), page + ahead)));
        const data = this.fill(first, page, stop, pagesOf(end), ahead, size, read);
        const length = Math.min(end - at, data.length - from);
        put(data.subarray(from, from + length), at - start);
        this.giveBack?.(data);
        at += length;
      }
    }
    this.lastPages.set(file, Math.floor((end - 1) / PAGE_BYTES));
  }

  /** Copies from the page at `pageAt`, kept as `word` says, with `put`; false where that is no longer so: look again. */
  private copy(pageAt: number, word: number, from: number, length: number, used: boolean, put: PiecePut, at: number): boolean {
    const { ints } = this;
    const frame = this.framesAt + (word - 1) * FRAME_INTS;
    const pins = Atomics.load(ints, frame + PINS);
    if (pins < 0) {
      // Another thread puts the page in or takes it out, a few steps' work.
      if (this.shared) Atomics.wait(ints, frame + PINS, pins, 1);
      return false;
    }
    if (Atomics.compareExchange(ints, frame + PINS, pins, pins + 1) !== pins) return false;
    try {
      // The frame may have got another page before it was pinned.
      if (Atomics.load(ints, pageAt) !== word) return false;
      const uses = Atomics.load(ints, frame + USES);
      if (uses < (used ? MOST_USES : 1)) Atomics.compareExchange(ints, frame + USES, uses, Math.max(uses, 0) + 1);
      const start = (word - 1) * PAGE_BYTES + from;
      put(this.bytes.subarray(start, start + length), at);
      return true;
    } finally {
      Atomics.sub(ints, frame + PINS, 1);
    }
  }

  /** Takes the page at `pageAt` for this thread to read, unless it is kept or another thread reads it. */
  private claim(pageAt: number): boolean {
    const { ints } = this;
    const word = Atomics.load(ints, pageAt);
    if (word > 0 || word === FILLING || Atomics.compareExchange(ints, pageAt, word, FILLING) !== word) return false;
    if (word < UNUSED) {
      // The page was kept and used: it would still be, with at most a frame more for each page that went since.
      const since = (Atomics.load(ints, GONE) - (-3 - word)) & COUNT;
      if (since <= this.frames - ints[START]!) {
        this.again++;
        this.room = Math.max(this.room, Atomics.load(ints, LIMIT) + since - ints[START]!);
      }
    }
    return true;
  }

  /**
   * After a read of `ms` that took `again` pages which a store of `room` frames more than at its start would have kept: takes
   * `again` frames more, where the time of all such reads is worth the memory of `room`.
   */
  private grow(ms: number, again: number, room: number): void {
    const { ints } = this;
    const limit = Atomics.load(ints, LIMIT);
    if (limit >= this.frames) return;
    const units = Math.round(10 * ms);
    const spent = (Atomics.add(ints, AGAIN, units) + units) / 10;
    const time = ints[THREADS]! * (performance.now() - this.began);
    if (spent * WORTH_BYTES >= time * room * PAGE_BYTES) Atomics.compareExchange(ints, LIMIT, limit, Math.min(this.frames, limit + again));
  }

  /** Claims the file's pages from `from` on, up to `until` or to the first that it cannot claim, and returns where it ended. */
  private claimTo(first: number, from: number, until: number): number {
    let page = from;
    while (page < until && this.claim(first + page)) page++;
    return page;
  }

  /** The pages that a read from `page` on takes in all: 1 for a read elsewhere. */
  private aheadOf(first: number, page: number): number {
    if (page === 0) return 1;
    const before = Atomics.load(this.ints, first + page - 1);
    // Being read by another thread: the threads read the file in turn.
    if (before === FILLING) return this.mostAhead;
    if (before <= 0) return 1;
    return Math.min(this.mostAhead, 2 * Atomics.load(this.ints, this.framesAt + (before - 1) * FRAME_INTS + AHEAD));
  }

  /**
   * In place of a wait: reads the next pages of the file from `from` on that are neither kept nor being read, where they
   * begin within a quarter of the frames that the store began with; false where there are none, or where the read fails: this
   * thread did not ask for these bytes, and one that does reads them itself and reports the error.
   */
  private readOn(first: number, from: number, size: number, read: PieceRead): boolean {
    const pages = pagesOf(size);
    const until = Math.min(pages, from + Math.floor(this.ints[START]! / 4));
    let page = from;
    while (page < until && !this.claim(first + page)) page++;
    if (page >= until) return false;
    const stop = this.claimTo(first, page + 1, Math.min(pages, page + this.mostAhead));
    try {
      const data = this.fill(first, page, stop, page, this.mostAhead, size, read);
      this.giveBack?.(data);
    } catch {
      return false;
    }
    return true;
  }

  /**
   * Reads the claimed pages `from` to `stop`, those before `asked` for the caller's read and the others ahead, and keeps
   * them; a page that finds no frame is given up. Returns their bytes.
   */
  private fill(first: number, from: number, stop: number, asked: number, ahead: number, size: number, read: PieceRead): Uint8Array {
    const { ints, again, room } = this;
    this.again = this.room = 0;
    let page = from;
    try {
      const start = from * PAGE_BYTES;
      const end = Math.min(size, stop * PAGE_BYTES);
      const before = performance.now();
      const data = read(start, end);
      if (again > 0) this.grow(performance.now() - before, again, room);
      if (data.length !== end - start) throw new Error(`a read of ${end - start} bytes of a file gave ${data.length}`);
      for (; page < stop; page++) {
        const index = this.frame();
        if (index < 0) break;
        const at = (page - from) * PAGE_BYTES;
        this.bytes.set(data.subarray(at, at + PAGE_BYTES), index * PAGE_BYTES);
        const frame = this.framesAt + index * FRAME_INTS;
        Atomics.store(ints, frame + PAGE, first + page);
        Atomics.store(ints, frame + USES, page < asked ? 1 : AHEAD_ONLY);
        Atomics.store(ints, frame + AHEAD, ahead);
        // The page's word first: a frame that others may take has its page's word to change.
        Atomics.store(ints, first + page, index + 1);
        Atomics.store(ints, frame + PINS, 0);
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

  /** Takes a frame for this thread alone (PINS -1): one not used yet, else one whose page goes; -1 where none is free. */
  private frame(): number {
    const { ints, framesAt } = this;
    let used = Atomics.load(ints, USED);
    while (used < Atomics.load(ints, LIMIT)) {
      const seen = Atomics.compareExchange(ints, USED, used, used + 1);
      if (seen === used) {
        Atomics.store(ints, framesAt + used * FRAME_INTS + PINS, -1);
        return used;
      }
      used = seen;
    }
    // The clock: each look takes a use off a frame, and the first without one goes.
    for (let looks = (MOST_USES + 2) * used; looks > 0; looks--) {
      const index = (Atomics.add(ints, HAND, 1) >>> 0) % used;
      const frame = framesAt + index * FRAME_INTS;
      const uses = Atomics.load(ints, frame + USES);
      if (uses !== 0 && uses !== LOOKED) {
        Atomics.compareExchange(ints, frame + USES, uses, uses > 0 ? uses - 1 : LOOKED);
        continue;
      }
      if (Atomics.load(ints, frame + PAGE) === 0 || Atomics.compareExchange(ints, frame + PINS, 0, -1) !== 0) continue;
      const unused = Atomics.load(ints, frame + USES) < 0;
      Atomics.store(ints, Atomics.load(ints, frame + PAGE), unused ? UNUSED : -3 - (Atomics.add(ints, GONE, 1) & COUNT));
      return index;
    }
    return -1;
  }

  private wait(pageAt: number): void {
    if (!this.shared) throw new Error("a read waits for bytes that another thread reads: this store is no other thread's");
    Atomics.add(this.ints, WAITING, 1);
    try {
      Atomics.wait(this.ints, pageAt, FILLING, WAIT_SLICE_MS);
    } finally {
      Atomics.sub(this.ints, WAITING, 1);
    }
  }

  private wake(pageAt: number): void {
    if (this.shared) Atomics.notify(this.ints, pageAt);
  }
}
