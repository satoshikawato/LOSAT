// The bytes that the reads of a run took from the user's files (their Blobs), kept for the run's next reads, as an OS
// keeps them in its cache (`KeptStore`; line NP WW4m, 2026-11-30). There is one store per run, a buffer of its own
// that the run's directory makes when the run's files are opened (run-directory.ts `open`): a SharedArrayBuffer in the
// threaded instance, which every thread of the run gets with its start, beside the run's files (thread-host.ts
// `spawn`), so that each thread finds the bytes that any thread of the run read, or an ArrayBuffer in the serial
// instance; one code path for both. The kept bytes go with the run: no one holds its store once the run's directory has
// the next run's files and its threads have returned. A search's threads take a database's blocks in turn, so that no
// thread's next block follows its own last one: with the bytes kept per thread, each block was a read of its own, and in
// one store the blocks form one stream again, read ahead as a file read in order (WW4m's replay of the reads that
// blastp of 5 proteins against 600,000 with 4 threads made in Chromium: 604 reads of the Blobs, 98 with one store).
//
// The store holds at most KEEP_BYTES of the files' bytes (the bytes of its pieces, each its read's exact bytes, as the
// pieces were counted before WW4m) in at most KEEP_PIECES pieces, whatever the number of threads; the pieces used longest
// ago go first, and a piece of more than KEEP_BYTES is not kept. A piece's bytes lie in whole blocks of BLOCK_BYTES, not
// always the next ones, its last block in part: the store has one block more per piece than KEEP_BYTES needs (SPARE_BYTES),
// so that the parts of blocks never let a piece go that the bound by bytes keeps, and a run of one thread makes the reads
// of the Blobs that it made before WW4m. The blocks are written only when a piece takes them (never filled before), so
// that the memory of the blocks that the run did not use costs nothing.
//
// One lock word (Atomics) guards the table of pieces and the free blocks, and the bytes are copied into and out of the
// blocks under it. A read of the Blob happens outside the lock, on a piece that it reserved as being filled: a thread
// that needs bytes of a piece being filled waits on the piece's word (`Atomics.wait`), which the filler changes and
// notifies once the bytes are in or its read failed, then looks again. The filler settles its piece however its read
// ends (`finally`): after a failed read the piece is free, the first waiter to look again reserves it and reads the bytes
// itself, and the others wait on that read, so that each thread that cannot have the bytes reports its own error. A
// piece being filled is never taken for another; where no room can be had (the others are all being filled), a read
// takes its bytes without keeping them. Every wait, for a piece or for the lock, waits in slices of WAIT_SLICE_MS, as
// every wait of the package does: WebKit ends a worker whose thread waits only once the wait returns
// (thread-host.ts, shared-memory.ts `endWaits`), and a cancel ends the run's workers while one may be inside a fill. The
// serial instance never waits: its one thread fills a piece only within a read of its own, after it looked up its bytes.
//
// The file of a piece is a number that means the same file on every thread of the run (its number in the run's list of
// files, run-directory.ts); a run never takes the bytes of another's files, which are in another store. Positions are
// kept in Float64Array, exact for every size of file.
// The module uses only syntax that Node can run by stripping its types (tests/support/kept-store-worker.ts).

/** The most bytes that a read of a file in order takes beyond what it asks for (`KeptStore.read`); the first time, 64 KiB. */
export const AHEAD_BYTES = 1024 * 1024;
export const FIRST_AHEAD_BYTES = 64 * 1024;
/**
 * The most bytes of the user's files that a run keeps from its reads (`KeptStore.read`), in blocks, and in how many
 * pieces: those used last, by any thread of the run. 8 MiB is room for a full read-ahead in each of the 8 places that a
 * search's reads in OID order take at once (LOSAT/src/seqdb/file.rs `IN_ORDER_WINDOWS`); 64 pieces also hold the small
 * reads around them (the last offset of an index, the sequences that a search fetches again). The bound is the run's,
 * shared by its threads (it was 8 MiB per reading thread before line NP WW4m).
 */
export const KEEP_BYTES = 8 * AHEAD_BYTES;
export const KEEP_PIECES = 64;
/** The bytes of a block of the store: a piece takes whole blocks, its last one in part. */
export const BLOCK_BYTES = 4096;
/**
 * The blocks of the store beyond KEEP_BYTES: one per piece, for the part of a block that each piece's last block leaves.
 * The pieces' bytes are at most KEEP_BYTES and their blocks at most KEEP_BYTES / BLOCK_BYTES + KEEP_PIECES, so a piece
 * that the bound by bytes keeps always finds its blocks.
 */
export const SPARE_BYTES = KEEP_PIECES * BLOCK_BYTES;
const BLOCKS = (KEEP_BYTES + SPARE_BYTES) / BLOCK_BYTES;
/**
 * The longest that a wait of the store waits before it looks again (thread-host.ts `WAIT_SLICE_MS`): a worker that WebKit
 * is ending ends between two slices, and a wait that a notify ended looks again at once.
 */
export const WAIT_SLICE_MS = 100;

// The Int32 words of the store: first its own.
/** 0 when free, 1 when a thread holds it, 2 when a thread holds it and another waits for it. */
const LOCK = 0;
/** The blocks handed out so far: those from here on were never used (never written). */
const HIGH = 1;
/** The first block of the chain of blocks that pieces gave back, plus 1 (0: none). */
const FREE = 2;
/** The blocks of that chain. */
const FREE_BLOCKS = 3;
/** The threads that wait for bytes being read (`waiting`). */
const WAITING = 4;
/** The bytes of the pieces, those being filled too (`keptBytes`; at most KEEP_BYTES). */
const KEPT = 5;
const HEAD_INTS = 8;
// Then each piece's: what it is, its file, its first block plus 1 (the next ones follow in the chain), how many bytes its
// read took beyond those it asked for, and the word that its waiters wait on, which changes at each change of the piece.
const STATE = 0;
const FILE = 1;
const FIRST_BLOCK = 2;
const AHEAD = 3;
const SEQ = 4;
const PIECE_INTS = 8;
/** Then per block, the block after it in its piece or in the free chain, plus 1 (0: none). */
const NEXT = HEAD_INTS + KEEP_PIECES * PIECE_INTS;
const INTS = NEXT + BLOCKS;
// The Float64 words: the store's clock of uses and count of pieces made, then each piece's start in its file, length, last
// use and when it was made (the piece made first goes first among those last used together, as a list in order would).
const CLOCK = 0;
const BORN = 1;
const HEAD_FLOATS = 2;
const START = 0;
const LENGTH = 1;
const USED = 2;
const PIECE_BORN = 3;
const PIECE_FLOATS = 4;
const FLOATS = HEAD_FLOATS + KEEP_PIECES * PIECE_FLOATS;

const EMPTY = 0;
const FILLING = 1;
const READY = 2;

const FLOATS_AT = Math.ceil((4 * INTS) / 8) * 8;
const BLOCKS_AT = Math.ceil((FLOATS_AT + 8 * FLOATS) / BLOCK_BYTES) * BLOCK_BYTES;
/** The bytes of a run's store (its table of pieces, then its blocks). */
export const STORE_BYTES = BLOCKS_AT + BLOCKS * BLOCK_BYTES;

/** Reads the bytes `start` to `end` of the file from its Blob. */
export type PieceRead = (start: number, end: number) => Uint8Array;
/**
 * Takes bytes of a read (`KeptStore.read`), in the order of the file: `bytes` are the file's from the read's byte `at` on,
 * a view of the store's blocks or of the Blob's bytes that it copies before it returns (the guest's vectors, an array).
 */
export type PiecePut = (bytes: Uint8Array, at: number) => void;

/** The kept bytes of the user's files of a run, in its buffer of STORE_BYTES, which the run's threads share (above). */
export class KeptStore {
  private readonly ints: Int32Array;
  private readonly floats: Float64Array;
  private readonly blocks: Uint8Array;
  /** Whether other threads share the buffer: only then may a thread wait. */
  private readonly shared: boolean;

  /**
   * @param buffer the run's store, of STORE_BYTES: a SharedArrayBuffer that every thread of the run of the threaded
   *   instance gets with its start, or an ArrayBuffer of the serial instance's run; all zeros (an empty store) when made
   */
  constructor(buffer: ArrayBuffer | SharedArrayBuffer) {
    if (buffer.byteLength !== STORE_BYTES) throw new Error(`a store has ${STORE_BYTES} bytes, not ${buffer.byteLength}`);
    this.ints = new Int32Array(buffer, 0, INTS);
    this.floats = new Float64Array(buffer, FLOATS_AT, FLOATS);
    this.blocks = new Uint8Array(buffer, BLOCKS_AT, BLOCKS * BLOCK_BYTES);
    this.shared = typeof SharedArrayBuffer === 'function' && buffer instanceof SharedArrayBuffer;
  }

  /** The bytes of the kept pieces, those being filled too (at most KEEP_BYTES). */
  get keptBytes(): number {
    return Atomics.load(this.ints, KEPT);
  }

  /** The threads that wait for bytes that another thread is reading. */
  get waiting(): number {
    return Atomics.load(this.ints, WAITING);
  }

  /** Lets go of the pieces of the file `file` (a file that the run removed). */
  forget(file: number): void {
    const dropped: number[] = [];
    this.lock();
    try {
      for (let piece = 0; piece < KEEP_PIECES; piece++) {
        const i = HEAD_INTS + piece * PIECE_INTS;
        if (this.ints[i + STATE] === EMPTY || this.ints[i + FILE] !== file) continue;
        this.drop(piece);
        dropped.push(piece);
      }
    } finally {
      this.unlock();
    }
    for (const piece of dropped) this.wake(piece);
  }

  /**
   * Puts the bytes `start` to `end` (within `size`) of the file `file` with `put`, each byte once: those that the pieces
   * keep straight from their blocks (under the lock), the others from the bytes of the read of the Blob, which it also
   * copies once into the piece that keeps them; no other copy is made. Bytes that a read of the run took from the file
   * are taken from the pieces that keep them, also when they lie in several. Where they are not all kept, the rest is
   * read with `read`, and as an OS reads ahead: a read that goes on from kept bytes (its first bytes
   * are kept, or it begins where kept bytes end, whichever thread read them) or begins at the file's start goes on in
   * order, and takes, beyond its own bytes, twice what the read of the piece it goes on from took (FIRST_AHEAD_BYTES
   * after a piece of no more than its own bytes, at most AHEAD_BYTES). Each place of a file thus has its read-ahead,
   * however its reads alternate with the file's other places, and the blocks that a run's threads take in turn are read
   * as one stream. A read elsewhere takes only its own bytes, so that reads here and there (a search's fetch of the
   * sequences that it found) read no more than they ask for; a read that goes on from there reads ahead from
   * FIRST_AHEAD_BYTES. What a read took is kept (unless it is more than KEEP_BYTES), the pieces used longest ago going.
   */
  read(file: number, size: number, start: number, end: number, read: PieceRead, put: PiecePut): void {
    if (end <= start) return;
    let at = start;
    // How many bytes the read of the piece that this read goes on from took ahead: the last piece that holds some of its
    // bytes, or one that ends where it begins.
    let fromAhead: number | undefined;
    for (;;) {
      let waitOn = -1;
      let waitSeq = 0;
      let reserved = -1;
      let reservedSeq = 0;
      let stop = 0;
      this.lock();
      try {
        const use = this.floats[CLOCK]! + 1;
        this.floats[CLOCK] = use;
        while (at < end) {
          const piece = this.find(file, at);
          if (piece < 0) break;
          const i = HEAD_INTS + piece * PIECE_INTS;
          if (this.ints[i + STATE] === FILLING) {
            waitOn = piece;
            waitSeq = Atomics.load(this.ints, i + SEQ);
            break;
          }
          const f = HEAD_FLOATS + piece * PIECE_FLOATS;
          this.floats[f + USED] = use;
          fromAhead = this.ints[i + AHEAD]!;
          const until = Math.min(end, this.floats[f + START]! + this.floats[f + LENGTH]!);
          this.copyOut(piece, at, until, put, at - start);
          at = until;
        }
        if (waitOn < 0 && at < end) {
          if (fromAhead === undefined) {
            const before = this.endingAt(file, at);
            if (before >= 0) fromAhead = this.ints[HEAD_INTS + before * PIECE_INTS + AHEAD]!;
          }
          const ahead = fromAhead !== undefined || at === 0 ? Math.min(AHEAD_BYTES, Math.max(FIRST_AHEAD_BYTES, 2 * (fromAhead ?? 0))) : 0;
          stop = Math.min(size, Math.max(end, at + ahead));
          // A piece of more than KEEP_BYTES is not kept, and reads as it did before WW4m; one that finds no room (the other
          // pieces are being filled) takes only its own bytes, which are not kept either.
          if (stop - at <= KEEP_BYTES) {
            reserved = this.reserve(file, at, stop - at, ahead, use);
            if (reserved >= 0) reservedSeq = Atomics.load(this.ints, HEAD_INTS + reserved * PIECE_INTS + SEQ);
            else stop = end;
          }
        }
      } finally {
        this.unlock();
      }
      if (waitOn >= 0) {
        this.wait(waitOn, waitSeq);
        continue;
      }
      if (at >= end) return;
      let data: Uint8Array | undefined;
      try {
        const got = read(at, stop);
        if (got.length !== stop - at) throw new Error(`a read of ${stop - at} bytes of a file gave ${got.length}`);
        data = got;
      } finally {
        // However the read ended: the bytes go into the piece, or the piece is freed, and its waiters look again.
        if (reserved >= 0) this.settle(reserved, reservedSeq, data);
      }
      put(data.subarray(0, end - at), at - start);
      return;
    }
  }

  /** Puts the bytes `data` of a read into its piece (or frees the piece of a read that failed), and wakes its waiters. */
  private settle(piece: number, seq: number, data: Uint8Array | undefined): void {
    const i = HEAD_INTS + piece * PIECE_INTS;
    this.lock();
    try {
      // The run forgot the file meanwhile (`forget`): the piece is no longer this read's.
      if (Atomics.load(this.ints, i + SEQ) !== seq) return;
      if (data === undefined) this.drop(piece);
      else {
        this.copyIn(piece, data);
        this.ints[i + STATE] = READY;
        Atomics.add(this.ints, i + SEQ, 1);
      }
    } finally {
      this.unlock();
    }
    this.wake(piece);
  }

  /** Under the lock: the piece of the file that holds its byte `at` (a ready one first, the one made first), or -1. */
  private find(file: number, at: number): number {
    let ready = -1;
    let readyBorn = Infinity;
    let filling = -1;
    let fillingBorn = Infinity;
    for (let piece = 0; piece < KEEP_PIECES; piece++) {
      const i = HEAD_INTS + piece * PIECE_INTS;
      const state = this.ints[i + STATE];
      if (state === EMPTY || this.ints[i + FILE] !== file) continue;
      const f = HEAD_FLOATS + piece * PIECE_FLOATS;
      const pieceStart = this.floats[f + START]!;
      if (at < pieceStart || at >= pieceStart + this.floats[f + LENGTH]!) continue;
      const born = this.floats[f + PIECE_BORN]!;
      if (state === READY && born < readyBorn) {
        ready = piece;
        readyBorn = born;
      } else if (state === FILLING && born < fillingBorn) {
        filling = piece;
        fillingBorn = born;
      }
    }
    return ready >= 0 ? ready : filling;
  }

  /** Under the lock: the piece of the file that ends where `at` begins (the one made first), or -1. */
  private endingAt(file: number, at: number): number {
    let found = -1;
    let foundBorn = Infinity;
    for (let piece = 0; piece < KEEP_PIECES; piece++) {
      const i = HEAD_INTS + piece * PIECE_INTS;
      if (this.ints[i + STATE] === EMPTY || this.ints[i + FILE] !== file) continue;
      const f = HEAD_FLOATS + piece * PIECE_FLOATS;
      if (this.floats[f + START]! + this.floats[f + LENGTH]! !== at) continue;
      const born = this.floats[f + PIECE_BORN]!;
      if (born >= foundBorn) continue;
      found = piece;
      foundBorn = born;
    }
    return found;
  }

  /**
   * Under the lock: a piece for `length` (at most KEEP_BYTES) bytes of the file from `start`, being filled, with its blocks
   * (the ready pieces used longest ago go to make room within KEEP_BYTES and KEEP_PIECES); -1 where no room can be had.
   */
  private reserve(file: number, start: number, length: number, ahead: number, use: number): number {
    let piece = -1;
    for (;;) {
      piece = -1;
      for (let p = 0; p < KEEP_PIECES && piece < 0; p++) if (this.ints[HEAD_INTS + p * PIECE_INTS + STATE] === EMPTY) piece = p;
      if (piece >= 0 && this.ints[KEPT]! + length <= KEEP_BYTES) break;
      const oldest = this.oldestReady();
      if (oldest < 0) return -1;
      this.drop(oldest);
    }
    const need = Math.ceil(length / BLOCK_BYTES);
    if (this.ints[FREE_BLOCKS]! + BLOCKS - this.ints[HIGH]! < need) throw new Error('the kept store has fewer free blocks than its pieces leave');
    let first = 0;
    let last = -1;
    for (let k = 0; k < need; k++) {
      let block: number;
      const free = this.ints[FREE]!;
      if (free !== 0) {
        block = free - 1;
        this.ints[FREE] = this.ints[NEXT + block]!;
        this.ints[FREE_BLOCKS] = this.ints[FREE_BLOCKS]! - 1;
      } else {
        block = this.ints[HIGH]!;
        this.ints[HIGH] = block + 1;
      }
      this.ints[NEXT + block] = 0;
      if (last < 0) first = block + 1;
      else this.ints[NEXT + last] = block + 1;
      last = block;
    }
    const i = HEAD_INTS + piece * PIECE_INTS;
    const f = HEAD_FLOATS + piece * PIECE_FLOATS;
    this.ints[i + STATE] = FILLING;
    this.ints[i + FILE] = file;
    this.ints[i + FIRST_BLOCK] = first;
    this.ints[i + AHEAD] = ahead;
    this.ints[KEPT] = this.ints[KEPT]! + length;
    const born = this.floats[BORN]! + 1;
    this.floats[BORN] = born;
    this.floats[f + START] = start;
    this.floats[f + LENGTH] = length;
    this.floats[f + USED] = use;
    this.floats[f + PIECE_BORN] = born;
    Atomics.add(this.ints, i + SEQ, 1);
    return piece;
  }

  /** Under the lock: the ready piece used longest ago (of those used together, the one made first), or -1. */
  private oldestReady(): number {
    let oldest = -1;
    let oldestUsed = Infinity;
    let oldestBorn = Infinity;
    for (let piece = 0; piece < KEEP_PIECES; piece++) {
      if (this.ints[HEAD_INTS + piece * PIECE_INTS + STATE] !== READY) continue;
      const f = HEAD_FLOATS + piece * PIECE_FLOATS;
      const used = this.floats[f + USED]!;
      const born = this.floats[f + PIECE_BORN]!;
      if (used > oldestUsed || (used === oldestUsed && born >= oldestBorn)) continue;
      oldest = piece;
      oldestUsed = used;
      oldestBorn = born;
    }
    return oldest;
  }

  /**
   * Under the lock: the piece's blocks go back to the free chain, in their order (the next piece takes them so, and its
   * copies take spans of several blocks), and the piece is empty.
   */
  private drop(piece: number): void {
    const i = HEAD_INTS + piece * PIECE_INTS;
    const first = this.ints[i + FIRST_BLOCK]!;
    if (first !== 0) {
      let last = first - 1;
      let count = 1;
      while (this.ints[NEXT + last] !== 0) {
        last = this.ints[NEXT + last]! - 1;
        count++;
      }
      this.ints[NEXT + last] = this.ints[FREE]!;
      this.ints[FREE] = first;
      this.ints[FREE_BLOCKS] = this.ints[FREE_BLOCKS]! + count;
    }
    this.ints[KEPT] = this.ints[KEPT]! - this.floats[HEAD_FLOATS + piece * PIECE_FLOATS + LENGTH]!;
    this.ints[i + STATE] = EMPTY;
    this.ints[i + FIRST_BLOCK] = 0;
    Atomics.add(this.ints, i + SEQ, 1);
  }

  /** Under the lock: puts the piece's bytes of the file from `from` to `until`, the read's from its byte `at`, with `put`. */
  private copyOut(piece: number, from: number, until: number, put: PiecePut, at: number): void {
    this.copy(piece, from - this.floats[HEAD_FLOATS + piece * PIECE_FLOATS + START]!, until - from, (blockAt, n, done) => put(this.blocks.subarray(blockAt, blockAt + n), at + done));
  }

  /** Under the lock: copies the bytes of the piece's read into its blocks. */
  private copyIn(piece: number, data: Uint8Array): void {
    this.copy(piece, 0, data.length, (blockAt, n, done) => this.blocks.set(data.subarray(done, done + n), blockAt));
  }

  /**
   * Under the lock: the `length` bytes of the piece from its byte `offset` in its blocks, as spans of blocks that follow
   * one another: `span(where in the blocks, bytes, bytes before it)`.
   */
  private copy(piece: number, offset: number, length: number, span: (blockAt: number, bytes: number, done: number) => void): void {
    let block = this.ints[HEAD_INTS + piece * PIECE_INTS + FIRST_BLOCK]! - 1;
    for (let skip = Math.floor(offset / BLOCK_BYTES); skip > 0; skip--) block = this.ints[NEXT + block]! - 1;
    let inBlock = offset % BLOCK_BYTES;
    let done = 0;
    while (done < length) {
      // The blocks that follow `block` in the buffer as in the piece are one span.
      let last = block;
      while ((last - block + 1) * BLOCK_BYTES - inBlock < length - done && this.ints[NEXT + last] === last + 2) last++;
      const n = Math.min(length - done, (last - block + 1) * BLOCK_BYTES - inBlock);
      span(block * BLOCK_BYTES + inBlock, n, done);
      done += n;
      inBlock = 0;
      block = this.ints[NEXT + last]! - 1;
    }
  }

  /**
   * Waits until the piece's word is no longer `seq` (its bytes are in, or its read failed), or for WAIT_SLICE_MS: the
   * read then looks again, and waits again while the piece is still being filled.
   */
  private wait(piece: number, seq: number): void {
    if (!this.shared) throw new Error("a read waits for bytes that its own thread reads: the serial instance's store has one thread");
    Atomics.add(this.ints, WAITING, 1);
    try {
      Atomics.wait(this.ints, HEAD_INTS + piece * PIECE_INTS + SEQ, seq, WAIT_SLICE_MS);
    } finally {
      Atomics.sub(this.ints, WAITING, 1);
    }
  }

  /** Wakes the threads that wait on the piece's word. */
  private wake(piece: number): void {
    if (this.shared) Atomics.notify(this.ints, HEAD_INTS + piece * PIECE_INTS + SEQ);
  }

  /**
   * Takes the lock, waiting while another thread holds it (a futex lock: 2 when a thread may wait for it), in slices of
   * WAIT_SLICE_MS after each of which it tries again.
   */
  private lock(): void {
    let held = Atomics.compareExchange(this.ints, LOCK, 0, 1);
    if (held === 0) return;
    if (!this.shared) throw new Error("the serial instance's store is locked by its own thread");
    for (;;) {
      if (held === 2 || Atomics.compareExchange(this.ints, LOCK, 1, 2) !== 0) Atomics.wait(this.ints, LOCK, 2, WAIT_SLICE_MS);
      held = Atomics.compareExchange(this.ints, LOCK, 0, 2);
      if (held === 0) return;
    }
  }

  private unlock(): void {
    if (Atomics.sub(this.ints, LOCK, 1) === 1) return;
    Atomics.store(this.ints, LOCK, 0);
    Atomics.notify(this.ints, LOCK, 1);
  }
}
