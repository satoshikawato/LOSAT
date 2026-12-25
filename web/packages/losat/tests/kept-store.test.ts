// The kept bytes of a run's files (src/infra/reactor/kept-store.ts; line NP WW4m R3, 2026-11-30): a thread's own pieces
// (the Blob's bytes of its reads that do not read ahead, which only it takes) and the run's shared pieces (the reads that
// read ahead, copied into the run's 64 KiB blocks for its other threads), each thread charged at most KEEP_BYTES and
// KEEP_PIECES, the shared pieces at most KEEP_BYTES and KEEP_PIECES in all; read ahead as run-directory.ts reads. Several
// store objects on one buffer are the run's threads in one JS thread; positions past 2^32, a read that finds no room, a
// fill that fails or whose file the run forgets, a thread that leaves, and threads in Node worker threads on one
// SharedArrayBuffer of which one waits, in slices, for the bytes that another is reading or for the lock. The store's reads
// through the run's directory are tested in run-directory.test.ts.
import { Worker } from 'node:worker_threads';
import { afterEach, describe, expect, it, vi } from 'vitest';
import {
  AGAIN_BYTES,
  AHEAD_BYTES,
  BLOCK_BYTES,
  FIRST_AHEAD_BYTES,
  KEEP_BYTES,
  KEEP_PIECES,
  KeptStore,
  WAIT_SLICE_MS,
  makeStore,
  storeBytes,
  type PieceRead,
} from '../src/infra/reactor/kept-store.ts';

/** The byte of the file `file` at `at` (any position: the bytes of a file never repeat in a short span). */
const byteAt = (file: number, at: number) => (file * 31 + at * 7 + Math.floor(at / 251)) % 256;
const bytesOf = (file: number, start: number, end: number) => {
  const bytes = new Uint8Array(end - start);
  // byteAt, step by step: 7 more per byte, and 1 more where `at` reaches a multiple of 251.
  let value = byteAt(file, start);
  let inStep = start % 251;
  for (let k = 0; k < bytes.length; k++) {
    bytes[k] = value;
    value = (value + 7) & 255;
    if (++inStep === 251) {
      inStep = 0;
      value = (value + 1) & 255;
    }
  }
  return bytes;
};

/** The bytes of a read of `store`, as its puts give them: in the file's order, each byte once; `parts`: the arrays put. */
function readOf(store: KeptStore, file: number, size: number, start: number, end: number, read: PieceRead, parts: Uint8Array[] = []): Uint8Array {
  const out = new Uint8Array(end - start);
  let next = 0;
  store.read(file, size, start, end, read, (bytes, at) => {
    expect(at).toBe(next);
    out.set(bytes, at);
    parts.push(bytes);
    next = at + bytes.length;
  });
  expect(next).toBe(end - start);
  return out;
}

/** The arrays that a read of kept bytes puts (one per span of blocks that follow one another in the store's buffer). */
function partsOf(store: KeptStore, file: number, size: number, start: number, end: number): Uint8Array[] {
  const parts: Uint8Array[] = [];
  const bytes = readOf(store, file, size, start, end, () => expect.unreachable('the bytes are kept'), parts);
  expect(Buffer.from(bytes).equals(Buffer.from(bytesOf(file, start, end)))).toBe(true);
  return parts;
}

/**
 * A thread of a run on its store `buffer` (`makeStore`; the serial instance's by default): its store object, its reads of
 * the "Blobs", the arrays that they returned, and its reads, each checked against the file's bytes.
 */
function threadOf(buffer: ArrayBuffer | SharedArrayBuffer = makeStore(1, false)) {
  const store = new KeptStore(buffer);
  const reads: Array<[number, number, number]> = [];
  const arrays: Uint8Array[] = [];
  const parts: Uint8Array[] = [];
  const get = (file: number, size: number, start: number, end: number) => {
    const bytes = readOf(
      store,
      file,
      size,
      start,
      end,
      (at, stop) => {
        reads.push([file, at, stop]);
        const array = bytesOf(file, at, stop);
        arrays.push(array);
        return array;
      },
      parts,
    );
    expect(Buffer.from(bytes).equals(Buffer.from(bytesOf(file, start, end))), `bytes ${start}-${end} of file ${file}`).toBe(true);
  };
  return { store, reads, arrays, parts, get };
}

/** The threads of a run of `count` threads on one store (in one JS thread). */
const threadsOf = (count: number) => {
  const buffer = makeStore(count, false);
  return Array.from({ length: count }, () => threadOf(buffer));
};

/** Reads 10 bytes of the file at each 64 KiB from its start to `until`, as a thread that takes a database's blocks in order. */
const stream = (thread: ReturnType<typeof threadOf>, file: number, size: number, until: number) => {
  for (let at = 0; at < until; at += FIRST_AHEAD_BYTES) thread.get(file, size, at, at + 10);
};

/** Where the run's chain of reads ahead from a file's start begins its pieces: 64 KiB, 128 KiB, ... 1 MiB, 1 MiB, ... */
const chainStarts = (count: number) => {
  const starts = [0];
  let ahead = FIRST_AHEAD_BYTES;
  while (starts.length < count) {
    starts.push(starts.at(-1)! + ahead);
    ahead = Math.min(AHEAD_BYTES, 2 * ahead);
  }
  return starts;
};

/**
 * Asks again for `count` blocks of the file from block `first`: a read elsewhere in each block (its whole block), then,
 * after the read of the next block, a read of bytes before where the block's read ended.
 */
const askAgainBlocks = (thread: ReturnType<typeof threadOf>, file: number, size: number, first: number, count: number) => {
  for (let k = 0; k <= count; k++) {
    if (k < count) thread.get(file, size, (first + k) * BLOCK_BYTES + 100, (first + k) * BLOCK_BYTES + 110);
    if (k > 0) thread.get(file, size, (first + k - 1) * BLOCK_BYTES + 50, (first + k - 1) * BLOCK_BYTES + 60);
  }
};

/** The store's words AGAIN_ALL and AGAIN_N (kept-store.ts): the bytes and the pieces asked again of the whole run. */
const againWords = (buffer: ArrayBuffer | SharedArrayBuffer) => {
  const ints = new Int32Array(buffer, 0, 12);
  return [ints[10], ints[11]];
};

describe("the kept bytes of a run's files", () => {
  it('keeps no block in the serial instance: its reads keep the arrays that the Blob gave, copied nowhere, and read as before WW4m', () => {
    // Its table only (140 KiB, of which the run's AGAIN_BYTES / BLOCK_BYTES pieces asked again take 120 KiB); a thread
    // more adds its place (8 KiB), and a run of more than one thread KEEP_BYTES of blocks.
    expect(storeBytes(1)).toBeLessThan(160 * 1024);
    expect(storeBytes(3) - storeBytes(2)).toBeLessThanOrEqual(12 * 1024);
    expect(storeBytes(2) - storeBytes(1)).toBeGreaterThanOrEqual(KEEP_BYTES);
    const { store, reads, arrays, parts, get } = threadOf();
    const size = 3 * AHEAD_BYTES;
    // In order from the file's start (it reads ahead), here and there, and again over kept bytes.
    for (let at = 0; at < 300_000; at += 4096) get(0, size, at, at + 4096);
    get(0, size, 2_000_000, 2_000_100);
    get(0, size, 2_000_100, 2_000_200);
    get(0, size, 1000, 200_000);
    get(1, size, 5, 10);
    get(1, size, 5, 10);
    // A read elsewhere takes its whole block, which holds the read that goes on from it; the read again over the first
    // pieces asks again for bytes of them, the second read of file 1, right after the first in its block, does not.
    expect(reads).toEqual([
      [0, 0, 65536],
      [0, 65536, 196608],
      [0, 196608, 458752],
      [0, 30 * BLOCK_BYTES, 31 * BLOCK_BYTES],
      [1, 0, BLOCK_BYTES],
    ]);
    // Every byte put is a view of an array that a read of the Blob returned.
    const returned = new Set(arrays.map((array) => array.buffer));
    expect(parts.every((part) => returned.has(part.buffer))).toBe(true);
    expect(store.sharedBytes).toBe(0);
    expect(store.keptBytes).toBe(458752 + 2 * BLOCK_BYTES);
    expect(store.againBytes).toBe(458752);
    expect(store.chargedBytes).toBe(2 * BLOCK_BYTES);
  });

  it("keeps a read that does not read ahead as its thread's own, which its re-read takes from the Blob's array and another thread reads ahead from", () => {
    const [a, b] = threadsOf(2);
    a!.get(0, 1_000_000, 5000, 5100);
    expect(a!.reads).toEqual([[0, 0, BLOCK_BYTES]]);
    expect(a!.store.sharedBytes).toBe(0);
    expect(a!.store.chargedBytes).toBe(BLOCK_BYTES);
    const parts = partsOf(a!.store, 0, 1_000_000, 5000, 5100);
    expect(parts.map((part) => part.buffer)).toEqual([a!.arrays[0]!.buffer]);
    // The re-read begins in the block where A's read of the file ended (one fetch's reads): it asks nothing again.
    expect([a!.store.chargedBytes, a!.store.againBytes]).toEqual([BLOCK_BYTES, 0]);
    // B finds none of A's own bytes: it reads them itself, and ahead (A's piece is where its read goes on from).
    b!.get(0, 1_000_000, 5000, 5100);
    expect(b!.reads).toEqual([[0, 5000, 5000 + 65536]]);
    expect(b!.store.chargedBytes).toBe(65536);
    expect(a!.store.keptBytes).toBe(BLOCK_BYTES + 65536);
    // B's read ahead is the run's: A takes from it, past A's block, with no read.
    a!.get(0, 1_000_000, 66_000, 67_000);
    expect(a!.reads).toEqual([[0, 0, BLOCK_BYTES]]);
  });

  it("reads a read elsewhere whose bytes lie in more than one block as its own bytes: two threads' concurrent chunks read no block twice; one in one block takes the block", () => {
    const [a, b] = threadsOf(2);
    const size = 64 * BLOCK_BYTES;
    // Two threads' chunks of 4 blocks that follow one another, not on a block's start, as a search's threads read a
    // database's sequences (line WPUB-COLTITLE R1I, 2026-12-23): B reads while A's read of the Blob is in flight, so
    // nothing is kept around B's bytes and each is a read elsewhere.
    const first = 3 * BLOCK_BYTES + 1000;
    const chunk = 4 * BLOCK_BYTES;
    const aReads: Array<[number, number]> = [];
    const bytes = readOf(a!.store, 0, size, first, first + chunk, (at, stop) => {
      aReads.push([at, stop]);
      b!.get(0, size, first + chunk, first + 2 * chunk);
      return bytesOf(0, at, stop);
    });
    expect(Buffer.from(bytes).equals(Buffer.from(bytesOf(0, first, first + chunk)))).toBe(true);
    // Each reads its own bytes: the block where A's chunk ends and B's begins is read once, by neither twice.
    expect(aReads).toEqual([[first, first + chunk]]);
    expect(b!.reads).toEqual([[0, first + chunk, first + 2 * chunk]]);
    expect([a!.store.chargedBytes, b!.store.chargedBytes]).toEqual([chunk, chunk]);
    // A read elsewhere of a few bytes that cross a block's end reads its own bytes too.
    b!.get(0, size, 30 * BLOCK_BYTES - 50, 30 * BLOCK_BYTES + 50);
    expect(b!.reads.at(-1)).toEqual([0, 30 * BLOCK_BYTES - 50, 30 * BLOCK_BYTES + 50]);
    // A read elsewhere in one block takes the whole block, which keeps the bytes around it.
    b!.get(0, size, 40 * BLOCK_BYTES + 100, 40 * BLOCK_BYTES + 200);
    expect(b!.reads.at(-1)).toEqual([0, 40 * BLOCK_BYTES, 41 * BLOCK_BYTES]);
    b!.get(0, size, 40 * BLOCK_BYTES + 60_000, 40 * BLOCK_BYTES + 61_000);
    expect(b!.reads).toHaveLength(3);
  });

  it("keeps a thread's own chunk while two other threads read more than KEEP_BYTES each in order", () => {
    const [a, b, c] = threadsOf(3);
    const chunk = Math.round(5.6 * AHEAD_BYTES);
    // A read elsewhere of more than one block: its own bytes.
    a!.get(0, 16 * AHEAD_BYTES, 1, 1 + chunk);
    expect(a!.store.chargedBytes).toBe(chunk);
    for (let at = 0; at < 9 * AHEAD_BYTES; at += FIRST_AHEAD_BYTES) {
      b!.get(1, 16 * AHEAD_BYTES, at, at + 10);
      c!.get(2, 16 * AHEAD_BYTES, at, at + 10);
      for (const thread of [a, b, c]) expect(thread!.store.chargedBytes).toBeLessThanOrEqual(KEEP_BYTES);
      expect(a!.store.sharedBytes).toBeLessThanOrEqual(KEEP_BYTES);
    }
    a!.get(0, 16 * AHEAD_BYTES, 1, 1 + chunk);
    expect(a!.reads).toEqual([[0, 1, 1 + chunk]]);
    // A's read of file 0 before it ended in the chunk: the second read asks nothing again, and the chunk stays among A's
    // pieces used once, which the other threads' reads do not make go.
    expect([a!.store.chargedBytes, a!.store.againBytes]).toEqual([chunk, 0]);
  });

  it("lets go of a thread's own piece used longest ago for one more than KEEP_PIECES, never another thread's", () => {
    // Files of 1000 bytes: a read elsewhere takes the whole file, its one block cut at the file's end.
    const [a, b] = threadsOf(2);
    b!.get(1, 1000, 5, 10);
    for (let file = 2; file < 2 + KEEP_PIECES + 1; file++) a!.get(file, 1000, 5, 10);
    expect(a!.store.chargedBytes).toBe(1000 * KEEP_PIECES);
    a!.get(3, 1000, 5, 10);
    b!.get(1, 1000, 5, 10);
    expect(b!.reads).toEqual([[1, 0, 1000]]);
    a!.reads.length = 0;
    a!.get(2, 1000, 5, 10);
    expect(a!.reads).toEqual([[2, 0, 1000]]);
  });

  for (const [threads, instance] of [
    [1, 'the serial instance'],
    [2, 'one thread of a run of 2 threads'],
  ] as const) {
    it(`keeps the pieces that a thread's reads ask again besides its KEEP_BYTES, up to the run's AGAIN_BYTES (120 MiB) in one thread, those used last (${instance})`, () => {
      // The run's bound (line WPUB-COLTITLE, DECISIONS 80): blast_formatter of a -db archive used 89.7 MiB asked again in
      // its one thread (RS2B).
      expect(AGAIN_BYTES).toBe(15 * KEEP_BYTES);
      const t = threadsOf(threads)[0]!;
      const size = 2 * AGAIN_BYTES;
      const count = AGAIN_BYTES / BLOCK_BYTES + 8;
      // Each block: a read elsewhere (its whole block), then, after the read of the next block, a read of bytes before where
      // its read ended: asked again.
      askAgainBlocks(t, 0, size, 0, count);
      expect(t.reads).toEqual(Array.from({ length: count }, (_, k) => [0, k * BLOCK_BYTES, (k + 1) * BLOCK_BYTES]));
      expect(t.store.againBytes).toBe(AGAIN_BYTES);
      expect(t.store.chargedBytes).toBe(0);
      expect(t.store.keptBytes).toBe(AGAIN_BYTES);
      // The 8 used longest ago went; the others are kept, however many bytes the thread reads once meanwhile.
      t.reads.length = 0;
      for (let at = 0; at < 2 * KEEP_BYTES; at += FIRST_AHEAD_BYTES) t.get(1, size, at, at + 10);
      expect(t.store.chargedBytes).toBeLessThanOrEqual(KEEP_BYTES);
      expect(t.store.againBytes).toBe(AGAIN_BYTES);
      t.reads.length = 0;
      for (let k = 8; k < count; k++) t.get(0, size, k * BLOCK_BYTES, (k + 1) * BLOCK_BYTES);
      expect(t.reads).toEqual([]);
      t.get(0, size, 7 * BLOCK_BYTES + 50, 7 * BLOCK_BYTES + 60);
      expect(t.reads).toEqual([[0, 7 * BLOCK_BYTES, 8 * BLOCK_BYTES]]);
    });
  }

  it("keeps at most AGAIN_BYTES asked again for the whole run, whichever of its threads asked: a thread past it lets go of its own pieces asked again used longest ago, never another thread's, else keeps the piece as read once; the run's count falls to 0 as its threads leave", () => {
    const buffer = makeStore(3, false);
    const [a, b, c] = [threadOf(buffer), threadOf(buffer), threadOf(buffer)];
    const size = 2 * AGAIN_BYTES;
    const pieces = AGAIN_BYTES / BLOCK_BYTES;
    // A asks again for all but 16 blocks of the run's bound, B for 24 blocks: B's first 16 fill the bound, and each of its
    // next 8 lets go of B's own block asked again used longest ago; A's stay.
    askAgainBlocks(a, 0, size, 0, pieces - 16);
    askAgainBlocks(b, 1, size, 0, 24);
    expect([a.store.againBytes, b.store.againBytes, againWords(buffer)]).toEqual([(pieces - 16) * BLOCK_BYTES, 16 * BLOCK_BYTES, [AGAIN_BYTES, pieces]]);
    a.reads.length = 0;
    b.reads.length = 0;
    for (let k = 0; k < pieces - 16; k++) a.get(0, size, k * BLOCK_BYTES + 200, k * BLOCK_BYTES + 210);
    for (let k = 8; k < 24; k++) b.get(1, size, k * BLOCK_BYTES + 200, k * BLOCK_BYTES + 210);
    expect([a.reads, b.reads]).toEqual([[], []]);
    b.get(1, size, 7 * BLOCK_BYTES + 200, 7 * BLOCK_BYTES + 210);
    expect(b.reads).toEqual([[1, 7 * BLOCK_BYTES, 8 * BLOCK_BYTES]]);
    // C, with no piece asked again of its own, finds the run's bound full: its blocks stay among those it read once (it
    // reads them again from them), and neither A's nor B's go; no thread waits.
    askAgainBlocks(c, 2, size, 0, 4);
    expect([c.store.againBytes, c.store.chargedBytes]).toEqual([0, 4 * BLOCK_BYTES]);
    c.reads.length = 0;
    for (let k = 0; k < 4; k++) c.get(2, size, k * BLOCK_BYTES + 200, k * BLOCK_BYTES + 210);
    expect(c.reads).toEqual([]);
    expect([a.store.againBytes, b.store.againBytes, againWords(buffer)]).toEqual([(pieces - 16) * BLOCK_BYTES, 16 * BLOCK_BYTES, [AGAIN_BYTES, pieces]]);
    expect([a.store.waiting, b.store.waiting, c.store.waiting]).toEqual([0, 0, 0]);
    // A leaves: its share goes back to the run, and C's blocks asked again now go among its pieces asked again.
    a.store.leave();
    expect(againWords(buffer)).toEqual([16 * BLOCK_BYTES, 16]);
    askAgainBlocks(c, 2, size, 0, 4);
    expect([c.store.againBytes, c.store.chargedBytes, againWords(buffer)]).toEqual([4 * BLOCK_BYTES, 0, [20 * BLOCK_BYTES, 20]]);
    b.store.leave();
    c.store.leave();
    expect(againWords(buffer)).toEqual([0, 0]);
    const d = threadOf(buffer);
    expect([d.store.keptBytes, d.store.memoryBytes]).toEqual([0, 0]);
  });

  it("keeps at most AGAIN_BYTES / BLOCK_BYTES pieces asked again for the whole run, also pieces of a few bytes: one thread may hold them all, and a thread past them lets go of its own", () => {
    const pieces = AGAIN_BYTES / BLOCK_BYTES;
    const size = (pieces + 32) * BLOCK_BYTES;
    // Piece k: the 10 bytes of a read over the end of block k (its own bytes), asked again by a read of 4 of them after the
    // read of piece k + 1.
    const askAgainEnds = (t: ReturnType<typeof threadOf>, file: number, count: number) => {
      for (let k = 0; k <= count; k++) {
        if (k < count) t.get(file, size, (k + 1) * BLOCK_BYTES - 5, (k + 1) * BLOCK_BYTES + 5);
        if (k > 0) t.get(file, size, k * BLOCK_BYTES - 4, k * BLOCK_BYTES);
      }
    };
    const one = threadOf(makeStore(1, false));
    askAgainEnds(one, 0, pieces + 8);
    expect(one.store.againBytes).toBe(10 * pieces);
    one.reads.length = 0;
    for (let k = 8; k < pieces + 8; k++) one.get(0, size, (k + 1) * BLOCK_BYTES - 5, (k + 1) * BLOCK_BYTES + 5);
    expect(one.reads).toEqual([]);
    one.get(0, size, 8 * BLOCK_BYTES - 4, 8 * BLOCK_BYTES);
    expect(one.reads).toEqual([[0, 7 * BLOCK_BYTES, 8 * BLOCK_BYTES]]);
    // Two threads of a run: B's first 4 pieces go for its last 4, then A's first one for A's next; none of the other's.
    const buffer = makeStore(2, false);
    const [a, b] = [threadOf(buffer), threadOf(buffer)];
    askAgainEnds(a, 0, pieces - 4);
    askAgainEnds(b, 1, 8);
    expect([a.store.againBytes, b.store.againBytes, againWords(buffer)]).toEqual([10 * (pieces - 4), 40, [10 * pieces, pieces]]);
    a.get(2, size, BLOCK_BYTES - 5, BLOCK_BYTES + 5);
    a.get(2, size, 3 * BLOCK_BYTES - 5, 3 * BLOCK_BYTES + 5);
    a.get(2, size, BLOCK_BYTES - 4, BLOCK_BYTES);
    expect([a.store.againBytes, b.store.againBytes, againWords(buffer)]).toEqual([10 * (pieces - 4), 40, [10 * pieces, pieces]]);
    a.reads.length = 0;
    b.reads.length = 0;
    for (let k = 4; k < 8; k++) b.get(1, size, (k + 1) * BLOCK_BYTES - 5, (k + 1) * BLOCK_BYTES + 5);
    for (let k = 1; k < pieces - 4; k++) a.get(0, size, (k + 1) * BLOCK_BYTES - 5, (k + 1) * BLOCK_BYTES + 5);
    expect([a.reads, b.reads]).toEqual([[], []]);
    a.get(0, size, BLOCK_BYTES - 4, BLOCK_BYTES);
    b.get(1, size, 4 * BLOCK_BYTES - 4, 4 * BLOCK_BYTES);
    expect([a.reads, b.reads]).toEqual([[[0, 0, BLOCK_BYTES]], [[1, 3 * BLOCK_BYTES, 4 * BLOCK_BYTES]]]);
  });

  it('asks nothing again of a file read in order, also where each read begins one byte before the last one ended', () => {
    const t = threadOf();
    const size = KEEP_BYTES + 2 * AHEAD_BYTES;
    for (let at = 0; at + 50_000 <= size; at += 50_000 - 1) {
      t.get(0, size, at, at + 50_000);
      expect(t.store.chargedBytes).toBeLessThanOrEqual(KEEP_BYTES);
    }
    expect(t.store.againBytes).toBe(0);
    t.reads.slice(1).forEach(([, start], i) => expect(start).toBe(t.reads[i]![2]));
  });

  it("asks nothing again for a fetch's own reads of a subject (header, last byte, sequence, last byte), also between another thread's reads; a later fetch of the subject asks again", () => {
    const [a, b] = threadsOf(2);
    const size = 4 * AHEAD_BYTES;
    const names = 1_000_000;
    // Subject 1: its header at 3,000 of file 1, its 1,500 letters at 100,000 of file 0 (block 1). Another thread's fetch
    // and A's read of the header file between A's reads of file 0 change nothing: each thread's reads of each file.
    a!.get(1, names, 3000, 3150);
    a!.get(0, size, 101_499, 101_500);
    b!.get(0, size, 2_000_000, 2_001_500);
    a!.get(0, size, 100_000, 101_500);
    a!.get(0, size, 101_499, 101_500);
    // Subject 2: its header at 9,000, its letters at 300,000 (block 4).
    a!.get(1, names, 9000, 9150);
    a!.get(0, size, 301_499, 301_500);
    a!.get(0, size, 300_000, 301_500);
    a!.get(0, size, 301_499, 301_500);
    expect(a!.reads).toEqual([
      [1, 0, BLOCK_BYTES],
      [0, BLOCK_BYTES, 2 * BLOCK_BYTES],
      [0, 4 * BLOCK_BYTES, 5 * BLOCK_BYTES],
    ]);
    expect([a!.store.chargedBytes, a!.store.againBytes]).toEqual([3 * BLOCK_BYTES, 0]);
    // A later fetch of subject 1 asks again for its block, from its first read: the last byte that its first fetch read
    // last, read again where A's last read of file 0 ended in another block.
    a!.get(0, size, 101_499, 101_500);
    expect([a!.store.chargedBytes, a!.store.againBytes]).toEqual([2 * BLOCK_BYTES, BLOCK_BYTES]);
    a!.get(0, size, 100_000, 101_500);
    a!.get(0, size, 101_499, 101_500);
    expect(a!.reads).toHaveLength(3);
    expect([a!.store.chargedBytes, a!.store.againBytes]).toEqual([2 * BLOCK_BYTES, BLOCK_BYTES]);
  });

  it("lowers a thread's charge when another thread's read ahead lets its shared pieces go, which keeps its older own piece", () => {
    // A's first read takes the whole file of 1000 bytes (its one block cut at the file's end).
    const [a, b] = threadsOf(2);
    a!.get(0, 1000, 5, 105);
    const starts = chainStarts(5);
    for (const at of starts) a!.get(1, 16 * AHEAD_BYTES, at, at + 10);
    expect(a!.store.chargedBytes).toBe(1000 + 2031616);
    expect(a!.store.sharedBytes).toBe(2031616);
    stream(b!, 2, 16 * AHEAD_BYTES, 9 * AHEAD_BYTES);
    // B's pieces are used later than A's: the run's room for shared pieces lets A's go first, and A is charged less.
    expect(a!.store.chargedBytes).toBe(1000);
    expect(b!.store.chargedBytes).toBeLessThanOrEqual(KEEP_BYTES);
    expect(a!.store.sharedBytes).toBeLessThanOrEqual(KEEP_BYTES);
    // A's 7 MiB own read (its own bytes: they lie in more than one block) now fits beside its first piece (with A's shared pieces still charged, the
    // piece would go). The re-read of the first piece, all of its file, begins where A's read of the file ended: it asks
    // nothing again.
    a!.get(3, 16 * AHEAD_BYTES, 1, 1 + 7 * AHEAD_BYTES);
    a!.reads.length = 0;
    a!.get(0, 1000, 5, 105);
    expect(a!.reads).toEqual([]);
    expect([a!.store.chargedBytes, a!.store.againBytes]).toEqual([7 * AHEAD_BYTES + 1000, 0]);
  });

  it("charges a shared piece its whole blocks: 64 KiB and 1 byte at a file's end take 2 blocks", () => {
    const [a, b] = threadsOf(2);
    const size = 2 * BLOCK_BYTES + 1;
    a!.get(0, size, 0, 10);
    a!.get(0, size, 65536, 65546);
    expect(a!.reads).toEqual([
      [0, 0, 65536],
      [0, 65536, size],
    ]);
    expect(a!.store.sharedBytes).toBe(3 * BLOCK_BYTES);
    expect(a!.store.chargedBytes).toBe(3 * BLOCK_BYTES);
    expect(a!.store.keptBytes).toBe(3 * BLOCK_BYTES);
    b!.get(0, size, 65530, size);
    expect(b!.reads).toEqual([]);
  });

  it("goes on from one byte of another thread's shared piece, reading ahead twice that piece's ahead", () => {
    const [a, b] = threadsOf(2);
    a!.get(0, 1_000_000, 0, 10);
    b!.get(0, 1_000_000, 65535, 70_000);
    expect(b!.reads).toEqual([[0, 65536, 196608]]);
  });

  it("goes on from another thread's own piece, one that holds the read's first byte or ends where it begins", () => {
    const [a, b] = threadsOf(2);
    a!.get(0, 1_000_000, 1000, 1100);
    b!.get(0, 1_000_000, 1050, 1200);
    a!.get(0, 1_000_000, 300_000, 300_100);
    b!.get(0, 1_000_000, 300_100, 300_200);
    expect(b!.reads).toEqual([
      [0, 1050, 1050 + 65536],
      [0, 300_100, 300_100 + 65536],
    ]);
  });

  it("lets go of every thread's pieces of a file that the run forgets: another thread's own pieces go when it next reads", () => {
    const [a, b] = threadsOf(2);
    a!.get(0, 1000, 5, 10);
    a!.get(1, 1000, 5, 10);
    b!.get(0, 1000, 0, 10);
    expect(b!.reads).toEqual([[0, 0, 1000]]);
    b!.store.forget(0);
    expect(a!.store.chargedBytes).toBe(1000);
    expect(b!.store.chargedBytes).toBe(0);
    a!.get(0, 1000, 5, 10);
    a!.get(1, 1000, 5, 10);
    b!.get(0, 1000, 0, 10);
    // Each read elsewhere takes the whole file of 1000 bytes (its one block cut at the file's end).
    expect(a!.reads).toEqual([
      [0, 0, 1000],
      [1, 0, 1000],
      [0, 0, 1000],
    ]);
    expect(b!.reads).toEqual([
      [0, 0, 1000],
      [0, 0, 1000],
    ]);
  });

  it("lets go of a thread's own pieces asked again when another thread forgets their file or the thread leaves: the charges and the run's memory fall with them", () => {
    const buffer = makeStore(2, false);
    const a = threadOf(buffer);
    const b = threadOf(buffer);
    // The store's word AGAIN_ALL (kept-store.ts): the bytes of every thread's own pieces asked again.
    const againAll = () => new Int32Array(buffer, 0, 11)[10];
    const size = 10 * BLOCK_BYTES;
    // A asks again for a block of file 0 and one of file 1: a read elsewhere, a read of another block, the first again.
    for (const file of [0, 1]) {
      a.get(file, size, 5 * BLOCK_BYTES + 100, 5 * BLOCK_BYTES + 200);
      a.get(file, size, 8 * BLOCK_BYTES + 100, 8 * BLOCK_BYTES + 200);
      a.get(file, size, 5 * BLOCK_BYTES + 50, 5 * BLOCK_BYTES + 60);
    }
    b.get(1, size, 2 * BLOCK_BYTES, 2 * BLOCK_BYTES + 10);
    expect([a.store.chargedBytes, a.store.againBytes, againAll(), b.store.chargedBytes]).toEqual([2, 2, 2, 1].map((n) => n * BLOCK_BYTES));
    expect([a.store.keptBytes, a.store.memoryBytes]).toEqual([5 * BLOCK_BYTES, 5 * BLOCK_BYTES]);
    // B forgets file 0: A's pieces of it go, the one asked again too, and the words fall at once (A lets go of the arrays
    // when it next reads); A then reads the block again.
    b.store.forget(0);
    expect([a.store.chargedBytes, a.store.againBytes, againAll(), b.store.chargedBytes]).toEqual([1, 1, 1, 1].map((n) => n * BLOCK_BYTES));
    expect([a.store.keptBytes, a.store.memoryBytes]).toEqual([3 * BLOCK_BYTES, 3 * BLOCK_BYTES]);
    a.get(0, size, 5 * BLOCK_BYTES + 50, 5 * BLOCK_BYTES + 60);
    expect(a.reads.at(-1)).toEqual([0, 5 * BLOCK_BYTES, 6 * BLOCK_BYTES]);
    a.get(1, size, 5 * BLOCK_BYTES + 50, 5 * BLOCK_BYTES + 60);
    expect(a.reads).toHaveLength(5);
    // A leaves: its pieces of both kinds go; B's stay; the thread that takes A's place starts with nothing.
    a.store.leave();
    expect([b.store.keptBytes, b.store.memoryBytes, againAll()]).toEqual([BLOCK_BYTES, BLOCK_BYTES, 0]);
    const c = threadOf(buffer);
    expect([c.store.chargedBytes, c.store.againBytes]).toEqual([0, 0]);
    b.get(1, size, 2 * BLOCK_BYTES + 20, 2 * BLOCK_BYTES + 30);
    c.get(1, size, 5 * BLOCK_BYTES + 50, 5 * BLOCK_BYTES + 60);
    expect([b.reads.length, c.reads.length]).toEqual([1, 1]);
  });

  it("gives back a thread's place when it leaves: its own pieces go, its shared ones stay; a thread more than the run's keeps its own", () => {
    const buffer = makeStore(2, false);
    const a = threadOf(buffer);
    const b = threadOf(buffer);
    a.get(0, 1_000_000, 0, 10);
    a.get(1, 1000, 5, 10);
    // A thread more than the run's (review of R3, nit 5) has no place: it keeps its reads in a store of its own, as each
    // thread did before WW4m, reading the bytes of the run's pieces from the Blob and charging the run nothing.
    const extra = threadOf(buffer);
    extra.get(0, 1_000_000, 0, 10);
    extra.get(0, 1_000_000, 20, 30);
    extra.get(1, 1000, 5, 10);
    expect(extra.reads).toEqual([
      [0, 0, FIRST_AHEAD_BYTES],
      [1, 0, 1000],
    ]);
    expect(extra.store.chargedBytes).toBe(FIRST_AHEAD_BYTES + 1000);
    expect(b.store.keptBytes).toBe(65536 + 1000);
    extra.store.leave();
    a.store.leave();
    expect(b.store.keptBytes).toBe(65536);
    const c = threadOf(buffer);
    expect(c.store.chargedBytes).toBe(65536);
    b.get(0, 1_000_000, 0, 100);
    c.get(1, 1000, 5, 10);
    expect(b.reads).toEqual([]);
    expect(c.reads).toEqual([[1, 0, 1000]]);
    expect(() => new KeptStore(new ArrayBuffer(storeBytes(2)))).toThrow(/made by makeStore/);
  });

  it('puts kept bytes of blocks that follow one another in the buffer with one copy, a freed piece giving its blocks back in their order', () => {
    const [a] = threadsOf(2);
    const size = 1_000_000;
    a!.get(0, size, 0, 10);
    a!.get(1, size, 0, 10);
    a!.get(0, size, 65536, 65546);
    expect(partsOf(a!.store, 0, size, 65536, 196608).length).toBe(1);
    // File 0's pieces go, their blocks back in their order (the 2 blocks of its second piece first, then its first's).
    a!.store.forget(0);
    a!.get(2, size, 0, 10);
    a!.get(2, size, 65536, 65546);
    expect(a!.reads.slice(-2)).toEqual([
      [2, 0, 65536],
      [2, 65536, 196608],
    ]);
    // The second piece of file 2 takes the last of file 0's 2 blocks and then the block of its first piece: two spans.
    expect(partsOf(a!.store, 2, size, 65536, 196608).length).toBe(2);
    expect(partsOf(a!.store, 2, size, 65536, 65636).length).toBe(1);
    expect(a!.store.sharedBytes).toBe(4 * BLOCK_BYTES);
  });

  it("keeps a read ahead that finds the shared pieces all being filled as the thread's own, read ahead, and lets go of nothing for it before; then the S pieces used longest ago go first, whichever thread read them", () => {
    // The review of R3 (should-fix 1): 12 threads each read ahead in a chain, each inside the read of the one before (its
    // piece being filled), until the 12th (at 8128 KiB) finds the run's room for shared pieces taken by those being filled.
    // Its thread held 7 MiB of its own before (whole blocks): 7 MiB and the 1 MiB ahead fit its charge, so both stay.
    const threads = threadsOf(13);
    const size = 16 * AHEAD_BYTES;
    const starts = chainStarts(12);
    const last = threads[11]!;
    last.get(1, size, 5 * AHEAD_BYTES, 12 * AHEAD_BYTES);
    const inner: Array<[number, number, number]> = [];
    const nest = (k: number): void => {
      const bytes = readOf(threads[k]!.store, 0, size, starts[k]!, starts[k]! + 10, (at, stop) => {
        inner.push([k, at, stop]);
        if (k < 11) nest(k + 1);
        return bytesOf(0, at, stop);
      });
      expect(Buffer.from(bytes).equals(Buffer.from(bytesOf(0, starts[k]!, starts[k]! + 10)))).toBe(true);
    };
    nest(0);
    expect(inner.slice(0, 11).map(([, at, stop]) => [at, stop])).toEqual(starts.slice(0, 11).map((at, k) => [at, starts[k + 1]!]));
    expect(inner[11]).toEqual([11, starts[11]!, starts[11]! + AHEAD_BYTES]);
    expect(last.store.sharedBytes).toBe(starts[11]!);
    expect(last.store.chargedBytes).toBe(KEEP_BYTES);
    // Its next reads in order take the bytes that it read ahead, and its 7 MiB are still kept: no read of the Blob.
    for (let k = 1; k < 6; k++) last.get(0, size, starts[11]! + 10 * k, starts[11]! + 10 * (k + 1));
    last.get(1, size, 5 * AHEAD_BYTES, 5 * AHEAD_BYTES + 100);
    expect(last.reads).toEqual([[1, 5 * AHEAD_BYTES, 12 * AHEAD_BYTES]]);
    // The next read ahead from there, of another thread, finds room: the run's oldest shared pieces go (those of the
    // threads 0-3, 64 KiB to 512 KiB), their makers' charges falling.
    const next = threads[12]!;
    next.get(0, size, starts[11]! + AHEAD_BYTES, starts[11]! + AHEAD_BYTES + 10);
    expect(next.reads).toEqual([[0, starts[11]! + AHEAD_BYTES, starts[11]! + 2 * AHEAD_BYTES]]);
    expect(next.store.sharedBytes).toBe(KEEP_BYTES);
    expect(threads.slice(0, 5).map((thread) => thread.store.chargedBytes)).toEqual([0, 0, 0, 0, AHEAD_BYTES]);
    expect(next.store.keptBytes).toBe(2 * KEEP_BYTES);
  });

  it("lets its own piece used longest ago go for a read ahead kept as its own where the shared pieces are all being filled, as before WW4m", () => {
    // The review of R3 (should-fix 1, its 7.5 MiB case): 7.5 MiB of its own and the 1 MiB ahead do not fit its charge.
    const threads = threadsOf(10);
    const size = 100 * AHEAD_BYTES;
    const last = threads[9]!;
    last.get(1, size, 5_000_000, 5_000_000 + 7.5 * AHEAD_BYTES);
    // Thread 0 reads ahead from the file's start to 1984 KiB; threads 1-8 each fill 1 MiB from there at once, and thread 9
    // goes on from the last of them, 10 bytes at a time.
    const starts = chainStarts(6);
    for (const start of starts.slice(0, 5)) threads[0]!.get(0, size, start, start + 10);
    const from = (k: number) => starts[5]! + (k - 1) * AHEAD_BYTES;
    const nest = (k: number): void => {
      if (k === 9) {
        for (let j = 0; j < 6; j++) last.get(0, size, from(9) + 10 * j, from(9) + 10 * (j + 1));
        return;
      }
      readOf(threads[k]!.store, 0, size, from(k), from(k) + 10, (at, stop) => {
        nest(k + 1);
        return bytesOf(0, at, stop);
      });
    };
    nest(1);
    expect(last.reads.slice(1)).toEqual([[0, from(9), from(9) + AHEAD_BYTES]]);
    expect(last.store.chargedBytes).toBe(AHEAD_BYTES);
    last.get(1, size, 5_000_000, 5_000_100);
    expect(last.reads.length).toBe(3);
  });

  it("keeps the run's own pieces and the blocks that it ever wrote within its threads times KEEP_BYTES: a thread whose own reads would pass it keeps none", () => {
    // The review of R3 (should-fix 2), T = 2: A reads ahead through 8 MiB of shared pieces (every block written), then A
    // and B each read 8 MiB here and there. A's shared pieces go for its own reads, but their blocks stay written: A keeps
    // its 8 MiB, and B, with nothing of its own to let go of, keeps none (before: 24 MiB, B's 8 MiB too). Their reads lie in
    // whole blocks, each 1 MiB.
    const [a, b] = threadsOf(2);
    const size = 64 * AHEAD_BYTES;
    for (const start of chainStarts(13)) a!.get(0, size, start, start + 10);
    expect(a!.store.memoryBytes).toBe(KEEP_BYTES);
    const here = (k: number) => (1 + 2 * k) * AHEAD_BYTES;
    for (const thread of [a!, b!]) {
      for (let k = 0; k < 8; k++) {
        thread.get(1, size, here(k), here(k) + AHEAD_BYTES);
        expect(a!.store.memoryBytes).toBeLessThanOrEqual(2 * KEEP_BYTES);
      }
    }
    expect(a!.store.chargedBytes).toBe(KEEP_BYTES);
    expect(a!.store.sharedBytes).toBe(0);
    expect(b!.store.chargedBytes).toBe(0);
    expect(a!.store.memoryBytes).toBe(2 * KEEP_BYTES);
    // A's reads are kept; B's are not, and B reads them again.
    const before = [a!.reads.length, b!.reads.length];
    for (const thread of [a!, b!]) thread.get(1, size, here(3) + 5, here(3) + 50);
    expect([a!.reads.length, b!.reads.length]).toEqual([before[0], before[1]! + 1]);
  });

  it("counts the run's memory for kept bytes exactly at any number of threads: 260 threads that each keep 8 MiB of their own reads, past 2^31 bytes", () => {
    const threads = 260;
    const buffer = makeStore(threads, false);
    const stores = Array.from({ length: threads }, () => new KeptStore(buffer));
    // Each thread's read elsewhere over more than one block is its own piece of its own bytes; the "Blob" gives one array
    // to all (the store keeps the array that a read gave).
    const bytes = new Uint8Array(KEEP_BYTES);
    stores.forEach((store, t) => store.read(t, 2 * KEEP_BYTES, 1, 1 + KEEP_BYTES, (from, stop) => bytes.subarray(0, stop - from), () => {}));
    expect([stores[0]!.keptBytes, stores[0]!.memoryBytes]).toEqual([threads * KEEP_BYTES, threads * KEEP_BYTES]);
    for (const store of stores) store.leave();
    expect([stores[0]!.keptBytes, stores[0]!.memoryBytes]).toEqual([0, 0]);
  });

  it("keeps each thread's 8 MiB of its own reads, as before WW4m, in a run that writes no block", () => {
    const [a, b] = threadsOf(2);
    const size = 64 * AHEAD_BYTES;
    const here = (k: number) => (1 + 2 * k) * AHEAD_BYTES;
    for (const thread of [a!, b!]) for (let k = 0; k < 8; k++) thread.get(1, size, here(k), here(k) + AHEAD_BYTES);
    expect([a!.store.chargedBytes, b!.store.chargedBytes, a!.store.memoryBytes]).toEqual([KEEP_BYTES, KEEP_BYTES, 2 * KEEP_BYTES]);
    for (const thread of [a!, b!]) for (let k = 0; k < 8; k++) thread.get(1, size, here(k) + 5, here(k) + 50);
    expect([a!.reads.length, b!.reads.length]).toEqual([8, 8]);
  });

  it("takes the bytes of a thread's own pieces without the run's lock, which it takes for those of shared pieces", () => {
    // The review of R3 (nit 3): with the lock word held, an own hit still reads; a read of a shared piece takes the lock
    // (in a store that no other thread shares, a held lock is an error). So does the first read that asks again for bytes
    // of an own piece, once: the piece's charge moves among the thread's pieces asked again, which other threads change
    // too (`forget`); its later reads take no lock. A read that fails (here at the held lock) is no read of the file.
    const buffer = makeStore(2, false);
    const a = threadOf(buffer);
    a.get(0, 1_000_000, 0, 10);
    a.get(1, 1_000_000, 5000, 9000);
    const lock = new Int32Array(buffer, 0, 1);
    lock[0] = 1;
    a.get(1, 1_000_000, 9000, 12_000);
    expect(() => a.get(0, 1_000_000, 20, 30)).toThrow(/locked by its own thread/);
    lock[0] = 0;
    // A reads another place of file 1: its next read of the first block is a later fetch's, which asks again.
    a.get(1, 1_000_000, 500_000, 500_010);
    lock[0] = 1;
    expect(() => a.get(1, 1_000_000, 6000, 8000)).toThrow(/locked by its own thread/);
    lock[0] = 0;
    a.get(1, 1_000_000, 6000, 8000);
    expect(a.store.againBytes).toBe(BLOCK_BYTES);
    lock[0] = 1;
    a.get(1, 1_000_000, 5000, 6000);
    lock[0] = 0;
    a.get(0, 1_000_000, 20, 30);
    expect(a.reads).toEqual([
      [0, 0, 65536],
      [1, 0, BLOCK_BYTES],
      [1, 7 * BLOCK_BYTES, 8 * BLOCK_BYTES],
    ]);
  });

  it("takes bytes that a thread's own piece and an older shared piece both keep from the shared piece, as before", () => {
    // A's own block of 100 bytes, then its read ahead from the block's end (a shared piece); B's read from before both
    // does not go on from anything, so it is B's own (its own bytes: they lie in more than one block), and holds bytes
    // of A's shared piece, which was made first.
    const buffer = makeStore(2, false);
    const [a, b] = [threadOf(buffer), threadOf(buffer)];
    a.get(0, 1_000_000, 100_000, 100_100);
    a.get(0, 1_000_000, 2 * BLOCK_BYTES, 2 * BLOCK_BYTES + 10);
    expect(a.reads).toEqual([
      [0, BLOCK_BYTES, 2 * BLOCK_BYTES],
      [0, 2 * BLOCK_BYTES, 2 * BLOCK_BYTES + FIRST_AHEAD_BYTES],
    ]);
    b.get(0, 1_000_000, 60_000, 140_000);
    expect(b.reads).toEqual([[0, 60_000, 140_000]]);
    // Bytes of the shared piece that B's piece holds too come from the store's blocks, those before it from B's own
    // array (compared as one boolean: a failing toBe of two buffers of megabytes would print them).
    b.get(0, 1_000_000, 135_000, 135_010);
    expect(b.parts.at(-1)!.buffer === buffer, 'bytes of the shared piece from the store').toBe(true);
    b.get(0, 1_000_000, 60_500, 60_510);
    expect(b.parts.at(-1)!.buffer === b.arrays[0]!.buffer, "bytes before it from B's own array").toBe(true);
    expect(b.reads.length).toBe(1);
  });

  it("stamps a use of a shared piece under the run's lock, after the thread's own bytes: the shared piece used last goes last, whichever thread used it", () => {
    // The second review of R3b (nit B): A takes its own bytes without the lock, then those of its shared piece Z under the
    // lock; meanwhile (inside A's put of its own bytes, standing for another thread) B uses Z, then its shared piece Y. Z,
    // used last (by A), goes after Y once the run's shared pieces are full. With A's stamp taken before its own bytes, Z
    // was taken as used before Y, and went first.
    const size = 1_000_000;
    const buffer = makeStore(3, false);
    const [a, b, c] = [threadOf(buffer), threadOf(buffer), threadOf(buffer)];
    a.get(0, size, 100_000, 100_100);
    a.get(0, size, 2 * BLOCK_BYTES, 2 * BLOCK_BYTES + 10);
    b.get(1, size, 0, 10);
    expect(a.reads).toEqual([
      [0, BLOCK_BYTES, 2 * BLOCK_BYTES],
      [0, 2 * BLOCK_BYTES, 2 * BLOCK_BYTES + FIRST_AHEAD_BYTES],
    ]);
    expect(b.reads).toEqual([[1, 0, FIRST_AHEAD_BYTES]]);
    // B's reads run where A holds no lock (in a store that no other thread shares, a held lock is an error).
    const bytes = new Uint8Array(100);
    let nested = false;
    a.store.read(0, size, 2 * BLOCK_BYTES - 50, 2 * BLOCK_BYTES + 50, () => expect.unreachable('the bytes are kept'), (part, at) => {
      bytes.set(part, at);
      if (nested) return;
      nested = true;
      b.get(0, size, 2 * BLOCK_BYTES + 100, 2 * BLOCK_BYTES + 110);
      b.get(1, size, 20, 30);
    });
    expect(Buffer.from(bytes).equals(Buffer.from(bytesOf(0, 2 * BLOCK_BYTES - 50, 2 * BLOCK_BYTES + 50)))).toBe(true);
    expect(b.reads.length).toBe(1);
    // C's reads ahead from file starts fill the run's shared pieces; its next lets go of the one used longest ago: Y (B's
    // charge falls), not Z.
    for (let file = 2; file < KEEP_PIECES; file++) c.get(file, size, 0, 10);
    expect(c.store.sharedBytes).toBe(KEEP_PIECES * FIRST_AHEAD_BYTES);
    c.get(KEEP_PIECES, size, 0, 10);
    expect([a.store.chargedBytes, b.store.chargedBytes]).toEqual([BLOCK_BYTES + FIRST_AHEAD_BYTES, 0]);
    b.get(0, size, 2 * BLOCK_BYTES + 200, 2 * BLOCK_BYTES + 210);
    b.get(1, size, 40, 50);
    expect(b.reads).toEqual([
      [1, 0, FIRST_AHEAD_BYTES],
      [1, 0, BLOCK_BYTES],
    ]);
  });

  it("stamps a thread's own piece when it keeps it, after its read of the Blob: its shared piece that another thread used meanwhile goes first", () => {
    // The second review of R3b (nit B), its keep: A keeps its own piece K after its read of the Blob, during which B uses
    // A's shared piece Z. A's piece past KEEP_PIECES lets go of Z, used before K, as A's own store did before WW4m (A used Z
    // before K there). With the stamp of A's pass taken before its read of the Blob, K went.
    const size = 1_000_000;
    const [a, b] = threadsOf(2);
    a!.get(0, size, 0, 10);
    const bytes = readOf(a!.store, 1, size, 500_000, 500_010, (at, stop) => {
      b!.get(0, size, 100, 110);
      return bytesOf(1, at, stop);
    });
    expect(Buffer.from(bytes).equals(Buffer.from(bytesOf(1, 500_000, 500_010)))).toBe(true);
    expect(b!.reads).toEqual([]);
    // A's other pieces, each used after both, each a block of a larger file: Z, K and KEEP_PIECES - 2 own pieces make
    // KEEP_PIECES, KEEP_BYTES.
    const large = 2 * KEEP_BYTES;
    for (let k = 0; k < KEEP_PIECES - 2; k++) a!.get(2, large, k * BLOCK_BYTES + 100, k * BLOCK_BYTES + 110);
    expect(a!.store.chargedBytes).toBe(KEEP_BYTES);
    a!.get(2, large, KEEP_PIECES * BLOCK_BYTES + 100, KEEP_PIECES * BLOCK_BYTES + 110);
    expect(a!.store.chargedBytes).toBe(KEEP_BYTES);
    a!.reads.length = 0;
    a!.get(1, size, 500_000, 500_010);
    expect(a!.reads).toEqual([]);
    a!.get(0, size, 200, 210);
    expect(a!.reads).toEqual([[0, 0, BLOCK_BYTES]]);
  });

  for (const threads of [1, 2]) {
    const instance = threads === 1 ? 'the serial instance' : 'a run of 2 threads';

    it(`keeps the places of files of more than 2^32 bytes exact (${instance})`, () => {
      const { reads, get } = threadsOf(threads)[0]!;
      const size = 2 ** 33 + 12_345;
      const at = 2 ** 32 + 7;
      get(0, size, at, at + 100);
      get(0, size, at + 100, at + 200);
      get(0, size, at + 50, at + 150);
      get(0, size, 2 ** 32 + BLOCK_BYTES, 2 ** 32 + BLOCK_BYTES + 100);
      get(0, size, size - 10, size);
      get(0, size, size - 30, size - 5);
      get(0, size, 2 ** 31 - 5, 2 ** 31 + 5);
      get(0, size, 2 ** 31 + 5, 2 ** 31 + 50);
      // A read elsewhere in one block takes the whole block (cut at the file's end), one over a block's end its own
      // bytes, as run-directory.ts reads; a read that goes on from where a piece ends reads ahead.
      expect(reads).toEqual([
        [0, 2 ** 32, 2 ** 32 + BLOCK_BYTES],
        [0, 2 ** 32 + BLOCK_BYTES, 2 ** 32 + BLOCK_BYTES + 64 * 1024],
        [0, 2 ** 33, size],
        [0, 2 ** 31 - 5, 2 ** 31 + 5],
        [0, 2 ** 31 + 5, 2 ** 31 + 5 + 64 * 1024],
      ]);
    });

    it(`lets the pieces that a read took bytes from make room for the rest of its bytes, as before WW4m (${instance})`, () => {
      const { store, reads, get } = threadsOf(threads)[0]!;
      const size = 2 * KEEP_BYTES;
      get(0, size, 1, 101);
      // The rest of a read of KEEP_BYTES bytes that goes on in the kept block needs its room too: the block goes, the rest
      // is kept.
      get(0, size, 101, 101 + KEEP_BYTES);
      expect(store.keptBytes).toBe(KEEP_BYTES + 101 - BLOCK_BYTES);
      get(0, size, BLOCK_BYTES + 1, BLOCK_BYTES + 1001);
      get(0, size, 1, 101);
      expect(reads).toEqual([
        [0, 0, BLOCK_BYTES],
        [0, BLOCK_BYTES, 101 + KEEP_BYTES],
        [0, 0, BLOCK_BYTES],
      ]);
    });

    it(`lets go of the pieces of a file of the run when it forgets it (${instance})`, () => {
      const { store, reads, get } = threadsOf(threads)[0]!;
      get(0, 1000, 0, 10);
      get(1, 1000, 0, 10);
      store.forget(0);
      // The read at the file's start took 64 KiB ahead, within the file's 1000 bytes (a shared piece: a block).
      expect(store.keptBytes).toBe(threads === 1 ? 1000 : BLOCK_BYTES);
      get(1, 1000, 0, 10);
      get(0, 1000, 0, 10);
      expect(reads.map(([file]) => file)).toEqual([0, 1, 0]);
    });

    it(`keeps nothing of a read that fails, also one that gave fewer bytes than it asked for, and keeps the next read (${instance})`, () => {
      const [a, b] = threadsOf(threads === 1 ? 1 : 2);
      const put = () => expect.unreachable('a failed read puts no bytes');
      expect(() => a!.store.read(0, 1000, 0, 10, () => bytesOf(0, 0, 999), put)).toThrow(/a read of 1000 bytes of a file gave 999/);
      const fail = () => {
        throw new Error('the file changed');
      };
      expect(() => a!.store.read(0, 1000, 0, 10, fail, put)).toThrow(/the file changed/);
      // A failed read that does not read ahead (an own piece) leaves no piece that another read would go on from.
      expect(() => a!.store.read(1, 1000, 5, 10, fail, put)).toThrow(/the file changed/);
      expect(a!.store.keptBytes).toBe(0);
      (b ?? a)!.get(1, 1000, 10, 20);
      expect((b ?? a)!.reads).toEqual([[1, 0, 1000]]);
      a!.get(0, 1000, 0, 10);
      a!.get(0, 1000, 10, 20);
      expect(a!.reads.filter(([file]) => file === 0)).toEqual([[0, 0, 1000]]);
      expect(a!.store.chargedBytes).toBe(threads === 1 ? 1000 + 1000 : BLOCK_BYTES);
    });

    it(`gives the bytes of every read of many places of several files by the run's threads, each within its charge (${instance})`, () => {
      const run = threadsOf(threads === 1 ? 1 : 3);
      // Reads here and there and in order in five files of 3 MiB (a fixed sequence of numbers), every one checked: the
      // pieces come and go many times over, each shared one taking the blocks that others left.
      let seed = 12345;
      const random = (below: number) => {
        seed = (seed * 48271) % 2147483647;
        return seed % below;
      };
      const files = 5;
      const fileSize = 3 * AHEAD_BYTES + 777;
      const next = new Array<number>(files).fill(0);
      for (let n = 0; n < 3000; n++) {
        const thread = run[random(run.length)]!;
        const file = random(files);
        const length = 1 + random(random(4) === 0 ? 200_000 : 5000);
        const start = random(3) === 0 ? random(fileSize - 1) : next[file]!;
        const end = Math.min(fileSize, start + length);
        thread.get(file, fileSize, start, end);
        next[file] = end === fileSize ? 0 : end;
        let again = 0;
        for (const each of run) {
          expect(each.store.chargedBytes).toBeLessThanOrEqual(KEEP_BYTES);
          expect(each.store.againBytes).toBeLessThanOrEqual(AGAIN_BYTES);
          again += each.store.againBytes;
        }
        expect(thread.store.sharedBytes).toBeLessThanOrEqual(threads === 1 ? 0 : KEEP_BYTES);
        // The pieces asked again have AGAIN_BYTES per thread besides the run's KEEP_BYTES per thread.
        expect(thread.store.memoryBytes - again).toBeLessThanOrEqual(run.length * KEEP_BYTES);
      }
    });
  }

  for (const threads of [1, 2, 3, 5]) {
    it(`gives the bytes of every read while the run's ${threads} thread(s) ask again for more than AGAIN_BYTES, of which the run keeps at most AGAIN_BYTES; its count falls to 0 as they leave`, { timeout: 120_000 }, () => {
      const buffer = makeStore(threads, false);
      const run = Array.from({ length: threads }, () => threadOf(buffer));
      // Reads of a few bytes here and there in two files of 256 MiB (8,192 blocks, more than the run's bound holds), half
      // of them again in one of the last 4 blocks that the thread read so, and some longer reads (a fixed sequence of
      // numbers); every read's bytes are checked, and the counts after each read.
      let seed = 4242 + threads;
      const random = (below: number) => {
        seed = (seed * 48271) % 2147483647;
        return seed % below;
      };
      const files = 2;
      const fileSize = 256 * AHEAD_BYTES + 777;
      const recent = run.map(() => [] as Array<[number, number]>);
      let most = 0;
      const wrong: string[] = [];
      for (let n = 0; n < 16_000; n++) {
        const t = random(threads);
        const kind = random(8);
        let file = random(files);
        let start = random(fileSize - 100);
        let end = start + 1 + random(99);
        if (kind < 4 && recent[t]!.length > 0) {
          const [again, block] = recent[t]![random(recent[t]!.length)]!;
          file = again;
          start = block * BLOCK_BYTES + random(50);
          end = start + 1 + random(99);
        } else if (kind === 7) end = Math.min(fileSize, start + 1 + random(20_000));
        else {
          recent[t]!.push([file, Math.floor(start / BLOCK_BYTES)]);
          if (recent[t]!.length > 4) recent[t]!.shift();
        }
        run[t]!.get(file, fileSize, start, end);
        // The arrays that the reads returned are the store's to keep or not: the test keeps none.
        run[t]!.arrays.length = 0;
        let again = 0;
        for (const each of run) {
          if (each.store.chargedBytes > KEEP_BYTES) wrong.push(`read ${n}: a thread charged ${each.store.chargedBytes}`);
          again += each.store.againBytes;
        }
        const [all, count] = againWords(buffer);
        if (all !== again || again > AGAIN_BYTES || count! > AGAIN_BYTES / BLOCK_BYTES) wrong.push(`read ${n}: asked again ${again}, run ${all} in ${count}`);
        if (run[t]!.store.memoryBytes - again > threads * KEEP_BYTES) wrong.push(`read ${n}: memory ${run[t]!.store.memoryBytes}`);
        most = Math.max(most, again);
      }
      expect(wrong).toEqual([]);
      // The reads asked again for more than the bound: it was full.
      expect(most).toBeGreaterThan(AGAIN_BYTES - KEEP_BYTES);
      for (const each of run) each.store.leave();
      expect(againWords(buffer)).toEqual([0, 0]);
    });
  }

  it('gives the bytes of a read ahead whose file the run forgets while it fills its piece, and keeps none of them', () => {
    const [a] = threadsOf(2);
    const bytes = readOf(a!.store, 0, 1_000_000, 0, 1000, (at, stop) => {
      a!.store.forget(0);
      return bytesOf(0, at, stop);
    });
    expect(Buffer.from(bytes).equals(Buffer.from(bytesOf(0, 0, 1000)))).toBe(true);
    expect(a!.store.keptBytes).toBe(0);
    a!.get(0, 1_000_000, 0, 1000);
    expect(a!.reads).toEqual([[0, 0, 65536]]);
  });
});

describe("threads of a run on the store that they share (Node worker threads, one SharedArrayBuffer)", () => {
  const workers: Worker[] = [];
  afterEach(async () => {
    await Promise.all(workers.splice(0).map((worker) => worker.terminate()));
  });

  /** A worker thread of the run (tests/support/kept-store-worker.ts) and what it answers to its asks, in order. */
  function thread(buffer: SharedArrayBuffer, gate: SharedArrayBuffer) {
    const answers: Array<{ reads: Array<[number, number]>; right?: boolean; error?: string; waits?: Array<number | undefined> }> = [];
    const worker = new Worker(new URL('./support/kept-store-worker.ts', import.meta.url), { workerData: { buffer, gate } });
    workers.push(worker);
    worker.on('message', (answer: (typeof answers)[number]) => answers.push(answer));
    worker.on('error', (error: Error) => answers.push({ reads: [], error: error.message }));
    return { worker, answers };
  }
  /** The store of a run of `threads` threads: the test's own thread (which watches it) and worker threads. */
  const runStore = (threads: number) => makeStore(threads, true) as SharedArrayBuffer;
  /** Waits for a step of the worker threads, which start slowly on a loaded machine. */
  const until = (check: () => void) => vi.waitFor(check, { timeout: 30_000, interval: 5 });
  const pause = (ms: number) => new Promise((resolve) => setTimeout(resolve, ms));
  /** Lets go of the held read of the threads on `gate`. */
  const letGo = (words: Int32Array) => {
    Atomics.store(words, 1, 1);
    Atomics.notify(words, 1);
  };
  /** That a thread waited, each wait for at most WAIT_SLICE_MS (none untimed), at least `times` times. */
  const slicedWaits = (waits: Array<number | undefined> | undefined, times: number) => {
    expect(waits!.length).toBeGreaterThanOrEqual(times);
    expect(waits!.every((timeout) => timeout === WAIT_SLICE_MS)).toBe(true);
  };

  it('a thread that needs bytes that another is reading ahead waits for them, then takes them without a read of its own', async () => {
    const buffer = runStore(3);
    const gate = new SharedArrayBuffer(8);
    const words = new Int32Array(gate);
    const store = new KeptStore(buffer);
    const a = thread(buffer, gate);
    const b = thread(buffer, gate);
    // A reads from the file's start (64 KiB ahead) and holds inside its read, on the shared piece being filled.
    a.worker.postMessage({ file: 3, size: 1_000_000, start: 0, end: 1000, hold: true });
    await until(() => expect(Atomics.load(words, 0)).toBe(1));
    // B asks for bytes of that piece: it waits, and stays waiting while A holds.
    b.worker.postMessage({ file: 3, size: 1_000_000, start: 500, end: 40_000 });
    await until(() => expect(store.waiting).toBe(1));
    await pause(3 * WAIT_SLICE_MS);
    expect(b.answers).toEqual([]);
    letGo(words);
    await until(() => expect(b.answers.length).toBe(1));
    await until(() => expect(a.answers.length).toBe(1));
    expect(a.answers).toMatchObject([{ reads: [[0, 65536]], right: true }]);
    expect(b.answers).toMatchObject([{ reads: [], right: true }]);
    // B waited in slices (R0 of WW4m waited with no timeout: once, until A's notify).
    slicedWaits(b.answers[0]!.waits, 2);
    expect(store.waiting).toBe(0);
    expect(store.keptBytes).toBe(65536);
  });

  it("a read ahead that fails frees its piece and wakes the thread that waits, which then reads for itself", async () => {
    const buffer = runStore(3);
    const gate = new SharedArrayBuffer(8);
    const words = new Int32Array(gate);
    const store = new KeptStore(buffer);
    const a = thread(buffer, gate);
    const b = thread(buffer, gate);
    a.worker.postMessage({ file: 3, size: 1_000_000, start: 0, end: 1000, hold: true, fail: true });
    await until(() => expect(Atomics.load(words, 0)).toBe(1));
    b.worker.postMessage({ file: 3, size: 1_000_000, start: 500, end: 40_000 });
    await until(() => expect(store.waiting).toBe(1));
    letGo(words);
    await until(() => expect(b.answers.length).toBe(1));
    await until(() => expect(a.answers.length).toBe(1));
    expect(a.answers).toMatchObject([{ reads: [[0, 65536]], error: 'Error: the file changed' }]);
    // B's read begins elsewhere (nothing is kept before it): its whole block, which it keeps as its own.
    expect(b.answers).toMatchObject([{ reads: [[0, BLOCK_BYTES]], right: true }]);
    slicedWaits(b.answers[0]!.waits, 1);
    expect(store.keptBytes).toBe(BLOCK_BYTES);
  });

  it('a thread that waits for bytes of a file that the run forgets meanwhile looks again and reads them; the fill is not kept', async () => {
    const buffer = runStore(3);
    const gate = new SharedArrayBuffer(8);
    const words = new Int32Array(gate);
    const store = new KeptStore(buffer);
    const a = thread(buffer, gate);
    const b = thread(buffer, gate);
    a.worker.postMessage({ file: 3, size: 1_000_000, start: 0, end: 1000, hold: true });
    await until(() => expect(Atomics.load(words, 0)).toBe(1));
    b.worker.postMessage({ file: 3, size: 1_000_000, start: 500, end: 40_000 });
    await until(() => expect(store.waiting).toBe(1));
    store.forget(3);
    // B does not wait for A any more: it reads for itself while A still holds.
    await until(() => expect(b.answers.length).toBe(1));
    expect(b.answers).toMatchObject([{ reads: [[0, BLOCK_BYTES]], right: true }]);
    expect(a.answers).toEqual([]);
    letGo(words);
    await until(() => expect(a.answers.length).toBe(1));
    expect(a.answers).toMatchObject([{ reads: [[0, 65536]], right: true }]);
    // A's piece was forgotten as it filled: only B's own block is kept.
    expect(store.keptBytes).toBe(BLOCK_BYTES);
    expect(store.waiting).toBe(0);
  });

  it('a read that takes bytes of a ready piece and then of one being filled waits after its first bytes, then takes the rest', async () => {
    const buffer = runStore(3);
    const gate = new SharedArrayBuffer(8);
    const words = new Int32Array(gate);
    const { store, get } = threadOf(buffer);
    // The ready piece: the file's first 64 KiB. A goes on from it (128 KiB) and holds while it fills.
    get(3, 1_000_000, 0, 1000);
    const a = thread(buffer, gate);
    const b = thread(buffer, gate);
    a.worker.postMessage({ file: 3, size: 1_000_000, start: 65536, end: 65600, hold: true });
    await until(() => expect(Atomics.load(words, 0)).toBe(1));
    b.worker.postMessage({ file: 3, size: 1_000_000, start: 60_000, end: 70_000 });
    await until(() => expect(store.waiting).toBe(1));
    letGo(words);
    await until(() => expect(b.answers.length).toBe(1));
    await until(() => expect(a.answers.length).toBe(1));
    expect(a.answers).toMatchObject([{ reads: [[65536, 65536 + 131072]], right: true }]);
    expect(b.answers).toMatchObject([{ reads: [], right: true }]);
    expect(store.keptBytes).toBe(65536 + 131072);
  });

  it('a thread that waits for a large piece being filled never takes part of its bytes; the lock is free meanwhile', async () => {
    const buffer = runStore(4);
    const gate = new SharedArrayBuffer(8);
    const words = new Int32Array(gate);
    const { store, get } = threadOf(buffer);
    // The test's thread reads the file's chain ahead to 983040; A goes on from there (1 MiB) and holds while it fills.
    const starts = chainStarts(6);
    for (const at of starts.slice(0, 4)) get(3, 4 * AHEAD_BYTES, at, at + 10);
    const a = thread(buffer, gate);
    const b = thread(buffer, gate);
    const c = thread(buffer, gate);
    a.worker.postMessage({ file: 3, size: 4 * AHEAD_BYTES, start: starts[4]!, end: starts[4]! + 10, hold: true });
    await until(() => expect(Atomics.load(words, 0)).toBe(1));
    // B needs the piece's last bytes, the last that A copies into its blocks once let go.
    b.worker.postMessage({ file: 3, size: 4 * AHEAD_BYTES, start: starts[5]! - 999, end: starts[5]! });
    await until(() => expect(store.waiting).toBe(1));
    // C reads another file meanwhile, without waiting.
    c.worker.postMessage({ file: 4, size: 1_000_000, start: 1, end: 1001 });
    await until(() => expect(c.answers.length).toBe(1));
    expect(c.answers).toMatchObject([{ reads: [[0, BLOCK_BYTES]], right: true, waits: [] }]);
    expect(b.answers).toEqual([]);
    letGo(words);
    await until(() => expect(b.answers.length).toBe(1));
    await until(() => expect(a.answers.length).toBe(1));
    expect(a.answers).toMatchObject([{ reads: [[starts[4]!, starts[5]!]], right: true }]);
    expect(b.answers).toMatchObject([{ reads: [], right: true }]);
    expect(store.keptBytes).toBe(starts[5]! + BLOCK_BYTES);
  });

  it('a thread that finds the lock held waits for it in slices, then reads', async () => {
    const buffer = runStore(2);
    const gate = new SharedArrayBuffer(8);
    const store = new KeptStore(buffer);
    // The test holds the lock, the store's first word (kept-store.ts LOCK: 1 held, 2 held and waited for).
    const lock = new Int32Array(buffer, 0, 1);
    expect(Atomics.compareExchange(lock, 0, 0, 1)).toBe(0);
    const b = thread(buffer, gate);
    b.worker.postMessage({ file: 3, size: 1_000_000, start: 0, end: 1000 });
    await until(() => expect(Atomics.load(lock, 0)).toBe(2));
    await pause(3 * WAIT_SLICE_MS);
    expect(b.answers).toEqual([]);
    Atomics.store(lock, 0, 0);
    Atomics.notify(lock, 0);
    await until(() => expect(b.answers.length).toBe(1));
    expect(b.answers).toMatchObject([{ reads: [[0, 65536]], right: true }]);
    slicedWaits(b.answers[0]!.waits, 2);
    expect(store.keptBytes).toBe(65536);
  });

  it("counts the run's pieces asked again exactly while two threads ask again at once past AGAIN_BYTES / BLOCK_BYTES pieces, and keeps no more (line WPUB-COLTITLE, DECISIONS 80)", { timeout: 120_000 }, async () => {
    const buffer = runStore(2);
    const gates = [new SharedArrayBuffer(8), new SharedArrayBuffer(8)];
    const threads = gates.map((gate) => thread(buffer, gate));
    // Each thread, on a file of its own, reads 10 bytes across a block's end (a read over two blocks keeps its own bytes),
    // 10 elsewhere, then the first again, which asks again for its piece: 1,200 times, 2,400 pieces for the run's 1,920.
    // Each holds inside its first read until both have begun, so that their asks run at the same time.
    const size = 1 << 30;
    const times = 1200;
    threads.forEach(({ worker }, t) => {
      for (let k = 0; k < times; k++) {
        const at = (2 * k + 1) * BLOCK_BYTES - 5;
        const elsewhere = (2 * k + 2) * BLOCK_BYTES - 5;
        [at, elsewhere, at].forEach((start, n) => worker.postMessage({ file: t + 1, size, start, end: start + 10, hold: k === 0 && n === 0 }));
      }
    });
    const words = gates.map((gate) => new Int32Array(gate));
    await until(() => expect(words.map((word) => Atomics.load(word, 0))).toEqual([1, 1]));
    words.forEach(letGo);
    await until(() => expect(threads.map(({ answers }) => answers.length)).toEqual([3 * times, 3 * times]));
    for (const { answers } of threads) expect(answers.every((answer) => answer.right === true && answer.error === undefined)).toBe(true);
    // The run's words against the places' (each written by its own thread here) and the table: the run's pieces asked
    // again (kept-store.ts: Int32 words 10 and 11, each place's 3 and 4 from word 12, 6 per place; the run's pieces asked
    // again after the shared ones and the places' own, 8 words each from word 12 + 2 x 6, its state first).
    const pool = AGAIN_BYTES / BLOCK_BYTES;
    const ints = new Int32Array(buffer, 0, 24 + (KEEP_PIECES + 2 * KEEP_PIECES + pool) * 8);
    const places = [0, 1].map((p) => [Atomics.load(ints, 12 + 6 * p + 3), Atomics.load(ints, 12 + 6 * p + 4)]);
    let held = 0;
    for (let piece = 3 * KEEP_PIECES; piece < 3 * KEEP_PIECES + pool; piece++) if (Atomics.load(ints, 24 + piece * 8) !== 0) held++;
    expect(againWords(buffer)).toEqual([places[0]![0]! + places[1]![0]!, places[0]![1]! + places[1]![1]!]);
    expect(againWords(buffer)).toEqual([10 * pool, pool]);
    expect(held).toBe(pool);
  });
});
