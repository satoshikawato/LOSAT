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
const bytesOf = (file: number, start: number, end: number) => Uint8Array.from({ length: end - start }, (_, k) => byteAt(file, start + k));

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

describe("the kept bytes of a run's files", () => {
  it('keeps no block in the serial instance: its reads keep the arrays that the Blob gave, copied nowhere, and read as before WW4m', () => {
    expect(storeBytes(1)).toBeLessThan(BLOCK_BYTES);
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
    expect(reads).toEqual([
      [0, 0, 65536],
      [0, 65536, 196608],
      [0, 196608, 458752],
      [0, 2_000_000, 2_000_100],
      [0, 2_000_100, 2_000_100 + 65536],
      [1, 5, 10],
    ]);
    // Every byte put is a view of an array that a read of the Blob returned.
    const returned = new Set(arrays.map((array) => array.buffer));
    expect(parts.every((part) => returned.has(part.buffer))).toBe(true);
    expect(store.sharedBytes).toBe(0);
    expect(store.keptBytes).toBe(458752 + 100 + 65536 + 5);
    expect(store.chargedBytes).toBe(store.keptBytes);
  });

  it("keeps a read that does not read ahead as its thread's own, which its re-read takes from the Blob's array and another thread reads ahead from", () => {
    const [a, b] = threadsOf(2);
    a!.get(0, 1_000_000, 5000, 5100);
    expect(a!.store.sharedBytes).toBe(0);
    expect(a!.store.chargedBytes).toBe(100);
    const parts = partsOf(a!.store, 0, 1_000_000, 5000, 5100);
    expect(parts.map((part) => part.buffer)).toEqual([a!.arrays[0]!.buffer]);
    // B finds none of A's own bytes: it reads them itself, and ahead (A's piece is where its read goes on from).
    b!.get(0, 1_000_000, 5000, 5100);
    expect(b!.reads).toEqual([[0, 5000, 5000 + 65536]]);
    expect(b!.store.chargedBytes).toBe(65536);
    expect(a!.store.keptBytes).toBe(100 + 65536);
    // B's read ahead is the run's: A takes from it, with no read.
    a!.get(0, 1_000_000, 6000, 7000);
    expect(a!.reads).toEqual([[0, 5000, 5100]]);
  });

  it("keeps a thread's own chunk while two other threads read more than KEEP_BYTES each in order", () => {
    const [a, b, c] = threadsOf(3);
    const chunk = Math.round(5.6 * AHEAD_BYTES);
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
    expect(a!.store.chargedBytes).toBe(chunk);
  });

  it("lets go of a thread's own piece used longest ago for its 65th, never another thread's", () => {
    const [a, b] = threadsOf(2);
    b!.get(1, 1000, 5, 10);
    for (let file = 2; file < 2 + KEEP_PIECES + 1; file++) a!.get(file, 1000, 5, 10);
    expect(a!.store.chargedBytes).toBe(5 * KEEP_PIECES);
    a!.get(3, 1000, 5, 10);
    b!.get(1, 1000, 5, 10);
    expect(b!.reads).toEqual([[1, 5, 10]]);
    a!.reads.length = 0;
    a!.get(2, 1000, 5, 10);
    expect(a!.reads).toEqual([[2, 5, 10]]);
  });

  it("keeps the pieces that a thread's reads ask again besides its KEEP_BYTES, at most AGAIN_BYTES, those used last", () => {
    const t = threadOf();
    const size = 64 * AHEAD_BYTES;
    const count = AGAIN_BYTES / BLOCK_BYTES + 8;
    // Each block: a read elsewhere (its whole block), then a read of bytes before where it ended: asked again.
    for (let k = 0; k < count; k++) {
      t.get(0, size, k * BLOCK_BYTES + 100, k * BLOCK_BYTES + 110);
      t.get(0, size, k * BLOCK_BYTES + 50, k * BLOCK_BYTES + 60);
    }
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

  it("lowers a thread's charge when another thread's read ahead lets its shared pieces go, which keeps its older own piece", () => {
    const [a, b] = threadsOf(2);
    a!.get(0, 1000, 5, 105);
    const starts = chainStarts(5);
    for (const at of starts) a!.get(1, 16 * AHEAD_BYTES, at, at + 10);
    expect(a!.store.chargedBytes).toBe(100 + 2031616);
    expect(a!.store.sharedBytes).toBe(2031616);
    stream(b!, 2, 16 * AHEAD_BYTES, 9 * AHEAD_BYTES);
    // B's pieces are used later than A's: the run's room for shared pieces lets A's go first, and A is charged less.
    expect(a!.store.chargedBytes).toBe(100);
    expect(b!.store.chargedBytes).toBeLessThanOrEqual(KEEP_BYTES);
    expect(a!.store.sharedBytes).toBeLessThanOrEqual(KEEP_BYTES);
    // A's 7 MiB own read now fits beside its first piece (with A's shared pieces still charged, the piece would go).
    a!.get(3, 16 * AHEAD_BYTES, 1, 1 + 7 * AHEAD_BYTES);
    a!.reads.length = 0;
    a!.get(0, 1000, 5, 105);
    expect(a!.reads).toEqual([]);
    expect(a!.store.chargedBytes).toBe(100 + 7 * AHEAD_BYTES);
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
    expect(a!.store.chargedBytes).toBe(5);
    expect(b!.store.chargedBytes).toBe(0);
    a!.get(0, 1000, 5, 10);
    a!.get(1, 1000, 5, 10);
    b!.get(0, 1000, 0, 10);
    expect(a!.reads).toEqual([
      [0, 5, 10],
      [1, 5, 10],
      [0, 5, 10],
    ]);
    expect(b!.reads).toEqual([
      [0, 0, 1000],
      [0, 0, 1000],
    ]);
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
      [1, 5, 10],
    ]);
    expect(extra.store.chargedBytes).toBe(FIRST_AHEAD_BYTES + 5);
    expect(b.store.keptBytes).toBe(65536 + 5);
    extra.store.leave();
    a.store.leave();
    expect(b.store.keptBytes).toBe(65536);
    const c = threadOf(buffer);
    expect(c.store.chargedBytes).toBe(65536);
    b.get(0, 1_000_000, 0, 100);
    c.get(1, 1000, 5, 10);
    expect(b.reads).toEqual([]);
    expect(c.reads).toEqual([[1, 5, 10]]);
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
    // Its thread held 7 MiB of its own before: 7 MiB and the 1 MiB ahead fit its charge, so both stay.
    const threads = threadsOf(13);
    const size = 16 * AHEAD_BYTES;
    const starts = chainStarts(12);
    const last = threads[11]!;
    last.get(1, size, 5_000_000, 5_000_000 + 7 * AHEAD_BYTES);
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
    last.get(1, size, 5_000_000, 5_000_100);
    expect(last.reads).toEqual([[1, 5_000_000, 5_000_000 + 7 * AHEAD_BYTES]]);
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
    // its 8 MiB, and B, with nothing of its own to let go of, keeps none (before: 24 MiB, B's 8 MiB too).
    const [a, b] = threadsOf(2);
    const size = 64 * AHEAD_BYTES;
    for (const start of chainStarts(13)) a!.get(0, size, start, start + 10);
    expect(a!.store.memoryBytes).toBe(KEEP_BYTES);
    const here = (k: number) => 1_000_000 + 2 * k * AHEAD_BYTES;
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

  it("keeps each thread's 8 MiB of its own reads, as before WW4m, in a run that writes no block", () => {
    const [a, b] = threadsOf(2);
    const size = 64 * AHEAD_BYTES;
    const here = (k: number) => 1_000_000 + 2 * k * AHEAD_BYTES;
    for (const thread of [a!, b!]) for (let k = 0; k < 8; k++) thread.get(1, size, here(k), here(k) + AHEAD_BYTES);
    expect([a!.store.chargedBytes, b!.store.chargedBytes, a!.store.memoryBytes]).toEqual([KEEP_BYTES, KEEP_BYTES, 2 * KEEP_BYTES]);
    for (const thread of [a!, b!]) for (let k = 0; k < 8; k++) thread.get(1, size, here(k) + 5, here(k) + 50);
    expect([a!.reads.length, b!.reads.length]).toEqual([8, 8]);
  });

  it("takes the bytes of a thread's own pieces without the run's lock, which it takes for those of shared pieces", () => {
    // The review of R3 (nit 3): with the lock word held, an own hit still reads; a read of a shared piece takes the lock
    // (in a store that no other thread shares, a held lock is an error).
    const buffer = makeStore(2, false);
    const a = threadOf(buffer);
    a.get(0, 1_000_000, 0, 10);
    a.get(1, 1_000_000, 5000, 9000);
    const lock = new Int32Array(buffer, 0, 1);
    lock[0] = 1;
    a.get(1, 1_000_000, 6000, 8000);
    expect(() => a.get(0, 1_000_000, 20, 30)).toThrow(/locked by its own thread/);
    lock[0] = 0;
    a.get(0, 1_000_000, 20, 30);
    expect(a.reads).toEqual([
      [0, 0, 65536],
      [1, 5000, 9000],
    ]);
  });

  it("takes bytes that a thread's own piece and an older shared piece both keep from the shared piece, as before", () => {
    // A's own 100 bytes, then its read ahead from their end (a shared piece); B's read from before both does not go on
    // from anything, so it is B's own, and holds bytes of A's shared piece, which was made first.
    const buffer = makeStore(2, false);
    const [a, b] = [threadOf(buffer), threadOf(buffer)];
    a.get(0, 1_000_000, 100_000, 100_100);
    a.get(0, 1_000_000, 100_100, 100_110);
    expect(a.reads.at(-1)).toEqual([0, 100_100, 100_100 + FIRST_AHEAD_BYTES]);
    b.get(0, 1_000_000, 99_000, 120_000);
    expect(b.reads).toEqual([[0, 99_000, 120_000]]);
    // Bytes of the shared piece come from the store's blocks, those before it from B's own array (compared as one
    // boolean: a failing toBe of two buffers of megabytes would print them).
    b.get(0, 1_000_000, 110_000, 110_010);
    expect(b.parts.at(-1)!.buffer === buffer, 'bytes of the shared piece from the store').toBe(true);
    b.get(0, 1_000_000, 99_500, 99_510);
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
    a.get(0, size, 100_100, 100_110);
    b.get(1, size, 0, 10);
    expect(a.reads).toEqual([
      [0, 100_000, 100_100],
      [0, 100_100, 100_100 + FIRST_AHEAD_BYTES],
    ]);
    expect(b.reads).toEqual([[1, 0, FIRST_AHEAD_BYTES]]);
    // B's reads run where A holds no lock (in a store that no other thread shares, a held lock is an error).
    const bytes = new Uint8Array(100);
    let nested = false;
    a.store.read(0, size, 100_050, 100_150, () => expect.unreachable('the bytes are kept'), (part, at) => {
      bytes.set(part, at);
      if (nested) return;
      nested = true;
      b.get(0, size, 100_200, 100_210);
      b.get(1, size, 20, 30);
    });
    expect(Buffer.from(bytes).equals(Buffer.from(bytesOf(0, 100_050, 100_150)))).toBe(true);
    expect(b.reads.length).toBe(1);
    // C's reads ahead from file starts fill the run's shared pieces; its next lets go of the one used longest ago: Y (B's
    // charge falls), not Z.
    for (let file = 2; file < KEEP_PIECES; file++) c.get(file, size, 0, 10);
    expect(c.store.sharedBytes).toBe(KEEP_PIECES * FIRST_AHEAD_BYTES);
    c.get(KEEP_PIECES, size, 0, 10);
    expect([a.store.chargedBytes, b.store.chargedBytes]).toEqual([100 + FIRST_AHEAD_BYTES, 0]);
    b.get(0, size, 100_300, 100_310);
    b.get(1, size, 40, 50);
    expect(b.reads).toEqual([
      [1, 0, FIRST_AHEAD_BYTES],
      [1, 40, 50],
    ]);
  });

  it("stamps a thread's own piece when it keeps it, after its read of the Blob: its shared piece that another thread used meanwhile goes first", () => {
    // The second review of R3b (nit B), its keep: A keeps its own piece K after its read of the Blob, during which B uses
    // A's shared piece Z. A's 65th piece lets go of Z, used before K, as A's own store did before WW4m (A used Z before K
    // there). With the stamp of A's pass taken before its read of the Blob, K went.
    const size = 1_000_000;
    const [a, b] = threadsOf(2);
    a!.get(0, size, 0, 10);
    const bytes = readOf(a!.store, 1, size, 500_000, 500_010, (at, stop) => {
      b!.get(0, size, 100, 110);
      return bytesOf(1, at, stop);
    });
    expect(Buffer.from(bytes).equals(Buffer.from(bytesOf(1, 500_000, 500_010)))).toBe(true);
    expect(b!.reads).toEqual([]);
    // A's other pieces, each used after both: Z, K and 62 own pieces make 64.
    for (let k = 0; k < KEEP_PIECES - 2; k++) a!.get(2, size, 100_000 + 1000 * k, 100_000 + 1000 * k + 10);
    expect(a!.store.chargedBytes).toBe(FIRST_AHEAD_BYTES + 10 * (KEEP_PIECES - 1));
    a!.get(2, size, 900_000, 900_010);
    expect(a!.store.chargedBytes).toBe(10 * KEEP_PIECES);
    a!.reads.length = 0;
    a!.get(1, size, 500_000, 500_010);
    expect(a!.reads).toEqual([]);
    a!.get(0, size, 200, 210);
    expect(a!.reads).toEqual([[0, 200, 210]]);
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
      get(0, size, size - 10, size);
      get(0, size, size - 30, size - 5);
      get(0, size, 2 ** 31 - 5, 2 ** 31 + 5);
      get(0, size, 2 ** 31 + 5, 2 ** 31 + 50);
      expect(reads).toEqual([
        [0, at, at + 100],
        [0, at + 100, at + 100 + 64 * 1024],
        [0, size - 10, size],
        // Not kept up to the kept bytes: a read elsewhere takes its own bytes, as run-directory.ts reads.
        [0, size - 30, size - 5],
        [0, 2 ** 31 - 5, 2 ** 31 + 5],
        [0, 2 ** 31 + 5, 2 ** 31 + 5 + 64 * 1024],
      ]);
    });

    it(`lets the pieces that a read took bytes from make room for the rest of its bytes, as before WW4m (${instance})`, () => {
      const { store, reads, get } = threadsOf(threads)[0]!;
      const size = 2 * KEEP_BYTES;
      get(0, size, 1, 1 + 65536);
      // The rest of a read of KEEP_BYTES + 100 bytes from the kept 64 KiB on needs their room too: they go, the rest is kept.
      get(0, size, 1, 1 + KEEP_BYTES + 100);
      expect(store.keptBytes).toBe(KEEP_BYTES + 100 - 65536);
      get(0, size, 65537, 65537 + 1000);
      get(0, size, 1, 101);
      expect(reads).toEqual([
        [0, 1, 65537],
        [0, 65537, 1 + KEEP_BYTES + 100],
        [0, 1, 101],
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
      expect((b ?? a)!.reads).toEqual([[1, 10, 20]]);
      a!.get(0, 1000, 0, 10);
      a!.get(0, 1000, 10, 20);
      expect(a!.reads.filter(([file]) => file === 0)).toEqual([[0, 0, 1000]]);
      expect(a!.store.chargedBytes).toBe(threads === 1 ? 1000 + 10 : BLOCK_BYTES);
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
        for (const each of run) expect(each.store.chargedBytes).toBeLessThanOrEqual(KEEP_BYTES);
        expect(thread.store.sharedBytes).toBeLessThanOrEqual(threads === 1 ? 0 : KEEP_BYTES);
        expect(thread.store.memoryBytes).toBeLessThanOrEqual(run.length * KEEP_BYTES);
      }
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
    // B's read begins elsewhere (nothing is kept before it): its own bytes, which it keeps as its own, charged exactly.
    expect(b.answers).toMatchObject([{ reads: [[500, 40_000]], right: true }]);
    slicedWaits(b.answers[0]!.waits, 1);
    expect(store.keptBytes).toBe(39_500);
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
    expect(b.answers).toMatchObject([{ reads: [[500, 40_000]], right: true }]);
    expect(a.answers).toEqual([]);
    letGo(words);
    await until(() => expect(a.answers.length).toBe(1));
    expect(a.answers).toMatchObject([{ reads: [[0, 65536]], right: true }]);
    // A's piece was forgotten as it filled: only B's own bytes are kept.
    expect(store.keptBytes).toBe(39_500);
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
    expect(c.answers).toMatchObject([{ reads: [[1, 1001]], right: true, waits: [] }]);
    expect(b.answers).toEqual([]);
    letGo(words);
    await until(() => expect(b.answers.length).toBe(1));
    await until(() => expect(a.answers.length).toBe(1));
    expect(a.answers).toMatchObject([{ reads: [[starts[4]!, starts[5]!]], right: true }]);
    expect(b.answers).toMatchObject([{ reads: [], right: true }]);
    expect(store.keptBytes).toBe(starts[5]! + 1000);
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
});
