// The kept bytes of a run's files (src/infra/reactor/kept-store.ts; line NP WW4m, 2026-11-30): one store for the run's
// threads, in blocks, read ahead as run-directory.ts reads; what its blocks hold when pieces take blocks that do not
// follow one another, positions past 2^32, a read that finds no room, a fill that fails or whose file the run forgets,
// and two threads (Node worker threads on one SharedArrayBuffer) of which one waits, in slices, for the bytes that the
// other is reading or for the lock. The store's reads through the run's directory are tested in run-directory.test.ts.
import { Worker } from 'node:worker_threads';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { AHEAD_BYTES, BLOCK_BYTES, KEEP_BYTES, KEEP_PIECES, KeptStore, STORE_BYTES, WAIT_SLICE_MS, type PieceRead } from '../src/infra/reactor/kept-store.ts';

/** The byte of the file `file` at `at` (any position: the bytes of a file never repeat in a short span). */
const byteAt = (file: number, at: number) => (file * 31 + at * 7 + Math.floor(at / 251)) % 256;
const bytesOf = (file: number, start: number, end: number) => Uint8Array.from({ length: end - start }, (_, k) => byteAt(file, start + k));

/**
 * The bytes of a read of `store`, as its puts give them: in the file's order, each byte once. `during` runs inside the
 * read's first put, before it copies the bytes that it was given (a view of the store's blocks, for kept bytes).
 */
function readOf(store: KeptStore, file: number, size: number, start: number, end: number, read: PieceRead, during?: () => void): Uint8Array {
  const out = new Uint8Array(end - start);
  let next = 0;
  store.read(file, size, start, end, read, (bytes, at) => {
    expect(at).toBe(next);
    if (next === 0) during?.();
    out.set(bytes, at);
    next = at + bytes.length;
  });
  expect(next).toBe(end - start);
  return out;
}

/** How many puts a read of kept bytes makes (one per span of blocks that follow one another in the store's buffer). */
function putsOf(store: KeptStore, file: number, size: number, start: number, end: number): number {
  let puts = 0;
  store.read(file, size, start, end, () => expect.unreachable('the bytes are kept'), () => puts++);
  return puts;
}

/** A store of its own (the serial instance's) and its reads, each checked against the file's bytes; the reads of the "Blobs". */
function storeOf(buffer: ArrayBuffer | SharedArrayBuffer = new ArrayBuffer(STORE_BYTES)) {
  const store = new KeptStore(buffer);
  const reads: Array<[number, number, number]> = [];
  const get = (file: number, size: number, start: number, end: number, during?: () => void) => {
    const bytes = readOf(
      store,
      file,
      size,
      start,
      end,
      (at, stop) => {
        reads.push([file, at, stop]);
        return bytesOf(file, at, stop);
      },
      during,
    );
    expect(Buffer.from(bytes).equals(Buffer.from(bytesOf(file, start, end))), `bytes ${start}-${end} of file ${file}`).toBe(true);
  };
  return { store, reads, get };
}

describe("the kept bytes of a run's files", () => {
  it('gives the bytes of pieces whose blocks do not follow one another, and of every read of many places of several files', () => {
    const { store, reads, get } = storeOf();
    const size = 1_000_000;
    // KEEP_PIECES pieces of 3 blocks each, read elsewhere (their own bytes), then one of 10 blocks: the first piece goes,
    // and the new one takes its 3 blocks and 7 after the others'.
    for (let file = 0; file < KEEP_PIECES; file++) get(file, size, 1000, 1000 + 3 * BLOCK_BYTES);
    get(KEEP_PIECES, size, 5, 5 + 10 * BLOCK_BYTES - 3);
    expect(store.keptBytes).toBe(3 * (KEEP_PIECES - 1) * BLOCK_BYTES + 10 * BLOCK_BYTES - 3);
    reads.length = 0;
    const boundary = 5 + 3 * BLOCK_BYTES;
    get(KEEP_PIECES, size, boundary - 10, boundary + 10);
    get(KEEP_PIECES, size, 5, 5 + 10 * BLOCK_BYTES - 3);
    get(KEEP_PIECES - 1, size, 1000, 1000 + 3 * BLOCK_BYTES);
    expect(reads).toEqual([]);
    get(0, size, 1000, 1010);
    expect(reads).toEqual([[0, 1000, 1010]]);

    // Reads here and there and in order in five files of 3 MiB (a fixed sequence of numbers), every one checked: the
    // pieces come and go many times over, each taking the blocks that others left.
    let seed = 12345;
    const random = (below: number) => {
      seed = (seed * 48271) % 2147483647;
      return seed % below;
    };
    const files = 5;
    const fileSize = 3 * AHEAD_BYTES + 777;
    const next = new Array<number>(files).fill(0);
    for (let n = 0; n < 3000; n++) {
      const file = random(files);
      const length = 1 + random(random(4) === 0 ? 200_000 : 5000);
      const start = random(3) === 0 ? random(fileSize - 1) : next[file]!;
      const end = Math.min(fileSize, start + length);
      get(file, fileSize, start, end);
      next[file] = end === fileSize ? 0 : end;
      expect(store.keptBytes).toBeLessThanOrEqual(KEEP_BYTES);
    }
  });

  it('keeps the places of files of more than 2^32 bytes exact', () => {
    const { reads, get } = storeOf();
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

  it('takes only its own bytes, without keeping them, in a read that finds no room (the other pieces all being filled)', () => {
    const { store, reads, get } = storeOf();
    const inner: Array<[number, number, number]> = [];
    // A read of KEEP_BYTES elsewhere takes all the room, and while it is filled, reads of other files find none: also one
    // at a file's start, which would read ahead (R0 of WW4m read 64 KiB there, and kept none of it).
    const bytes = readOf(store, 0, 2 * KEEP_BYTES, 1, 1 + KEEP_BYTES, (at, stop) => {
      for (const [file, start, end] of [
        [1, 5, 10],
        [1, 5, 10],
        [2, 0, 10],
      ] as const) {
        const got = readOf(store, file, 1_000_000, start, end, (from, until) => {
          inner.push([file, from, until]);
          return bytesOf(file, from, until);
        });
        expect(Buffer.from(got).equals(Buffer.from(bytesOf(file, start, end)))).toBe(true);
      }
      return bytesOf(0, at, stop);
    });
    expect(bytes.length).toBe(KEEP_BYTES);
    expect(inner).toEqual([
      [1, 5, 10],
      [1, 5, 10],
      [2, 0, 10],
    ]);
    expect(store.keptBytes).toBe(KEEP_BYTES);
    // Now the ready piece makes room.
    get(1, 1000, 5, 10);
    get(1, 1000, 5, 10);
    expect(reads).toEqual([[1, 5, 10]]);
    expect(store.keptBytes).toBe(5);
  });

  it('lets go of the pieces of a file of the run when it forgets it', () => {
    const { store, reads, get } = storeOf();
    get(0, 1000, 0, 10);
    get(1, 1000, 0, 10);
    store.forget(0);
    // The read at the file's start took 64 KiB ahead, within the file's 1000 bytes.
    expect(store.keptBytes).toBe(1000);
    get(1, 1000, 0, 10);
    get(0, 1000, 0, 10);
    expect(reads.map(([file]) => file)).toEqual([0, 1, 0]);
  });

  it('frees the piece of a fill that fails, also one that gave fewer bytes than it asked for, and keeps the next read', () => {
    const { store, reads, get } = storeOf();
    const put = () => expect.unreachable('a failed read puts no bytes');
    expect(() => store.read(0, 1000, 0, 10, () => bytesOf(0, 0, 999), put)).toThrow(/a read of 1000 bytes of a file gave 999/);
    expect(() =>
      store.read(
        0,
        1000,
        0,
        10,
        () => {
          throw new Error('the file changed');
        },
        put,
      ),
    ).toThrow(/the file changed/);
    expect(store.keptBytes).toBe(0);
    get(0, 1000, 0, 10);
    get(0, 1000, 10, 20);
    expect(reads).toEqual([[0, 0, 1000]]);
    expect(store.keptBytes).toBe(1000);
  });

  it('gives the bytes of a read whose file the run forgets while it fills its piece, and keeps none of them', () => {
    const { store, reads, get } = storeOf();
    const bytes = readOf(store, 0, 1_000_000, 0, 1000, (at, stop) => {
      store.forget(0);
      return bytesOf(0, at, stop);
    });
    expect(Buffer.from(bytes).equals(Buffer.from(bytesOf(0, 0, 1000)))).toBe(true);
    expect(store.keptBytes).toBe(0);
    get(0, 1_000_000, 0, 1000);
    expect(reads).toEqual([[0, 0, 65536]]);
  });
  it("copies kept bytes without the lock: a read inside the copy (inside `put`) that needs room never takes the piece copied from", () => {
    const { reads, get } = storeOf();
    for (let file = 0; file < KEEP_PIECES; file++) get(file, 1000, 1, 101);
    reads.length = 0;
    get(0, 1000, 1, 101, () => {
      // Inside the copy from file 0's piece, which the read pins: the other pieces are used after it, so that it is the one
      // used longest ago, and a read of a new file needs a piece. The one used longest ago that no read pins goes (file
      // 1's), not file 0's, whose blocks the copy is given (`get` checks its bytes once the copy is done).
      for (let file = 1; file < KEEP_PIECES; file++) get(file, 1000, 1, 101);
      get(KEEP_PIECES, 1000, 1, 101);
    });
    get(0, 1000, 1, 101);
    get(1, 1000, 1, 101);
    expect(reads).toEqual([
      [KEEP_PIECES, 1, 101],
      [1, 1, 101],
    ]);
  });

  it('copies kept bytes of a file that the run forgets during the copy: no read finds them from then on, and they are freed once copied', () => {
    const { store, reads, get } = storeOf();
    get(0, 1_000_000, 0, 1000);
    get(0, 1_000_000, 100, 60_000, () => {
      store.forget(0);
      // Forgotten, but still the copy's: its bytes count until the copy ends, and a read of some of them reads them again,
      // into blocks of its own (the copy's bytes, checked once it is done, are still the file's).
      expect(store.keptBytes).toBe(65536);
      get(0, 1_000_000, 100, 200);
      expect(store.keptBytes).toBe(65536 + 100);
    });
    expect(store.keptBytes).toBe(100);
    // The forgotten bytes are read again: from the kept [100, 200) on, in order (64 KiB ahead).
    get(0, 1_000_000, 100, 60_000);
    expect(reads).toEqual([
      [0, 0, 65536],
      [0, 100, 200],
      [0, 200, 200 + 65536],
    ]);
    expect(store.keptBytes).toBe(100 + 65536);
  });

  it('takes only its own bytes, without keeping them, in a read that finds every piece pinned (each read inside the copy of the one before)', () => {
    const { store, reads, get } = storeOf();
    for (let file = 0; file < KEEP_PIECES; file++) get(file, 1000, 1, 101);
    reads.length = 0;
    const pinFrom = (file: number): void => {
      if (file < KEEP_PIECES) get(file, 1000, 1, 101, () => pinFrom(file + 1));
      else {
        get(KEEP_PIECES, 1000, 1, 101);
        get(KEEP_PIECES, 1000, 1, 101);
        expect(store.keptBytes).toBe(KEEP_PIECES * 100);
      }
    };
    pinFrom(0);
    expect(reads).toEqual([
      [KEEP_PIECES, 1, 101],
      [KEEP_PIECES, 1, 101],
    ]);
    // Unpinned, the pieces make room again.
    get(KEEP_PIECES, 1000, 1, 101);
    get(KEEP_PIECES, 1000, 1, 101);
    expect(reads.length).toBe(3);
    expect(store.keptBytes).toBe(KEEP_PIECES * 100);
  });

  it('lets no piece go for a read that would not find room even then, the pieces that could make it being pinned', () => {
    const { store, reads, get } = storeOf();
    const big = 6 * AHEAD_BYTES;
    get(0, 2 * big, 1, 1 + big);
    get(1, 1000, 1, 101);
    get(0, 2 * big, 1, 1001, () => {
      // File 0's piece is pinned: a read of 3 MiB would need its room too (file 1's 100 bytes are not enough), so it takes
      // its own bytes unkept, and file 1's piece stays.
      get(2, 4 * AHEAD_BYTES, 1, 1 + 3 * AHEAD_BYTES);
      expect(store.keptBytes).toBe(big + 100);
    });
    get(1, 1000, 1, 101);
    expect(reads).toEqual([
      [0, 1, 1 + big],
      [1, 1, 101],
      [2, 1, 1 + 3 * AHEAD_BYTES],
    ]);
  });

  it('lets the pieces that a read took bytes from make room for the rest of its bytes, as before WW4m: it reserves holding no pin', () => {
    const { store, reads, get } = storeOf();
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

  it('puts kept bytes of blocks that follow one another in the buffer with one copy, a freed piece giving its blocks back in their order', () => {
    const { store, get } = storeOf();
    const size = 1_000_000;
    get(0, size, 1, 1 + 5 * BLOCK_BYTES);
    expect(putsOf(store, 0, size, 1, 1 + 5 * BLOCK_BYTES)).toBe(1);
    get(1, size, 1, 1 + 2 * BLOCK_BYTES);
    store.forget(0);
    // File 2's piece takes file 0's 5 blocks, in their order, then 3 never used: two spans.
    get(2, size, 1, 1 + 8 * BLOCK_BYTES);
    expect(putsOf(store, 2, size, 1, 1 + 8 * BLOCK_BYTES)).toBe(2);
    expect(putsOf(store, 2, size, 1000, 4 * BLOCK_BYTES)).toBe(1);
  });
});

describe("two threads of a run on the store that they share (Node worker threads, one SharedArrayBuffer)", () => {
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

  it('a thread that needs bytes that another is reading waits for them, then takes them without a read of its own', async () => {
    const buffer = new SharedArrayBuffer(STORE_BYTES);
    const gate = new SharedArrayBuffer(8);
    const words = new Int32Array(gate);
    const store = new KeptStore(buffer);
    const a = thread(buffer, gate);
    const b = thread(buffer, gate);
    // A reads from the file's start (64 KiB ahead) and holds inside its read, on the piece being filled.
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

  it("a read that fails frees its piece and wakes the thread that waits, which then reads for itself", async () => {
    const buffer = new SharedArrayBuffer(STORE_BYTES);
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
    // B's read begins elsewhere (nothing is kept before it): its own bytes, which it reserved and keeps.
    expect(b.answers).toMatchObject([{ reads: [[500, 40_000]], right: true }]);
    slicedWaits(b.answers[0]!.waits, 1);
    expect(store.keptBytes).toBe(39_500);
  });

  it('a thread that waits for bytes of a file that the run forgets meanwhile looks again and reads them; the fill is not kept', async () => {
    const buffer = new SharedArrayBuffer(STORE_BYTES);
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
    // A's piece was forgotten as it filled: only B's bytes are kept.
    expect(store.keptBytes).toBe(39_500);
    expect(store.waiting).toBe(0);
  });

  it('a read that takes bytes of a ready piece and then of one being filled waits after its first bytes, then takes the rest', async () => {
    const buffer = new SharedArrayBuffer(STORE_BYTES);
    const gate = new SharedArrayBuffer(8);
    const words = new Int32Array(gate);
    const { store, get } = storeOf(buffer);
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

  it('a thread that finds the lock held waits for it in slices, then reads', async () => {
    const buffer = new SharedArrayBuffer(STORE_BYTES);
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
  it("a thread's copy of kept bytes holds up no other thread: while one is inside its copy of a large piece, another copies", async () => {
    const buffer = new SharedArrayBuffer(STORE_BYTES);
    const gate = new SharedArrayBuffer(8);
    const words = new Int32Array(gate);
    const { store, get } = storeOf(buffer);
    const big = 4 * AHEAD_BYTES;
    get(3, 2 * big, 1, 1 + big);
    get(4, 1_000_000, 1, 1001);
    const a = thread(buffer, gate);
    const b = thread(buffer, gate);
    // A copies the large piece, pinned, and holds inside its first put.
    a.worker.postMessage({ file: 3, size: 2 * big, start: 1, end: 1 + big, holdPut: true });
    await until(() => expect(Atomics.load(words, 0)).toBe(1));
    // B copies bytes of another piece and of A's while A holds: it neither waits nor reads (R1 of WW4m copied under the
    // lock: B waited for it until A let go).
    b.worker.postMessage({ file: 4, size: 1_000_000, start: 1, end: 1001 });
    b.worker.postMessage({ file: 3, size: 2 * big, start: 1000, end: 5000 });
    await until(() => expect(b.answers.length).toBe(2));
    expect(a.answers).toEqual([]);
    expect(b.answers).toMatchObject([
      { reads: [], right: true, waits: [] },
      { reads: [], right: true, waits: [] },
    ]);
    letGo(words);
    await until(() => expect(a.answers.length).toBe(1));
    expect(a.answers).toMatchObject([{ reads: [], right: true, waits: [] }]);
    expect(store.keptBytes).toBe(big + 1000);
  });

  it('a thread that waits for a large piece being filled never takes part of its bytes; the lock is free meanwhile', async () => {
    const buffer = new SharedArrayBuffer(STORE_BYTES);
    const gate = new SharedArrayBuffer(8);
    const words = new Int32Array(gate);
    const store = new KeptStore(buffer);
    const big = 6 * AHEAD_BYTES;
    const a = thread(buffer, gate);
    const b = thread(buffer, gate);
    const c = thread(buffer, gate);
    // A reads 6 MiB elsewhere (its own bytes) and holds inside its read of the Blob, its piece being filled.
    a.worker.postMessage({ file: 3, size: 2 * big, start: 1, end: 1 + big, hold: true });
    await until(() => expect(Atomics.load(words, 0)).toBe(1));
    // B needs the piece's last bytes, the last that A copies into its blocks once let go.
    b.worker.postMessage({ file: 3, size: 2 * big, start: big - 999, end: big + 1 });
    await until(() => expect(store.waiting).toBe(1));
    // C reads another file meanwhile, without waiting.
    c.worker.postMessage({ file: 4, size: 1_000_000, start: 1, end: 1001 });
    await until(() => expect(c.answers.length).toBe(1));
    expect(c.answers).toMatchObject([{ reads: [[1, 1001]], right: true, waits: [] }]);
    expect(b.answers).toEqual([]);
    letGo(words);
    await until(() => expect(b.answers.length).toBe(1));
    await until(() => expect(a.answers.length).toBe(1));
    expect(a.answers).toMatchObject([{ reads: [[1, 1 + big]], right: true }]);
    expect(b.answers).toMatchObject([{ reads: [], right: true }]);
    expect(store.keptBytes).toBe(big + 1000);
  });
});
