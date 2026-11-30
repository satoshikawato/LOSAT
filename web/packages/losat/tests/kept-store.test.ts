// The kept bytes of a run's files (src/infra/reactor/kept-store.ts; line NP WW4m, 2026-11-30): one store for the run's
// threads, in blocks, read ahead as run-directory.ts reads; what its blocks hold when pieces take blocks that do not
// follow one another, positions past 2^32, a read that finds no room, and two threads (Node worker threads on one
// SharedArrayBuffer) of which one waits for the bytes that the other is reading. The store's reads through the run's
// directory are tested in run-directory.test.ts.
import { Worker } from 'node:worker_threads';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { AHEAD_BYTES, BLOCK_BYTES, KEEP_BYTES, KEEP_PIECES, KeptStore, STORE_BYTES } from '../src/infra/reactor/kept-store.ts';

/** The byte of the file `file` at `at` (any position: the bytes of a file never repeat in a short span). */
const byteAt = (file: number, at: number) => (file * 31 + at * 7 + Math.floor(at / 251)) % 256;
const bytesOf = (file: number, start: number, end: number) => Uint8Array.from({ length: end - start }, (_, k) => byteAt(file, start + k));

/** A store of its own (the serial instance's) and its reads, each checked against the file's bytes; the reads of the "Blobs". */
function storeOf(buffer: ArrayBuffer | SharedArrayBuffer = new ArrayBuffer(STORE_BYTES)) {
  const store = new KeptStore(buffer, 0);
  const reads: Array<[number, number, number]> = [];
  const get = (file: number, size: number, start: number, end: number) => {
    const bytes = store.read(store.run, file, size, start, end, (at, stop) => {
      reads.push([file, at, stop]);
      return bytesOf(file, at, stop);
    });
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
    expect(store.keptBytes).toBe((3 * (KEEP_PIECES - 1) + 10) * BLOCK_BYTES);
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

  it('takes the bytes of a read that finds no room (the other pieces all being filled) without keeping them', () => {
    const { store, reads, get } = storeOf();
    const inner: Array<[number, number]> = [];
    // A read of KEEP_BYTES elsewhere takes every block, and while it is filled, two reads of another file find none.
    const bytes = store.read(store.run, 0, 2 * KEEP_BYTES, 1, 1 + KEEP_BYTES, (at, stop) => {
      for (let i = 0; i < 2; i++) {
        const got = store.read(store.run, 1, 1000, 5, 10, (start, end) => {
          inner.push([start, end]);
          return bytesOf(1, start, end);
        });
        expect(Buffer.from(got).equals(Buffer.from(bytesOf(1, 5, 10)))).toBe(true);
      }
      return bytesOf(0, at, stop);
    });
    expect(bytes.length).toBe(KEEP_BYTES);
    expect(inner).toEqual([
      [5, 10],
      [5, 10],
    ]);
    expect(store.keptBytes).toBe(KEEP_BYTES);
    // Now the ready piece makes room.
    get(1, 1000, 5, 10);
    get(1, 1000, 5, 10);
    expect(reads).toEqual([[1, 5, 10]]);
    expect(store.keptBytes).toBe(BLOCK_BYTES);
  });

  it('lets go of every piece and counts the run on when it is emptied, and of a file of the run when it forgets it', () => {
    const { store, reads, get } = storeOf();
    get(0, 1000, 0, 10);
    get(1, 1000, 0, 10);
    store.forget(store.run, 0);
    expect(store.keptBytes).toBe(BLOCK_BYTES);
    get(1, 1000, 0, 10);
    // A file of another run's number is another file.
    store.forget(store.run + 1, 1);
    get(1, 1000, 0, 10);
    expect(reads.map(([file]) => file)).toEqual([0, 1]);
    const run = store.run;
    store.empty();
    expect(store.run).toBe(run + 1);
    expect(store.keptBytes).toBe(0);
    get(1, 1000, 0, 10);
    expect(reads.map(([file]) => file)).toEqual([0, 1, 1]);
  });
});

describe("two threads of a run on the store that they share (Node worker threads, one SharedArrayBuffer)", () => {
  const workers: Worker[] = [];
  afterEach(async () => {
    await Promise.all(workers.splice(0).map((worker) => worker.terminate()));
  });

  /** A worker thread of the run (tests/support/kept-store-worker.ts) and what it answers to its asks, in order. */
  function thread(buffer: SharedArrayBuffer, gate: SharedArrayBuffer) {
    const answers: Array<{ reads: Array<[number, number]>; right?: boolean; error?: string }> = [];
    const worker = new Worker(new URL('./support/kept-store-worker.ts', import.meta.url), { workerData: { buffer, gate } });
    workers.push(worker);
    worker.on('message', (answer: (typeof answers)[number]) => answers.push(answer));
    worker.on('error', (error: Error) => answers.push({ reads: [], error: error.message }));
    return { worker, answers };
  }
  /** Waits for a step of the worker threads, which start slowly on a loaded machine. */
  const until = (check: () => void) => vi.waitFor(check, { timeout: 30_000, interval: 5 });
  const pause = (ms: number) => new Promise((resolve) => setTimeout(resolve, ms));

  it('a thread that needs bytes that another is reading waits for them, then takes them without a read of its own', async () => {
    const buffer = new SharedArrayBuffer(STORE_BYTES);
    const gate = new SharedArrayBuffer(8);
    const words = new Int32Array(gate);
    const store = new KeptStore(buffer, 0);
    const a = thread(buffer, gate);
    const b = thread(buffer, gate);
    // A reads from the file's start (64 KiB ahead) and holds inside its read, on the piece being filled.
    a.worker.postMessage({ file: 3, size: 1_000_000, start: 0, end: 1000, hold: true });
    await until(() => expect(Atomics.load(words, 0)).toBe(1));
    // B asks for bytes of that piece: it waits, and stays waiting while A holds.
    b.worker.postMessage({ file: 3, size: 1_000_000, start: 500, end: 40_000 });
    await until(() => expect(store.waiting).toBe(1));
    await pause(100);
    expect(b.answers).toEqual([]);
    Atomics.store(words, 1, 1);
    Atomics.notify(words, 1);
    await until(() => expect(b.answers.length).toBe(1));
    await until(() => expect(a.answers.length).toBe(1));
    expect(a.answers).toEqual([{ reads: [[0, 65536]], right: true }]);
    expect(b.answers).toEqual([{ reads: [], right: true }]);
    expect(store.waiting).toBe(0);
    expect(store.keptBytes).toBe(65536);
  });

  it("a read that fails frees its piece and wakes the thread that waits, which then reads for itself", async () => {
    const buffer = new SharedArrayBuffer(STORE_BYTES);
    const gate = new SharedArrayBuffer(8);
    const words = new Int32Array(gate);
    const store = new KeptStore(buffer, 0);
    const a = thread(buffer, gate);
    const b = thread(buffer, gate);
    a.worker.postMessage({ file: 3, size: 1_000_000, start: 0, end: 1000, hold: true, fail: true });
    await until(() => expect(Atomics.load(words, 0)).toBe(1));
    b.worker.postMessage({ file: 3, size: 1_000_000, start: 500, end: 40_000 });
    await until(() => expect(store.waiting).toBe(1));
    Atomics.store(words, 1, 1);
    Atomics.notify(words, 1);
    await until(() => expect(b.answers.length).toBe(1));
    await until(() => expect(a.answers.length).toBe(1));
    expect(a.answers).toEqual([{ reads: [[0, 65536]], error: 'Error: the file changed' }]);
    // B's read begins elsewhere (nothing is kept before it): its own bytes.
    expect(b.answers).toEqual([{ reads: [[500, 40_000]], right: true }]);
    expect(store.keptBytes).toBe(Math.ceil(39_500 / BLOCK_BYTES) * BLOCK_BYTES);
  });
});
