// The kept bytes of a run's files (src/infra/reactor/kept-store.ts): pages that the run's threads share without a lock. The
// threads are KeptStores of one buffer on this thread, and worker threads (support/kept-store-worker.ts) where one must be
// inside its read of the Blob while another reads.
import { Worker } from 'node:worker_threads';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { COUNTED_BYTES, giveBack } from '../src/infra/reactor/input-source.ts';
import { AHEAD_BYTES, KEEP_BYTES, KeptStore, makeStore, PAGE_BYTES, START_BYTES, STORE_BYTES, WAIT_SLICE_MS } from '../src/infra/reactor/kept-store.ts';

const P = PAGE_BYTES;
const MIB = 1024 * 1024;
/** The files' bytes: they repeat after 251, so that every page and every place in it differs from its neighbours. */
const PATTERN = Uint8Array.from({ length: 16 * MIB }, (_, k) => k % 251);
const bytesOf = (file: number, start: number, end: number) => {
  const from = (start + 31 * file) % 251;
  return PATTERN.subarray(from, from + end - start);
};

type Store = ArrayBuffer | SharedArrayBuffer;

/** The store, which grows wherever more memory would have kept a page: its count of the time of such reads is set very high. */
const growing = <T extends Store>(buffer: T): T => {
  new Int32Array(buffer)[10] = 1_000_000_000;
  return buffer;
};

/** A thread of a run on its store: its reads of the Blobs, in pages (`reads`), each of which calls `onRead`, and `get`, a read whose bytes are checked. */
function threadOf(buffer: Store, sizes: readonly number[], onRead?: () => void) {
  let given = 0;
  // Every read's array goes back: one used after that throws.
  const store = new KeptStore(buffer, (data) => {
    given++;
    return giveBack(data);
  });
  const reads: Array<[file: number, from: number, to: number]> = [];
  let fail = false;
  return {
    store,
    reads,
    given: () => given,
    failNext: () => (fail = true),
    get(file: number, start: number, end: number): void {
      let next = 0;
      let wrong = 0;
      store.read(file, sizes[file]!, start, end, (from, to) => {
        reads.push([file, from / P, Math.ceil(to / P)]);
        onRead?.();
        if (fail) {
          fail = false;
          throw new Error('the file changed');
        }
        return bytesOf(file, from, to).slice();
      }, (part, at) => {
        if (at !== next) wrong++;
        next = at + part.length;
        if (Buffer.compare(part, bytesOf(file, start + at, start + at + part.length)) !== 0) wrong++;
      });
      expect([next, wrong]).toEqual([Math.max(0, end - start), 0]);
    },
    /** One byte of each of the file's pages `from` to `to`. */
    touch(file: number, from: number, to: number): void {
      for (let page = from; page < to; page++) this.get(file, page * P, page * P + 1);
    },
    /** The reads since the last call. */
    take: () => reads.splice(0),
  };
}

const pagesRead = (reads: ReadonlyArray<readonly [number, number, number]>) => reads.reduce((sum, [, from, to]) => sum + to - from, 0);

for (const shared of [false, true]) {
  describe(`the pages that a run keeps (${shared ? 'threaded' : 'serial'} instance)`, () => {
    afterEach(() => vi.restoreAllMocks());

    it('gives the bytes of a read, also over the ends of pages, of the file and of no bytes, and reads each page once', () => {
      const sizes = [0, 3 * P + 100, 5 * P];
      const t = threadOf(makeStore(sizes, 1, shared), sizes);
      t.get(1, 2 * P - 10, 3 * P + 100);
      expect(t.take()).toEqual([[1, 1, 4]]);
      t.get(1, 0, 3 * P + 100);
      expect(t.take()).toEqual([[1, 0, 1]]);
      t.get(1, 7, 7);
      t.get(0, 0, 0);
      t.get(1, P - 1, 3 * P + 1);
      t.get(2, 3 * P + 5, 3 * P + 6);
      expect(t.take()).toEqual([[2, 3, 4]]);
      expect(t.store.keptBytes).toBe(5 * P);
    });

    it('reads a file in order ahead, twice as far each time, each of its places by itself; a page elsewhere alone', () => {
      const sizes = [400 * P];
      const t = threadOf(makeStore(sizes, 1, shared), sizes);
      // From the file's start and from page 200 in turn; at most AHEAD_BYTES at once.
      for (let page = 0; page < 191; page++) {
        t.touch(0, page, page + 1);
        t.touch(0, 200 + page, 201 + page);
      }
      const place = (from: number) => [1, 2, 4, 8, 16, 32, 64, 64].map((_, i, all) => all.slice(0, i).reduce((sum, n) => sum + n, from));
      expect(t.reads.filter(([, from]) => from < 200).map(([, from]) => from)).toEqual(place(0));
      expect(t.reads.filter(([, from]) => from >= 200).map(([, from]) => from)).toEqual(place(200));
      expect(t.reads.at(-1)).toEqual([0, 327, 391]);
    });

    it('reads a page alone that it read ahead and that went before its use', () => {
      const sizes = [60 * P, 3000 * P];
      const t = threadOf(makeStore(sizes, 1, shared), sizes);
      t.touch(0, 0, 8);
      expect(t.take()).toEqual([[0, 0, 1], [0, 1, 3], [0, 3, 7], [0, 7, 15]]);
      t.touch(1, 0, 2400);
      t.take();
      t.touch(0, 8, 16);
      expect(t.take()).toEqual([[0, 8, 9], [0, 9, 10], [0, 10, 11], [0, 11, 12], [0, 12, 13], [0, 13, 14], [0, 14, 15], [0, 15, 17]]);
    });

    it('keeps what it kept at its start of a file read once, and more as it reads again what went, up to all of it', () => {
      const pages = 4 * (START_BYTES / P);
      const sizes = [pages * P];
      const t = threadOf(growing(makeStore(sizes, 1, shared)), sizes);
      t.touch(0, 0, pages);
      expect(t.store.keptBytes).toBe(START_BYTES);
      expect(pagesRead(t.take())).toBe(pages);
      t.touch(0, 0, pages);
      expect(pagesRead(t.take())).toBeLessThanOrEqual(pages);
      t.touch(0, 0, pages);
      t.take();
      t.touch(0, 0, pages);
      t.get(0, 0, pages * P);
      expect(t.take()).toEqual([]);
      expect(t.store.keptBytes).toBe(pages * P);
    });

    it('keeps more where its reads of what went take a larger share of the threads\' time than the memory is of 8 GiB', () => {
      let now = 0;
      vi.spyOn(performance, 'now').mockImplementation(() => now);
      // A file of 128 MiB, read `passes` times by a run of `threads` threads: each read takes 1 ms, and `rest` ms follow.
      const keptAfter = (threads: number, passes: number, rest: number) => {
        const pages = (4 * START_BYTES) / P;
        const t = threadOf(makeStore([pages * P], threads, shared), [pages * P], () => (now += 1));
        for (let pass = 0; pass < passes; pass++) {
          for (let page = 0; page < pages; page += 16) {
            const reads = t.reads.length;
            t.touch(0, page, page + 16);
            now += rest * (t.reads.length - reads);
          }
        }
        return t.store.keptBytes / START_BYTES;
      };
      // One thread begins with 32 MiB: the other 96 are 1.2 % of 8 GiB.
      expect(keptAfter(1, 1, 50)).toBe(1);
      expect(keptAfter(1, 8, 90)).toBe(1);
      expect(keptAfter(1, 8, 65)).toBe(4);
      // Eight begin with 64 MiB: the other 64 are 0.8 % of 8 GiB, and the same reads are an eighth of the share.
      expect(keptAfter(8, 8, 17)).toBe(2);
      expect(keptAfter(8, 8, 12)).toBe(4);
    });

    it('does not count the reads of what it never kept', () => {
      let now = 0;
      vi.spyOn(performance, 'now').mockImplementation(() => now);
      const sizes = [584 * P];
      const t = threadOf(makeStore(sizes, 1, shared), sizes, () => (now += 1));
      t.touch(0, 0, 584);
      now += 20_000;
      // One read of 1 ms in 20 s is less than the 72 pages are of 8 GiB; with those of the first pass it is more.
      t.touch(0, 0, 1);
      t.touch(0, 583, 584);
      expect(t.store.keptBytes).toBe(START_BYTES);
    });

    it('never counts more frames than it has, also where a read of several pages makes it grow', () => {
      const sizes = [1200 * P];
      for (let seed = 1; seed <= 5; seed++) {
        let x = seed;
        const next = (most: number) => (x = (x * 48271) % 2147483647) % most;
        const buffer = growing(makeStore(sizes, 1, shared, 2 * START_BYTES));
        const t = threadOf(buffer, sizes);
        for (let k = 0; k < 5000; k++) {
          const page = next(1195);
          t.get(0, page * P, (page + 1 + next(5)) * P);
        }
        expect(new Int32Array(buffer)[5], `seed ${seed}`).toBe((2 * START_BYTES) / P);
      }
    });

    it('takes a frame for each page that it reads again, and none for the pages that it reads first', () => {
      const sizes = [600 * P, 2400 * P];
      const t = threadOf(growing(makeStore(sizes, 1, shared)), sizes);
      t.touch(0, 0, 600);
      t.touch(0, 0, 1);
      t.touch(1, 0, 2400);
      expect(t.store.keptBytes).toBe(START_BYTES + P);
    });

    it('keeps no more than it may of files that are larger, however often it reads them', () => {
      const most = 2 * START_BYTES;
      const pages = (3 * most) / P;
      const sizes = [pages * P];
      const t = threadOf(growing(makeStore(sizes, 1, shared, most)), sizes);
      for (let pass = 0; pass < 3; pass++) t.touch(0, 0, pages);
      expect(t.store.keptBytes).toBe(START_BYTES);
      // Places that it reads again and again, within what it may keep, stay.
      const places = Array.from({ length: (1.5 * START_BYTES) / P }, (_, k) => (k * 7) % pages);
      for (let pass = 0; pass < 6; pass++) for (const page of places) t.touch(0, page, page + 1);
      t.take();
      for (const page of places) t.touch(0, page, page + 1);
      expect(t.take()).toEqual([]);
      expect(t.store.keptBytes).toBeLessThanOrEqual(most);
    });

    it('keeps the pages that it uses again while it reads much else once', () => {
      const sizes = [600 * P, 8 * P];
      const t = threadOf(makeStore(sizes, 1, shared, KEEP_BYTES), sizes);
      for (let page = 0; page < 600; page++) {
        t.touch(0, page, page + 1);
        t.touch(1, page % 8, (page % 8) + 1);
      }
      expect(pagesRead(t.reads.filter(([file]) => file === 1))).toBe(8);
      expect(t.store.keptBytes).toBe(KEEP_BYTES);
    });

    it('keeps no more than at its start of files read side by side once, one of them seldom', () => {
      const sizes = [2400 * P, 200 * P];
      const t = threadOf(growing(makeStore(sizes, 1, shared)), sizes);
      for (let page = 0; page < 2400; page++) {
        t.touch(0, page, page + 1);
        t.touch(1, Math.floor(page / 12), Math.floor(page / 12) + 1);
      }
      expect(t.store.keptBytes).toBe(START_BYTES);
      expect(pagesRead(t.reads.filter(([file]) => file === 0))).toBe(2400);
    });

    it('keeps a page that a thread reads all the time, however often the same thread reads it', () => {
      const sizes = [2000 * P, P];
      const t = threadOf(makeStore(sizes, 1, shared), sizes);
      for (let page = 0; page < 2000; page++) {
        t.touch(0, page, page + 1);
        t.touch(1, 0, 1);
      }
      expect(pagesRead(t.reads.filter(([file]) => file === 1))).toBeLessThanOrEqual(10);
    });

    it('goes on where its counters of pages that went and of looks wrap', () => {
      const sizes = [800 * P];
      for (const [word, near] of [[6, 0x7fffff80], [6, -0x80], [7, 0x3fffff80], [7, 0x7fffff80], [7, -0x80]] as const) {
        const buffer = growing(makeStore(sizes, 1, shared, 2 * START_BYTES));
        new Int32Array(buffer)[word] = near;
        const t = threadOf(buffer, sizes);
        for (let pass = 0; pass < 2; pass++) for (let k = 0; k < 800; k++) t.touch(0, (k * 7) % 800, ((k * 7) % 800) + 1);
        expect(t.store.keptBytes, `word ${word} from ${near}`).toBeGreaterThan(START_BYTES);
        expect(t.store.keptBytes).toBeLessThanOrEqual(2 * START_BYTES);
      }
    });

    it('is smaller where the browser has no memory for all of it, and then reads less far ahead', () => {
      const name = shared ? 'SharedArrayBuffer' : 'ArrayBuffer';
      const Real = shared ? SharedArrayBuffer : ArrayBuffer;
      const sizes = [4000 * P];
      const under = (limit: number) => {
        vi.stubGlobal(name, function (length: number) {
          if (length > limit) throw new RangeError('Array buffer allocation failed');
          return new Real(length);
        });
        try {
          return makeStore(sizes, 8, shared);
        } finally {
          vi.unstubAllGlobals();
        }
      };
      const buffer = under(20 * MIB);
      expect(buffer.byteLength).toBeLessThanOrEqual(20 * MIB);
      const t = threadOf(buffer, sizes);
      t.touch(0, 0, 1000);
      expect(pagesRead(t.reads)).toBeLessThan(1100);
      expect(Math.max(...t.reads.map(([, from, to]) => to - from))).toBeLessThanOrEqual(buffer.byteLength / P / 8);
      expect(() => under(MIB)).toThrow('Array buffer allocation failed');
    });

    it('gives a read its bytes where every frame is held, and keeps nothing of it', () => {
      const sizes = [400 * P];
      const buffer = makeStore(sizes, 1, shared, KEEP_BYTES);
      const t = threadOf(buffer, sizes);
      t.touch(0, 0, 128);
      t.take();
      // The frames' words follow the store's 12, the files' and the pages'; PINS is a frame's second.
      const hold = (pins: number) => new Int32Array(buffer, 4 * (12 + 2 + 400), 4 * 128).forEach((_, k, words) => k % 4 === 1 && (words[k] = pins));
      hold(1);
      t.get(0, 300 * P, 302 * P);
      t.get(0, 300 * P, 302 * P);
      expect(t.take()).toEqual([[0, 300, 302], [0, 300, 302]]);
      hold(0);
      t.get(0, 300 * P, 302 * P);
      t.get(0, 300 * P, 302 * P);
      expect(t.take()).toEqual([[0, 300, 302]]);
    });

    it('refuses a file larger than the one that it was made for, whose pages would be the next file\'s', () => {
      const t = threadOf(makeStore([P, P], 1, shared), [2 * P, P]);
      expect(() => t.get(0, P, 2 * P)).toThrow("a file is larger than the run's store was made for");
    });

    it('keeps nothing of a read that fails or gives too few bytes, and reads it again', () => {
      const sizes = [10 * P];
      const t = threadOf(makeStore(sizes, 1, shared), sizes);
      t.failNext();
      expect(() => t.get(0, 5 * P, 7 * P)).toThrow('the file changed');
      expect(() => t.store.read(0, 10 * P, 5 * P, 7 * P, () => new Uint8Array(P), () => undefined)).toThrow(`a read of ${2 * P} bytes of a file gave ${P}`);
      expect(t.store.keptBytes).toBe(0);
      t.take();
      t.get(0, 5 * P, 7 * P);
      expect(t.take()).toEqual([[0, 5, 7]]);
    });

    it('keeps a page that is being copied, also when the copy fails, and gives its frame to no other', () => {
      const sizes = [400 * P];
      const buffer = makeStore(sizes, 1, shared, KEEP_BYTES);
      const t = threadOf(buffer, sizes);
      const other = threadOf(buffer, sizes);
      t.touch(0, 399, 400);
      let same = false;
      expect(() => t.store.read(0, sizes[0]!, 399 * P, 400 * P, () => new Uint8Array(0), (part) => {
        other.touch(0, 0, 390);
        same = Buffer.compare(part, bytesOf(0, 399 * P, 400 * P)) === 0;
        throw new Error('the guest has no room');
      })).toThrow('the guest has no room');
      expect(same).toBe(true);
      // It is no longer held: others take its frame.
      other.touch(0, 0, 390);
      other.take();
      other.touch(0, 399, 400);
      expect(other.take()).toEqual([[0, 399, 400]]);
    });

    it('keeps the places of files of more than 2^32 bytes exact', () => {
      const size = 2 ** 33 + 1000;
      const buffer = makeStore([10, size, 10], 1, shared, KEEP_BYTES);
      const t = threadOf(buffer, [10, size, 10]);
      t.get(1, 2 ** 33 - 5, 2 ** 33 + 1000);
      t.get(2, 0, 10);
      t.get(1, 2 ** 33 + 990, 2 ** 33 + 1000);
      expect(t.take()).toEqual([[1, 2 ** 33 / P - 1, 2 ** 33 / P + 1], [2, 0, 1]]);
    });
  });
}

describe('the store of a run of several threads', () => {
  it('holds the files whole where they are smaller than what it may keep, and is made for one thread or more', () => {
    expect(makeStore([3 * P, 1], 16, true).byteLength).toBeLessThan(6 * P);
    expect(makeStore([8 * STORE_BYTES], 1, true, 4 * KEEP_BYTES).byteLength).toBeLessThan(5 * KEEP_BYTES);
    expect(() => makeStore([1], 0, true)).toThrow('a run has 1 thread or more, not 0');
    expect(() => new KeptStore(new ArrayBuffer(2 * P))).toThrow("a run's store is made by makeStore");
  });

  it('begins with KEEP_BYTES for each thread, at least START_BYTES, never more than it may keep, and reads ahead at most AHEAD_BYTES and an eighth of it', () => {
    for (const [threads, most, start, ahead] of [
      [1, STORE_BYTES, START_BYTES, AHEAD_BYTES],
      [4, STORE_BYTES, START_BYTES, AHEAD_BYTES],
      [5, STORE_BYTES, 5 * KEEP_BYTES, AHEAD_BYTES],
      [32, STORE_BYTES, 32 * KEEP_BYTES, AHEAD_BYTES],
      [1, KEEP_BYTES, KEEP_BYTES, MIB],
      [2, KEEP_BYTES, 2 * KEEP_BYTES, 2 * MIB],
    ] as const) {
      const sizes = [start + 64 * MIB];
      const reads: number[] = [];
      const store = new KeptStore(makeStore(sizes, threads, true, most));
      for (let at = 0; at < sizes[0]!; at += P) {
        store.read(0, sizes[0]!, at, at + 1, (from, to) => {
          reads.push(to - from);
          return new Uint8Array(to - from);
        }, () => undefined);
      }
      expect(Math.max(...reads)).toBe(ahead);
      expect(store.keptBytes).toBe(start);
    }
  });

  it('gives a thread the pages that another read, and reads the blocks that threads take in turn as one stream', () => {
    const sizes = [128 * P];
    const buffer = makeStore(sizes, 3, true);
    const threads = [0, 1, 2].map(() => threadOf(buffer, sizes));
    for (let block = 0; block < 32; block++) threads[block % 3]!.get(0, block * 4 * P, (block + 1) * 4 * P);
    const reads = threads.flatMap((t) => t.reads);
    expect(pagesRead(reads)).toBe(128);
    expect(reads.length).toBeLessThan(10);
  });
});

describe('a thread that another one overtakes', () => {
  afterEach(() => vi.restoreAllMocks());

  /**
   * One read of a thread, once for each of its steps (its calls of Atomics) with all that another thread can do there in
   * between: it reads so much that every frame which it may take gets another page.
   */
  function atEachStep(prepare: (own: ReturnType<typeof threadOf>, other: ReturnType<typeof threadOf>) => void, most: number) {
    const sizes = [P, 2000 * P];
    const names = ['load', 'store', 'add', 'sub', 'compareExchange'] as const;
    const real = Object.fromEntries(names.map((name) => [name, Atomics[name]])) as unknown as Record<string, (...args: unknown[]) => number>;
    let steps = 0;
    for (let at = 0; at <= steps; at++) {
      const buffer = makeStore(sizes, 1, true, most);
      const [own, other] = [threadOf(buffer, sizes), threadOf(buffer, sizes)];
      prepare(own, other);
      let step = 0;
      let inside = false;
      for (const name of names) {
        vi.spyOn(Atomics, name).mockImplementation(((...args: unknown[]) => {
          if (!inside && step++ === at) {
            inside = true;
            for (let page = 0; page < 1000; page += 2) other.touch(1, page, page + 1);
            inside = false;
          }
          return real[name]!(...args);
        }) as never);
      }
      own.get(0, 0, P);
      steps = Math.max(steps, step);
      vi.restoreAllMocks();
      // What the store keeps now is right, on both threads, and it still has its frames.
      for (const thread of [own, other]) {
        thread.get(0, 0, P);
        for (let page = 0; page < 1000; page += 2) thread.touch(1, page, page + 1);
        thread.get(0, 0, P);
      }
      const frames = (buffer.byteLength - most) / P;
      const words = new Int32Array(buffer, 0, (frames * P) / 4);
      const pins = Array.from({ length: most / P }, (_, k) => words[12 + sizes.length + 1 + 2001 + 4 * k + 1]);
      expect(pins.filter((pin) => pin !== 0), `step ${at}`).toEqual([]);
      if (at > 200) throw new Error('the read does not end');
    }
    return steps;
  }

  it('gets its own bytes where the page goes at any step of its copy', () => {
    expect(atEachStep((own) => own.get(0, 0, P), KEEP_BYTES)).toBeGreaterThan(5);
  });

  it('keeps its page right where others take frames at any step of its read, from a full store and from one with room', () => {
    expect(atEachStep((_, other) => other.touch(1, 0, 400), KEEP_BYTES)).toBeGreaterThan(10);
    expect(atEachStep((_, other) => other.touch(1, 0, 60), KEEP_BYTES)).toBeGreaterThan(10);
  });
});

describe('the arrays of the reads', () => {
  it('go back once each', () => {
    const sizes = [200 * P + 5];
    const t = threadOf(makeStore(sizes, 1, true), sizes);
    t.get(0, 0, sizes[0]!);
    t.get(0, 0, sizes[0]!);
    expect(t.reads.length).toBeGreaterThan(0);
    expect(t.given()).toBe(t.reads.length);
  });

  it('are freed at once, and an array of COUNTED_BYTES or more counts for them, where the browser can make it', () => {
    const back = (bytes: number) => {
      const data = new Uint8Array(bytes);
      const counts = giveBack(data)?.byteLength;
      expect(data.buffer.byteLength).toBe(0);
      return counts;
    };
    // What the reads before left uncounted.
    while (back(P) === undefined);
    for (let given = P; given < COUNTED_BYTES; given += P) expect(back(P)).toBeUndefined();
    expect(back(P)).toBe(COUNTED_BYTES);
    expect(back(COUNTED_BYTES + 1)).toBe(COUNTED_BYTES + 1);
    const old = new Uint8Array(COUNTED_BYTES);
    Object.defineProperty(old.buffer, 'transfer', { value: undefined });
    expect(giveBack(old)).toBeUndefined();
    expect(old.byteLength).toBe(COUNTED_BYTES);
    // No memory for the array: the read has its bytes all the same.
    const last = new Uint8Array(COUNTED_BYTES);
    const made = globalThis.ArrayBuffer;
    globalThis.ArrayBuffer = class {
      constructor() {
        throw new RangeError('Array buffer allocation failed');
      }
    } as unknown as ArrayBufferConstructor;
    try {
      expect(giveBack(last)).toBeUndefined();
    } finally {
      globalThis.ArrayBuffer = made;
    }
    expect(last.byteLength).toBe(0);
    expect(back(P)).toBeUndefined();
  });
});

describe('threads that read at the same time', () => {
  interface Answer {
    readonly reads: Array<[number, number]>;
    readonly right?: boolean;
    readonly given: number;
    readonly error?: string;
    readonly waits: Array<number | undefined>;
    readonly ended: string[];
  }
  const workers: Worker[] = [];
  afterEach(async () => {
    await Promise.all(workers.splice(0).map((worker) => worker.terminate()));
  });

  /** A run of `count` worker threads on one store, with a gate that a held read opens (0) and waits for (1). */
  function run(sizes: readonly number[], count: number, buffer = makeStore(sizes, count, true) as SharedArrayBuffer) {
    const words = new Int32Array(new SharedArrayBuffer(8));
    const threads = Array.from({ length: count }, () => {
      const worker = new Worker(new URL('./support/kept-store-worker.ts', import.meta.url), { workerData: { buffer, gate: words.buffer } });
      workers.push(worker);
      const answers: Answer[] = [];
      worker.on('message', (answer: Answer) => answers.push(answer));
      const ask = (file: number, start: number, end: number, more: { hold?: boolean; fail?: boolean } = {}) => worker.postMessage({ file, size: sizes[file], start, end, ...more });
      const race = (more: { sizes: readonly number[]; count: number; seed: number }) => worker.postMessage({ race: more });
      return { ask, race, answers };
    });
    return {
      threads,
      store: new KeptStore(buffer),
      held: () => until(() => expect(Atomics.load(words, 0)).toBe(1)),
      letGo: () => {
        Atomics.store(words, 1, 1);
        Atomics.notify(words, 1);
      },
    };
  }
  const until = (check: () => void) => expect.poll(() => {
    try {
      check();
      return true;
    } catch {
      return false;
    }
  }, { timeout: 10_000, interval: 5 }).toBe(true);

  it('a thread that needs bytes that another reads waits for them in slices, with no read of its own; a third reads on', async () => {
    const { threads: [a, b, c], store, held, letGo } = run([P, 2 * P], 3);
    a!.ask(0, 0, 10, { hold: true });
    await held();
    b!.ask(0, 5, P);
    await until(() => expect(store.waiting).toBe(1));
    c!.ask(1, P, 2 * P);
    await until(() => expect(c!.answers.length).toBe(1));
    expect(c!.answers).toMatchObject([{ reads: [[P, 2 * P]], right: true, waits: [] }]);
    await new Promise((resolve) => setTimeout(resolve, 3 * WAIT_SLICE_MS));
    expect(b!.answers).toEqual([]);
    letGo();
    await until(() => expect([a!.answers.length, b!.answers.length]).toEqual([1, 1]));
    expect(a!.answers).toMatchObject([{ reads: [[0, P]], right: true }]);
    expect(b!.answers).toMatchObject([{ reads: [], right: true }]);
    expect(b!.answers[0]!.waits.length).toBeGreaterThanOrEqual(2);
    expect(b!.answers[0]!.waits.every((timeout) => timeout === WAIT_SLICE_MS || timeout === 1)).toBe(true);
    // The reader woke it: it did not wait its slice out.
    expect(b!.answers[0]!.ended.at(-1)).toBe('ok');
    expect(store.waiting).toBe(0);
  });

  it('a thread that waits reads itself what another failed to read, and each thread reports its own error', async () => {
    const { threads: [a, b], store, held, letGo } = run([P], 2);
    a!.ask(0, 0, 10, { hold: true, fail: true });
    await held();
    b!.ask(0, 5, P);
    await until(() => expect(store.waiting).toBe(1));
    letGo();
    await until(() => expect([a!.answers.length, b!.answers.length]).toEqual([1, 1]));
    expect(a!.answers).toMatchObject([{ reads: [[0, P]], error: 'Error: the file changed' }]);
    expect(b!.answers).toMatchObject([{ reads: [[0, P]], right: true }]);
    expect(b!.answers[0]!.ended.at(-1)).toBe('ok');
  });

  it('a thread that would wait reads the pages after those being read, then waits', async () => {
    const { threads: [a, b], store, held, letGo } = run([1000 * P], 2);
    a!.ask(0, 0, 10, { hold: true });
    await held();
    b!.ask(0, 5, 10);
    await until(() => expect(store.waiting).toBe(1));
    letGo();
    await until(() => expect(b!.answers.length).toBe(1));
    // Reads of 4 MiB (64 pages) from page 1 on, over a quarter of the 32 MiB that a run of two threads begins with.
    expect(b!.answers).toMatchObject([{ reads: [0, 1].map((k) => [(1 + 64 * k) * P, (65 + 64 * k) * P]), right: true, given: 2 }]);
    expect(a!.answers).toMatchObject([{ reads: [[0, P]], right: true }]);
  });

  it('a thread that would wait reads no further in a store that has grown', async () => {
    const sizes = [1000 * P, 1200 * P];
    const buffer = growing(makeStore(sizes, 2, true) as SharedArrayBuffer);
    const { threads: [a, b], store, held, letGo } = run(sizes, 2, buffer);
    const t = threadOf(buffer, sizes);
    for (let pass = 0; pass < 3; pass++) t.touch(1, 0, 1200);
    expect(t.store.keptBytes).toBeGreaterThan(2 * START_BYTES);
    a!.ask(0, 0, 10, { hold: true });
    await held();
    b!.ask(0, 5, 10);
    await until(() => expect(store.waiting).toBe(1));
    letGo();
    await until(() => expect(b!.answers.length).toBe(1));
    expect(b!.answers).toMatchObject([{ reads: [[P, 65 * P], [65 * P, 129 * P]], right: true }]);
  });

  it('the pages that a waiting thread read, gone before a read used them, do not make the store grow', async () => {
    const sizes = [100 * P, 3000 * P];
    const buffer = growing(makeStore(sizes, 2, true) as SharedArrayBuffer);
    const { threads: [a, b], store, held, letGo } = run(sizes, 2, buffer);
    a!.ask(0, 0, 10, { hold: true });
    await held();
    b!.ask(0, 5, 10);
    await until(() => expect(store.waiting).toBe(1));
    letGo();
    await until(() => expect([a!.answers.length, b!.answers.length]).toEqual([1, 1]));
    const t = threadOf(buffer, sizes);
    t.touch(1, 0, 2400);
    t.touch(0, 1, 60);
    expect(pagesRead(t.reads.filter(([file]) => file === 0))).toBeGreaterThan(50);
    expect(t.store.keptBytes).toBe(START_BYTES);
  });

  it('a thread whose read of the pages after those being read fails reports nothing, and a thread that needs them reads them', async () => {
    const { threads: [a, b, c], store, held, letGo } = run([100 * P], 3);
    a!.ask(0, 0, 10, { hold: true });
    await held();
    b!.ask(0, 5, 10, { fail: true });
    await until(() => expect(store.waiting).toBe(1));
    letGo();
    await until(() => expect([a!.answers.length, b!.answers.length]).toEqual([1, 1]));
    expect(b!.answers[0]!.right).toBe(true);
    expect(b!.answers[0]!.reads[0]).toEqual([P, 65 * P]);
    c!.ask(0, 2 * P, 2 * P + 10);
    await until(() => expect(c!.answers.length).toBe(1));
    expect(c!.answers[0]).toMatchObject({ right: true });
    expect(c!.answers[0]!.reads[0]![0]).toBe(2 * P);
  });

  it('a thread that reads the page after those being read takes the most at once', async () => {
    const { threads: [a, b], held, letGo } = run([100 * P], 2);
    a!.ask(0, 0, 10, { hold: true });
    await held();
    b!.ask(0, P, P + 10);
    await until(() => expect(b!.answers.length).toBe(1));
    letGo();
    expect(b!.answers).toMatchObject([{ reads: [[P, 65 * P]], right: true, waits: [] }]);
  });

  it('a thread that waits for a page read alone reads nothing after it', async () => {
    const { threads: [a, b], store, held, letGo } = run([100 * P], 2);
    a!.ask(0, 50 * P, 50 * P + 10, { hold: true });
    await held();
    b!.ask(0, 50 * P + 5, 50 * P + 10);
    await until(() => expect(store.waiting).toBe(1));
    letGo();
    await until(() => expect(b!.answers.length).toBe(1));
    expect(b!.answers).toMatchObject([{ reads: [], right: true }]);
  });

  it('gives every thread its bytes, in turn and here and there, in a store with room for few of them', async () => {
    const sizes = [90 * MIB + 12_345, 3 * MIB + 1, P, 0, 40 * MIB].filter((size) => size > 0);
    const { threads, store } = run(sizes, 8, growing(makeStore(sizes, 1, true, START_BYTES + 2 * KEEP_BYTES) as SharedArrayBuffer));
    threads.forEach((thread, k) => thread.race({ sizes, count: 1500, seed: 1000 + k }));
    await expect.poll(() => threads.map(({ answers }) => answers[0]), { timeout: 60_000, interval: 20 }).toEqual(threads.map(() => ({ wrong: 0 })));
    expect(store.waiting).toBe(0);
  }, 90_000);
});
