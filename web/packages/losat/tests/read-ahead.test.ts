// The input of a check, read ahead (src/infra/reactor/read-ahead.ts): the engine's side on a thread of its own, which waits as
// a check's worker does, and the side that reads on this one. The messages between them in a check are worker-checker.test.ts's
// and check-worker.test.ts's; the browsers run both (web/app/tests/e2e/check-worker.spec.ts).
import { fileURLToPath } from 'node:url';
import { Worker } from 'node:worker_threads';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { BlobRanges, type BlobRange } from '../src/infra/reactor/input-source.ts';
import { ReadAhead, SharedSource } from '../src/infra/reactor/read-ahead.ts';
import type { EngineReads, EngineReport } from './support/read-ahead-worker.ts';

const N = 100_003;
const FILE = new Uint8Array(N).map((_, i) => (Math.imul(i, 2654435761) >>> 13) & 255);
const WHOLE: readonly BlobRange[] = [{ blob: new Blob([FILE]), start: 0, end: N }];
const HEADER_BYTES = 64;

/** Pseudo-random numbers below `below`: the same in every run. */
function numbers(seed: number): (below: number) => number {
  let state = seed;
  return (below) => {
    state = (Math.imul(state, 1_103_515_245) + 12_345) & 0x7fffffff;
    return (state >>> 8) % below;
  };
}

/** Reads of `step` bytes from the start of `size` bytes to their end. */
const inOrder = (size: number, step: number): [number, number][] =>
  Array.from({ length: Math.ceil(size / step) }, (_, i) => [i * step, Math.min(step, size - i * step)]);

const workers: Worker[] = [];
afterEach(async () => {
  vi.unstubAllGlobals();
  await Promise.all(workers.splice(0).map((worker) => worker.terminate()));
});

/** Makes `reads` on the engine's side of a check of `ranges`, whose bytes are `bytes`; `asked` are the windows that it asked for. */
async function engineReads(ranges: BlobRanges, bytes: Uint8Array, reads: EngineReads['reads']) {
  const ahead = ReadAhead.of(ranges)!;
  const asked: number[] = [];
  const workerData: EngineReads = { ranges: { ...ranges.columns, blobs: [] }, windowBytes: ranges.windowBytes, shared: ahead.shared, bytes, reads };
  const worker = new Worker(new URL('./support/read-ahead-worker.ts', import.meta.url), {
    workerData,
    execArgv: ['--import', fileURLToPath(new URL('./support/transpile-ts.mjs', import.meta.url))],
  });
  workers.push(worker);
  ahead.start();
  const report = await new Promise<EngineReport>((resolve, reject) => {
    worker.on('error', reject);
    worker.on('message', (message: EngineReport | { slot: number; window: number }) => {
      if ('right' in message) return resolve(message);
      asked.push(message.window);
      ahead.read(message.slot, message.window);
    });
  });
  return { report, asked, ahead };
}

/** A Blob whose reads take a while, each another one, and fail from the byte `gone` on; `most` is the most that ran at once. */
function slowBlob(gone = Infinity, error: unknown = undefined) {
  const next = numbers(7);
  const state = { reads: [] as [number, number][], running: 0, most: 0 };
  const slice = (start: number, end: number) => ({
    async arrayBuffer() {
      state.reads.push([start, end]);
      state.most = Math.max(state.most, ++state.running);
      await new Promise((resolve) => setTimeout(resolve, next(4)));
      state.running--;
      if (end > gone) throw error;
      return FILE.slice(start, end).buffer;
    },
  });
  return { blob: { slice } as unknown as Blob, state };
}

describe('the windows of an input, read ahead', () => {
  it.each([N + 1, N, N - 1, 60_000, 30_000, 4096, 777])('are the bytes of the input, in windows of %i: in order, twice, and at any offset', async (windowBytes) => {
    const next = numbers(windowBytes);
    const anywhere = Array.from({ length: 300 }, (): [number, number] => {
      const offset = next(N);
      return [offset, next(Math.min(N - offset, 3 * windowBytes) + 1)];
    });
    const reads = [...inOrder(N, 1111), ...inOrder(N, 1111), ...anywhere];
    const { report } = await engineReads(new BlobRanges(WHOLE, windowBytes), FILE, reads);
    expect(report).toEqual({ right: reads.length, unread: N, failed: false });
  });

  it('are the bytes of the ranges alone, of short ones with gaps between them and of several Blobs', async () => {
    const next = numbers(3);
    const blobs = [WHOLE[0]!.blob, new Blob([FILE])];
    const ranges: BlobRange[] = [];
    const parts: Uint8Array[] = [];
    for (let start = 0; start < N - 5000; ) {
      const end = start + 1 + next(4000);
      ranges.push({ blob: blobs[next(2)]!, start, end });
      parts.push(FILE.subarray(start, end));
      start = end + next(900);
    }
    const bytes = new Uint8Array(Buffer.concat(parts));
    const reads = [...inOrder(bytes.length, 777), ...inOrder(bytes.length, 5000)];
    const { report } = await engineReads(new BlobRanges(ranges, 16_384), bytes, reads);
    expect(report).toEqual({ right: reads.length, unread: bytes.length, failed: false });
  });

  // A window that is asked for in place of one that is still read: the bytes of the one before would come last.
  it('are never those of another window, however far the engine jumps while they are read; one buffer is read at a time', async () => {
    const { blob, state } = slowBlob();
    const next = numbers(11);
    const reads = Array.from({ length: 150 }, (): [number, number] => [next(N - 100), 100]);
    const { report } = await engineReads(new BlobRanges([{ blob, start: 0, end: N }], 5000), FILE, reads);
    expect(report).toMatchObject({ right: reads.length, failed: false });
    expect(state.most).toBe(1);
  });

  it('are asked for one ahead of the engine, and an input of two windows is read once', async () => {
    const { report, asked } = await engineReads(new BlobRanges(WHOLE, 30_000), FILE, [[0, 10], [29_999, 1], [30_000, 1], [60_000, 1], [90_000, 10_003]]);
    expect(report).toMatchObject({ right: 5, failed: false });
    expect(asked).toEqual([60_000, 90_000]);
    const twice = [...inOrder(N, 9999), ...inOrder(N, 9999)];
    expect(await engineReads(new BlobRanges(WHOLE, 60_000), FILE, twice)).toMatchObject({ report: { right: twice.length }, asked: [] });
  });

  it('give the error of a read to the side that read, and where it began, when the engine needs its window', async () => {
    const gone = new DOMException('The requested file could not be read', 'NotReadableError');
    const { blob } = slowBlob(52_000, gone);
    // The window from 50,000 on is of two reads: the second one fails.
    const ranges = new BlobRanges([{ blob, start: 0, end: 51_000 }, { blob: WHOLE[0]!.blob, start: 51_000, end: 51_500 }, { blob, start: 51_500, end: N }], 10_000);
    const { report, ahead } = await engineReads(ranges, FILE, inOrder(N, 10_000));
    expect(report).toEqual({ right: 5, error: 'the input could not be read', unread: 50_000, failed: true });
    expect(ahead.failureOf(report.unread)).toEqual({ window: 50_000, at: 51_500, error: gone });
    expect(ahead.failureOf(40_000)).toBeUndefined();
  });

  it('fail for a file that is shorter than when it was chosen', async () => {
    const short = new BlobRanges([{ blob: new Blob([FILE.subarray(0, 45_000)]), start: 0, end: N }], 10_000);
    const { report, ahead } = await engineReads(short, FILE, inOrder(N, 10_000));
    expect(report).toMatchObject({ right: 4, unread: 40_000, failed: true });
    expect(ahead.failureOf(40_000)).toMatchObject({ at: 40_000, error: new Error('the file is shorter than when it was chosen') });
  });

  it('fail for the engine only when it needs them: it turns back before the window that could not be read', async () => {
    const { blob } = slowBlob(20_000, new Error('gone'));
    const reads: [number, number][] = [[0, 100], [10_000, 100], [0, 100], [10_000, 100]];
    const { report, asked } = await engineReads(new BlobRanges([{ blob, start: 0, end: N }], 10_000), FILE, reads);
    expect(asked).toEqual([20_000, 0, 10_000, 20_000]);
    expect(report).toEqual({ right: 4, unread: 20_000, failed: false });
  });
});

describe('the side that reads', () => {
  it('shares no more memory than the input has bytes, and that of two windows at most', () => {
    const sized = (size: number) => ReadAhead.of(new BlobRanges([{ blob: new Blob(), start: 0, end: size }], 1000))!.shared.byteLength - HEADER_BYTES;
    expect([1, 999, 1500, 2000, 2_000_000].map(sized)).toEqual([1, 999, 1500, 2000, 2000]);
    expect(ReadAhead.of(new BlobRanges([]))!.shared.byteLength).toBe(HEADER_BYTES);
  });

  it('is not there where the page can share no memory, or has none', () => {
    const ranges = new BlobRanges(WHOLE);
    vi.stubGlobal('crossOriginIsolated', false);
    expect(ReadAhead.of(ranges)).toBeUndefined();
    vi.stubGlobal('crossOriginIsolated', true);
    expect(ReadAhead.of(ranges)).toBeDefined();
    vi.stubGlobal('SharedArrayBuffer', class { constructor() { throw new RangeError('Array buffer allocation failed'); } });
    expect(ReadAhead.of(ranges)).toBeUndefined();
    vi.stubGlobal('SharedArrayBuffer', undefined);
    expect(ReadAhead.of(ranges)).toBeUndefined();
  });

  it('reads no more after its end, and calls no window read that it left', async () => {
    const reads: [number, number][] = [];
    let give: (() => void) | undefined;
    const slice = (start: number, end: number) => ({ arrayBuffer: () => (reads.push([start, end]), new Promise((resolve) => (give = () => resolve(FILE.slice(start, end).buffer)))) });
    const blobOf = () => ({ slice }) as unknown as Blob;
    // The first window is of two reads.
    const ahead = ReadAhead.of(new BlobRanges([{ blob: blobOf(), start: 0, end: 10 }, { blob: blobOf(), start: 10, end: 40 }], 20))!;
    ahead.start();
    await vi.waitFor(() => expect(reads).toHaveLength(1));
    ahead.end();
    give!();
    ahead.read(0, 0);
    await new Promise((resolve) => setTimeout(resolve, 20));
    expect(reads).toEqual([[0, 10]]);
    expect([...new Int32Array(ahead.shared, 0, 2)]).toEqual([0, 0]);
  });

  it('gives the memory of each read back at once', async () => {
    const buffers: ArrayBuffer[] = [];
    const blob = { slice: (start: number, end: number) => ({ arrayBuffer: async () => (buffers.push(FILE.slice(start, end).buffer), buffers.at(-1)) }) } as unknown as Blob;
    const ahead = ReadAhead.of(new BlobRanges([{ blob, start: 0, end: 30 }], 20))!;
    ahead.start();
    await vi.waitFor(() => expect([...new Int32Array(ahead.shared, 0, 2)]).toEqual([1, 1]));
    expect(buffers.map(({ byteLength }) => byteLength)).toEqual([0, 0]);
    expect(new Uint8Array(ahead.shared, HEADER_BYTES)).toEqual(FILE.subarray(0, 30));
  });
});

describe('SharedSource', () => {
  it('refuses a read that is not inside the input, which is no failed one, and reads nothing of an empty one', () => {
    const shared = ReadAhead.of(new BlobRanges([]))!.shared;
    const empty = new SharedSource(new BlobRanges([]), shared, () => { throw new Error('asked'); });
    empty.read(0, new Uint8Array());
    expect(() => empty.read(0, new Uint8Array(1))).toThrow(RangeError);
    expect(empty).toMatchObject({ size: 0, unread: 0, failed: false });
  });
});
