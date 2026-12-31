// The bytes of a run input from ranges of its sources (src/infra/data/run-input.ts), against the same ranges as plain slices.
import { BlobRanges, type BlobRange } from 'losat';
import { describe, expect, it } from 'vitest';
import { readPieces, readWhole } from '../../src/infra/data/run-input';

/** Numbers from 0 to `below`, the same in every run of the test. */
function numbers(seed: number): (below: number) => number {
  let state = seed;
  return (below) => {
    state = (Math.imul(state, 1_103_515_245) + 12_345) >>> 0;
    return Math.floor((state / 2 ** 32) * below);
  };
}

interface Stretch {
  readonly source: number;
  readonly start: number;
  readonly end: number;
}

const sources = [0, 1, 2].map((source) => new Uint8Array(60).map((_, i) => source * 64 + i));
const blobs = sources.map((bytes) => new Blob([bytes]));

/** What `readWhole` and `readPieces` give for the stretches of `sources`, as plain arrays, and what they are. */
async function readings(stretches: readonly Stretch[], windowBytes: number, from = 0) {
  const ranges = new BlobRanges(
    stretches.map(({ source, start, end }): BlobRange => ({ blob: blobs[source]!, start, end })),
    windowBytes,
  );
  const whole = await readWhole(ranges);
  const pieces: number[] = [];
  for await (const piece of readPieces(ranges, from)) pieces.push(...piece);
  return {
    whole: [...whole],
    ownBuffer: whole.buffer.byteLength === whole.length,
    pieces,
    expected: stretches.flatMap(({ source, start, end }) => [...sources[source]!.subarray(start, end)]),
  };
}

describe('readWhole and readPieces', () => {
  it.each<[string, number, Stretch[]]>([
    // The read of the first source is 9 bytes long, 6 of them the input's, and the input holds 9.
    ['a read over left-out bytes, as many as the next source gives', 100, [{ source: 0, start: 0, end: 3 }, { source: 0, start: 6, end: 9 }, { source: 1, start: 0, end: 3 }]],
    // The window ends the first read after 8 bytes, 6 of them the input's, and the input holds 8.
    ['a read that the window ends, in one source', 8, [{ source: 0, start: 0, end: 3 }, { source: 0, start: 5, end: 8 }, { source: 0, start: 9, end: 11 }]],
  ])('give every byte of %s', async (_, windowBytes, stretches) => {
    const { whole, ownBuffer, pieces, expected } = await readings(stretches, windowBytes);
    expect(whole).toEqual(expected);
    expect(ownBuffer).toBe(true);
    expect(pieces).toEqual(expected);
  });

  it('give the bytes of plain slices for any ranges of several sources, in any window', async () => {
    const below = numbers(20_261_229);
    for (let round = 0; round < 3000; round++) {
      const stretches: Stretch[] = [];
      for (let source = 0; source < 1 + (round % 3); source++) {
        for (let start = below(4); start < 40 && below(6) > 0; ) {
          const end = start + 1 + below(8);
          stretches.push({ source, start, end });
          start = end + below(8);
        }
      }
      const windowBytes = 1 + below(40);
      const size = stretches.reduce((sum, { start, end }) => sum + end - start, 0);
      const from = below(size + 1);
      const { whole, ownBuffer, pieces, expected } = await readings(stretches, windowBytes, from);
      const input = JSON.stringify({ round, windowBytes, from, stretches });
      expect(whole, input).toEqual(expected);
      expect(ownBuffer, input).toBe(true);
      expect(pieces, input).toEqual(expected.slice(from));
    }
  });

  it('reads the next piece while one is copied, one read at a time, and fails with the error of the first that fails', async () => {
    let reading = 0;
    const asked: number[] = [];
    /** Range `i`, of a source of its own: `length` bytes, of which its read gives `given`, or fails. */
    const range = (i: number, length: number, given = length): BlobRange => ({
      blob: new Blob(['x'.repeat(length)]),
      start: 0,
      end: length,
      read: async () => {
        asked.push(i);
        expect(++reading).toBe(1);
        await new Promise((resolve) => setTimeout(resolve));
        reading--;
        if (given < 0) throw new Error(`no source ${i}`);
        return new Uint8Array(given).fill(i);
      },
    });
    expect([...(await readWhole(new BlobRanges([range(1, 2), range(2, 1), range(3, 2)])))]).toEqual([1, 1, 2, 3, 3]);
    expect(asked).toEqual([1, 2, 3]);
    asked.length = 0;
    // The read after the short one is under way when that is copied; its own error is nobody's (an unhandled one fails the run).
    await expect(readWhole(new BlobRanges([range(1, 2, 1), range(2, 1, -1), range(3, 2)]))).rejects.toThrow('the file is shorter than when it was chosen');
    await new Promise((resolve) => setTimeout(resolve, 10));
    expect(asked).toEqual([1, 2]);
    await expect(readWhole(new BlobRanges([range(4, 2), range(5, 1, -1), range(6, 2)]))).rejects.toThrow('no source 5');
    expect(asked).toEqual([1, 2, 4, 5]);
  });
});
