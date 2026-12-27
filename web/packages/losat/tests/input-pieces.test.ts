// How a run's input goes to the Engine worker in pieces, and the ranges of the pieces of a check's input
// (src/infra/engine-worker/input-pieces.ts); how pieces, there at once or read as they come, go into the engine's memory
// (reactor/abi.ts).
import { describe, expect, it } from 'vitest';
import { INPUT_PIECE_BYTES, inputPieces, pieceRanges, takePieces } from '../src/infra/engine-worker/input-pieces.ts';
import { ReactorAbi, type AbiExports } from '../src/infra/reactor/abi.ts';

const bytesOf = (length: number) => new Uint8Array(length).map((_, i) => (i * 7 + 1) % 256);
const joined = (pieces: readonly Uint8Array[]) => new Uint8Array(Buffer.concat(pieces));

describe('inputPieces', () => {
  it.each([
    [0, []],
    [1, [1]],
    [8, [8]],
    [9, [8, 1]],
    [24, [8, 8, 8]],
  ])('cuts %i bytes into pieces of 8', (length, lengths) => {
    const bytes = bytesOf(length);
    const pieces = inputPieces(bytes, 8);
    expect(pieces.map((piece) => piece.length)).toEqual(lengths);
    expect(joined(pieces)).toEqual(bytes);
  });

  it('copies a view of a larger or a shared buffer into buffers of the pieces alone', () => {
    const shared = new Uint8Array(new SharedArrayBuffer(40), 5, 20);
    shared.set(bytesOf(20));
    for (const bytes of [new Uint8Array(bytesOf(40).buffer, 5, 20), shared]) {
      const pieces = inputPieces(bytes, 16);
      expect(joined(pieces)).toEqual(new Uint8Array(bytes));
      expect(pieces.map((piece) => [piece.buffer instanceof ArrayBuffer, piece.buffer.byteLength])).toEqual([[true, 16], [true, 4]]);
    }
  });

  it('keeps a piece far below what a browser can copy at once', () => {
    expect(INPUT_PIECE_BYTES).toBe(16 * 1024 * 1024);
  });
});

describe('pieceRanges', () => {
  it.each([
    [0, 20, [[0, 8], [8, 16], [16, 20]]],
    [0, 16, [[0, 8], [8, 16]]],
    // A range that starts and ends inside a piece's span.
    [3, 17, [[3, 11], [11, 17]]],
    [6, 7, [[6, 7]]],
    [9, 9, []],
  ])('gives the bytes %i to %i as the ranges of pieces of at most 8, in order', (start, end, ranges) => {
    expect([...pieceRanges(start, end, 8)]).toEqual(ranges);
  });
});

describe('takePieces', () => {
  it('gives each piece in turn and frees it once the next one is asked for', () => {
    const pieces = inputPieces(bytesOf(20), 8);
    const taken = takePieces(pieces);
    expect(taken.size).toBe(20);
    const seen: number[][] = [];
    for (const piece of taken.pieces) {
      seen.push([...piece]);
      expect(pieces.filter((each) => each.length > 0).length).toBe(4 - seen.length);
    }
    expect(seen.flat()).toEqual([...bytesOf(20)]);
    expect(pieces.map((piece) => piece.buffer.byteLength)).toEqual([0, 0, 0]);
  });
});

describe('an input in pieces in the engine\'s memory', () => {
  /** An engine of 4 pages whose `register` keeps the bytes that it was given at (ptr, len). */
  function engine() {
    const memory = new WebAssembly.Memory({ initial: 4 });
    const given: Uint8Array[] = [];
    const freed: Array<[number, number]> = [];
    let next = 1024;
    const ref: { abi?: ReactorAbi } = {};
    const exports = {
      memory,
      losat_web2_abi_version: () => 21,
      losat_web2_alloc: (length: number) => (next += length) - length,
      losat_web2_dealloc: (ptr: number, length: number) => void freed.push([ptr, length]),
      losat_web2_register: (...args: number[]) => {
        given.push(new Uint8Array(memory.buffer, args[5], args[6]).slice());
        const response = new TextEncoder().encode('{"handle":1,"record_count":0}');
        new Uint8Array(memory.buffer, 200_000, response.length).set(response);
        ref.abi!.emit(2, 200_000, response.length);
        return 1;
      },
    } as unknown as AbiExports;
    ref.abi = new ReactorAbi(exports, () => '');
    return { abi: ref.abi, given, freed, memory };
  }

  /** `pieces` as a check reads them from a file: each comes after an await, and `between` runs before it comes. */
  async function* reading(pieces: readonly Uint8Array[], between: () => void = () => undefined): AsyncGenerator<Uint8Array> {
    for (const piece of pieces) {
      await Promise.resolve();
      between();
      yield piece;
    }
  }

  it('takes an input whose pieces are read as they come: each copied into its memory, the bytes that they held given, all of `size` freed', async () => {
    const { abi, given, freed, memory } = engine();
    const bytes = bytesOf(13);
    // The memory grows before each piece comes: each is copied through a view taken after it came.
    const pieces = reading(inputPieces(bytes, 4), () => memory.grow(1));
    expect((await abi.registerRead('blastn', 1, true, false, { size: 20, pieces })).handle).toBe(1);
    expect(given).toEqual([bytes]);
    // The program's name (6 bytes) and the input's 20.
    expect(freed.map(([, size]) => size).sort((a, b) => a - b)).toEqual([6, 20]);
  });

  it('ends a read input with an error of its pieces as it was thrown, frees its memory, and the instance goes on', async () => {
    const { abi, given, freed } = engine();
    const gone = new DOMException('The requested file could not be read', 'NotReadableError');
    const failing = (async function* () {
      yield* reading([bytesOf(8)]);
      throw gone;
    })();
    await expect(abi.registerRead('blastn', 1, true, false, { size: 20, pieces: failing })).rejects.toBe(gone);
    expect(freed.map(([, size]) => size)).toEqual([20]);
    // Pieces that hold more than `size` are refused the same way.
    await expect(abi.registerRead('blastn', 1, true, false, { size: 7, pieces: reading([bytesOf(8)]) })).rejects.toThrow('the pieces of an input hold more than its 7 bytes');
    expect(freed.map(([, size]) => size)).toEqual([20, 7]);
    expect(given).toEqual([]);
    expect(abi.stoppedBy).toBeUndefined();
    await abi.registerRead('blastn', 1, true, false, { size: 5, pieces: [bytesOf(5)] });
    expect(given).toEqual([bytesOf(5)]);
  });

  it('takes no other call while it waits for a piece of an input that is read', async () => {
    const { abi, given } = engine();
    let come!: () => void;
    const later = new Promise<void>((resolve) => (come = resolve));
    const pieces = (async function* () {
      yield bytesOf(4);
      await later;
      yield bytesOf(9).subarray(4);
    })();
    const registered = abi.registerRead('blastn', 1, true, false, { size: 9, pieces });
    expect(() => abi.abiVersion()).toThrow('the instance is taking an input as it is read (registerRead), and takes no other call until then');
    come();
    expect((await registered).handle).toBe(1);
    expect(given).toEqual([bytesOf(9)]);
    expect(abi.stoppedBy).toBeUndefined();
    expect(abi.abiVersion()).toBe(21);
  });

  it('gives the engine the bytes that the pieces held when they hold fewer than `size`, and frees all of `size`', () => {
    const { abi, given, freed } = engine();
    const bytes = bytesOf(13);
    abi.register('blastn', 1, true, false, { size: 20, pieces: inputPieces(bytes, 8) });
    expect(given).toEqual([bytes]);
    expect(freed.map(([, size]) => size)).toContain(20);
  });

  it('ends the call with an error of the pieces as it was thrown, frees what it took, and the instance goes on', () => {
    const { abi, given, freed } = engine();
    const gone = new DOMException('The requested file could not be read', 'NotReadableError');
    const failing = (function* () {
      yield bytesOf(8);
      throw gone;
    })();
    expect(() => abi.register('blastn', 1, true, false, { size: 20, pieces: failing })).toThrow(gone);
    // The program's name (6 bytes) and the input's 20.
    expect(freed.map(([, size]) => size).sort((a, b) => a - b)).toEqual([6, 20]);
    expect(given).toEqual([]);
    // Pieces that hold more than `size` are refused the same way.
    expect(() => abi.register('blastn', 1, true, false, { size: 7, pieces: [bytesOf(8)] })).toThrow('the pieces of an input hold more than its 7 bytes');
    expect(freed).toHaveLength(4);
    expect(abi.stoppedBy).toBeUndefined();
    abi.register('blastn', 1, true, false, bytesOf(5));
    expect(given).toEqual([bytesOf(5)]);
  });

  it.each([[0], [5], [20], [50_000]])('holds %i bytes in one piece of memory, as for the whole array, and frees it after the call', (length) => {
    const { abi, given, freed } = engine();
    const bytes = bytesOf(length);
    abi.register('blastn', 1, true, false, bytes);
    abi.register('blastn', 1, true, false, takePieces(inputPieces(bytes, 8 * 1024)));
    expect(given).toEqual([bytes, bytes]);
    expect(freed.map(([, size]) => size).filter((size) => size === length)).toHaveLength(2);
  });
});
