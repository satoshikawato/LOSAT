// How a run's input goes to the Engine worker (src/infra/engine-worker/input-pieces.ts), and from its pieces into the engine's memory (reactor/abi.ts).
import { describe, expect, it } from 'vitest';
import { INPUT_PIECE_BYTES, inputPieces, takePieces } from '../src/infra/engine-worker/input-pieces.ts';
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
      losat_web2_alloc: (length: number) => (next += length) - length,
      losat_web2_dealloc: (ptr: number, length: number) => void freed.push([ptr, length]),
      losat_web2_register: (...args: number[]) => {
        given.push(new Uint8Array(memory.buffer, args[6], args[7]).slice());
        const response = new TextEncoder().encode('{"handle":1,"records":[]}');
        new Uint8Array(memory.buffer, 200_000, response.length).set(response);
        ref.abi!.emit(2, 200_000, response.length);
        return 1;
      },
    } as unknown as AbiExports;
    ref.abi = new ReactorAbi(exports, () => '');
    return { abi: ref.abi, given, freed };
  }

  it.each([[0], [5], [20], [50_000]])('holds %i bytes in one piece of memory, as for the whole array, and frees it after the call', (length) => {
    const { abi, given, freed } = engine();
    const bytes = bytesOf(length);
    abi.register('blastn', 1, true, false, false, bytes);
    abi.register('blastn', 1, true, false, false, takePieces(inputPieces(bytes, 8 * 1024)));
    expect(given).toEqual([bytes, bytes]);
    expect(freed.map(([, size]) => size).filter((size) => size === length)).toHaveLength(2);
  });
});
