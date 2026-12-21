// How a run's input goes to the Engine worker, and the input of a check from its file (src/infra/engine-worker/input-pieces.ts),
// and from their pieces into the engine's memory (reactor/abi.ts).
import { describe, expect, it } from 'vitest';
import { blobPieces, INPUT_PIECE_BYTES, inputPieces, takePieces } from '../src/infra/engine-worker/input-pieces.ts';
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

describe('blobPieces', () => {
  /** A Blob of `parts` and a read of it that tells the ranges it was asked for, as FileReaderSync reads a worker's File. */
  function source(parts: readonly number[]) {
    const bytes = bytesOf(parts.reduce((sum, part) => sum + part, 0));
    const blobParts: Array<Uint8Array<ArrayBuffer>> = [];
    for (let at = 0, i = 0; i < parts.length; at += parts[i]!, i++) blobParts.push(bytes.slice(at, at + parts[i]!));
    const blob = new Blob(blobParts);
    const reads: Array<[number, number]> = [];
    const read = (given: Blob, from: number, to: number) => {
      expect(given).toBe(blob);
      reads.push([from, to]);
      return bytes.slice(from, to);
    };
    return { blob, bytes, reads, read };
  }

  it.each([
    [0, 20, [[0, 8], [8, 16], [16, 20]]],
    [0, 16, [[0, 8], [8, 16]]],
    // A range that starts and ends inside the Blob's parts (5, 7 and 8 bytes) and crosses them.
    [3, 17, [[3, 11], [11, 17]]],
    [6, 7, [[6, 7]]],
    [9, 9, []],
  ])('reads the bytes %i to %i in pieces of 8, each when it is asked for', (start, end, ranges) => {
    const { blob, bytes, reads, read } = source([5, 7, 8]);
    const pieces = blobPieces(blob, start, end, read, 8);
    expect(reads).toEqual([]);
    const given: Uint8Array[] = [];
    for (const piece of pieces) {
      expect(reads).toHaveLength(given.length + 1);
      given.push(piece);
    }
    expect(reads).toEqual(ranges);
    expect(joined(given)).toEqual(bytes.slice(start, end));
  });

  it('ends with the error of a read as it was thrown, and reads no more', () => {
    const { blob, reads, read } = source([20]);
    const gone = new DOMException('The requested file could not be read', 'NotReadableError');
    const failing = (given: Blob, from: number, to: number) => {
      if (from > 0) throw gone;
      return read(given, from, to);
    };
    const pieces = blobPieces(blob, 0, 20, failing, 8);
    expect(pieces.next().value).toHaveLength(8);
    expect(() => pieces.next()).toThrow(gone);
    expect(pieces.next().done).toBe(true);
    expect(reads).toEqual([[0, 8]]);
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
        given.push(new Uint8Array(memory.buffer, args[5], args[6]).slice());
        const response = new TextEncoder().encode('{"handle":1,"records":[]}');
        new Uint8Array(memory.buffer, 200_000, response.length).set(response);
        ref.abi!.emit(2, 200_000, response.length);
        return 1;
      },
    } as unknown as AbiExports;
    ref.abi = new ReactorAbi(exports, () => '');
    return { abi: ref.abi, given, freed };
  }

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
