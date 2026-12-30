// How a run's input goes to the Engine worker in pieces (src/infra/engine-worker/input-pieces.ts); the sources that the
// engine reads an input from (reactor/input-source.ts), and its reading of them (reactor/abi.ts, `inputRead`).
import { describe, expect, it } from 'vitest';
import { INPUT_PIECE_BYTES, inputPieces, pieceRanges } from '../src/infra/engine-worker/input-pieces.ts';
import { EngineCallError, EngineStoppedError, ReactorAbi, type AbiExports } from '../src/infra/reactor/abi.ts';
import { BLOB_WINDOW_BYTES, BlobRanges, BlobSource, PieceSource, type BlobRange, type BlobReader } from '../src/infra/reactor/input-source.ts';
import type { InputSource } from '../src/ports/input-check.ts';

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

/** The bytes that `source` gives when it is read in reads of `length`, the first one at `from`. */
function readBy(source: InputSource, length: number, from = 0): Uint8Array {
  const parts: Uint8Array[] = [];
  for (let at = from; at < source.size; at += length) {
    const into = new Uint8Array(Math.min(length, source.size - at));
    source.read(at, into);
    parts.push(into);
  }
  return joined(parts);
}

describe('PieceSource', () => {
  it('gives the bytes of its pieces at any offset, across their ends, any number of times', () => {
    const bytes = bytesOf(23);
    // Pieces of 8, and uneven ones with an empty one between them.
    for (const pieces of [inputPieces(bytes, 8), [bytes.slice(0, 1), bytes.slice(1, 1), bytes.slice(1, 12), bytes.slice(12)], [bytes]]) {
      const source = new PieceSource(pieces);
      expect(source.size).toBe(23);
      for (const length of [1, 3, 7, 8, 9, 23]) for (const from of [0, 1, 7, 8, 22]) expect(readBy(source, length, from)).toEqual(bytes.subarray(from));
      source.read(23, new Uint8Array());
      expect(() => source.read(20, new Uint8Array(4))).toThrow('the bytes 20 to 24 are not in an input of 23 bytes');
    }
    expect(new PieceSource([]).size).toBe(0);
  });

  it('gives the memory of its pieces back when it is freed, not before', () => {
    const pieces = inputPieces(bytesOf(20), 8);
    const source = new PieceSource(pieces);
    readBy(source, 20);
    expect(pieces.map((piece) => piece.buffer.byteLength)).toEqual([8, 8, 4]);
    source.free();
    expect(pieces.map((piece) => piece.buffer.byteLength)).toEqual([0, 0, 0]);
  });
});

describe('BlobSource', () => {
  /** Ranges of two Blobs, 5 + 9 + 1 bytes, their bytes together, and a reader of them that counts its reads and fails from the `fail`-th on. */
  function ranged(fail = Infinity, error: unknown = undefined) {
    const contents = [bytesOf(20), bytesOf(40).slice(20)];
    const blobs = contents.map((bytes) => new Blob([bytes]));
    const ranges: BlobRange[] = [
      { blob: blobs[0]!, start: 3, end: 8 },
      { blob: blobs[1]!, start: 0, end: 9 },
      { blob: blobs[0]!, start: 19, end: 20 },
    ];
    const reads: Array<[number, number]> = [];
    const read: BlobReader = (blob, start, end) => {
      reads.push([start, end]);
      if (reads.length >= fail) throw error;
      return contents[blobs.indexOf(blob)]!.slice(start, end);
    };
    const bytes = joined([contents[0]!.slice(3, 8), contents[1]!.slice(0, 9), contents[0]!.slice(19, 20)]);
    return { ranges, reads, read, bytes };
  }

  it('gives the bytes of its ranges at any offset, across their ends and those of its window, any number of times', () => {
    const { ranges, read, bytes } = ranged();
    for (const windowBytes of [1, 3, 4, 5, 7, 14, 15, 16]) {
      const source = new BlobSource(new BlobRanges(ranges, windowBytes), read);
      expect(source.size).toBe(15);
      for (const length of [1, 2, 6, 15]) for (const from of [0, 4, 5, 13, 14]) expect(readBy(source, length, from)).toEqual(bytes.subarray(from));
    }
    expect(new BlobSource(new BlobRanges([]), read).size).toBe(0);
  });

  it('reads no more than a window at once, and an input no larger than one a single time', () => {
    const { ranges, reads, read } = ranged();
    const small = new BlobSource(new BlobRanges(ranges, 15), read);
    for (let pass = 0; pass < 3; pass++) readBy(small, 2);
    expect(reads).toEqual([[3, 8], [0, 9], [19, 20]]);
    reads.length = 0;
    const large = new BlobSource(new BlobRanges(ranges, 4), read);
    readBy(large, 15);
    expect(reads).toEqual([[3, 7], [7, 8], [0, 3], [3, 7], [7, 9], [19, 20]]);
    expect(BLOB_WINDOW_BYTES).toBe(16 * 1024 * 1024);
  });

  // A read costs a browser 0.4 to 1 ms whatever its length: 50,000 short records left in, read one by one, took over 20 s.
  it('reads ranges that are near in one Blob with one read, and gives the bytes of the ranges alone', () => {
    const KIB = 1024;
    const file = bytesOf(3_000 * KIB);
    const blob = new Blob([file]);
    const reads: Array<[number, number]> = [];
    const read: BlobReader = (_, start, end) => (reads.push([start, end]), file.slice(start, end));
    const range = (start: number, end: number): BlobRange => ({ blob, start, end });
    const check = (ranges: readonly BlobRange[], windowBytes?: number) => {
      reads.length = 0;
      const bytes = joined(ranges.map(({ start, end }) => file.slice(start, end)));
      const source = new BlobSource(new BlobRanges(ranges, windowBytes), read);
      for (const length of [bytes.length, 777]) expect(Buffer.compare(readBy(source, length, 0), bytes)).toBe(0);
      return reads;
    };
    // Every other record of 100 bytes: one read, and none for the second pass.
    expect(check(Array.from({ length: 5_000 }, (_, i) => range(i * 200, i * 200 + 100)))).toEqual([[0, 999_900]]);
    // Ranges that touch; a gap of 256 KiB is read over, a longer one is not; nor is a range before the last one.
    expect(check([range(5, 10), range(10, 20)])).toEqual([[5, 20]]);
    expect(check([range(0, 10), range(10 + 256 * KIB, 20 + 256 * KIB)])).toEqual([[0, 20 + 256 * KIB]]);
    expect(check([range(0, 10), range(11 + 256 * KIB, 20 + 256 * KIB)])).toEqual([[0, 10], [11 + 256 * KIB, 20 + 256 * KIB]]);
    expect(check([range(50, 60), range(0, 10)])).toEqual([[50, 60], [0, 10]]);
    // No read is longer than the window, wherever the ranges end.
    for (const windowBytes of [1, 7, 10, 64, 1000]) {
      check([range(3, 14), range(15, 16), range(20, 90), range(95, 99), range(1200, 1205)], windowBytes);
      expect(reads.every(([start, end]) => end > start && end - start <= windowBytes)).toBe(true);
    }
  });

  it('is the same from the columns of its ranges, as a message copies them: a Blob that several ranges are in is there once', () => {
    const { ranges, reads, read, bytes } = ranged();
    const made = new BlobRanges(ranges, 7);
    const { blobs, ...numbers } = made.columns;
    expect(blobs).toEqual([ranges[0]!.blob, ranges[1]!.blob]);
    expect(numbers).toEqual({ blobAt: new Uint32Array([0, 1, 0]), starts: new Float64Array([3, 0, 19]), ends: new Float64Array([8, 9, 20]) });
    // The Blobs stay those of the test's reader.
    const sent = new BlobRanges({ blobs, ...structuredClone(numbers) }, made.windowBytes);
    expect(sent).toMatchObject({ size: 15, windowBytes: 7 });
    for (const from of [made, sent]) {
      reads.length = 0;
      expect(readBy(new BlobSource(from, read), 4)).toEqual(bytes);
      expect(reads).toEqual([[3, 8], [0, 2], [2, 9], [19, 20]]);
    }
    expect(new BlobRanges(new BlobRanges([]).columns).size).toBe(0);
  });

  it('loads what take gives, by the read of a range where it has one: one for all ranges of a source, also two of one Blob', async () => {
    const blob = new Blob(['0123456789']);
    const asked: string[] = [];
    const by = (name: string) => async (start: number, end: number) => {
      asked.push(`${name} ${start}-${end}`);
      return new Uint8Array(await blob.slice(start, end).arrayBuffer());
    };
    const [a, b] = [by('a'), by('b')];
    const ranges = new BlobRanges([{ blob, start: 1, end: 3, read: a }, { blob, start: 5, end: 7, read: a }, { blob, start: 0, end: 4, read: b }, { blob, start: 8, end: 10 }]);
    let text = '';
    for (let at = 0; at < ranges.size; at = text.length) text += new TextDecoder().decode(await ranges.readAt(at, ranges.size - at).load());
    expect(text).toBe('1256012389');
    expect(asked).toEqual(['a 1-7', 'b 0-4']);
    expect(ranges.columns.blobs).toEqual([blob, blob, blob]);
    // put gives the same bytes, from where it is told on.
    const into = new Uint8Array(12);
    for (let at = 0; at < ranges.size; ) {
      const read = ranges.readAt(at, ranges.size - at);
      read.put(await read.raw(), into, at + 1);
      at += read.length;
    }
    expect(new TextDecoder().decode(into)).toBe('\u00001256012389\u0000');
    expect(() => ranges.readAt(0, 4).put(new Uint8Array(5), into, 0)).toThrow('the file is shorter than when it was chosen');
    const gone = new Error('changed');
    await expect(new BlobRanges([{ blob, start: 0, end: 4, read: () => Promise.reject(gone) }]).readAt(0, 4).load()).rejects.toBe(gone);
    await expect(new BlobRanges([{ blob, start: 0, end: 11 }]).readAt(0, 11).load()).rejects.toThrow('the file is shorter than when it was chosen');
  });

  it('throws the error of a read, and says that the thread of the ranges read nothing', () => {
    const gone = new DOMException('The requested file could not be read', 'NotReadableError');
    const { ranges, read } = ranged(8, gone);
    const source = new BlobSource(new BlobRanges(ranges, 4), read);
    readBy(source, 7);
    // A read that is not inside the input is its caller's error, no failed read.
    expect(() => source.read(15, new Uint8Array(1))).toThrow(RangeError);
    expect(source.failed).toBe(false);
    // The second pass fails in its second read, which begins where the first one ended.
    expect(() => readBy(source, 7)).toThrow(gone);
    expect(source.failed).toBe(true);
    expect(source.unread).toBe(0);
    // A file that gives fewer bytes than its size, and a thread that has no synchronous read.
    expect(() => new BlobSource(new BlobRanges(ranges), () => new Uint8Array(2)).read(0, new Uint8Array(1))).toThrow('the file is shorter than when it was chosen');
    expect(() => new BlobSource(new BlobRanges(ranges)).read(0, new Uint8Array(1))).toThrow('this thread cannot read a file synchronously (FileReaderSync)');
  });
});

describe('an input that the engine reads', () => {
  const UNREAD = 'the host could not read the input';

  /**
   * An engine that reads each input twice in windows of `window` bytes, as ABI v2 §4 lets it, and keeps what each pass gave. A
   * read that the host fails ends its call with -1. `between` runs before each read.
   */
  function engine({ window = 5, shared = false, between = () => undefined }: { window?: number; shared?: boolean; between?: (memory: WebAssembly.Memory) => void } = {}) {
    const memory = new WebAssembly.Memory({ initial: 4, ...(shared ? { maximum: 64, shared } : {}) });
    const given: Uint8Array[] = [];
    const freed: Array<[number, number]> = [];
    let next = 1024;
    let error = '';
    const ref: { abi?: ReactorAbi } = {};
    const takes = (input: number, size: number): boolean => {
      for (let pass = 0; pass < 2; pass++) {
        const parts: Uint8Array[] = [];
        for (let at = 0; at < size; at += window) {
          between(memory);
          const length = Math.min(window, size - at);
          if (ref.abi!.inputRead(input, at, 150_000, length) !== 0) {
            error = UNREAD;
            return false;
          }
          parts.push(new Uint8Array(memory.buffer, 150_000, length).slice());
        }
        given.push(joined(parts));
      }
      return true;
    };
    const answers = (text: string) => {
      const response = new TextEncoder().encode(text);
      new Uint8Array(memory.buffer, 200_000, response.length).set(response);
      ref.abi!.emit(2, 200_000, response.length);
    };
    const exports = {
      memory,
      losat_web2_abi_version: () => 24,
      losat_web2_alloc: (length: number) => (next += length) - length,
      losat_web2_dealloc: (ptr: number, length: number) => void freed.push([ptr, length]),
      losat_web2_last_error_ptr: () => {
        new Uint8Array(memory.buffer, 180_000, error.length).set(new TextEncoder().encode(error));
        return 180_000;
      },
      losat_web2_last_error_len: () => error.length,
      losat_web2_register: (...args: number[]) => {
        if (!takes(0, args[5]!)) return -1;
        answers('{"handle":1,"record_count":0}');
        return 1;
      },
      losat_web2_register_inputs: (...args: number[]) => {
        if (!takes(0, args[2]!) || !takes(1, args[3]!)) return -1;
        answers('{"query":{"handle":1,"record_count":0},"subject":{"handle":2,"record_count":0}}');
        return 0;
      },
    } as unknown as AbiExports;
    ref.abi = new ReactorAbi(exports, () => '');
    return { abi: ref.abi, given, freed, exports };
  }

  /** A source of `bytes` whose `at`-th read fails with `error`. */
  function failing(bytes: Uint8Array, at: number, error: unknown): InputSource {
    let reads = 0;
    const source = new PieceSource([bytes]);
    return {
      size: source.size,
      read: (offset, into) => {
        if (++reads === at) throw error;
        source.read(offset, into);
      },
    };
  }

  it.each([[0], [5], [20], [50_000]])('gives the engine the %i bytes of an array and of pieces, and holds none of them in its memory', (length) => {
    for (const shared of [false, true]) {
      const { abi, given, freed } = engine({ window: 4099, shared });
      const bytes = bytesOf(length);
      expect(abi.register('blastn', 1, true, false, bytes).handle).toBe(1);
      abi.register('blastn', 1, true, false, new PieceSource(inputPieces(bytes, 8 * 1024)));
      expect(given).toEqual([bytes, bytes, bytes, bytes]);
      // The host takes engine memory for the program's name alone (6 bytes).
      expect(freed.map(([, size]) => size)).toEqual([6, 6]);
    }
  });

  it('copies each read into the memory as it is then: it may have grown since the last one', () => {
    const { abi, given } = engine({ between: (memory) => void memory.grow(1) });
    abi.register('blastn', 1, true, false, bytesOf(13));
    expect(given).toEqual([bytesOf(13), bytesOf(13)]);
  });

  it('gives the query as input 0 and the subject as input 1', () => {
    const { abi, given } = engine();
    const [query, subject] = [bytesOf(13), bytesOf(30).slice(13)];
    const taken = [new PieceSource(inputPieces(query, 4)), new PieceSource(inputPieces(subject, 6))] as const;
    // The fake's answer has no columns of the shown IDs.
    expect(abi.registerInputs(['blastn', '-parse_deflines'], ...taken)).toMatchObject({ query: { handle: 1 }, subject: { handle: 2 } });
    expect(given).toEqual([query, query, subject, subject]);
  });

  it.each([
    ['the first read', 1],
    ['a later read', 3],
    ['a read of the second pass', 5],
  ])('ends the call with the error of %s as the source threw it, and the instance goes on', (_, at) => {
    const { abi, given, freed } = engine();
    const bytes = bytesOf(13);
    for (const error of [new DOMException('The requested file could not be read', 'NotReadableError'), new EngineCallError('a message of the source'), 'out of memory']) {
      const thrown = (call: () => unknown) => {
        try {
          call();
        } catch (caught) {
          return caught;
        }
        throw new Error('the call did not fail');
      };
      expect(thrown(() => abi.register('blastn', 1, true, false, failing(bytes, at, error)))).toBe(error);
      expect(thrown(() => abi.registerInputs(['blastn'], bytes, failing(bytes, at, error)))).toBe(error);
      expect(thrown(() => abi.registerInputs(['blastn'], failing(bytes, at, error), bytes))).toBe(error);
      expect(abi.stoppedBy).toBeUndefined();
      freed.length = given.length = 0;
      abi.register('blastn', 1, true, false, bytes);
      expect(given).toEqual([bytes, bytes]);
      expect(freed.map(([, size]) => size)).toEqual([6]);
    }
  });

  it('answers a read of an input that the call does not have, or outside of a call, as one that failed', () => {
    const { abi, exports } = engine();
    expect(abi.inputRead(0, 0, 0, 1)).toBe(1);
    Object.assign(exports, { losat_web2_register: () => (abi.inputRead(1, 0, 0, 1) === 0 ? 1 : -1) });
    expect(() => abi.register('blastn', 1, true, false, bytesOf(3))).toThrow('the engine asked for input 1, which its call does not have');
  });

  it('reads the offsets of the engine as unsigned numbers: they arrive negative from 2^31 on', () => {
    const { abi, exports } = engine();
    const asked: number[] = [];
    Object.assign(exports, {
      losat_web2_register: () => {
        for (const offset of [2 ** 31 - 1, 2 ** 31, 2 ** 32 - 4]) expect(abi.inputRead(0, offset | 0, 1024, 3)).toBe(0);
        return -1;
      },
    });
    const largest: InputSource = { size: 2 ** 32 - 1, read: (offset, into) => void asked.push(offset, into.length) };
    expect(() => abi.register('blastn', 1, true, false, largest)).toThrow(EngineCallError);
    expect(asked).toEqual([2 ** 31 - 1, 3, 2 ** 31, 3, 2 ** 32 - 4, 3]);
  });

  it('refuses an input whose size would wrap in the engine before the call, and reads none of it', () => {
    const { abi, exports, freed } = engine();
    const called: string[] = [];
    Object.assign(exports, { losat_web2_register: () => called.push('register'), losat_web2_register_inputs: () => called.push('register_inputs') });
    const huge: InputSource = { size: 2 ** 32 + 15, read: () => void called.push('read') };
    const refusal = new EngineCallError('the input (4294967311 bytes) is larger than the engine can hold');
    expect(() => abi.register('blastn', 1, true, false, huge)).toThrow(refusal);
    expect(() => abi.registerInputs(['blastn'], huge, bytesOf(3))).toThrow(refusal);
    expect(() => abi.registerInputs(['blastn'], bytesOf(3), huge)).toThrow(refusal);
    expect([called, freed]).toEqual([[], []]);
    expect(abi.stoppedBy).toBeUndefined();
  });

  it('stops the instance on a trap while the engine reads', () => {
    const { abi, exports } = engine();
    Object.assign(exports, {
      losat_web2_register: () => {
        abi.inputRead(0, 0, 1024, 3);
        throw new WebAssembly.RuntimeError('unreachable');
      },
    });
    expect(() => abi.register('blastn', 1, true, false, bytesOf(3))).toThrow(EngineStoppedError);
    expect(abi.stoppedBy).toBeInstanceOf(EngineStoppedError);
  });
});
