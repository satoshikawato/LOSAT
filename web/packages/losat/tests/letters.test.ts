// The letters of records (ABI version 20): the rule of the bytes to give (`recordReadings`), what ReactorAbi sends and takes
// of the engine's calls and ReactorLetterReader makes of them, and, with LOSAT_WEB_REACTORS (the folder of web/adapter/tools/build_reactors.py's output), the
// letters that the built serial reactor gives. The reader's own cases are in web/adapter/tests/letters.rs, scan_ncbi_properties.rs
// and v_abi.js.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { describe, expect, it } from 'vitest';
import { recordAt } from '../src/domain/dataset.ts';
import { recordReadings } from '../src/domain/record-reading.ts';
import { EngineStoppedError, ReactorAbi, type AbiExports } from '../src/infra/reactor/abi.ts';
import { ABI_EXPORTS } from '../src/infra/reactor/artifact.ts';
import { compileReactor, instantiateSerial } from '../src/infra/reactor/instance.ts';
import { ReactorLetterReader } from '../src/infra/reactor/letters.ts';
import { ReactorScanner } from '../src/infra/reactor/scanner.ts';
import type { RecordLetters } from '../src/ports/letters.ts';

const encode = (text: string) => new TextEncoder().encode(text);
const NUCLEOTIDE = { program: 'blastn', role: 'subject', dataLoaders: true, parseDeflines: false } as const;

/** The bytes in parts of `size`, and how many parts were taken and whether the reader let go of them. */
function parts(bytes: Uint8Array, size: number) {
  const seen = { taken: 0, closed: false };
  async function* chunks() {
    try {
      for (let at = 0; at < bytes.length; at += size) {
        seen.taken++;
        yield bytes.subarray(at, at + size);
      }
    } finally {
      seen.closed = true;
    }
  }
  return { chunks: chunks(), seen };
}

/** The letters of the records that have any, by record, in the order they came. */
async function textsOf(parts: AsyncIterable<RecordLetters>): Promise<[number, string][]> {
  const texts: [number, string[]][] = [];
  for await (const { record, letters } of parts) {
    if (texts.at(-1)?.[0] !== record) texts.push([record, []]);
    texts.at(-1)![1].push(Buffer.from(letters).toString());
  }
  return texts.map(([record, each]) => [record, each.join('')]);
}

describe('recordReadings', () => {
  const places = [{ index: 1, start: 6, end: 12 }, { index: 0, start: 0, end: 6 }, { index: 2, start: 12, end: 14 }, { index: 5, start: 20, end: 22 }];
  it.each([
    ['LF', '>a\nAC\n>b\nGT\n'],
    ['CRLF', '>a\r\nAC\r\n>b\r\nGT\r\n'],
    ['CR alone', '>a\rAC\r>b\rGT\r'],
    ['no line end', '>a'],
  ])('give each record its own bytes: %s', (_, input) => {
    expect(recordReadings(encode(input), places)).toEqual(places.map(({ start, end }) => ({ start, end, records: [0] })));
  });
  it.each([
    ['a CR inside a file of LF', '>a\nA\rC\n>b\nGT\n'],
    ['an LF inside a file of CR', '>a\rAC\r>b\nGT\r'],
    ['a CR that ends the file', '>a\nAC\n>b\nGT\r'],
    ['a CR before a CRLF', '>a\r\nAC\r\r\n>b\r\nGT\r\n'],
  ])('go over the whole input once for the records whose indexes rise: %s', (_, input) => {
    const whole = encode(input);
    const reading = (...records: number[]) => ({ start: 0, end: whole.length, records });
    expect(recordReadings(whole, places)).toEqual([reading(1), reading(0, 2, 5)]);
    expect(recordReadings(whole, [places[0]!, places[0]!])).toEqual([reading(1), reading(1)]);
    expect(recordReadings(whole, [])).toEqual([]);
  });
});

/**
 * An engine whose reading sends one letter for each byte given: `letters[n]` of them are those of the nth record asked for, and
 * each call sends a frame of its own for each record. The reading ends with the last record.
 */
function fake(letters: readonly number[], failAt = Infinity) {
  const log: string[] = [];
  const memory = new Uint8Array(64);
  let wanted: readonly number[] = [];
  let count = 0;
  let at = 0;
  let sent = 0;
  const engine = {
    stoppedBy: undefined as Error | undefined,
    lettersBegin: (_reader: unknown, records: readonly number[]) => (log.push(`begin ${records.join(' ')}`), (wanted = records), 7),
    lettersChunk: (_reading: number, bytes: Uint8Array, sink: (record: number, letters: Uint8Array) => void) => {
      if (count >= failAt) throw new Error('the reader says no');
      for (let from = 0; at < letters.length; at++, sent = 0) {
        const taken = Math.min(bytes.length - from, letters[at]! - sent);
        memory.set(bytes.subarray(from, from + taken));
        if (taken > 0) sink(wanted[at]!, memory.subarray(0, taken));
        from += taken;
        count += taken;
        sent += taken;
        if (sent < letters[at]!) return false;
      }
      return true;
    },
    lettersEnd: () => void log.push('end'),
  };
  return { engine, reader: new ReactorLetterReader(async () => engine as unknown as ReactorAbi), log };
}

describe('ReactorLetterReader', () => {
  const request = { reader: NUCLEOTIDE, records: [{ record: 3, length: 8 }] };
  const input = encode('ACGTACGTACGTACGT');

  it('gives letters of its own, and takes no more of the bytes once the record has ended', async () => {
    const { reader, log } = fake([8]);
    const { chunks, seen } = parts(input, 3);
    expect(await textsOf(reader.letters(request, chunks))).toEqual([[3, 'ACGTACGT']]);
    expect(log).toEqual(['begin 3', 'end']);
    expect(seen).toEqual({ taken: 3, closed: true });
  });

  it('gives the letters of several records from one reading, each with its record', async () => {
    const records = [{ record: 0, length: 2 }, { record: 3, length: 0 }, { record: 4, length: 5 }, { record: 9, length: 4 }];
    for (const size of [1, 3, 8, 16]) {
      const { reader, log } = fake([2, 0, 5, 4]);
      const { chunks, seen } = parts(input, size);
      expect(await textsOf(reader.letters({ reader: NUCLEOTIDE, records }, chunks))).toEqual([[0, 'AC'], [4, 'GTACG'], [9, 'TACG']]);
      expect(log).toEqual(['begin 0 3 4 9', 'end']);
      expect(seen.taken).toBe(Math.ceil(11 / size));
    }
  });

  it('refuses another number of letters, in each record', async () => {
    const two = { reader: NUCLEOTIDE, records: [{ record: 3, length: 8 }, { record: 4, length: 2 }] };
    for (const size of [3, 16]) {
      await expect(textsOf(fake([6]).reader.letters(request, parts(input, size).chunks))).rejects.toThrow('the engine read 6 letters in a record of 8');
      await expect(textsOf(fake([6, 2]).reader.letters(two, parts(input, size).chunks))).rejects.toThrow('the engine read 6 letters in a record of 8');
      await expect(textsOf(fake([8, 1]).reader.letters(two, parts(input, size).chunks))).rejects.toThrow('the engine read 1 letters in a record of 2');
      await expect(textsOf(fake([8, 0]).reader.letters(two, parts(input, size).chunks))).rejects.toThrow('the engine read 0 letters in a record of 2');
    }
    const more = fake([12, 2]);
    await expect(textsOf(more.reader.letters(two, parts(input, 5).chunks))).rejects.toThrow('the engine read at least 10 letters in a record of 8');
    expect(more.log).toEqual(['begin 3 4', 'end']);
  });

  it('copies no letters past the length of a record, and none of a record that nobody asked for', async () => {
    const copied: number[] = [];
    const frame = (length: number) => Object.assign(new Uint8Array(length), { slice: () => (copied.push(length), new Uint8Array(length)) });
    const sends = (...frames: [number, number][]) => {
      const engine = {
        stoppedBy: undefined,
        lettersBegin: () => 7,
        lettersChunk: (_reading: number, _bytes: Uint8Array, sink: (record: number, letters: Uint8Array) => void) => (frames.forEach(([record, length]) => sink(record, frame(length))), true),
        lettersEnd: () => undefined,
      };
      return textsOf(new ReactorLetterReader(async () => engine as unknown as ReactorAbi).letters(request, parts(input, 16).chunks));
    };
    await expect(sends([3, 6], [3, 5], [3, 7])).rejects.toThrow('the engine read at least 11 letters in a record of 8');
    expect(copied).toEqual([6]);
    await expect(sends([2, 1])).rejects.toThrow('the engine read letters of record 2, which are not wanted');
    await expect(sends([3, 8], [4, 1])).rejects.toThrow('the engine read letters of record 4, which are not wanted');
    expect(copied).toEqual([6, 8]);
  });

  it('ends the reading of a caller that stops, or whose bytes fail', async () => {
    const stopped = fake([8]);
    const { chunks, seen } = parts(input, 3);
    for await (const { record, letters } of stopped.reader.letters(request, chunks)) {
      expect([record, Buffer.from(letters).toString()]).toEqual([3, 'ACG']);
      break;
    }
    expect(stopped.log).toEqual(['begin 3', 'end']);
    expect(seen.closed).toBe(true);
    const failing = fake([8]);
    async function* broken() {
      yield input.subarray(0, 3);
      throw new Error('the file is gone');
    }
    await expect(textsOf(failing.reader.letters(request, broken()))).rejects.toThrow('the file is gone');
    expect(failing.log).toEqual(['begin 3', 'end']);
  });

  it("gives the reader's error, whose reading the engine has dropped, and calls a stopped engine no more", async () => {
    const refused = fake([8], 3);
    await expect(textsOf(refused.reader.letters(request, parts(input, 3).chunks))).rejects.toThrow('the reader says no');
    expect(refused.log).toEqual(['begin 3']);
    const trapped = fake([8]);
    async function* stops() {
      yield input.subarray(0, 3);
      trapped.engine.stoppedBy = new EngineStoppedError('stopped');
      throw trapped.engine.stoppedBy;
    }
    await expect(textsOf(trapped.reader.letters(request, stops()))).rejects.toThrow('stopped');
    expect(trapped.log).toEqual(['begin 3']);
  });
});

describe('ReactorAbi.lettersBegin and lettersChunk', () => {
  /** An engine that keeps the bytes of its begin's last argument, and sends `frame` on stream 14 from its chunk. */
  function recorded(frame: Uint8Array) {
    const memory = new WebAssembly.Memory({ initial: 2 });
    const seen = { records: undefined as Uint8Array | undefined };
    const ref: { abi?: ReactorAbi } = {};
    let next = 64;
    const exports = {
      memory,
      losat_web2_alloc: (len: number) => (next += len) - len,
      losat_web2_dealloc: () => 0,
      losat_web2_letters_begin: (...args: number[]) => ((seen.records = new Uint8Array(memory.buffer, args[5], args[6]).slice()), 7),
      losat_web2_letters_chunk: () => {
        new Uint8Array(memory.buffer).set(frame, 100_001);
        ref.abi!.emit(14, 100_001, frame.length);
        return 1;
      },
    };
    ref.abi = new ReactorAbi(exports as unknown as AbiExports);
    return { abi: ref.abi, seen };
  }

  it('sends the numbers of the records as unsigned 32-bit little-endian numbers, and reads those of the letters', () => {
    const { abi, seen } = recorded(Uint8Array.of(0xfe, 0xff, 0xff, 0xff, 65, 67));
    expect(abi.lettersBegin(NUCLEOTIDE, [0, 258, 0xffff_ffff])).toBe(7);
    expect([...seen.records!]).toEqual([0, 0, 0, 0, 2, 1, 0, 0, 255, 255, 255, 255]);
    const got: unknown[] = [];
    expect(abi.lettersChunk(7, encode('A'), (record, letters) => got.push([record, Buffer.from(letters).toString()]))).toBe(true);
    expect(got).toEqual([[0xffff_fffe, 'AC']]);
  });

  it.each([2 ** 32, -1, 1.5, NaN])('asks the engine for no record %d, whose number would wrap', (record) => {
    const { abi, seen } = recorded(new Uint8Array(5));
    expect(() => abi.lettersBegin(NUCLEOTIDE, [0, record])).toThrow(`there is no record ${record}`);
    expect(seen.records).toBeUndefined();
  });
});

const REACTORS = process.env['LOSAT_WEB_REACTORS'];
it('the module check wants the three calls', () => {
  for (const call of ['begin', 'chunk', 'end']) expect(ABI_EXPORTS).toContain(`losat_web2_letters_${call}`);
});

describe.skipIf(REACTORS === undefined)('the letters from the built serial reactor', () => {
  const serial = async () => {
    const { module } = await compileReactor(readFileSync(join(REACTORS!, 'losat-web-serial.wasm')));
    const instance = await instantiateSerial(module);
    return async () => instance.abi;
  };

  it.each([
    ['LF, a gap line, lower case and U', '>a\nacgu\n>?5\nRYN\n;c\n\n>b x\nGG\n', ['ACGTNNNNNRYN', 'GG']],
    ['CRLF', '>a\r\nACGT\r\nTT\r\n>b\r\nGG', ['ACGTTT', 'GG']],
    ['a gap line of more than one frame of the engine', '>a\nAC\n>?2500000\nGT\n>b\nGG\n', [`AC${'N'.repeat(2_500_000)}GT`, 'GG']],
    ['a file of CR joined with a file of LF', '>a\rAC\rGT\r>b\rGG\r>c\nTT\nCC\n>d\nA\n', ['ACGT', 'GG', 'TTCC', 'A']],
    ['lines that end in CR CR LF', '>a\r\r\nAC\r\r\nGT\r\r\n>b\r\r\nGG\r\r\n', ['ACGT', 'GG']],
  ])('as many as the scan counts, from the bytes that recordReadings names: %s', async (_, text, wanted) => {
    const abi = await serial();
    const input = encode(text);
    const { records: columns } = await new ReactorScanner(abi).scan(NUCLEOTIDE, parts(input, 5).chunks);
    const records = Array.from({ length: columns.count }, (_, index) => recordAt(columns, index));
    expect(records.map((record) => record.length)).toEqual(wanted.map((letters) => letters.length));
    const reader = new ReactorLetterReader(abi);
    const readings = recordReadings(input, records.map((record, index) => ({ index, start: record.header_offset, end: record.end_offset })));
    expect(readings.length).toBe(/\r(?!\n)/.test(text) ? 1 : records.length);
    for (const size of [1, 7, input.length]) {
      // The records of the readings, one after another, are the places in their order.
      const got: string[] = [];
      for (const { start, end, records: numbers } of readings) {
        const lengths = numbers.map((record, at) => ({ record, length: records[got.length + at]!.length }));
        const texts = await textsOf(reader.letters({ reader: NUCLEOTIDE, records: lengths }, parts(input.subarray(start, end), size).chunks));
        expect(texts.map(([record]) => record)).toEqual(numbers);
        got.push(...texts.map(([, letters]) => letters));
      }
      expect(got.length === wanted.length && got.every((letters, at) => letters === wanted[at])).toBe(true);
    }
    const missing = { reader: NUCLEOTIDE, records: [{ record: 0, length: wanted[0]!.length }, { record: 9, length: 1 }] };
    await expect(textsOf(reader.letters(missing, parts(input, 64).chunks))).rejects.toThrow(`record 9 is not in the input, which has ${wanted.length} records`);
  });
});
