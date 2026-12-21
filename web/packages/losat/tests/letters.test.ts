// The letters of one record (ABI version 20): the rule of the bytes to give (`recordReading`), what ReactorLetterReader does
// with the engine's calls, and, with LOSAT_WEB_REACTORS (the folder of web/adapter/tools/build_reactors.py's output), the
// letters that the built serial reactor gives. The reader's own cases are in web/adapter/tests/letters.rs, scan_ncbi_properties.rs
// and v_abi.js.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { describe, expect, it } from 'vitest';
import { recordReading } from '../src/domain/record-reading.ts';
import { EngineStoppedError, type ReactorAbi } from '../src/infra/reactor/abi.ts';
import { ABI_EXPORTS } from '../src/infra/reactor/artifact.ts';
import { compileReactor, instantiateSerial } from '../src/infra/reactor/instance.ts';
import { ReactorLetterReader } from '../src/infra/reactor/letters.ts';
import { ReactorScanner } from '../src/infra/reactor/scanner.ts';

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

async function textOf(chunks: AsyncIterable<Uint8Array>): Promise<string> {
  const all: Uint8Array[] = [];
  for await (const chunk of chunks) all.push(chunk);
  return Buffer.concat(all).toString();
}

describe('recordReading', () => {
  const place = { index: 1, start: 6, end: 12 };
  it.each([
    ['LF', '>a\nAC\n>b\nGT\n'],
    ['CRLF', '>a\r\nAC\r\n>b\r\nGT\r\n'],
    ['CR alone', '>a\rAC\r>b\rGT\r'],
    ['no line end', '>a'],
  ])('gives the record its own bytes: %s', (_, input) => {
    expect(recordReading(encode(input), place)).toEqual({ start: 6, end: 12, record: 0 });
  });
  it.each([
    ['a CR inside a file of LF', '>a\nA\rC\n>b\nGT\n'],
    ['an LF inside a file of CR', '>a\rAC\r>b\nGT\r'],
    ['a CR that ends the file', '>a\nAC\n>b\nGT\r'],
    ['a CR before a CRLF', '>a\r\nAC\r\r\n>b\r\nGT\r\n'],
  ])('gives the whole input: %s', (_, input) => {
    const whole = encode(input);
    expect(recordReading(whole, place)).toEqual({ start: 0, end: whole.length, record: 1 });
    expect(recordReading(whole, { ...place, index: 0 })).toEqual({ start: 0, end: whole.length, record: 0 });
  });
});

/** An engine whose reading sends one letter for each byte given and ends the record at `letters` of them. */
function fake(letters: number, failAt = Infinity) {
  const log: string[] = [];
  const memory = new Uint8Array(64);
  let count = 0;
  const engine = {
    stoppedBy: undefined as Error | undefined,
    lettersBegin: (_reader: unknown, record: number) => (log.push(`begin ${record}`), 7),
    lettersChunk: (_reading: number, bytes: Uint8Array, sink: (bytes: Uint8Array) => void) => {
      if (count >= failAt) throw new Error('the reader says no');
      const sent = Math.min(bytes.length, letters - count);
      memory.set(bytes.subarray(0, sent));
      sink(memory.subarray(0, sent));
      count += sent;
      return count === letters;
    },
    lettersEnd: () => (log.push('end'), count),
  };
  return { engine, reader: new ReactorLetterReader(async () => engine as unknown as ReactorAbi), log };
}

describe('ReactorLetterReader', () => {
  const request = { reader: NUCLEOTIDE, record: 3, length: 8 };
  const input = encode('ACGTACGTACGTACGT');

  it('gives chunks of its own, and takes no more of the bytes once the record has ended', async () => {
    const { reader, log } = fake(8);
    const { chunks, seen } = parts(input, 3);
    expect(await textOf(reader.letters(request, chunks))).toBe('ACGTACGT');
    expect(log).toEqual(['begin 3', 'end']);
    expect(seen).toEqual({ taken: 3, closed: true });
  });

  it('refuses another number of letters', async () => {
    await expect(textOf(fake(6).reader.letters(request, parts(input, 3).chunks))).rejects.toThrow('the engine read 6 letters in a record of 8');
    const more = fake(12);
    await expect(textOf(more.reader.letters(request, parts(input, 5).chunks))).rejects.toThrow('the engine read at least 10 letters in a record of 8');
    expect(more.log).toEqual(['begin 3', 'end']);
  });

  it('ends the reading of a caller that stops, or whose bytes fail', async () => {
    const stopped = fake(8);
    const { chunks, seen } = parts(input, 3);
    for await (const chunk of stopped.reader.letters(request, chunks)) {
      expect(Buffer.from(chunk).toString()).toBe('ACG');
      break;
    }
    expect(stopped.log).toEqual(['begin 3', 'end']);
    expect(seen.closed).toBe(true);
    const failing = fake(8);
    async function* broken() {
      yield input.subarray(0, 3);
      throw new Error('the file is gone');
    }
    await expect(textOf(failing.reader.letters(request, broken()))).rejects.toThrow('the file is gone');
    expect(failing.log).toEqual(['begin 3', 'end']);
  });

  it("gives the reader's error, whose reading the engine has dropped, and calls a stopped engine no more", async () => {
    const refused = fake(8, 3);
    await expect(textOf(refused.reader.letters(request, parts(input, 3).chunks))).rejects.toThrow('the reader says no');
    expect(refused.log).toEqual(['begin 3']);
    const trapped = fake(8);
    async function* stops() {
      yield input.subarray(0, 3);
      trapped.engine.stoppedBy = new EngineStoppedError('stopped');
      throw trapped.engine.stoppedBy;
    }
    await expect(textOf(trapped.reader.letters(request, stops()))).rejects.toThrow('stopped');
    expect(trapped.log).toEqual(['begin 3']);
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
    ['a gap line of more than one chunk of the engine', '>a\nAC\n>?2500000\nGT\n>b\nGG\n', [`AC${'N'.repeat(2_500_000)}GT`, 'GG']],
  ])('as many as the scan counts, from the bytes that recordReading names: %s', async (_, text, wanted) => {
    const abi = await serial();
    const input = encode(text);
    const { records } = await new ReactorScanner(abi).scan(NUCLEOTIDE, parts(input, 5).chunks);
    expect(records.map((record) => record.length)).toEqual(wanted.map((letters) => letters.length));
    const reader = new ReactorLetterReader(abi);
    for (const [index, record] of records.entries()) {
      const { start, end, record: number } = recordReading(input, { index, start: record.header_offset, end: record.end_offset });
      for (const size of [1, 7, input.length]) {
        const got = await textOf(reader.letters({ reader: NUCLEOTIDE, record: number, length: record.length }, parts(input.subarray(start, end), size).chunks));
        expect(got === wanted[index]).toBe(true);
      }
    }
    await expect(textOf(reader.letters({ reader: NUCLEOTIDE, record: 9, length: 1 }, parts(input, 64).chunks))).rejects.toThrow('record 9 is not in the input, which has 2 records');
  });

  it('a file that mixes a lone CR with LF: each record from the whole input, as the scan reads it', async () => {
    const abi = await serial();
    const input = encode('>a\nAC\rGT\nTT\n>b\nGG\rCC\n>c\nTTT\n');
    const { records } = await new ReactorScanner(abi).scan(NUCLEOTIDE, parts(input, 64).chunks);
    const reader = new ReactorLetterReader(abi);
    for (const [index, record] of records.entries()) {
      const place = recordReading(input, { index, start: record.header_offset, end: record.end_offset });
      expect(place).toEqual({ start: 0, end: input.length, record: index });
      const got = await textOf(reader.letters({ reader: NUCLEOTIDE, record: index, length: record.length }, parts(input, 3).chunks));
      expect(got).toMatch(/^[ACGT]+$/);
      expect(got.length).toBe(record.length);
    }
  });
});
