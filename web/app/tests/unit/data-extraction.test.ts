// The Data worker's part of the extraction of sequences (infra/data/data-service.ts): where the records of a run's
// input are in its bytes, the letters of a record's intervals (`openResidues`, `nextResidues`, `closeResidues`), and the
// HSP records of a committed run by their index (`readHspRecords`). The records are written by the test, which keeps
// their letters (support/fasta-writer.ts); the readers are the fakes, or stubs that show what they were given.
import { describe, expect, it, vi } from 'vitest';
import { RunOutputWriter, sha256Hex } from 'losat';
import { OUTPUT_FORMATS, recordColumns, recordKeyAt, recordKeyList, type FastaReader } from 'losat/domain';
import type { HspRecord, LettersRequest, RecordLetterReader, RecordLetters } from 'losat/ports';
import { residues } from '../../src/application/residues';
import type { Interval } from '../../src/domain/coordinates';
import { extractionFasta, extractionTarget, planExtraction, sequenceHeader, type ReadResidues, type RunRef } from '../../src/domain/extraction';
import { DataService, type DataServiceDeps } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import type { ResidueRead, RunInput } from '../../src/ports/data';
import { between, FastaWriter, pick, randomLetters, seeded, type LineEnd } from './support/fasta-writer';
import { NodeInflater } from './support/node-inflater';
import { until } from './support/wait';
import { servedBlockDigests } from './support/hashing';

const encoder = new TextEncoder();
const text = (bytes: Uint8Array) => new TextDecoder('latin1').decode(bytes);
const NUCLEOTIDE: FastaReader = { program: 'blastn', role: 'query', dataLoaders: true, parseDeflines: false };
const PROTEIN: FastaReader = { program: 'blastp', role: 'query', dataLoaders: true, parseDeflines: false };
const DNA = 'ACGTUNRYKMSWBDHV';
const AMINO = 'ACDEFGHIKLMNPQRSTVWY*';

function service(overrides: Partial<DataServiceDeps> & { readonly store?: MemoryBlockStore } = {}) {
  let token = 0;
  const { store = new MemoryBlockStore(), ...deps } = overrides;
  return new DataService({
    session: { store, cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker: new FakeInputChecker(),
    letters: new FakeLetterReader(),
    digest: sha256Hex,
    blockDigests: servedBlockDigests,
    newToken: () => `token-${++token}`,
    ...deps,
  });
}

/** The record table of a text, as the page adds a file. */
async function source(data: DataService, content: string, reader = NUCLEOTIDE): Promise<string> {
  const { sourceId } = await data.addSource(new File([content], 'x.fa'));
  return (await data.indexSource(sourceId, reader)).revisionId;
}

/** A Blob that adds up the bytes that are read of it. */
class CountingBlob extends Blob {
  read = 0;
  slices = 0;
  override slice(start = 0, end = this.size, type?: string): Blob {
    this.read += end - start;
    this.slices++;
    return super.slice(start, end, type);
  }
}

/** A reading with its own bytes. */
type Reading = Omit<ResidueRead, 'start' | 'end'> & { readonly bytes: Blob };

/** The bytes of readings and the readings as `openResidues` takes them: one Blob, each reading a range of it; the Blob of a reading given again is not put in it again. */
function oneBlob(reads: readonly Reading[]): [Blob, ResidueRead[]] {
  const blobs = [...new Set(reads.map(({ bytes }) => bytes))];
  const starts = new Map<Blob, number>();
  blobs.reduce((at, blob) => (starts.set(blob, at), at + blob.size), 0);
  const ranges = reads.map(({ bytes, ...read }) => ({ ...read, start: starts.get(bytes)!, end: starts.get(bytes)! + bytes.size }));
  return [blobs.length === 1 ? blobs[0]! : new Blob(blobs), ranges];
}

/** What to read for `intervals` of the record at `position` of a run's input: the record's own bytes. */
const recordRead = (input: RunInput, position: number, intervals?: readonly Interval[], reader = NUCLEOTIDE): Reading => {
  const length = input.records.lengths[position]!;
  const bytes = new CountingBlob([input.bytes.slice(input.recordStarts[position], input.recordEnds[position])]);
  return { reader, bytes, records: [{ record: 0, length, intervals: intervals ?? [{ from: 1, to: length }] }] };
};

async function lettersOf(data: DataService, reads: readonly Reading[]): Promise<string> {
  let out = '';
  for await (const part of residues(data, ...oneBlob(reads))) out += text(part);
  return out;
}

const cut = (letters: string, { from, to }: Interval) => letters.slice(from - 1, to);

/** The letters of a record of one defline line and lines of letters, given as its bytes are read, and what became of the readings. */
class LineReader implements RecordLetterReader {
  readonly events: string[] = [];

  async *letters({ records }: LettersRequest, chunks: AsyncIterable<Uint8Array>): AsyncGenerator<RecordLetters, void, void> {
    const { record } = records[0]!;
    this.events.push(`open ${record}`);
    let header = true;
    try {
      for await (const chunk of chunks) {
        const from = header ? chunk.indexOf(0x0a) + 1 : 0;
        header = false;
        yield { record, letters: chunk.slice(from).filter((byte) => byte !== 0x0a) };
      }
    } finally {
      this.events.push(`close ${record}`);
    }
  }
}

describe('where the records of a run input are in its bytes', () => {
  /** Checks each record of the input against the text and the letters that the test wrote for it. */
  async function check(data: DataService, revisions: readonly string[], written: ReadonlyArray<{ readonly text: string; readonly letters: string }>, reader = NUCLEOTIDE) {
    const input = await data.buildRunInput(revisions);
    expect([...input.records.lengths]).toEqual(written.map(({ letters }) => letters.length));
    expect(input.recordStarts).toBeInstanceOf(Float64Array);
    expect(Array.from(input.recordStarts, (start, i) => text(input.bytes.subarray(start, input.recordEnds[i])))).toEqual(written.map((record) => record.text));
    expect(await lettersOf(data, written.map((_, i) => recordRead(input, i, undefined, reader)))).toBe(written.map(({ letters }) => letters).join(''));
    return input;
  }
  const textsOf = (writer: FastaWriter, content = writer.toString()) => writer.records.map(({ start, end, letters }) => ({ text: content.slice(start, end), letters }));

  it('keeps the places of one file whose records are all included, whatever stands before the first', async () => {
    const data = service({ readChunkBytes: 16 });
    const random = seeded(11);
    const writer = new FastaWriter(random, 1).raw('; leading comment\n\n');
    writer.record('dup first', randomLetters(random, 37, DNA, 0.5), { width: [2, 9], eol: '\n', noise: true });
    writer.record('dup second', randomLetters(random, 23, 'acgtn'), { width: 6, eol: '\r\n' });
    writer.record('c', randomLetters(random, 12, DNA), { width: 5, eol: '\n' });
    const input = await check(data, [await source(data, writer.unended())], textsOf(writer));
    expect(input.recordStarts[0]).toBe(19);
    expect(input.recordEnds[2]).toBe(input.bytes.length);
    expect(input.assembled).toBeUndefined();
  });

  it('starts a first record without a defline at the first byte of its file', async () => {
    const data = service({ readChunkBytes: 16 });
    const random = seeded(29);
    const writer = new FastaWriter(random, 2).raw('; a comment\n\n');
    writer.record(null, randomLetters(random, 30, AMINO, 0.2), { width: [3, 8], eol: '\n', noise: true });
    writer.record('b', randomLetters(random, 20, AMINO), { width: 7, eol: '\r\n' });
    const revision = await source(data, writer.toString(), PROTEIN);
    const input = await check(data, [revision], textsOf(writer), PROTEIN);
    expect(input.recordStarts[0]).toBe(0);
    const { revisionId } = await data.reviseDataset(revision, [0]);
    expect((await check(data, [revisionId], textsOf(writer).slice(1), PROTEIN)).recordStarts).toEqual(Float64Array.of(0));
  });

  it('counts the records left out and the line ends added between files, of LF, CR LF and CR', async () => {
    const random = seeded(47);
    for (let round = 0; round < 60; round++) {
      const data = service({ readChunkBytes: 32 });
      // Files of lone CRs are joined with a CR only where no file has an LF; such files are not mixed with the others here.
      const eols: readonly LineEnd[] = round % 3 === 0 ? ['\r'] : ['\n', '\r\n'];
      const revisions: string[] = [];
      const written: { text: string; letters: string }[] = [];
      for (let files = between(random, 1, 3); files > 0; files--) {
        const writer = new FastaWriter(random, 1);
        const count = between(random, 1, 5);
        for (let i = 0; i < count; i++) writer.record(`r${i}`, randomLetters(random, between(random, 1, 40), DNA, 0.3), { width: [1, 12], eol: pick(random, eols), noise: true });
        const content = random() < 0.5 ? writer.unended() : writer.toString();
        const whole = await source(data, content);
        const excluded = writer.records.flatMap((_, i) => (random() < 0.3 ? [i] : []));
        const left = excluded.length === count ? excluded.slice(1) : excluded;
        revisions.push(left.length === 0 ? whole : (await data.reviseDataset(whole, left)).revisionId);
        written.push(...textsOf(writer, content).filter((_, i) => !left.includes(i)));
      }
      await check(data, revisions, written);
    }
  });

  it("keeps the places of the records before the reader's error", async () => {
    const data = service();
    const revision = await source(data, '>a\nACGT\n>b\nAC\n>c\n$$$$\n>d\nACGT\n');
    await check(data, [revision], [{ text: '>a\nACGT\n', letters: 'ACGT' }, { text: '>b\nAC\n', letters: 'AC' }]);
    await check(data, [(await data.reviseDataset(revision, [0])).revisionId], [{ text: '>b\nAC\n', letters: 'AC' }]);
  });
});

describe('the records of a run input as one reading finds them', () => {
  it('gives the number of letters and the place of each, in the bytes of the whole input', async () => {
    const data = service({ readChunkBytes: 5 });
    const input = 'AC\n>b one\nGG\n>?3\nTT\r\n>c\n>d\nA';
    const { records, recordStarts, recordEnds } = await data.indexInput(NUCLEOTIDE, new Blob([input]));
    expect(recordKeyList(records)).toEqual([{ id: '', length: 2 }, { id: 'b', length: 7 }, { id: 'c', length: 0 }, { id: 'd', length: 1 }]);
    expect([...recordStarts].map((start, i) => input.slice(start, recordEnds[i]))).toEqual(['AC\n', '>b one\nGG\n>?3\nTT\r\n', '>c\n', '>d\nA']);
  });

  it("gives the records before the reader's error, as the run has them", async () => {
    const data = service();
    const text = '>a\nACGT\n>b\n%%%%%%%%%%\n>c\nTT\n';
    const input = await data.buildRunInput([await source(data, text)]);
    expect(input.records.count).toBe(1);
    expect(await data.indexInput(NUCLEOTIDE, new Blob([text]))).toEqual({ records: input.records, recordStarts: input.recordStarts, recordEnds: input.recordEnds });
  });

  it('refuses a scan whose records are not in their order in the input', async () => {
    const record = { index: 0, id: 'a', header_offset: 0, sequence_offset: 3, end_offset: 9, length: 4, residue_counts: {} };
    const data = service({ scanner: { scan: async () => ({ records: recordColumns([record]) }) } });
    await expect(data.indexInput(NUCLEOTIDE, new Blob(['>a\nACGT\n']))).rejects.toThrow('invalid record table');
  });
});

describe('the letters of records', () => {
  it('gives the intervals of the records in their order, across the chunks of the reader and of the file', async () => {
    const random = seeded(5);
    const writer = new FastaWriter(random, 1);
    for (let i = 0; i < 6; i++) writer.record(`r${i}`, randomLetters(random, between(random, 1, 3000), DNA, 0.2), { width: [40, 80], eol: '\n', noise: true });
    const amino = new FastaWriter(random, 2);
    const protein = amino.record('p', randomLetters(random, 500, AMINO), { width: 60, eol: '\n' });
    for (const [readChunkBytes, chunkLetters] of [[7, 1], [64, 13], [4096, 100], [undefined, undefined]] as const) {
      const data = service({ ...(readChunkBytes === undefined ? {} : { readChunkBytes }), letters: new FakeLetterReader(chunkLetters) });
      const input = await data.buildRunInput([await source(data, writer.toString())]);
      const other = await data.buildRunInput([await source(data, amino.toString(), PROTEIN)]);
      const reads: Reading[] = [];
      let expected = '';
      for (const position of [4, 0, 5, 1, 2, 3]) {
        const { letters } = writer.records[position]!;
        const intervals: Interval[] = [];
        for (let from = between(random, 1, 20); from <= letters.length; ) {
          const to = Math.min(letters.length, from + between(random, 0, 300));
          intervals.push({ from, to });
          expected += cut(letters, { from, to });
          from = to + between(random, 1, 50);
        }
        reads.push(recordRead(input, position, intervals));
      }
      reads.splice(3, 0, recordRead(other, 0, [{ from: 500, to: 500 }], PROTEIN));
      const before = reads.slice(0, 3).reduce((sum, { records }) => sum + records[0]!.intervals.reduce((all, { from, to }) => all + to - from + 1, 0), 0);
      expect(await lettersOf(data, reads)).toBe(expected.slice(0, before) + protein.letters[499]! + expected.slice(before));
    }
  });

  it('gives the records of one reading of an input, each with its own intervals, across the chunks of the reader and of the file', async () => {
    const random = seeded(23);
    const writer = new FastaWriter(random, 1);
    for (let i = 0; i < 9; i++) writer.record(`r${i}`, i === 4 ? '' : randomLetters(random, between(random, 1, 900), DNA, 0.2), { width: [40, 80], eol: '\n' });
    const content = writer.toString();
    for (const [readChunkBytes, chunkLetters] of [[7, 1], [64, 13], [4096, 100], [undefined, undefined]] as const) {
      const data = service({ ...(readChunkBytes === undefined ? {} : { readChunkBytes }), letters: new FakeLetterReader(chunkLetters) });
      const bytes = new CountingBlob([content]);
      // Record 4 has no letters, records 0, 2 and 7 are not asked for.
      const records = [1, 3, 4, 5, 6, 8].map((record) => {
        const { length } = writer.records[record]!.letters;
        return { record, length, intervals: length === 0 ? [] : [{ from: 1, to: Math.ceil(length / 3) }, { from: length, to: length }] };
      });
      const expected = records.map(({ record, intervals }) => intervals.map((each) => cut(writer.records[record]!.letters, each)).join('')).join('');
      expect(await lettersOf(data, [{ reader: NUCLEOTIDE, bytes, records }])).toBe(expected);
      expect(bytes.read).toBe(content.length);
    }
  });

  it('gives the letters of short records as a pass over a large input goes on, and those of small readings together', async () => {
    /** The reader's letters come with the chunk that has them, as the engine's do. */
    const reader: RecordLetterReader = {
      async *letters({ records }, chunks) {
        let at = 0;
        for await (const chunk of chunks) {
          for (const letter of chunk.filter((byte) => byte !== 0x0a)) yield { record: records[at++]!.record, letters: Uint8Array.of(letter) };
        }
      },
    };
    const data = service({ letters: reader });
    const lines = (mib: number) => '\n'.repeat(mib * 1024 * 1024);
    const one = [{ from: 1, to: 1 }];
    const wide: Reading = { reader: NUCLEOTIDE, bytes: new Blob(['A', lines(3), 'C', lines(14), 'G', lines(1), 'T', lines(8)]), records: [0, 3, 5, 8].map((record) => ({ record, length: 1, intervals: one })) };
    const small = [...'ACG'].map((letter): Reading => ({ reader: NUCLEOTIDE, bytes: new Blob([letter]), records: [{ record: 0, length: 1, intervals: one }] }));
    const parts = async (reads: readonly Reading[]) => {
      const out: string[] = [];
      for await (const part of residues(data, ...oneBlob(reads))) out.push(text(part));
      return out;
    };
    // Letters are given with the first one that comes after 8 MiB more.
    expect(await parts([wide])).toEqual(['ACG', 'T']);
    expect(await parts(small)).toEqual(['ACG']);
    expect(await parts([...small, wide])).toEqual(['ACGACG', 'T']);
  });

  it('reads readings that follow one another in a Blob in one pass, and a reading that steps back from its start', async () => {
    const data = service({ readChunkBytes: 16 });
    const bytes = new CountingBlob(['>a\nAC\n', '>b\nGTT\n', '>c\nTTTT\n']);
    const read = (start: number, end: number, length: number) => ({ reader: NUCLEOTIDE, start, end, records: [{ record: 0, length, intervals: [{ from: 1, to: length }] }] });
    const letters = async (reads: readonly ResidueRead[]) => {
      let out = '';
      for await (const part of residues(data, bytes, reads)) out += text(part);
      return out;
    };
    expect(await letters([read(0, 6, 2), read(6, 13, 3), read(13, 21, 4)])).toBe('ACGTTTTTT');
    expect([bytes.read, bytes.slices]).toEqual([21, 2]);
    expect(await letters([read(13, 21, 4), read(0, 6, 2)])).toBe('TTTTAC');
    expect([bytes.read, bytes.slices]).toEqual([21 + 8 + 16, 4]);
  });

  it('gives a gap line of the record as the letters that the reader counts for it', async () => {
    const data = service();
    const input = await data.buildRunInput([await source(data, '>a\nACGT\n>?6\nuu\n>b\nGG\n')]);
    expect(input.records.lengths[0]).toBe(12);
    expect(await lettersOf(data, [recordRead(input, 0, [{ from: 3, to: 6 }, { from: 10, to: 12 }])])).toBe('GTNNNTT');
  });

  // Line WPUB, trap W5 M1 of the first implementation: each short interval read 8 MiB of its record.
  it('reads the bytes of a record once, whatever the number of its intervals', async () => {
    const random = seeded(17);
    const writer = new FastaWriter(random, 1);
    const { letters } = writer.record('chromosome', randomLetters(random, 600_000, 'ACGT'), { width: 60, eol: '\n' });
    const data = service({ readChunkBytes: 64 * 1024 });
    const input = await data.buildRunInput([await source(data, writer.toString())]);
    const many = Array.from({ length: 1000 }, (_, i): Interval => ({ from: i * 600 + 11, to: i * 600 + 110 }));
    for (const intervals of [many.slice(500, 501), many]) {
      const read = recordRead(input, 0, intervals);
      expect(await lettersOf(data, [read])).toBe(intervals.map((each) => cut(letters, each)).join(''));
      expect((read.bytes as CountingBlob).read).toBe(610_000 + '>chromosome\n'.length);
      expect(read.bytes.size).toBe((read.bytes as CountingBlob).read);
    }
  });

  it('reads nothing before the letters are asked for, and no more than the next part needs', async () => {
    const MIB = 1024 * 1024;
    const chunk = 256 * 1024;
    const reader = new LineReader();
    const data = service({ readChunkBytes: chunk, letters: reader });
    const line = `${'ACGTTGCA'.repeat(8)}\n`;
    const bytes = new CountingBlob([`>big\n${line.repeat(5 * 16 * 1024)}`]);
    const length = 64 * 5 * 16 * 1024;
    const read: Reading = { reader: NUCLEOTIDE, bytes, records: [{ record: 0, length, intervals: [{ from: 1, to: length }] }] };
    const reading = await data.openResidues(...oneBlob([read, read]));
    expect([bytes.read, reader.events]).toEqual([0, []]);
    let given = 0;
    for (let part = await data.nextResidues(reading); part !== undefined; part = await data.nextResidues(reading)) {
      given += part.length;
      expect(part.length).toBeLessThan(MIB + chunk);
      if (given < 2 * length) expect(part.length).toBeGreaterThanOrEqual(MIB);
      // The part owns its buffer, which the worker's channel then moves instead of copying (infra/data-worker/rpc.ts).
      expect(part.buffer.byteLength).toBe(part.length);
      expect(bytes.read).toBeLessThanOrEqual((given * 65) / 64 + chunk);
    }
    expect(given).toBe(2 * length);
    expect(reader.events).toEqual(['open 0', 'close 0', 'open 0', 'close 0']);
    await expect(data.nextResidues(reading)).rejects.toThrow('this reading of records has ended');
    await data.closeResidues(reading);
  });

  it('gives a short interval without the rest of the chunk that it was cut from', async () => {
    const data = service();
    const input = await data.buildRunInput([await source(data, `>a\n${'ACGT'.repeat(1000)}\n`)]);
    const part = await data.nextResidues(await data.openResidues(...oneBlob([recordRead(input, 0, [{ from: 6, to: 8 }])])));
    // A view of a larger buffer would cross to the page with the whole of it.
    expect([text(part!), part!.buffer.byteLength]).toEqual(['CGT', 3]);
  });

  it('ends the reading of a record when the caller leaves the letters, or closes the reading', async () => {
    const reader = new LineReader();
    const data = service({ readChunkBytes: 256 * 1024, letters: reader });
    const length = 3 * 1024 * 1024;
    const bytes = new CountingBlob([`>a\n${'A'.repeat(length)}\n`]);
    const read: Reading = { reader: NUCLEOTIDE, bytes, records: [{ record: 0, length, intervals: [{ from: 1, to: length }] }] };
    for await (const part of residues(data, ...oneBlob([read]))) {
      expect(part.length).toBeGreaterThan(0);
      break;
    }
    expect(reader.events).toEqual(['open 0', 'close 0']);
    expect(bytes.read).toBeLessThan(length / 2);
    // Closed before its first part, no record was opened.
    const unread = await data.openResidues(...oneBlob([read]));
    await data.closeResidues(unread);
    await expect(data.nextResidues(unread)).rejects.toThrow('this reading of records has ended');
    expect(reader.events).toHaveLength(2);
    await data.closeResidues('no-such-reading');
  });

  it('stops within a pass over a record when the reading is closed while a part of it is awaited', async () => {
    const reader = new LineReader();
    const chunk = 64 * 1024;
    const data = service({ readChunkBytes: chunk, letters: reader });
    const length = 1024 * 1024;
    let closed: Promise<void> | undefined;
    /** A record that is closed while its third range of bytes is read. */
    class ClosingBlob extends CountingBlob {
      override slice(start?: number, end?: number, type?: string): Blob {
        if (this.read === 2 * chunk) closed = data.closeResidues(reading);
        return super.slice(start, end, type);
      }
    }
    const bytes = new ClosingBlob([`>a\n${'A'.repeat(length)}\n`]);
    // Its only letter is the last one: the part that has it takes the whole pass.
    const read: Reading = { reader: NUCLEOTIDE, bytes, records: [{ record: 0, length, intervals: [{ from: length, to: length }] }] };
    const reading: string = await data.openResidues(...oneBlob([read, read]));
    await expect(data.nextResidues(reading)).rejects.toThrow('this reading of records has ended');
    await closed;
    expect(bytes.read).toBe(3 * chunk);
    expect(reader.events).toEqual(['open 0', 'close 0']);
    await expect(data.nextResidues(reading)).rejects.toThrow('this reading of records has ended');
  });

  it('ends at once when its signal is aborted, also where the Data worker does not answer', async () => {
    const never = new Promise<never>(() => undefined);
    const store = { openResidues: vi.fn(async () => 'r'), nextResidues: vi.fn((): Promise<Uint8Array | undefined> => never), closeResidues: vi.fn((): Promise<void> => never) };
    const stop = new AbortController();
    const reading = residues(store, new Blob(), [], stop.signal).next();
    await until(() => store.nextResidues.mock.calls.length === 1);
    stop.abort(new Error('stopped'));
    await expect(reading).rejects.toThrow('stopped');
    await until(() => store.closeResidues.mock.calls.length === 1);
    expect(store.closeResidues).toHaveBeenCalledWith('r');
    // A reading that opens after the abort is closed then.
    let opened!: (reading: string) => void;
    store.openResidues.mockImplementation(() => new Promise((resolve) => (opened = resolve)));
    const late = new AbortController();
    const waiting = residues(store, new Blob(), [], late.signal).next();
    late.abort(new Error('stopped too'));
    await expect(waiting).rejects.toThrow('stopped too');
    expect(store.closeResidues).toHaveBeenCalledTimes(1);
    opened('late');
    await until(() => store.closeResidues.mock.calls.length === 2);
    expect(store.closeResidues).toHaveBeenLastCalledWith('late');
    expect(store.nextResidues).toHaveBeenCalledTimes(1);
  });

  it('keeps no listener on its signal', async () => {
    const data = service();
    const input = await data.buildRunInput([await source(data, '>a\nAAAA\n')]);
    const { signal } = new AbortController();
    const [add, remove] = [vi.spyOn(signal, 'addEventListener'), vi.spyOn(signal, 'removeEventListener')];
    for await (const part of residues(data, ...oneBlob([recordRead(input, 0)]), signal)) expect(text(part)).toBe('AAAA');
    // The opening, the part and the end.
    expect(add).toHaveBeenCalledTimes(3);
    expect(remove.mock.calls.map(([, listener]) => listener)).toEqual(add.mock.calls.map(([, listener]) => listener));
  });

  it('keeps readings that go on at the same time apart', async () => {
    const data = service();
    const input = await data.buildRunInput([await source(data, '>a\nAAAA\n>b\nCCC\n')]);
    const [a, b] = [await data.openResidues(...oneBlob([recordRead(input, 0)])), await data.openResidues(...oneBlob([recordRead(input, 1)]))];
    const parts = await Promise.all([data.nextResidues(b), data.nextResidues(a)]);
    expect(parts.map((part) => text(part!))).toEqual(['CCC', 'AAAA']);
    expect(await Promise.all([data.nextResidues(a), data.nextResidues(b)])).toEqual([undefined, undefined]);
  });

  it('refuses a record that is not read with its length in the record table, and ends the reading', async () => {
    const data = service();
    const input = await data.buildRunInput([await source(data, '>a\nACGT\n>b\nAC\n')]);
    for (const length of [1, 3]) {
      const reading = await data.openResidues(...oneBlob([recordRead(input, 0), { ...recordRead(input, 1), records: [{ record: 0, length, intervals: [{ from: 1, to: 1 }] }] }]));
      await expect(data.nextResidues(reading)).rejects.toThrow(`the engine read 2 letters in a record of ${length}`);
      await expect(data.nextResidues(reading)).rejects.toThrow('this reading of records has ended');
    }
  });
});

describe('an extraction from the bytes of its runs', () => {
  it('writes the letters that the test wrote, for pieces of several records, roles and runs in any order', async () => {
    const random = seeded(101);
    const data = service({ readChunkBytes: 512, letters: new FakeLetterReader(97) });
    const inputs: { run: RunRef; subject: RunInput; query: RunInput; letters: { subject: readonly string[]; query: readonly string[] } }[] = [];
    for (const number of [1, 2]) {
      const [subject, query] = [new FastaWriter(random, 1), new FastaWriter(random, 1)];
      for (const writer of [subject, query]) for (let i = 0; i < 4; i++) writer.record(`r${i}`, randomLetters(random, between(random, 50, 900), DNA, 0.2), { width: 70, eol: '\n', noise: true });
      const input = async (writer: FastaWriter) => data.buildRunInput([(await data.reviseDataset(await source(data, writer.toString()), [0])).revisionId]);
      const letters = (writer: FastaWriter) => writer.records.slice(1).map((record) => record.letters);
      inputs.push({ run: { runId: `run-${number}`, number, program: 'blastn' }, subject: await input(subject), query: await input(query), letters: { subject: letters(subject), query: letters(query) } });
    }
    const targets = Array.from({ length: 60 }, (_, rank) => {
      const { run, subject, query } = pick(random, inputs);
      const role = pick(random, ['query', 'subject'] as const);
      const position = between(random, 0, 2);
      const { id, length } = recordKeyAt((role === 'query' ? query : subject).records, position);
      const [start, end] = [between(random, 1, length), between(random, 1, length)];
      return extractionTarget(run, { q_idx: position, s_idx: position, rank, q_start: start, q_end: end, s_start: start, s_end: end, query_frame: null, subject_frame: null }, role, { id, length });
    });
    const plan = planExtraction(targets, { region: { kind: 'flanked', flanks: { left: 30, right: 5 } }, join: 'separate', form: 'ncbi' });
    const inputOf = (runId: string) => inputs.find(({ run }) => run.runId === runId)!;
    let reads = 0;
    const read: ReadResidues = (requests) => {
      reads += requests.length;
      return residues(data, ...oneBlob(requests.map(({ runId, source: role, position, intervals }) => recordRead(inputOf(runId)[role as 'query' | 'subject'], position, intervals))));
    };
    const expected = plan.pieces
      // Records without a title: NCBI's header keeps the space after the ID (BLAST+ 2.17.0 blastdbcmd `>rec2 `).
      .map((piece) => `>${sequenceHeader(piece, 'ncbi')} \n${cut(inputOf(piece.runId).letters[piece.role][piece.position]!, piece.interval.actual).replace(/.{1,80}/g, '$&\n')}`)
      .join('');
    for (const maxResidues of [80, 1200, undefined]) {
      reads = 0;
      let file = '';
      for await (const block of extractionFasta(plan, read, maxResidues)) file += text(block);
      expect(file).toBe(expected);
      expect(reads).toBe(new Set(plan.pieces.map(({ runId, role, position }) => `${runId} ${role} ${position}`)).size);
    }
  });
});

describe('HSP records by their index', () => {
  const hit = (index: number, aligned: string): HspRecord => ({
    index,
    q_idx: 0,
    s_idx: index % 3,
    rank: index,
    raw_score: 10,
    bit_score: 20.5,
    e_value: 1e-5,
    q_start: 1,
    q_end: aligned.length,
    s_start: aligned.length,
    s_end: 1,
    query_frame: null,
    subject_frame: null,
    subject_length: 100,
    query_aligned: aligned,
    subject_aligned: aligned.toLowerCase(),
    out6: [index * 10, index * 10 + 10],
    out0: null,
    out0_subject: null,
  });

  /** A run whose stream 1 is `content`, and the ranges read of its blocks. */
  async function committed(content: string, readChunkBytes?: number) {
    const store = new MemoryBlockStore();
    const reads: number[] = [];
    const read = store.read.bind(store);
    store.read = async (path, offset, length) => {
      reads.push(length);
      return read(path, offset, length);
    };
    const data = service({ store, ...(readChunkBytes === undefined ? {} : { readChunkBytes }) });
    const writer = new RunOutputWriter(await data.openRun('run-1', OUTPUT_FORMATS));
    // Split anywhere, as the engine's chunks may come.
    const bytes = encoder.encode(content);
    for (let at = 0; at < bytes.length; at += 997) writer.write(1, bytes.subarray(at, at + 997));
    writer.end();
    await data.commitRun('run-1');
    reads.length = 0;
    return { data, store, reads };
  }

  it('gives the records of the indices asked for, in that order, with their aligned rows, and reads in bounded ranges', async () => {
    const records = Array.from({ length: 50 }, (_, i) => hit(i, `ACGT-${'A'.repeat(i)}`));
    const lines = records.flatMap((record, i) => (i % 10 === 3 ? ['', '  ', JSON.stringify(record)] : [JSON.stringify(record)]));
    for (const end of ['', '\n', '\n\n']) {
      const { data, reads } = await committed(lines.join('\n') + end, 64);
      expect(await data.readHspRecords('run-1', [42, 0, 7, 42])).toEqual([records[42], records[0], records[7], records[42]]);
      expect(Math.max(...reads)).toBeLessThanOrEqual(Math.max(...lines.map((line) => line.length)));
      reads.length = 0;
      expect(await data.readHspRecords('run-1', [49])).toEqual([records[49]]);
      // Where the lines are is known now: the record's line alone is read.
      expect(reads).toEqual([JSON.stringify(records[49]).length]);
      await expect(data.readHspRecords('run-1', [50])).rejects.toThrow('run run-1 has no HSP 50 (it has 50 HSP records)');
      for (const bad of [-1, 0.5, Number.NaN]) await expect(data.readHspRecords('run-1', [bad])).rejects.toThrow(RangeError);
      await expect(data.readHspRecords('run-2', [0])).rejects.toThrow('run run-2 has no committed result');
      expect(await data.readHspRecords('run-1', [])).toEqual([]);
    }
  });

  it('gives the same records as readHits, with names of letters outside ASCII', async () => {
    const records = Array.from({ length: 9 }, (_, i) => ({ ...hit(i, 'MKV'), note: 'é'.repeat(i) }));
    const { data } = await committed(records.map((record) => JSON.stringify(record)).join('\n'), 50);
    expect(await data.readHspRecords('run-1', records.map((record) => record.index))).toEqual(await data.readHits('run-1'));
  });

  it('reads lines that lie close together with one read of the store, and not the bytes between lines far apart', async () => {
    const records = Array.from({ length: 1000 }, (_, i) => hit(i, 'ACGT'.repeat(10)));
    const { data, reads } = await committed(records.map((record) => JSON.stringify(record)).join('\n'));
    await data.readHspRecords('run-1', [0]);
    reads.length = 0;
    const backwards = Array.from({ length: 1000 }, (_, i) => 999 - i);
    expect((await data.readHspRecords('run-1', backwards)).map((record) => record.index)).toEqual(backwards);
    expect(reads).toHaveLength(1);
    reads.length = 0;
    expect((await data.readHspRecords('run-1', [999, 0, 1, 2])).map((record) => record.index)).toEqual([999, 0, 1, 2]);
    expect(reads).toHaveLength(2);
    expect(reads.reduce((sum, length) => sum + length, 0)).toBeLessThan(5 * JSON.stringify(records[999]).length);
  });

  it('finds the records by their index where the lines are not in the order of the indices', async () => {
    const records = Array.from({ length: 12 }, (_, i) => hit(i, 'MKV'.repeat(i + 1)));
    const { data, reads } = await committed([...records].reverse().map((record) => JSON.stringify(record)).join('\n'), 50);
    for (const indices of [[3, 11, 0], [5, 6], [11]]) {
      expect(await data.readHspRecords('run-1', indices)).toEqual(indices.map((index) => records[index]));
    }
    reads.length = 0;
    await data.readHspRecords('run-1', [2]);
    expect(reads).toHaveLength(1);
    await expect(data.readHspRecords('run-1', [12])).rejects.toThrow('run run-1 has no HSP 12 (it has 12 HSP records)');
  });

  it('looks for the lines again after a read of the store that failed, and not in a run that was deleted', async () => {
    const { data, store } = await committed([hit(0, 'AC'), hit(1, 'GT')].map((record) => JSON.stringify(record)).join('\n'));
    const { read } = store;
    store.read = () => Promise.reject(new Error('the disk did not answer'));
    await expect(data.readHspRecords('run-1', [1])).rejects.toThrow('the disk did not answer');
    store.read = read;
    expect((await data.readHspRecords('run-1', [1]))[0]!.query_aligned).toBe('GT');
    await data.deleteRun('run-1');
    await expect(data.readHspRecords('run-1', [1])).rejects.toThrow('run run-1 has no committed result');
  });
});
