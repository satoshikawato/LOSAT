import { createHash } from 'node:crypto';
import { gzipSync } from 'node:zlib';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { type BlobSource, EngineAllocationError, EngineStoppedError, RunOutputWriter, sha256Hex, UnavailableError } from 'losat';
import { ARCHIVE_STREAM, CUSTOM_OUTPUT, OUTPUT_FORMATS, recordColumns, recordKeyAt, recordKeyList, recordKeys, type FastaReader, type IndexedRecord, type StoredOutput } from 'losat/domain';
import type { Compression, FileInflater, InputChecker, InputSource, RecordScanner, ScanResponse } from 'losat/ports';
import { MEMORY_FULL_MESSAGE, RESULTS_REMOVED_MESSAGE, StorageRemovedError } from '../../src/infra/data/block-store';
import { untilAborted } from '../../src/domain/until-aborted';
import { recordTableOf, tableRecord, type DatasetRevision, type RecordTable } from '../../src/domain/dataset';
import { DataService, runInputRanges, STORED_CHECK_READS, type DataServiceDeps } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { REFUSED_REASON } from '../../src/infra/data/session';
import { FakeScanner } from '../../src/infra/fake/fake-fasta';
import { failRead } from './support/blob-reader';
import { DiskFile } from './support/disk-file';
import { numbered, testData } from './support/services';
import { settle, until } from './support/wait';

const encoder = new TextEncoder();
const decoder = new TextDecoder();
const sha256 = (bytes: Uint8Array | string) => createHash('sha256').update(bytes).digest('hex');

/** A reason whose `instanceof` throws: a revoked Proxy (ECMA-262 Proxy [[GetPrototypeOf]]). */
function revokedProxy(): unknown {
  const { proxy, revoke } = Proxy.revocable({}, {});
  revoke();
  return proxy;
}

/** The bytes of a check's input, read as the engine reads them: `length` at a time. */
function readInput(input: Uint8Array | InputSource, length: number): Uint8Array {
  if (input instanceof Uint8Array) throw new Error('the check was given the input whole');
  const bytes = new Uint8Array(input.size);
  for (let at = 0; at < bytes.length; at += length) input.read(at, bytes.subarray(at, at + length));
  return bytes;
}

function service({ store = new MemoryBlockStore(), ...deps }: Partial<DataServiceDeps> & { store?: MemoryBlockStore } = {}) {
  return { data: testData({ store, newToken: numbered('token'), ...deps }), store };
}

const rows = (t: RecordTable) => Array.from({ length: t.count }, (_, i) => tableRecord(t, i));

const THREE = '>a one\nACGT\nAC\n>b\nGG\n>c three\nTTT';
/** The engine's readers of kinds 1 and 2: BLASTN's query and BLASTP's query, with NCBI's data loaders on. */
const NUCLEOTIDE: FastaReader = { program: 'blastn', role: 'query', dataLoaders: true, parseDeflines: false };
const PROTEIN: FastaReader = { program: 'blastp', role: 'query', dataLoaders: true, parseDeflines: false };

describe('DataService sources and record tables', () => {
  it('keeps a File reference and builds its record table with the kind of each record', async () => {
    const { data } = service({ readChunkBytes: 5 });
    const file = new File([THREE], 'three.fa');
    const source = await data.addSource(file);
    expect(source).toEqual({ sourceId: 'token-1', name: 'three.fa', size: file.size });
    const revision = await data.indexSource(source.sourceId, NUCLEOTIDE);
    expect(Object.isFrozen(revision)).toBe(true);
    expect(Object.isFrozen(revision.records)).toBe(true);
    expect(revision.excluded).toEqual([]);
    expect(rows(revision.records)).toEqual([
      { index: 0, id: 'a', header_offset: 0, sequence_offset: 7, end_offset: 15, length: 6, kind: 'nucleotide' },
      { index: 1, id: 'b', header_offset: 15, sequence_offset: 18, end_offset: 21, length: 2, kind: 'nucleotide' },
      { index: 2, id: 'c', header_offset: 21, sequence_offset: 30, end_offset: 33, length: 3, kind: 'nucleotide' },
    ]);
    for (const record of rows(revision.records)) expect(Object.isFrozen(record)).toBe(true);
  });

  it('gives each record the kind of its own letter counts', async () => {
    const { data } = service({ readChunkBytes: 7 });
    const source = await data.addSource(new File(['>a\nACGT\n>b\nMKLV\n>c\n*\n>d\nACGTN\n'], 'mixed.fa'));
    const revision = await data.indexSource(source.sourceId, PROTEIN);
    expect(rows(revision.records)).toEqual([
      { index: 0, id: 'a', header_offset: 0, sequence_offset: 3, end_offset: 8, length: 4, kind: 'nucleotide' },
      { index: 1, id: 'b', header_offset: 8, sequence_offset: 11, end_offset: 16, length: 4, kind: 'protein' },
      { index: 2, id: 'c', header_offset: 16, sequence_offset: 19, end_offset: 21, length: 1 },
      { index: 3, id: 'd', header_offset: 21, sequence_offset: 24, end_offset: 30, length: 5, kind: 'nucleotide' },
    ]);
  });

  // Line WUX (2026-12-01): NCBI pdbaa as a subject (100.9 MB, 156,894 records, deflines up to 168,784 characters, with ^A
  // between the titles) stayed on "Reading the records…" with no change for 11-19 s: the data layer took a SHA-256 of
  // every record, which nothing read, and kept and sent every record's residue counts, where the page reads only the kind
  // that they suggest.
  it('reads many records with long deflines without a digest per record, keeps the kind of each, and tells how much it has read', async () => {
    const digested: number[] = [];
    const chunk = 64 * 1024;
    const { data } = service({ readChunkBytes: chunk, digest: async (bytes) => (digested.push(bytes.length), sha256Hex(bytes)) });
    const count = 20_000;
    const long = Array.from({ length: 6_000 }, (_, i) => `pdb|${1000 + i}|A Chain A, Protein`).join('\x01');
    const sequence = (i: number) => (i % 1000 === 1 ? 'ACGTACGTAC' : i === 3 ? '**' : 'MKVLAAGIVG');
    const text = Array.from({ length: count }, (_, i) => `>${i === 7 ? long : `r${i} protein ${i} ${'x'.repeat(i % 400)}`}\n${sequence(i)}\n`).join('');
    expect(long.length).toBeGreaterThanOrEqual(100_000);
    const source = await data.addSource(new File([text], 'many.fa'));
    const reads: Array<readonly [number, number]> = [];
    const revision = await data.indexSource(source.sourceId, PROTEIN, (read, size) => reads.push([read, size]));
    expect(digested).toEqual([]);
    expect(revision.records.count).toBe(count);
    expect(tableRecord(revision.records, 7).id).toBe(long.slice(0, long.indexOf(' ')));
    for (const record of rows(revision.records)) {
      expect(Object.keys(record).sort()).toEqual(
        record.index === 3
          ? ['end_offset', 'header_offset', 'id', 'index', 'length', 'sequence_offset']
          : ['end_offset', 'header_offset', 'id', 'index', 'kind', 'length', 'sequence_offset'],
      );
      if (record.index !== 3) expect(record.kind, record.id).toBe(record.index % 1000 === 1 ? 'nucleotide' : 'protein');
    }
    // One for each range read, after the scan has taken it, up to the size of the source.
    const size = source.size;
    expect(reads).toEqual(Array.from({ length: Math.ceil(size / chunk) }, (_, i) => [Math.min(size, (i + 1) * chunk), size]));
    expect(reads.length).toBeGreaterThan(10);
  }, 60_000);

  it('keeps records with the same ID apart and keeps the original headers and case (REQ-05)', async () => {
    const { data } = service();
    const text = '>dup First Header\nacgtACGT\n>dup second\nGGCC\n';
    const source = await data.addSource(new File([text], 'dup.fa'));
    const revision = await data.indexSource(source.sourceId, NUCLEOTIDE);
    expect(rows(revision.records).map((r) => [r.index, r.id, r.length])).toEqual([
      [0, 'dup', 8],
      [1, 'dup', 4],
    ]);
    // The reader stores residues upper case; the extracted record keeps the original bytes.
    expect(tableRecord(revision.records, 0).kind).toBe('nucleotide');
    const second = await data.reviseDataset(revision.revisionId, [0]);
    const input = await data.buildRunInput([second.revisionId]);
    expect(decoder.decode(input.bytes)).toBe('>dup second\nGGCC\n');
  });

  it('builds the run input and checks an input of more records than a call can take as arguments', async () => {
    const { data } = service();
    const count = 150_000;
    const text = Array.from({ length: count }, (_, i) => `>r${i}\nA\n`).join('');
    const source = await data.addSource(new File([text], 'many.fa'));
    const revision = await data.indexSource(source.sourceId, NUCLEOTIDE);
    const excluded = await data.reviseDataset(revision.revisionId, [0]);
    const input = await data.buildRunInput([excluded.revisionId]);
    expect(input.records.count).toBe(count - 1);
    expect(recordKeyAt(input.records, 0)).toEqual({ id: 'r1', length: 1 });
    expect(await data.checkInput(NUCLEOTIDE, [excluded.revisionId])).toMatchObject({ ok: true });
  }, 60_000);

  // Line WQA's D10, 2026-11-19: the reader's error ends the records, as the command line's query
  // batches end; a run input keeps the bytes from the error on, and lists no record after it.
  it("keeps the records before the reader's error, and the error, which every run input of the source keeps", async () => {
    const { data } = service();
    const text = '>a\nACGT\n>b\nAC\n>c\n$$$$\n>d\nACGT\n';
    const source = await data.addSource(new File([text], 'stop.fa'));
    const revision = await data.indexSource(source.sourceId, NUCLEOTIDE);
    expect(rows(revision.records).map((record) => record.id)).toEqual(['a', 'b']);
    expect(revision.readerError).toEqual({
      offset: 14,
      defline: true,
      message: "FASTA input: Near line 6, there's a line that doesn't look like plausible data, but it's not marked as defline or comment.",
    });
    const whole = await data.buildRunInput([revision.revisionId]);
    expect(decoder.decode(whole.bytes)).toBe(text);
    expect(recordKeyList(whole.records)).toEqual([
      { id: 'a', length: 4 },
      { id: 'b', length: 2 },
    ]);
    const excluded = await data.reviseDataset(revision.revisionId, [0]);
    expect(excluded.readerError).toEqual(revision.readerError);
    const input = await data.buildRunInput([excluded.revisionId]);
    expect(decoder.decode(input.bytes)).toBe('>b\nAC\n>c\n$$$$\n>d\nACGT\n');
    expect(recordKeyList(input.records)).toEqual([{ id: 'b', length: 2 }]);
    const later = await data.addSource(new File(['>e\nACGT\n'], 'later.fa'));
    const laterRevision = await data.indexSource(later.sourceId, NUCLEOTIDE);
    const joined = await data.buildRunInput([revision.revisionId, laterRevision.revisionId]);
    expect(decoder.decode(joined.bytes)).toBe(text);
    expect(joined.records.count).toBe(2);
    expect(await data.checkInput(NUCLEOTIDE, [excluded.revisionId])).toEqual({
      ok: true,
      records: 1,
      readerError: "LOSAT query error: FASTA input: Near line 4, there's a line that doesn't look like plausible data, but it's not marked as defline or comment.",
    });
    expect(await data.checkInput({ program: 'blastn', role: 'subject', dataLoaders: true, parseDeflines: false }, [revision.revisionId])).toMatchObject({ ok: false });
  });

  it("rejects a reader's error that is not after the records inside the source", async () => {
    for (const offset of [2, 40]) {
      const { data } = service({
        scanner: {
          async scan() {
            const { records } = await new FakeScanner().scan(NUCLEOTIDE, (async function* () { yield new TextEncoder().encode('>a\nACGT\n'); })());
            return { records, reader_error: { offset, defline: true, message: 'x' } };
          },
        },
      });
      const source = await data.addSource(new File(['>a\nACGT\n>b\n'], 'x.fa'));
      await expect(data.indexSource(source.sourceId, NUCLEOTIDE)).rejects.toThrow("invalid offset of the reader's error");
    }
  });

  it('rejects a record table whose offsets are not ordered inside the source', async () => {
    const broken: RecordScanner = {
      async scan() {
        const record: IndexedRecord = {
          index: 0,
          id: 'x',
          header_offset: 0,
          sequence_offset: 3,
          end_offset: 999,
          length: 1,
          residue_counts: { A: 1 },
        };
        return { records: recordColumns([record]) };
      },
    };
    const { data } = service({ scanner: broken });
    const source = await data.addSource(new File(['>x\nA\n'], 'x.fa'));
    await expect(data.indexSource(source.sourceId, NUCLEOTIDE)).rejects.toThrow('invalid record table');
  });

  it('makes a new revision for a new selection and refuses unknown records', async () => {
    const { data } = service();
    const source = await data.addSource(new File([THREE], 'three.fa'));
    const base = await data.indexSource(source.sourceId, NUCLEOTIDE);
    const revised = await data.reviseDataset(base.revisionId, [2, 0, 2]);
    expect(revised.revisionId).not.toBe(base.revisionId);
    expect(revised.excluded).toEqual([0, 2]);
    expect(base.excluded).toEqual([]);
    await expect(data.reviseDataset(base.revisionId, [3])).rejects.toThrow('not in the record table');
  });

  it('gives the source unchanged when every record is included', async () => {
    const { data } = service();
    const text = `${THREE}\n\n`;
    const source = await data.addSource(new File([text], 'three.fa'));
    const revision = await data.indexSource(source.sourceId, NUCLEOTIDE);
    const input = await data.buildRunInput([revision.revisionId]);
    expect(decoder.decode(input.bytes)).toBe(text);
    expect(input.sha256).toBe(sha256(text));
    expect(recordKeyList(input.records)).toEqual([
      { id: 'a', length: 6 },
      { id: 'b', length: 2 },
      { id: 'c', length: 3 },
    ]);
  });

  it('gives the included original records in order when records are left out', async () => {
    const { data } = service();
    const source = await data.addSource(new File([THREE], 'three.fa'));
    const revision = await data.reviseDataset((await data.indexSource(source.sourceId, NUCLEOTIDE)).revisionId, [1]);
    const input = await data.buildRunInput([revision.revisionId]);
    expect(decoder.decode(input.bytes)).toBe('>a one\nACGT\nAC\n>c three\nTTT');
    expect(recordKeyList(input.records)).toEqual([
      { id: 'a', length: 6 },
      { id: 'c', length: 3 },
    ]);
  });

  it('adds one newline after a source without a final newline when another follows', async () => {
    const { data } = service();
    const first = await data.indexSource((await data.addSource(new File(['>x\nAC'], 'x.fa'))).sourceId, NUCLEOTIDE);
    const second = await data.indexSource((await data.addSource(new File(['>y\nGG\n'], 'y.fa'))).sourceId, NUCLEOTIDE);
    const input = await data.buildRunInput([first.revisionId, second.revisionId, first.revisionId]);
    expect(decoder.decode(input.bytes)).toBe('>x\nAC\n>y\nGG\n>x\nAC');
    expect(recordKeyList(input.records).map((r) => r.id)).toEqual(['x', 'y', 'x']);
    // A source whose records are all left out adds nothing, not even the newline.
    const none = await data.reviseDataset(second.revisionId, [0]);
    expect(decoder.decode((await data.buildRunInput([first.revisionId, none.revisionId])).bytes)).toBe('>x\nAC');
  });

  it('joins every record left in where the read of the first source goes over as many bytes as the next one gives', async () => {
    const { data } = service();
    const record = (id: string) => `>${id}\n${'ACGT'.repeat(75)}\n`;
    const index = async (text: string) => data.indexSource((await data.addSource(new File([text], 'x.fa'))).sourceId, NUCLEOTIDE);
    const three = await index(['read1', 'read2', 'read3'].map(record).join(''));
    const selected = await data.reviseDataset(three.revisionId, [1]);
    const input = await data.buildRunInput([selected.revisionId, (await index(record('read4'))).revisionId]);
    expect(decoder.decode(input.bytes)).toBe(['read1', 'read3', 'read4'].map(record).join(''));
    expect(input.records.count).toBe(3);
    expect(input.recordEnds.at(-1)).toBe(input.bytes.length);
  });

  // Line WQA's D17: mixed line endings in combined and selected inputs keep CR mode for pure-CR
  // joins, mark assembled inputs so the engine's register can report its own reading without a
  // second scan in buildRunInput, and leave single unmodified sources unflagged.
  it('handles CR, CRLF and LF combinations without corrupting CR mode and avoids rescanning (D17)', async () => {
    let scans = 0;
    const baseScanner = new FakeScanner();
    const countingScanner: RecordScanner = {
      async scan(reader, chunks) {
        scans++;
        return baseScanner.scan(reader, chunks);
      },
    };
    const { data } = service({ scanner: countingScanner });
    const crNoFinal = await data.indexSource((await data.addSource(new File(['>a\rACGT\r>b\rGGCC'], 'cr_nf.fa'))).sourceId, NUCLEOTIDE);
    const crFinal = await data.indexSource((await data.addSource(new File(['>c\rTTTT\r'], 'cr.fa'))).sourceId, NUCLEOTIDE);
    const lf = await data.indexSource((await data.addSource(new File(['>d\nAAAA\n'], 'lf.fa'))).sourceId, NUCLEOTIDE);
    const crlf = await data.indexSource((await data.addSource(new File(['>e\r\nCCCC\r\n'], 'crlf.fa'))).sourceId, NUCLEOTIDE);
    const lfStrayCr = await data.indexSource((await data.addSource(new File(['>f\nACGT\r'], 'stray.fa'))).sourceId, NUCLEOTIDE);
    expect(scans).toBe(5);

    // Single unmodified source: not assembled, no rescan.
    const single = await data.buildRunInput([crFinal.revisionId]);
    expect(single.assembled).toBeUndefined();
    expect(recordKeyList(single.records)).toEqual([{ id: 'c', length: 4 }]);

    // Pure-CR without trailing CR + pure-CR gets a CR separator (not LF) and is marked assembled.
    const crJoined = await data.buildRunInput([crNoFinal.revisionId, crFinal.revisionId]);
    expect(decoder.decode(crJoined.bytes)).toBe('>a\rACGT\r>b\rGGCC\r>c\rTTTT\r');
    expect(crJoined.assembled).toBe(true);
    expect(recordKeyList(crJoined.records).map((r) => [r.id, r.length])).toEqual([
      ['a', 4],
      ['b', 4],
      ['c', 4],
    ]);

    // Pure-CR already ending in CR + LF adds no extra newline.
    const crThenLf = await data.buildRunInput([crFinal.revisionId, lf.revisionId]);
    expect(decoder.decode(crThenLf.bytes)).toBe('>c\rTTTT\r>d\nAAAA\n');
    expect(crThenLf.assembled).toBe(true);

    // CRLF + LF keeps original bytes unchanged.
    const crlfThenLf = await data.buildRunInput([crlf.revisionId, lf.revisionId]);
    expect(decoder.decode(crlfThenLf.bytes)).toBe('>e\r\nCCCC\r\n>d\nAAAA\n');

    // LF stream ending in a stray CR gets an LF separator so CRLF completes the line.
    const strayJoined = await data.buildRunInput([lfStrayCr.revisionId, lf.revisionId]);
    expect(decoder.decode(strayJoined.bytes)).toBe('>f\nACGT\r\n>d\nAAAA\n');

    // Selection (one source with a record left out) is marked assembled without rescanning.
    const selected = await data.reviseDataset(crNoFinal.revisionId, [0]);
    const selectedInput = await data.buildRunInput([selected.revisionId]);
    expect(selectedInput.assembled).toBe(true);
    expect(recordKeyList(selectedInput.records)).toEqual([{ id: 'b', length: 4 }]);

    // buildRunInput never calls the scanner again.
    expect(scans).toBe(5);
  });
});

describe('runInputRanges', () => {
  // Records of 10 bytes that touch, except the last: 5 bytes that belong to no record lie before it.
  const starts = [0, 10, 20, 30, 45];
  const records = recordTableOf(
    starts.map((at, index) => ({ index, id: `r${index}`, header_offset: at, sequence_offset: at + 4, end_offset: at + 10, length: 5 })),
  );
  const revision = (excluded: number[], stop?: number): DatasetRevision => ({
    revisionId: 'r',
    sourceId: 's',
    parser: 1,
    records,
    excluded,
    ...(stop === undefined ? {} : { readerError: { offset: stop, defline: true, message: 'x' } }),
  });

  it('is the whole source where no record is left out', () => {
    expect(runInputRanges(revision([]), 60)).toEqual([[0, 60]]);
  });

  it('is one range for included records that touch, and a new one after a hole', () => {
    expect(runInputRanges(revision([0]), 60)).toEqual([[10, 40], [45, 55]]);
    expect(runInputRanges(revision([1]), 60)).toEqual([[0, 10], [20, 40], [45, 55]]);
    expect(runInputRanges(revision([4]), 60)).toEqual([[0, 40]]);
    expect(runInputRanges(revision([0, 1, 2, 3, 4]), 60)).toEqual([]);
  });

  it("ends with the bytes from the reader's error on", () => {
    expect(runInputRanges(revision([0, 4], 55), 60)).toEqual([[10, 40], [55, 60]]);
  });
});

describe('DataService dropSource (SURVEY #15)', () => {
  it('forgets a source and every revision of it, and leaves the other sources alone', async () => {
    const { data } = service();
    const dropped = await data.addSource(new File([THREE], 'three.fa'));
    const kept = await data.addSource(new File(['>k\nACGT\n'], 'kept.fa'));
    const nucleotide = await data.indexSource(dropped.sourceId, NUCLEOTIDE);
    const protein = await data.indexSource(dropped.sourceId, PROTEIN);
    const selection = await data.reviseDataset(nucleotide.revisionId, [1]);
    const other = await data.indexSource(kept.sourceId, NUCLEOTIDE);
    await data.dropSource(dropped.sourceId);
    await expect(data.previewSource(dropped.sourceId, 10)).rejects.toThrow(`unknown source ${dropped.sourceId}`);
    await expect(data.indexSource(dropped.sourceId, NUCLEOTIDE)).rejects.toThrow(`unknown source ${dropped.sourceId}`);
    for (const revision of [nucleotide, protein, selection]) {
      await expect(data.buildRunInput([revision.revisionId])).rejects.toThrow(`unknown dataset revision ${revision.revisionId}`);
      await expect(data.reviseDataset(revision.revisionId, [])).rejects.toThrow(`unknown dataset revision ${revision.revisionId}`);
    }
    expect(decoder.decode((await data.buildRunInput([other.revisionId])).bytes)).toBe('>k\nACGT\n');
    // An unknown or dropped id is ignored.
    await data.dropSource(dropped.sourceId);
    await data.dropSource('never-added');
  });

  it('gives a dropped source back its memory in the tables it holds', async () => {
    const { data } = service();
    const tables = data as unknown as { sources: Map<string, File>; revisions: Map<string, unknown> };
    const source = await data.addSource(new File([THREE], 'three.fa'));
    const base = await data.indexSource(source.sourceId, NUCLEOTIDE);
    await data.reviseDataset(base.revisionId, [0]);
    expect([tables.sources.size, tables.revisions.size]).toEqual([1, 2]);
    await data.dropSource(source.sourceId);
    expect([tables.sources.size, tables.revisions.size]).toEqual([0, 0]);
  });
});

describe('DataService runs and storage status', () => {
  it('reports the storage it uses, the session bytes and the cleanup state', async () => {
    let settle!: (value: { state: 'done'; removedSessions: number }) => void;
    const { data } = service({
      session: {
        store: new MemoryBlockStore(),
        fallbackReason: REFUSED_REASON,
        fallbackError: 'SecurityError: Security error when calling GetDirectory',
        cleanup: new Promise((resolve) => {
          settle = resolve;
        }),
      },
      estimate: async () => ({ usage: 10, quota: 1000 }),
    });
    expect(await data.storageInfo()).toEqual({
      backend: 'memory',
      fallbackReason: REFUSED_REASON,
      fallbackError: 'SecurityError: Security error when calling GetDirectory',
      sessionBytes: 0,
      estimate: { usage: 10, quota: 1000 },
      cleanup: { state: 'pending' },
    });
    settle({ state: 'done', removedSessions: 2 });
    const port = await data.openRun('run-1', OUTPUT_FORMATS);
    const writer = new RunOutputWriter(port);
    writer.write(6, encoder.encode('12345'));
    writer.end();
    await data.commitRun('run-1');
    const info = await data.storageInfo();
    expect(info.sessionBytes).toBe(5);
    expect(info.cleanup).toEqual({ state: 'done', removedSessions: 2 });
  });

  // The output of the argv's -outfmt (stream 4, WA2-OP-03): stored only for a run that writes it.
  it("stores the output of the argv's -outfmt for a run that writes it, and only there", async () => {
    const { data, store } = service();
    const create = store.create.bind(store);
    const blocks: string[] = [];
    store.create = async (path) => {
      blocks.push(path.split('/').at(-1)!);
      return create(path);
    };
    const custom = new RunOutputWriter(await data.openRun('run-1', [0, 6, 7, CUSTOM_OUTPUT]));
    custom.write(6, encoder.encode('row\n'));
    custom.write(CUSTOM_OUTPUT, encoder.encode('q\ts\n'));
    custom.end();
    expect((await data.commitRun('run-1')).byteLengths).toEqual({ 0: 0, 6: 4, 7: 0, [CUSTOM_OUTPUT]: 4 });
    expect(new TextDecoder().decode(await data.readOutput('run-1', CUSTOM_OUTPUT))).toBe('q\ts\n');
    expect(new TextDecoder().decode(await data.readOutputRange('run-1', CUSTOM_OUTPUT, 2, 3))).toBe('s');
    // An empty output of the -outfmt (no hits) is stored as such.
    const empty = new RunOutputWriter(await data.openRun('run-2', [0, 6, 7, CUSTOM_OUTPUT]));
    empty.end();
    expect((await data.commitRun('run-2')).byteLengths[CUSTOM_OUTPUT]).toBe(0);
    expect(await data.readOutput('run-2', CUSTOM_OUTPUT)).toEqual(new Uint8Array(0));
    // A run without it has no block of it, and says so when it is asked for.
    blocks.length = 0;
    const plain = new RunOutputWriter(await data.openRun('run-3', OUTPUT_FORMATS));
    expect(blocks).toEqual(['out0', 'out6', 'out7', 'hits', 'scores', 'diagnostics']);
    plain.end();
    expect((await data.commitRun('run-3')).byteLengths).toEqual({ 0: 0, 6: 0, 7: 0 });
    await expect(data.readOutput('run-3', CUSTOM_OUTPUT)).rejects.toThrow('run run-3 does not write output 4');
    // An engine that writes it for a run that does not fails the run.
    const stray = new RunOutputWriter(await data.openRun('run-4', OUTPUT_FORMATS));
    stray.write(CUSTOM_OUTPUT, encoder.encode('x'));
    stray.end();
    await expect(data.commitRun('run-4')).rejects.toThrow('The engine wrote output stream 4, which this run does not write');
  });

  // The engine's signal of stream 9 (ABI v2 §5): an output that failed, alone in the search of the others or with its
  // search in a run of two searches, is empty and named in the result with where its error is, as the engine said,
  // also where no chunk of it came (line WQA's sweep, D7, 2026-11-19 and 2026-11-20); an empty output that the engine
  // did not name is not.
  it('names the outputs that the engine said failed in the result, with where their errors are, and keeps them empty', async () => {
    const { data } = service();
    const writer = new RunOutputWriter(await data.openRun('run-1', OUTPUT_FORMATS));
    writer.write(0, encoder.encode('BLASTN 2.17.0+\n'));
    writer.write(6, encoder.encode('row\n'));
    writer.discard(0, 'diagnostics');
    writer.write(7, encoder.encode('# BLASTN\n'));
    writer.end();
    const result = await data.commitRun('run-1');
    expect(result.failed).toEqual([{ output: 0, error: 'diagnostics' }]);
    expect(result.byteLengths).toEqual({ 0: 0, 6: 4, 7: 9 });
    expect(await data.readOutput('run-1', 0)).toEqual(new Uint8Array(0));
    const tabular = new RunOutputWriter(await data.openRun('run-2', OUTPUT_FORMATS));
    tabular.discard(7, 'logfile');
    tabular.discard(6, 'logfile');
    tabular.write(0, encoder.encode('TBLASTX 2.17.0+\n'));
    tabular.end();
    expect((await data.commitRun('run-2')).failed).toEqual([
      { output: 6, error: 'logfile' },
      { output: 7, error: 'logfile' },
    ]);
    const nowhere = new RunOutputWriter(await data.openRun('run-4', OUTPUT_FORMATS));
    nowhere.discard(6, 'nowhere');
    nowhere.end();
    expect((await data.commitRun('run-4')).failed).toEqual([{ output: 6, error: 'nowhere' }]);
    const empty = new RunOutputWriter(await data.openRun('run-3', OUTPUT_FORMATS));
    empty.end();
    const none = await data.commitRun('run-3');
    expect(none.byteLengths[0]).toBe(0);
    expect(none.failed).toEqual([]);
  });

  it('refuses a second run with the same id and a commit of an unknown run', async () => {
    const { data } = service();
    await data.openRun('run-1', OUTPUT_FORMATS);
    await expect(data.openRun('run-1', OUTPUT_FORMATS)).rejects.toThrow('already exists');
    await expect(data.commitRun('run-2')).rejects.toThrow('not staged');
  });

  it('reports the storage failure even if removing the failed run fails too', async () => {
    const store = new MemoryBlockStore();
    const removeAll = store.removeAll.bind(store);
    let removals = 0;
    store.removeAll = async (prefix) => {
      removals++;
      await removeAll(prefix);
      throw Object.assign(new Error('in use'), { name: 'NoModificationAllowedError' });
    };
    const { data } = service({ store });
    const port = await data.openRun('run-1', OUTPUT_FORMATS);
    store.setCapacity(0);
    const writer = new RunOutputWriter(port);
    writer.write(6, encoder.encode('row'));
    writer.end();
    await expect(data.commitRun('run-1')).rejects.toThrow('Not enough temporary storage');
    expect(removals).toBeGreaterThan(0);
  });

  // Line WQA, D49b: a command whose failure could not be turned into an Error rejected, and so did the run's command chain:
  // every later command of the run rejected unrun, and its commit neither answered with the failure nor removed the blocks.
  const UNREADABLE = 'an error without a message';
  it.each([
    // String() of it throws.
    ['an object without a prototype', () => Object.create(null) as unknown, UNREADABLE],
    // `instanceof` of it throws.
    ['a revoked Proxy', () => revokedProxy(), UNREADABLE],
    // Its name is not read (a store-full reason is told by its name), but its string form is: the run keeps those words.
    [
      'an object whose name getter throws',
      () => ({
        get name(): string {
          throw new Error('no name');
        },
      }),
      '[object Object]',
    ],
    [
      'an Error whose message getter throws',
      () =>
        Object.defineProperty(new Error(), 'message', {
          get(): string {
            throw new Error('no message');
          },
        }),
      UNREADABLE,
    ],
  ])("answers every command of a tool run after one whose store failed with %s, with the run's failure", async (_, why, words) => {
    const store = new MemoryBlockStore();
    const create = store.create.bind(store);
    store.create = async (path) => {
      if (path.endsWith('/f0')) throw why();
      return create(path);
    };
    const removeAll = store.removeAll.bind(store);
    const removed: string[] = [];
    store.removeAll = async (prefix) => {
      removed.push(prefix);
      await removeAll(prefix);
    };
    const { data } = service({ store });
    await data.openToolRun('tool-1');
    const failure = { name: 'Error', message: words };
    expect(await data.toolOutput('tool-1', { id: 1, op: 'open', key: 'file:0', name: 'db.pin' })).toEqual({
      id: 1,
      ok: false,
      error: failure,
    });
    expect(await data.toolOutput('tool-1', { id: 2, op: 'stdout', bytes: encoder.encode('later') })).toEqual({
      id: 2,
      ok: false,
      error: failure,
    });
    expect(await data.toolOutput('tool-1', { id: 3, op: 'commit' })).toEqual({ id: 3, ok: false, error: failure });
    expect(removed).toContain('tools/token-1');
    expect(await data.toolOutput('tool-1', { id: 4, op: 'commit' })).toEqual({
      id: 4,
      ok: false,
      error: { name: 'Error', message: 'run tool-1 was discarded' },
    });
  });

  // WUX-3 W5: an output that blast_formatter made from a search run's archive is kept among the run's blocks, each making
  // in a folder of its own, and goes with the run.
  it("keeps a made output in a folder of its own among the search run's blocks, and deletes it with the run", async () => {
    const { data, store } = service();
    await expect(data.openToolRun('made-0', 'run-1')).rejects.toThrow('run run-1 has no stored results');
    const writer = new RunOutputWriter(await data.openRun('run-1', OUTPUT_FORMATS));
    writer.write(6, encoder.encode('row\n'));
    await expect(data.openToolRun('made-0', 'run-1')).rejects.toThrow('run run-1 has no stored results');
    writer.end();
    await data.commitRun('run-1');
    for (const [id, text] of [
      ['made-1', '<xml/>'],
      ['made-2', '{}'],
    ] as const) {
      await data.openToolRun(id, 'run-1');
      expect(await data.toolOutput(id, { id: 1, op: 'stdout', bytes: encoder.encode(text) })).toMatchObject({ ok: true });
      expect(await data.toolOutput(id, { id: 2, op: 'commit' })).toMatchObject({ ok: true });
    }
    expect(decoder.decode(await store.read('runs/token-1/made-token-2/stdout', 0, 6))).toBe('<xml/>');
    expect(decoder.decode(await store.read('runs/token-1/made-token-3/stdout', 0, 2))).toBe('{}');
    expect(decoder.decode(await data.readToolOutputRange('made-1', 'stdout', 0, 6))).toBe('<xml/>');
    // A run of Tools keeps its blocks in a folder of its own, which the search run's deletion does not reach.
    await data.openToolRun('tool-1');
    await data.toolOutput('tool-1', { id: 1, op: 'stdout', bytes: encoder.encode('out') });
    await data.toolOutput('tool-1', { id: 2, op: 'commit' });
    expect(await store.size('tools/token-4/stdout')).toBe(3);
    await data.deleteRun('run-1');
    await expect(data.readToolOutputRange('made-1', 'stdout', 0, 6)).rejects.toThrow('tool run made-1 has no committed output');
    await expect(store.size('runs/token-1/made-token-2/stdout')).rejects.toThrow('does not exist');
    expect(decoder.decode(await data.readToolOutputRange('tool-1', 'stdout', 0, 3))).toBe('out');
  });

  it('counts the HSP records as readHits reads them: blank lines and empty chunks are not records', async () => {
    const { data } = service();
    const port = await data.openRun('run-1', OUTPUT_FORMATS);
    // Raw messages, as an engine that does not filter empty chunks would send them.
    const chunks = [new Uint8Array(0), encoder.encode('{"index":0}\n\n{"inde'), encoder.encode('x":1}\n  \n{"index":2}')];
    for (const bytes of chunks) port.postMessage({ type: 'chunk', stream: 1, bytes }, []);
    port.postMessage({ type: 'end', chunks: chunks.length, bytes: chunks.reduce((sum, c) => sum + c.length, 0), discards: 0 }, []);
    expect((await data.commitRun('run-1')).hitCount).toBe(3);
    expect((await data.readHits('run-1')).map((hit) => hit.index)).toEqual([0, 1, 2]);
  });

  it('commits a run once when the commit is asked for twice', async () => {
    const { data } = service();
    const writer = new RunOutputWriter(await data.openRun('run-1', OUTPUT_FORMATS));
    writer.write(6, encoder.encode('row\n'));
    const [first, second] = [data.commitRun('run-1'), data.commitRun('run-1')];
    writer.end();
    expect(await first).toEqual(await second);
    expect(decoder.decode(await data.readOutput('run-1', 6))).toBe('row\n');
  });

  it('frees the bytes of a run that runs out of storage at once', async () => {
    const { data, store } = service();
    const port = await data.openRun('run-1', OUTPUT_FORMATS);
    store.setCapacity(8);
    const writer = new RunOutputWriter(port);
    writer.write(6, encoder.encode('1234'));
    writer.write(6, encoder.encode('56789'));
    writer.end();
    await expect(data.commitRun('run-1')).rejects.toThrow('Not enough temporary storage');
    expect(store.usage()).toBe(0);
  });

  // Line WQA, D49b: the same reason left `append` from its catch, so the run kept no failure and lost the chunk.
  it('keeps a store failure whose reason is a revoked Proxy as the run failure', async () => {
    const store = new MemoryBlockStore();
    const create = store.create.bind(store);
    store.create = async (path) => {
      const writer = await create(path);
      return {
        ...writer,
        append: () => {
          throw revokedProxy();
        },
      };
    };
    const { data } = service({ store });
    const writer = new RunOutputWriter(await data.openRun('run-1', OUTPUT_FORMATS));
    writer.write(6, encoder.encode('row'));
    writer.end();
    await expect(data.commitRun('run-1')).rejects.toThrow('an error without a message');
  });

  it('reports the memory budget of results kept in memory with its own message', async () => {
    const store = new MemoryBlockStore({ capacityBytes: 8, fullMessage: MEMORY_FULL_MESSAGE });
    const { data } = service({ store });
    const port = await data.openRun('run-1', OUTPUT_FORMATS);
    const writer = new RunOutputWriter(port);
    writer.write(0, encoder.encode('123456789'));
    writer.end();
    await expect(data.commitRun('run-1')).rejects.toMatchObject({ name: 'StorageFullError', message: MEMORY_FULL_MESSAGE });
  });
});

// WUX-3 design §5.2 and §7 (r3 M-r3-2, r4 M-r4-1, r5 M-r5-1, r6 M-r6-1; line WUX's W3-C1, 2026-12-09): where the
// storage runs out, the run's archive (stream 13) goes first, and the run keeps the outputs that dev keeps; with no
// archive bytes to give back, the run fails as on dev.
describe("DataService storage full: the run's archive goes first", () => {
  const CAPACITY = 100;
  const ARCHIVED: readonly StoredOutput[] = [...OUTPUT_FORMATS, ARCHIVE_STREAM];
  const fill = (length: number, seed: number) => Uint8Array.from({ length }, (_, index) => (seed * 31 + index) & 255);
  const row = encoder.encode('row\n');

  /**
   * A memory store that gives space back in the order that OPFS does in Chromium (line WUX's W3 notes, e2e-diag-4.log):
   * a block's `clear()` keeps its space from the other blocks until the block closes (`discard`, before it returns, or
   * `seal`).
   */
  function opfsOrderStore(): MemoryBlockStore {
    const store = new MemoryBlockStore({ capacityBytes: CAPACITY });
    const create = store.create.bind(store);
    let held = 0;
    store.create = async (path) => {
      const writer = await create(path);
      let kept = 0;
      const close = () => {
        held -= kept;
        kept = 0;
        store.setCapacity(CAPACITY - held);
      };
      return {
        ...writer,
        clear: () => {
          const before = store.usage();
          writer.clear();
          kept += before - store.usage();
          held += before - store.usage();
          store.setCapacity(CAPACITY - held);
        },
        seal: () => {
          const sealing = writer.seal();
          close();
          return sealing;
        },
        discard: () => {
          const discarding = writer.discard();
          close();
          return discarding;
        },
      };
    };
    return store;
  }

  const stores = [
    ['a memory store', () => new MemoryBlockStore({ capacityBytes: CAPACITY })],
    ["a store whose clear() gives other blocks no space (OPFS's order)", opfsOrderStore],
  ] as const;

  /** The chunks that the engine sends up to the archive's drop and one chunk after it; all fit without the archive. */
  type Chunk = readonly [stream: 0 | typeof ARCHIVE_STREAM, bytes: Uint8Array];
  const drops: ReadonlyArray<readonly [name: string, chunks: readonly Chunk[]]> = [
    ['the archive, then outfmt 0 beyond the storage, stored in the space that the archive held', [
      [ARCHIVE_STREAM, fill(60, 1)],
      [0, fill(30, 2)],
      [0, fill(30, 3)],
    ]],
    ['outfmt 0, then the archive beyond the storage, then outfmt 0 that fits only in the space that the archive held', [
      [0, fill(40, 4)],
      [ARCHIVE_STREAM, fill(50, 5)],
      [ARCHIVE_STREAM, fill(20, 6)],
      [0, fill(50, 7)],
    ]],
    ['an archive whose first chunk does not fit, then outfmt 0', [
      [0, fill(40, 8)],
      [ARCHIVE_STREAM, fill(70, 9)],
      [0, fill(50, 10)],
    ]],
  ];

  async function dropped(store: MemoryBlockStore, chunks: readonly Chunk[]) {
    const { data } = service({ store });
    const writer = new RunOutputWriter(await data.openRun('run-1', ARCHIVED));
    for (const [stream, bytes] of chunks) writer.write(stream, bytes);
    // A later chunk of the archive is stored nowhere and fails nothing.
    writer.write(ARCHIVE_STREAM, fill(10, 11));
    writer.write(6, row);
    const out0 = Buffer.concat(chunks.filter(([stream]) => stream === 0).map(([, bytes]) => bytes));
    return { data, writer, out0: new Uint8Array(out0) };
  }

  for (const [storeName, makeStore] of stores) {
    describe(storeName, () => {
      for (const [dropName, chunks] of drops) {
        it(`${dropName}: the run commits without its archive, with the outputs that dev stores`, async () => {
          const store = makeStore();
          const { data, writer, out0 } = await dropped(store, chunks);
          writer.end();
          const result = await data.commitRun('run-1');
          expect(result.byteLengths).toEqual({ 0: out0.length, 6: 4, 7: 0 });
          expect(result.failed).toEqual([]);
          expect(result.archiveLost).toEqual({ reason: 'storage-full' });
          expect(await data.readOutput('run-1', 0)).toEqual(out0);
          expect(await data.readOutput('run-1', 6)).toEqual(row);
          await expect(data.readOutput('run-1', ARCHIVE_STREAM)).rejects.toThrow('run run-1 does not write output 13');
          expect(store.usage()).toBe(out0.length + 4);
        });

        it(`${dropName}: the engine's later discard of the archive says where its error is, and fails nothing`, async () => {
          const store = makeStore();
          const { data, writer, out0 } = await dropped(store, chunks);
          writer.discard(ARCHIVE_STREAM, 'diagnostics');
          writer.end();
          const result = await data.commitRun('run-1');
          expect(result.byteLengths).toEqual({ 0: out0.length, 6: 4, 7: 0 });
          expect(result.failed).toEqual([]);
          expect(result.archiveLost).toEqual({ reason: 'failed', error: 'diagnostics' });
          expect(await data.readOutput('run-1', 0)).toEqual(out0);
        });

        it(`${dropName}: a run that the engine fails after the drop keeps the outputs that dev keeps`, async () => {
          const store = makeStore();
          const { data, writer, out0 } = await dropped(store, chunks);
          writer.discard(7, 'run');
          writer.discard(ARCHIVE_STREAM, 'run');
          writer.fail();
          const kept = await data.keepFailedRun('run-1');
          expect(kept?.result?.byteLengths).toEqual({ 0: out0.length, 6: 4, 7: 0 });
          expect(kept?.result?.failed).toEqual([{ output: 7, error: 'run' }]);
          expect(kept?.result?.archiveLost).toEqual({ reason: 'failed', error: 'run' });
          expect(await data.readOutput('run-1', 0)).toEqual(out0);
          expect(await data.readOutput('run-1', 6)).toEqual(row);
          await expect(data.readOutput('run-1', ARCHIVE_STREAM)).rejects.toThrow('run run-1 does not write output 13');
        });
      }

      it('an archive without bytes gives nothing back: the run fails as on dev', async () => {
        const store = makeStore();
        const { data } = service({ store });
        const writer = new RunOutputWriter(await data.openRun('run-1', ARCHIVED));
        writer.write(0, fill(60, 12));
        writer.write(0, fill(50, 13));
        writer.write(ARCHIVE_STREAM, fill(10, 14));
        writer.end();
        await expect(data.commitRun('run-1')).rejects.toThrow('Not enough temporary storage');
        expect(store.usage()).toBe(0);
      });

      it('after the drop, a chunk beyond the storage fails the run as on dev', async () => {
        const store = makeStore();
        const { data, writer } = await dropped(store, drops[0]![1]);
        writer.write(0, fill(50, 15));
        writer.end();
        await expect(data.commitRun('run-1')).rejects.toThrow('Not enough temporary storage');
        expect(store.usage()).toBe(0);
      });
    });
  }

  // PR-2 review round 1, A-L1: where the store could not undo the failed append (OPFS: the browser refused to truncate
  // the file back, and the block takes no more bytes), the second append after the archive's drop fails for the block,
  // not for the storage; the run fails as on dev, for the storage, and not with "block ... is not open".
  it('a block that its store could not undo fails the run for the storage, as on dev', async () => {
    const store = new MemoryBlockStore({ capacityBytes: CAPACITY });
    const create = store.create.bind(store);
    store.create = async (path) => {
      const writer = await create(path);
      let full = false;
      return {
        ...writer,
        append: (bytes: Uint8Array) => {
          if (full) throw new Error(`block ${path} is not open`);
          try {
            writer.append(bytes);
          } catch (error) {
            full = true;
            throw error;
          }
        },
      };
    };
    const { data, writer } = await dropped(store, drops[0]![1]);
    writer.end();
    const commit = data.commitRun('run-1');
    await expect(commit).rejects.toThrow('Not enough temporary storage');
    await expect(commit).rejects.toMatchObject({ name: 'StorageFullError' });
    expect(store.usage()).toBe(0);
  });
});

// WA2-SC-05: the browser removed the stored results of every run under a tab hidden for about half an hour, and
// the check after the tab came back said they were available. The check reads a byte of each run's HSP records.
describe('DataService checkStoredResults', () => {
  async function committed(data: DataService, runId: string, hits: string): Promise<void> {
    const writer = new RunOutputWriter(await data.openRun(runId, OUTPUT_FORMATS));
    writer.write(6, encoder.encode('row\n'));
    if (hits !== '') writer.write(1, encoder.encode(hits));
    writer.end();
    await data.commitRun(runId);
  }

  /** A memory store whose blocks under `runs/<token>/` fail to read as the browser fails for a removed or broken file. */
  function failingStore() {
    const store = new MemoryBlockStore();
    const read = store.read.bind(store);
    const reads: Array<{ path: string; length: number }> = [];
    const failures = new Map<string, () => Error>();
    store.read = async (path, offset, length) => {
      reads.push({ path, length });
      const failure = failures.get(path.split('/')[1]!);
      if (failure !== undefined) throw failure();
      return read(path, offset, length);
    };
    return { store, reads, failures };
  }

  it('finds the committed runs whose stored results the browser removed or could not read, in the order of the runs', async () => {
    const { store, reads, failures } = failingStore();
    const { data } = service({ store });
    await committed(data, 'run-1', '{"index":0}\n');
    await committed(data, 'run-2', ''); // no HSPs: an empty block, opened but not read
    await committed(data, 'run-3', '{"index":0}\n');
    await committed(data, 'run-4', '{"index":0}\n');
    await data.openRun('run-5', OUTPUT_FORMATS); // staged: nothing stored to check yet
    expect(await data.checkStoredResults()).toEqual({ removed: [], unreadable: [] });
    // One block of each committed run, the HSP records that opening the run reads, and at most its first byte.
    expect(reads).toEqual([
      { path: 'runs/token-1/hits', length: 1 },
      { path: 'runs/token-2/hits', length: 0 },
      { path: 'runs/token-3/hits', length: 1 },
      { path: 'runs/token-4/hits', length: 1 },
    ]);
    // Tokens are given in order: run-1 has token-1, run-2 token-2, ...
    failures.set('token-3', () => new DOMException('A requested file or directory could not be found', 'NotFoundError'));
    failures.set('token-1', () => new StorageRemovedError(RESULTS_REMOVED_MESSAGE));
    failures.set('token-4', () => new DOMException('fault', 'NotReadableError'));
    expect(await data.checkStoredResults()).toEqual({ removed: ['run-1', 'run-3'], unreadable: ['run-4'] });
  });

  it(`reads at most ${STORED_CHECK_READS} blocks at a time, however many runs there are`, async () => {
    const store = new MemoryBlockStore();
    const read = store.read.bind(store);
    let open = 0;
    let most = 0;
    store.read = async (path, offset, length) => {
      most = Math.max(most, ++open);
      await new Promise((resolve) => setTimeout(resolve, 1));
      open--;
      return read(path, offset, length);
    };
    const { data } = service({ store });
    for (let i = 1; i <= 100; i++) await committed(data, `run-${i}`, '{"index":0}\n');
    expect(await data.checkStoredResults()).toEqual({ removed: [], unreadable: [] });
    expect(most).toBe(STORED_CHECK_READS);
  });

  it('does not report a run deleted while it was checked', async () => {
    const { store, failures } = failingStore();
    const { data } = service({ store });
    await committed(data, 'run-1', '{"index":0}\n');
    await committed(data, 'run-2', '{"index":0}\n');
    failures.set('token-1', () => {
      void data.deleteRun('run-1');
      return new DOMException('gone', 'NotFoundError');
    });
    failures.set('token-2', () => new DOMException('gone', 'NotFoundError'));
    expect(await data.checkStoredResults()).toEqual({ removed: ['run-2'], unreadable: [] });
  });
});

describe('DataService sources named .gz, .bz2 or .zst (the inflation port)', () => {
  const MIB = 1024 * 1024;

  /**
   * An inflater that records its calls. Every name but those of `plain` is of `compression`; with
   * no compression, every name is plain.
   * Each pushed slice is "inflated" to itself and given to the sink in 1 MiB views of one buffer
   * that the next view overwrites, as the engine's memory is valid only during the call.
   */
  function scripted(options: { compression?: Compression; plainName?: string; fail?: 'push' | 'end'; plain?: string } = {}) {
    const calls: string[] = [];
    const inflater: FileInflater = {
      open: async (name, sink) => {
        calls.push(`open ${name}`);
        if (options.compression === undefined || name === options.plain) return undefined;
        const failing = (step: 'push' | 'end') => {
          if (options.fail === step) throw new Error(`the engine's sentence at ${step}`);
        };
        return {
          compression: options.compression,
          plainName: options.plainName ?? 'plain.fa',
          push: async (bytes) => {
            calls.push(`push ${bytes.length}`);
            failing('push');
            const buffer = new Uint8Array(MIB);
            for (let offset = 0; offset < bytes.length; offset += MIB) {
              const view = buffer.subarray(0, Math.min(MIB, bytes.length - offset));
              view.set(bytes.subarray(offset, offset + view.length));
              sink(view);
              buffer.fill(0);
            }
          },
          end: async () => {
            calls.push('end');
            failing('end');
          },
          cancel: async () => {
            calls.push('cancel');
          },
        };
      },
    };
    return { inflater, calls };
  }

  async function rejection(promise: Promise<unknown>): Promise<string> {
    try {
      await promise;
    } catch (error) {
      return (error as Error).message;
    }
    throw new Error('the promise resolved');
  }

  it('keeps a file whose name the engine reads as plain as it is', async () => {
    const { inflater, calls } = scripted();
    const { data } = service({ inflater });
    const file = new File([THREE], 'three.fa.gzip');
    expect(await data.addSource(file)).toEqual({ sourceId: 'token-1', name: 'three.fa.gzip', size: file.size });
    expect(calls).toEqual(['open three.fa.gzip']);
  });

  it('pushes the file in 64 KiB pieces and keeps every inflated byte, copied, under the plain name, with the name it came from', async () => {
    const { inflater, calls } = scripted({ compression: 'zstd', plainName: 'big.fa' });
    const { data } = service({ inflater });
    // 17 MiB and 5 bytes: three Blob parts; each byte tells its MiB.
    const text = new Uint8Array(17 * MIB + 5).map((_, i) => 0x41 + ((i / MIB) | 0));
    const source = await data.addSource(new File([text], 'big.fa.zst'));
    // The source says that it was decompressed (REV-NCBICMD1 N3): the page does not compare names to know it.
    expect(source).toEqual({ sourceId: 'token-1', name: 'big.fa', size: text.length, inflatedFrom: 'big.fa.zst' });
    expect(calls).toEqual(['open big.fa.zst', ...Array.from({ length: 17 * 16 }, () => 'push 65536'), 'push 5', 'end', 'cancel']);
    const kept = new Uint8Array(await data.previewSource(source.sourceId, text.length));
    expect(kept.length).toBe(text.length);
    expect(kept.every((byte, i) => byte === text[i])).toBe(true);
  });

  it("refuses a file with the engine's sentence, at a slice or at the end, and adds no source", async () => {
    for (const fail of ['push', 'end'] as const) {
      const { inflater, calls } = scripted({ compression: 'gzip', fail, plain: 'ok.fa' });
      const { data } = service({ inflater });
      expect(await rejection(data.addSource(new File([THREE], 'x.fa.gz')))).toBe(`the engine's sentence at ${fail}`);
      expect(calls).toEqual(fail === 'push' ? ['open x.fa.gz', `push ${THREE.length}`, 'cancel'] : ['open x.fa.gz', `push ${THREE.length}`, 'end', 'cancel']);
      // A refused file takes no token: the next source is the first.
      expect(await data.addSource(new File([THREE], 'ok.fa'))).toMatchObject({ sourceId: 'token-1', name: 'ok.fa' });
    }
  });

  it('ends an empty file without a slice: the engine gives its sentence at the end', async () => {
    const { inflater, calls } = scripted({ compression: 'zstd', fail: 'end' });
    const { data } = service({ inflater });
    expect(await rejection(data.addSource(new File([], 'e.fa.zst')))).toBe("the engine's sentence at end");
    expect(calls).toEqual(['open e.fa.zst', 'end', 'cancel']);
  });

  it('reads a file that the engine names bzip2 as it reads gzip and zstd', async () => {
    const { inflater, calls } = scripted({ compression: 'bzip2', plainName: 'x.fa' });
    const { data } = service({ inflater });
    expect(await data.addSource(new File([THREE], 'x.fa.Bz2'))).toEqual({ sourceId: 'token-1', name: 'x.fa', size: THREE.length, inflatedFrom: 'x.fa.Bz2' });
    expect(calls).toEqual(['open x.fa.Bz2', `push ${THREE.length}`, 'end', 'cancel']);
  });

  it('frees the inflation of a file that cannot be read', async () => {
    const { inflater, calls } = scripted({ compression: 'gzip' });
    const { data } = service({ inflater });
    const file = new File([THREE], 'gone.fa.gz');
    file.slice = () => ({ arrayBuffer: () => Promise.reject(new Error('the file is gone')) }) as unknown as Blob;
    expect(await rejection(data.addSource(file))).toBe('the file is gone');
    expect(calls).toEqual(['open gone.fa.gz', 'cancel']);
  });

  // WPUB-BIGFA (2026-12-21): the file was inflated to its end before the scan began, so the card of a large .gz showed no
  // share, and a file that no run can take was inflated whole.
  const LARGE = '>first\n' + 'ACGT'.repeat(700_000) + '\n>late one\nGGCCTTAA\n>last\nTT\n';

  it('scans a compressed file in the pass that inflates it, telling the share of its own bytes from the first range', async () => {
    const { inflater, calls } = scripted({ compression: 'gzip', plainName: 'x.fa' });
    let scans = 0;
    const scanner = new FakeScanner();
    const scan: RecordScanner = {
      scan: (reader, chunks) => {
        scans++;
        return scanner.scan(reader, chunks);
      },
    };
    const { data } = service({ inflater, scanner: scan });
    const shares: Array<readonly [number, number]> = [];
    const source = await data.addSource(new File([LARGE], 'x.fa.gz'), NUCLEOTIDE, (read, size) => shares.push([read, size]));
    expect(source).toEqual({ sourceId: 'token-1', name: 'x.fa', size: LARGE.length, inflatedFrom: 'x.fa.gz' });
    expect(shares).toEqual([
      [MIB, LARGE.length],
      [2 * MIB, LARGE.length],
      [LARGE.length, LARGE.length],
    ]);
    expect(scans).toBe(1);
    const inOnePass = await data.indexSource(source.sourceId, NUCLEOTIDE);
    expect(scans).toBe(1);
    expect(rows(inOnePass.records).map((record) => record.id)).toEqual(['first', 'late', 'last']);
    // The same table as a scan of the inflated file, which every later index of the source makes; the file is not inflated again.
    const again = await data.indexSource(source.sourceId, NUCLEOTIDE);
    expect(scans).toBe(2);
    expect(rows(again.records)).toEqual(rows(inOnePass.records));
    expect(calls.filter((call) => call.startsWith('open'))).toEqual(['open x.fa.gz']);
    // The inflated bytes stay readable by their place: the letters of a late record.
    const late = tableRecord(inOnePass.records, 1);
    const { bytes } = await data.buildRunInput([(await data.reviseDataset(inOnePass.revisionId, [0, 2])).revisionId]);
    expect(decoder.decode(bytes)).toBe(LARGE.slice(late.header_offset, late.end_offset));
    expect(decoder.decode(bytes)).toBe('>late one\nGGCCTTAA\n');
  });

  it('scans the inflated file again for another reader than that of the pass', async () => {
    const { inflater } = scripted({ compression: 'gzip' });
    const { data } = service({ inflater });
    const source = await data.addSource(new File([THREE], 'x.fa.gz'), PROTEIN);
    expect((await data.indexSource(source.sourceId, NUCLEOTIDE)).parser).toBe(1);
    expect((await data.indexSource(source.sourceId, PROTEIN)).records.count).toBe(3);
  });

  it("keeps a source whose scan failed, with the scan's error for its index, unless the file itself is damaged", async () => {
    const failing: RecordScanner = {
      scan: async (_reader, chunks) => {
        for await (const chunk of chunks) if (chunk.length > 0) throw new Error('the reader refuses it');
        throw new Error('no bytes came');
      },
    };
    const { inflater, calls } = scripted({ compression: 'gzip' });
    const { data } = service({ inflater, scanner: failing });
    const source = await data.addSource(new File([LARGE], 'x.fa.gz'), NUCLEOTIDE);
    expect(source.size).toBe(LARGE.length);
    expect(calls.slice(-2)).toEqual(['end', 'cancel']);
    expect(await rejection(data.indexSource(source.sourceId, NUCLEOTIDE))).toBe('the reader refuses it');
    const damaged = service({ inflater: scripted({ compression: 'gzip', fail: 'end' }).inflater, scanner: failing });
    expect(await rejection(damaged.data.addSource(new File([LARGE], 'x.fa.gz'), NUCLEOTIDE))).toBe("the engine's sentence at end");
  });

  it('stops reading, compressed or plain, once its signal is given, and keeps no source', async () => {
    const { inflater, calls } = scripted({ compression: 'gzip', plain: 'x.fa' });
    const { data } = service({ inflater, readChunkBytes: MIB });
    const stop = new AbortController();
    await expect(data.addSource(new File([LARGE], 'x.fa.gz'), NUCLEOTIDE, () => stop.abort(), stop.signal)).rejects.toMatchObject({ name: 'AbortError' });
    // One of the file's three ranges was read.
    expect(calls).toEqual(['open x.fa.gz', ...Array.from({ length: 16 }, () => 'push 65536'), 'cancel']);
    const source = await data.addSource(new File([LARGE], 'x.fa'));
    expect(source.sourceId).toBe('token-1');
    const read: number[] = [];
    const stopPlain = new AbortController();
    const onRead = (bytes: number) => {
      read.push(bytes);
      stopPlain.abort();
    };
    await expect(data.indexSource(source.sourceId, NUCLEOTIDE, onRead, stopPlain.signal)).rejects.toMatchObject({ name: 'AbortError' });
    expect(read).toEqual([MIB]);
  });

  it.each([
    ['a source', 'x.fa', (data: DataService, file: File, signal: AbortSignal) => data.addSource(file).then(({ sourceId }) => data.indexSource(sourceId, NUCLEOTIDE, undefined, signal))],
    ['a compressed source', 'x.fa.gz', (data: DataService, file: File, signal: AbortSignal) => data.addSource(file, NUCLEOTIDE, undefined, signal)],
    ['the first lines of a compressed file', 'x.fa.gz', (data: DataService, file: File, signal: AbortSignal) => data.previewFile(file, 100, signal)],
    ["a tool's compressed file", 'x.fa.gz', (data: DataService, file: File, signal: AbortSignal) => data.inflateToSessionFile(file, signal)],
  ] as const)('gives back the place of the reading of %s whose disk does not answer once its signal is given', async (_name, name, read) => {
    const { inflater, calls } = scripted({ compression: 'gzip', plain: 'x.fa' });
    let scans = 0;
    const scanner: RecordScanner = {
      scan: async (_reader, chunks) => {
        scans++;
        try {
          for await (const chunk of chunks) void chunk;
        } finally {
          scans--;
        }
        return { records: recordColumns([]) };
      },
    };
    const { data } = service({ inflater, scanner });
    const file = new DiskFile('>x\nACGT\n', name);
    file.dead = true;
    const stop = new AbortController();
    const reading = read(data, file, stop.signal);
    await settle();
    stop.abort(new Error('removed'));
    await expect(reading).rejects.toThrow('removed');
    expect(scans).toBe(0);
    if (name.endsWith('.gz')) expect(calls).toEqual(['open x.fa.gz', 'cancel']);
  });

  it('gives back the turn of the check of a large input whose disk does not answer once a source of it is dropped', async () => {
    const { data } = service({ checkPieceBytes: 4 });
    const source = async (file: File) => {
      const { sourceId } = await data.addSource(file);
      return { sourceId, revisionId: (await data.indexSource(sourceId, NUCLEOTIDE)).revisionId };
    };
    const files = [new DiskFile('>a\nACGT', 'a.fa'), new DiskFile('>b\nACGT\n', 'b.fa'), new DiskFile('>c\nACGT\n', 'c.fa')];
    const [a, b, c] = [await source(files[0]!), await source(files[1]!), await source(files[2]!)];
    files[0]!.dead = true;
    // The first waits for the end of the line of a.fa, before the engine has anything to check.
    const joined = data.checkInput(NUCLEOTIDE, [a!.revisionId, b!.revisionId]);
    const next = data.checkInput(NUCLEOTIDE, [c!.revisionId]);
    await settle();
    await data.dropSource(a!.sourceId);
    await expect(joined).rejects.toThrow();
    await expect(next).resolves.toMatchObject({ ok: true });
  });

  it('gives that turn back too where the disk stops after the engine has ended, before the rest of the file is read', async () => {
    let checked!: () => void;
    const engine = new Promise<void>((resolve) => (checked = resolve));
    // As an engine that ends at an error before the end of the input.
    const checker: InputChecker = { check: async () => (await engine, { ok: true, records: recordColumns([]) }) };
    const { data } = service({ checkPieceBytes: 4, checker });
    const files = [new DiskFile('>a\nACGT\n', 'a.fa'), new DiskFile('>b\nACGT\n', 'b.fa')];
    const added = await Promise.all(files.map((file) => data.addSource(file)));
    const [a, b] = await Promise.all(added.map(({ sourceId }) => data.indexSource(sourceId, NUCLEOTIDE)));
    files[0]!.dead = true;
    const first = data.checkInput(NUCLEOTIDE, [a!.revisionId]);
    const next = data.checkInput(NUCLEOTIDE, [b!.revisionId]);
    checked();
    await settle();
    await data.dropSource(added[0]!.sourceId);
    await expect(first).rejects.toThrow();
    await expect(next).resolves.toMatchObject({ ok: true });
  });

  it('goes on with the check of an input when a source after the one that the reader ends it in is dropped', async () => {
    let checked!: () => void;
    const engine = new Promise<void>((resolve) => (checked = resolve));
    const checker: InputChecker = { check: async () => (await engine, { ok: true, records: recordColumns([]) }) };
    const { data } = service({ checker });
    const added = await Promise.all(['>a\nACGT\n>c\n$$$$\n', '>b\nACGT\n'].map((text) => data.addSource(new File([text], 'x.fa'))));
    const [ends, after] = await Promise.all(added.map(({ sourceId }) => data.indexSource(sourceId, NUCLEOTIDE)));
    expect(ends!.readerError).toBeDefined();
    const check = data.checkInput(NUCLEOTIDE, [ends!.revisionId, after!.revisionId]);
    await settle();
    await data.dropSource(added[1]!.sourceId);
    checked();
    await expect(check).resolves.toMatchObject({ ok: true });
  });

  it('opens no scan for a compressed source that was stopped while it waited for its turn to be inflated', async () => {
    const { inflater, calls } = scripted({ compression: 'gzip' });
    const stop = new AbortController();
    const waited: FileInflater = {
      open: async (name, sink) => {
        const inflation = await inflater.open(name, sink);
        stop.abort();
        return inflation;
      },
    };
    let scans = 0;
    const { data } = service({ inflater: waited, scanner: { scan: async () => (scans++, { records: recordColumns([]) }) } });
    await expect(data.addSource(new File([LARGE], 'x.fa.gz'), NUCLEOTIDE, undefined, stop.signal)).rejects.toMatchObject({ name: 'AbortError' });
    expect(scans).toBe(0);
    expect(calls).toEqual(['open x.fa.gz', 'cancel']);
  });

  it('stops a read, compressed or plain, that waits for its turn to be scanned: a compressed one lets its inflation go at once', async () => {
    // The scanner's places are all taken (MAX_SCANS long reads, ReactorScanner): a scan waits until its signal is given.
    const signals: Array<AbortSignal | undefined> = [];
    let asked = (): void => undefined;
    const waiting: RecordScanner = {
      scan: (_reader, _chunks, signal) =>
        new Promise((_resolve, reject) => {
          signals.push(signal);
          signal?.addEventListener('abort', () => reject(signal.reason));
          asked();
        }),
    };
    const { inflater, calls } = scripted({ compression: 'gzip', plain: 'x.fa' });
    const { data } = service({ inflater, scanner: waiting });
    const stop = new AbortController();
    let turn = new Promise<void>((resolve) => (asked = resolve));
    const added = data.addSource(new File([LARGE], 'x.fa.gz'), NUCLEOTIDE, undefined, stop.signal);
    await turn;
    stop.abort();
    await expect(added).rejects.toMatchObject({ name: 'AbortError' });
    // Nothing of it was inflated, and the inflation (in the Data worker, with its place among MAX_INFLATIONS) is let go.
    expect(calls).toEqual(['open x.fa.gz', 'cancel']);
    const source = await data.addSource(new File([LARGE], 'x.fa'));
    const stopPlain = new AbortController();
    turn = new Promise<void>((resolve) => (asked = resolve));
    const indexed = data.indexSource(source.sourceId, NUCLEOTIDE, undefined, stopPlain.signal);
    await turn;
    stopPlain.abort();
    await expect(indexed).rejects.toMatchObject({ name: 'AbortError' });
    expect(signals).toEqual([stop.signal, stopPlain.signal]);
  });

  it("stops inflating a tool's file once its signal is given, before its first range too, and leaves nothing of it", async () => {
    const { inflater, calls } = scripted({ compression: 'gzip' });
    const stop = new AbortController();
    const stopping: FileInflater = {
      open: async (name, sink) => {
        const inflation = (await inflater.open(name, sink))!;
        return { ...inflation, push: async (bytes) => (stop.abort(), inflation.push(bytes)) };
      },
    };
    const { data, store } = service({ inflater: stopping });
    for (const read of [['push 1048576'], []]) {
      calls.length = 0;
      await expect(data.inflateToSessionFile(new File([LARGE], 'x.fa.gz'), stop.signal)).rejects.toMatchObject({ name: 'AbortError' });
      expect(calls).toEqual(['open x.fa.gz', ...read, 'cancel']);
      expect(store.usage()).toBe(0);
    }
  });

  it('takes no more FASTA text than one input may hold: a plain file by its size, a compressed one by what comes out of it', async () => {
    const TOO_LARGE = 'This input holds more than 2.1\u00A0GB of text, the most that the browser can search as FASTA.';
    const limited = (options: Parameters<typeof scripted>[0], maxInputBytes: number) => {
      const { inflater, calls } = scripted(options);
      return { calls, data: service({ inflater, maxInputBytes }).data };
    };
    // At the limit, both are read.
    expect(await limited({}, THREE.length).data.addSource(new File([THREE], 'x.fa'))).toMatchObject({ size: THREE.length });
    expect(await limited({ compression: 'gzip' }, THREE.length).data.addSource(new File([THREE], 'x.fa.gz'))).toMatchObject({ size: THREE.length });
    // One byte over it, a plain file is refused without a read.
    const plain = new File([THREE], 'x.fa');
    plain.slice = () => {
      throw new Error('the file was read');
    };
    await expect(limited({}, THREE.length - 1).data.addSource(plain, NUCLEOTIDE)).rejects.toMatchObject({ name: 'InputTooLargeError', message: TOO_LARGE });
    await expect(limited({ compression: 'gzip' }, THREE.length - 1).data.addSource(new File([THREE], 'x.fa.gz'))).rejects.toMatchObject({
      name: 'InputTooLargeError',
      message: TOO_LARGE,
    });
    // A larger one is stopped at the piece that passes the limit.
    const { data, calls } = limited({ compression: 'gzip' }, 100_000);
    await expect(data.addSource(new File([LARGE], 'x.fa.gz'), NUCLEOTIDE)).rejects.toMatchObject({ name: 'InputTooLargeError' });
    expect(calls).toEqual(['open x.fa.gz', 'push 65536', 'push 65536', 'cancel']);
  });

  it('says that an input needs more memory than there is when its scan or its check runs out of it, and passes any other failure on', async () => {
    const MEMORY = { name: 'InputMemoryError', message: 'This input needs more memory than the browser can give.' };
    const full = new EngineStoppedError('The engine stopped (it ran out of memory): …', { outOfMemory: true });
    const trapped = new EngineStoppedError('The engine stopped: unreachable');
    // An instance that could not be opened is LOSAT's failure (openInstance), and a RangeError of the engine's side is not the page's.
    const unopened = new UnavailableError('LOSAT could not start its engine (WebAssembly.instantiate(): Out of memory)');
    for (const [error, said] of [
      [full, MEMORY],
      [new EngineAllocationError("the browser could not hold the engine's answer of 9 bytes"), MEMORY],
      [trapped, { name: 'EngineStoppedError', message: trapped.message }],
      [unopened, { name: 'UnavailableError', message: unopened.message }],
      [new RangeError('Out of memory'), { name: 'RangeError' }],
    ] as const) {
      const scanner: RecordScanner = { scan: () => Promise.reject(error) };
      const { inflater } = scripted({ compression: 'gzip', plain: 'x.fa' });
      for (const name of ['x.fa', 'x.fa.gz']) {
        const { data } = service({ inflater, scanner });
        const source = await data.addSource(new File([THREE], name), NUCLEOTIDE);
        await expect(data.indexSource(source.sourceId, NUCLEOTIDE)).rejects.toMatchObject(said);
      }
      const { data } = service({ checker: { check: () => Promise.reject(error) } });
      const source = await data.addSource(new File([THREE], 'x.fa'));
      const { revisionId } = await data.indexSource(source.sourceId, NUCLEOTIDE);
      await expect(data.checkInput(NUCLEOTIDE, [revisionId])).rejects.toMatchObject(said);
    }
    // The page has no memory for the bytes of the input, read whole or in parts (`held` false): also where it read them before,
    // which says nothing of the file (no ChangedFileError).
    class Unheld extends File {
      held = false;
      override arrayBuffer(): Promise<ArrayBuffer> {
        return this.held ? super.arrayBuffer() : Promise.reject(new RangeError('Array buffer allocation failed'));
      }
      override slice(...range: Parameters<File['slice']>): Blob {
        const part = super.slice(...range);
        return this.held ? part : failRead(part, new RangeError('Array buffer allocation failed'));
      }
    }
    const { data } = service({ scanner: { scan: async () => ({ records: recordColumns([]) }) } });
    const source = await data.addSource(new Unheld([THREE], 'x.fa'));
    const { revisionId } = await data.indexSource(source.sourceId, NUCLEOTIDE);
    await expect(data.checkInput(NUCLEOTIDE, [revisionId])).rejects.toMatchObject(MEMORY);
    const reading = service();
    const read = await reading.data.addSource(new Unheld([THREE], 'x.fa'));
    await expect(reading.data.indexSource(read.sourceId, NUCLEOTIDE)).rejects.toMatchObject(MEMORY);
    const once = new Unheld([THREE], 'x.fa');
    once.held = true;
    const again = await reading.data.addSource(once);
    const indexed = await reading.data.indexSource(again.sourceId, NUCLEOTIDE);
    once.held = false;
    await expect(reading.data.checkInput(NUCLEOTIDE, [indexed.revisionId])).rejects.toMatchObject(MEMORY);
  });

  // What a browser throws where it has no memory for a buffer: a RangeError, or in Firefox the string "out of memory".
  describe.each([
    ['a RangeError', new RangeError('Array buffer allocation failed')],
    ["Firefox's string", 'out of memory'],
  ])('without the memory for an input (%s)', (_, refusal) => {
    const MEMORY = { name: 'InputMemoryError', message: 'This input needs more memory than the browser can give.', cause: refusal };
    const refuse = (): never => {
      throw refusal;
    };
    afterEach(() => {
      vi.restoreAllMocks();
      vi.unstubAllGlobals();
    });

    /** Refuses every new array of `type` with this many elements. */
    function refuseNew(type: 'Uint8Array' | 'Float64Array', length: number): void {
      const Real = globalThis[type] as typeof Uint8Array;
      vi.stubGlobal(
        type,
        class extends Real {
          constructor(...given: unknown[]) {
            if (given[0] === length) refuse();
            super(...(given as [number]));
          }
        },
      );
    }

    /** Two sources, of three records and of one, 33 and 6 bytes, and their revisions, each read by the fake scanner. */
    async function indexed(File_ = File, deps: Partial<DataServiceDeps> = {}) {
      const { data } = service(deps);
      const ids: string[] = [];
      for (const text of [THREE, '>d\nTT\n']) {
        const { sourceId } = await data.addSource(new File_([text], 'x.fa'));
        ids.push((await data.indexSource(sourceId, NUCLEOTIDE)).revisionId);
      }
      return { data, ids };
    }

    it.each<[string, () => void]>([
      ['the kinds', () => refuseNew('Uint8Array', 3)],
      ["the bytes of the IDs in the page's copy", () => vi.spyOn(Uint8Array.prototype, 'slice').mockImplementation(refuse)],
      ["a column of numbers in the page's copy", () => vi.spyOn(Float64Array.prototype, 'slice').mockImplementation(refuse)],
    ])('says so for a record table without %s, and keeps no revision of it', async (_what, run) => {
      const scanner: RecordScanner = {
        scan: async (reader, chunks) => {
          const answer = await new FakeScanner().scan(reader, chunks);
          run();
          return answer;
        },
      };
      const { data } = service({ scanner });
      const { sourceId } = await data.addSource(new File([THREE], 'x.fa'));
      await expect(data.indexSource(sourceId, NUCLEOTIDE)).rejects.toMatchObject(MEMORY);
      expect((data as unknown as { revisions: Map<string, DatasetRevision> }).revisions.size).toBe(0);
    });

    it.each<[string, () => void]>([
      ['its joined bytes', () => refuseNew('Uint8Array', THREE.length + 1 + '>d\nTT\n'.length)],
      ['the bytes of its IDs', () => refuseNew('Uint8Array', 'a\nb\nc\nd\n'.length)],
      ['the ends of its IDs', () => refuseNew('Float64Array', 4)],
    ])('says so for a run input without %s', async (_, run) => {
      const records = recordKeys(['a', 'b', 'c', 'd'].map((id) => ({ id, length: 1 })));
      const checker: DataServiceDeps['checker'] = {
        check: async (_reader, input) => {
          if (input instanceof Uint8Array) throw new Error('the check was given the input whole');
          for (let at = 0; at < input.size; at++) input.read(at, new Uint8Array(1));
          return { ok: true, records };
        },
      };
      const { data, ids } = await indexed(File, { checker, checkPieceBytes: 15 });
      run();
      await expect(data.buildRunInput(ids)).rejects.toMatchObject(MEMORY);
      // A check reads its input in pieces: it neither joins the bytes nor makes the IDs and lengths of the records.
      await expect(data.checkInput(NUCLEOTIDE, ids)).resolves.toMatchObject({ ok: true, records: 4 });
    });

    it('says so for a run input and for a check without the list of the ranges to read', async () => {
      const { data, ids } = await indexed();
      const { revisionId } = await data.reviseDataset(ids[0]!, [1]);
      const push = Array.prototype.push;
      vi.spyOn(Array.prototype, 'push').mockImplementation(function (this: unknown[], ...items: unknown[]) {
        const [range] = items;
        // The range of record c, after the one left out.
        if (Array.isArray(range) && range.length === 2 && range[0] === 21 && range[1] === 33) refuse();
        return push.apply(this, items);
      });
      await expect(data.checkInput(NUCLEOTIDE, [revisionId])).rejects.toMatchObject(MEMORY);
      await expect(data.buildRunInput([revisionId])).rejects.toMatchObject(MEMORY);
    });

    it("says so for the bytes of a file's range, and for the digest's copy of a run input", async () => {
      class Unheld extends File {
        held = true;
        override arrayBuffer(): Promise<ArrayBuffer> {
          return this.held ? super.arrayBuffer() : Promise.reject(refusal);
        }
        override slice(...range: Parameters<File['slice']>): Blob {
          const part = super.slice(...range);
          return this.held ? part : failRead(part, refusal);
        }
      }
      const { data } = service();
      const file = new Unheld([THREE], 'x.fa');
      const { sourceId } = await data.addSource(file);
      const { revisionId } = await data.indexSource(sourceId, NUCLEOTIDE);
      file.held = false;
      await expect(data.buildRunInput([revisionId])).rejects.toMatchObject(MEMORY);
      await expect(data.checkInput(NUCLEOTIDE, [revisionId])).rejects.toMatchObject(MEMORY);
      await expect(data.previewSource(sourceId, 9)).rejects.toMatchObject(MEMORY);
      await expect(data.previewFile(file, 9)).rejects.toMatchObject(MEMORY);
      const compressed = new Unheld([gzipSync(THREE)], 'x.fa.gz');
      compressed.held = false;
      await expect(data.addSource(compressed)).rejects.toMatchObject(MEMORY);

      let refused = false;
      const digesting = await indexed(File, { digest: (bytes) => (refused ? Promise.reject(refusal) : sha256Hex(bytes)) });
      refused = true;
      await expect(digesting.data.buildRunInput(digesting.ids)).rejects.toMatchObject(MEMORY);
    });

    it('says so for the records that a revision leaves out, and names an index of no record as what it is', async () => {
      const { data, ids } = await indexed();
      const failure = (call: Promise<unknown>) => call.then(() => 'revised', (error: unknown) => error);
      vi.stubGlobal(
        'Set',
        class {
          constructor() {
            refuse();
          }
        },
      );
      const failed = [await failure(data.reviseDataset(ids[0]!, [0])), await failure(data.reviseDataset(ids[0]!, [3]))];
      // The test runner makes Sets as well.
      vi.unstubAllGlobals();
      expect(failed[0]).toMatchObject(MEMORY);
      const noRecord = { name: 'RangeError', message: 'record index 3 is not in the record table (3 records)' };
      expect(failed[1]).toMatchObject(noRecord);
      expect(await failure(data.reviseDataset(ids[0]!, [3]))).toMatchObject(noRecord);
      expect((data as unknown as { revisions: Map<string, DatasetRevision> }).revisions.size).toBe(2);
    });

    // The engine gives the inflated bytes within its call, which an error of the page would stop.
    it.each<[string, readonly string[]]>([
      ['the first', ['>a\nACGT\n']],
      ['the last, which comes at the end of the file', ['>c\nTTT\n']],
      ['only one in the middle', ['>b\nGG\n']],
    ])('says so for a compressed file of which it cannot keep %s part, with or without a scan, and throws nothing into the engine', async (_what, refused) => {
      const real = Uint8Array.prototype.slice;
      vi.spyOn(Uint8Array.prototype, 'slice').mockImplementation(function (this: Uint8Array<ArrayBuffer>, ...range) {
        return refused.includes(decoder.decode(this)) ? refuse() : real.apply(this, range);
      });
      const intoEngine: unknown[] = [];
      const inflater: FileInflater = {
        open: async (_name, sink) => {
          const give = (text: string) => {
            try {
              sink(encoder.encode(text));
            } catch (error) {
              intoEngine.push(error);
            }
          };
          return {
            compression: 'gzip',
            plainName: 'x.fa',
            push: async () => {
              give('>a\nACGT\n');
              give('>b\nGG\n');
            },
            end: async () => give('>c\nTTT\n'),
            cancel: async () => undefined,
          };
        },
      };
      for (const reader of [undefined, NUCLEOTIDE]) {
        const { data } = service({ inflater });
        await expect(data.addSource(new File(['z'], 'x.fa.gz'), reader)).rejects.toMatchObject(MEMORY);
        expect((data as unknown as { sources: Map<string, File> }).sources.size).toBe(0);
      }
      expect(intoEngine).toEqual([]);
    });

    it('says so for a compressed file whose inflated parts it cannot join', async () => {
      const { data } = service();
      const file = new File([gzipSync(THREE)], 'x.fa.gz');
      for (const type of ['Blob', 'File'] as const) {
        const Real = globalThis[type];
        // `instanceof` stays that of the real one.
        vi.stubGlobal(type, new Proxy(Real, { construct: refuse }));
        await expect(data.addSource(file)).rejects.toMatchObject(MEMORY);
        vi.unstubAllGlobals();
      }
      expect(await data.addSource(file)).toMatchObject({ name: 'x.fa', size: THREE.length });
    });
  });

  it('says that a compressed file needs more memory than there is when the engine runs out of it as it inflates', async () => {
    const full = new EngineStoppedError('The engine stopped (it ran out of memory): …', { outOfMemory: true });
    const inflater: FileInflater = {
      open: async () => ({ compression: 'gzip', plainName: 'x.fa', push: () => Promise.reject(full), end: async () => undefined, cancel: async () => undefined }),
    };
    await expect(service({ inflater }).data.addSource(new File(['z'], 'x.fa.gz'))).rejects.toMatchObject({ name: 'InputMemoryError', cause: full });
  });

  it('gives the first bytes of a file that is no source, reading no more of a compressed one than they need', async () => {
    const { inflater, calls } = scripted({ compression: 'gzip', plain: 'x.fa' });
    const { data } = service({ inflater });
    expect(await data.previewFile(new File([LARGE], 'x.fa.gz'), 9)).toEqual(encoder.encode(LARGE.slice(0, 9)));
    expect(calls).toEqual(['open x.fa.gz', 'push 65536', 'cancel']);
    expect(await data.previewFile(new File([THREE], 'x.fa'), 9)).toEqual(encoder.encode(THREE.slice(0, 9)));
    // A file shorter than asked for, plain or compressed, gives what it holds.
    expect(await data.previewFile(new File([THREE], 'x.fa'), 1000)).toEqual(encoder.encode(THREE));
    expect(await service().data.previewFile(new File([gzipSync(THREE)], 'x.fa.gz'), 1000)).toEqual(encoder.encode(THREE));
  });

  it('sums the inputs that a run joins, with the line ends between them, before it reads them', async () => {
    const joined = async (maxInputBytes: number) => {
      const { data } = service({ maxInputBytes });
      const ids: string[] = [];
      for (const text of ['>a\nACGT', '>b\nGG\n']) {
        const { sourceId } = await data.addSource(new File([text], 'x.fa'));
        ids.push((await data.indexSource(sourceId, NUCLEOTIDE)).revisionId);
      }
      return { data, ids };
    };
    // 7 and 6 bytes, and the line end that joins them.
    const fits = await joined(14);
    expect((await fits.data.buildRunInput(fits.ids)).bytes).toHaveLength(14);
    for (const limit of [13, 12]) {
      const { data, ids } = await joined(limit);
      const reads: number[] = [];
      // A source's file is read whole (`arrayBuffer`) or in parts (`slice`), by its SourceFile.
      for (const { file } of (data as unknown as { sources: Map<string, { readonly file: File }> }).sources.values()) {
        const slice = file.slice.bind(file);
        const arrayBuffer = file.arrayBuffer.bind(file);
        file.slice = (...range) => {
          reads.push(limit);
          return slice(...range);
        };
        file.arrayBuffer = () => {
          reads.push(limit);
          return arrayBuffer();
        };
      }
      await expect(data.buildRunInput(ids)).rejects.toMatchObject({ name: 'InputTooLargeError', message: expect.stringContaining('These inputs together hold more than') });
      await expect(data.checkInput(NUCLEOTIDE, ids)).rejects.toMatchObject({ name: 'InputTooLargeError' });
      if (limit === 12) expect(reads).toEqual([]);
      // What is left out does not count.
      const less = (await data.reviseDataset(ids[0]!, [0])).revisionId;
      expect(decoder.decode((await data.buildRunInput([less, ids[1]!])).bytes)).toBe('>b\nGG\n');
    }
  });
});

// Line WPUB-BIGFA (F2a, 2026-12-22): the check was given the run input read whole into one buffer of the Data worker, which
// stayed beside the engine's copy of it until the next garbage collection.
describe('DataService checkInput: the run input read from its sources, a window at a time', () => {
  const SUBJECT: FastaReader = { program: 'blastn', role: 'subject', dataLoaders: true, parseDeflines: false };
  const PIECE = 4;
  const GONE = 'The requested file could not be read, typically due to permission problems that have occurred after a reference to a file was acquired.';
  const blobSlice = Blob.prototype.slice;
  const blobArrayBuffer = Blob.prototype.arrayBuffer;

  afterEach(() => vi.restoreAllMocks());

  /** The bytes of the first `windows` windows of an input, all of them by default, read as ReadAhead reads them for a check in a worker. */
  async function readAhead(source: BlobSource, windows = Infinity): Promise<Uint8Array> {
    const { ranges } = source;
    const parts: Uint8Array[] = [];
    while (source.unread < Math.min(ranges.size, windows * ranges.windowBytes)) {
      try {
        parts.push(await ranges.readAt(source.unread, ranges.windowBytes - (source.unread % ranges.windowBytes)).load());
      } catch (error) {
        source.failed = true;
        throw error;
      }
      source.unread += parts.at(-1)!.length;
    }
    return new Uint8Array(Buffer.concat(parts));
  }

  /** A checker whose engine reads the input twice in reads of 3 bytes, and the Blobs itself: where threads share no memory. */
  const READS_ITSELF: DataServiceDeps['checker'] = {
    check: async (_, input) => {
      const bytes = readInput(input, 3);
      expect(readInput(input, 3)).toEqual(bytes);
      return { ok: true, records: recordKeys([]) };
    },
  };

  /**
   * A service whose check has its input read ahead a window at a time, as WorkerInputChecker, and keeps it, with the reads of the
   * sources (Blob slices, and Files read whole: SourceFile) made before the check and in it; `reads` are those since it was last
   * emptied.
   */
  function checking(overrides: Partial<DataServiceDeps> = {}, sizes: Partial<DataServiceDeps> = { checkPieceBytes: PIECE, readChunkBytes: PIECE }) {
    type Read = readonly [Blob, number, number];
    const given: Array<{ readonly reader: FastaReader; readonly bytes: Uint8Array; readonly before: readonly Read[]; readonly made: readonly Read[] }> = [];
    const reads: Read[] = [];
    vi.spyOn(Blob.prototype, 'slice').mockImplementation(function (this: Blob, start?: number, end?: number, type?: string) {
      reads.push([this, start ?? 0, end ?? this.size]);
      return blobSlice.call(this, start, end, type);
    });
    vi.spyOn(File.prototype, 'arrayBuffer').mockImplementation(function (this: File) {
      reads.push([this, 0, this.size]);
      return blobArrayBuffer.call(this);
    });
    /** Whether a source is being added: the check that begins with its scan then waits until it is ended. */
    let adding = false;
    const checker: DataServiceDeps['checker'] = overrides.checker ?? {
      check: async (reader, input) => {
        const before = [...reads];
        const bytes = await readAhead(input);
        given.push({ reader, bytes, before, made: reads.slice(before.length) });
        return { ok: true, records: recordKeys([]) };
      },
    };
    const { data } = service({
      ...sizes,
      ...overrides,
      checker: { check: (reader, input, stop) => (adding ? untilAborted(new Promise(() => undefined), stop) : checker.check(reader, input, stop)) },
    });
    /** Adds a source without the check that began with its scan, which a run's input ends: the tests here are of a check that begins when it is asked for. */
    const addFile = async (file: File, excluded: readonly number[] = []) => {
      const { sourceId } = await data.addSource(file);
      adding = true;
      const revision = await data.indexSource(sourceId, NUCLEOTIDE);
      await data.buildRunInput([revision.revisionId]);
      adding = false;
      return excluded.length === 0 ? revision : { ...revision, ...(await data.reviseDataset(revision.revisionId, excluded)) };
    };
    const add = (parts: BlobPart[], name = 'x.fa', excluded: readonly number[] = []) => addFile(new File(parts, name), excluded);
    /**
     * Checks the revisions, and tells that the engine was given exactly the bytes of their run input, from reads of whole blocks,
     * each block read once, and that nothing was read before them unless inputs are joined, nor after them.
     */
    const check = async (ids: readonly string[], reader = NUCLEOTIDE) => {
      const run = await data.buildRunInput(ids);
      reads.length = 0;
      expect(await data.checkInput(reader, ids)).toEqual({ ok: true, records: 0 });
      const { bytes, before, made } = given.pop()!;
      expect(bytes).toEqual(run.bytes);
      const blocks = new Map<Blob, number[]>();
      // The line ends between inputs are Blobs of one byte.
      for (const [blob, start, end] of made.filter(([{ size }]) => size > 1)) {
        const read = blocks.get(blob) ?? [];
        blocks.set(blob, read);
        expect(start % PIECE).toBe(0);
        expect(end % PIECE === 0 || end === blob.size).toBe(true);
        for (let at = start; at < end; at += PIECE) read.push(at);
      }
      for (const read of blocks.values()) expect(new Set(read).size).toBe(read.length);
      if (ids.length === 1) expect(before).toEqual([]);
      expect(reads).toHaveLength(before.length + made.length);
      return { bytes, before, made: made.map(([, start, end]) => [start, end] as const), last: made.at(-1)![0] };
    };
    return { data, given, reads, add, addFile, check };
  }

  /** A File whose reads fail with `error` from the `at`-th after `fail` on, as one changed or removed after it was chosen. */
  function changing(parts: BlobPart[], name = 'x.fa') {
    let count = 0;
    let failing: { readonly at: number; readonly error: unknown; readonly sync: [unknown?] } | undefined;
    class Changing extends File {
      override slice(...range: Parameters<File['slice']>): Blob {
        const part = super.slice(...range);
        return failing !== undefined && ++count >= failing.at ? failRead(part, failing.error, ...failing.sync) : part;
      }
    }
    return {
      file: new Changing(parts, name),
      fail: (at: number, error: unknown, ...sync: [unknown?]) => {
        count = 0;
        failing = { at, error, sync };
      },
    };
  }

  it('reads the source for the check, for either role, one window after another, as the engine asks', async () => {
    const { add, check, given, reads, data } = checking();
    const { revisionId } = await add([THREE]);
    for (const reader of [NUCLEOTIDE, SUBJECT]) {
      const { made } = await check([revisionId], reader);
      expect(made).toEqual(Array.from({ length: Math.ceil(THREE.length / PIECE) }, (_, i) => [i * PIECE, Math.min(THREE.length, (i + 1) * PIECE)]));
    }
    // The check is given the reader that it was asked for.
    reads.length = 0;
    await data.checkInput(SUBJECT, [revisionId]);
    expect(given.pop()!.reader).toBe(SUBJECT);
  });

  it('reads an input of up to 16 MiB with one read, however often the engine reads it: each read of a Blob has a cost of its own', async () => {
    const { add, data, given, reads } = checking({}, {});
    const MIB = 1024 * 1024;
    const { revisionId } = await add(['>a\n', new Uint8Array(9 * MIB).fill(65)]);
    reads.length = 0;
    await data.checkInput(NUCLEOTIDE, [revisionId]);
    expect(given.pop()!.bytes).toHaveLength(9 * MIB + 3);
    expect(reads.map(([, start, end]) => [start, end])).toEqual([[0, 9 * MIB + 3]]);
  }, 60_000);

  it('reads only the blocks that hold the records left in, whose ends lie inside the parts of the File, joining those that touch', async () => {
    const { add, check } = checking();
    // Records at 0-12, 12-18 and 18-31; the File's parts end at 9, 18, 26 and 31.
    const revision = await add(['>a one\nAC', 'GT\n>b\nGG\n', '>c three', '\nTTT\n'], 'x.fa', [1]);
    const { bytes, made } = await check([revision.revisionId]);
    expect(decoder.decode(bytes)).toBe('>a one\nACGT\n>c three\nTTT\n');
    expect(made).toEqual([[0, 4], [4, 8], [8, 12], [16, 24], [24, 28], [28, 31]]);
    // Two records that touch are read as one range, which starts inside a part, and whose pieces cross the parts' ends.
    const touching = await add(['>a one\nAC', 'GT\n>b\nGG\n', '>c three', '\nTTT\n'], 'x.fa', [0]);
    const joined = await check([touching.revisionId]);
    expect(decoder.decode(joined.bytes)).toBe('>b\nGG\n>c three\nTTT\n');
    expect(joined.made).toEqual([[12, 16], [16, 20], [20, 24], [24, 28], [28, 31]]);
  });

  it('reads a compressed source from its inflated bytes', async () => {
    const { add, check, reads } = checking();
    const { revisionId } = await add([gzipSync(THREE)], 'x.fa.gz');
    const { bytes } = await check([revisionId]);
    expect(decoder.decode(bytes)).toBe(THREE);
    expect(reads.every(([blob]) => blob.size === THREE.length)).toBe(true);
  });

  it.each([
    ['without a line end at its end', ['>a\nACGT', '>b\nGG\n'], '>a\nACGT\n>b\nGG\n'],
    ['with a line end at its end', ['>a\nACGT\n', '>b\nGG'], '>a\nACGT\n>b\nGG'],
    ['of CR line ends', ['>a\rACGT', '>b\rGG', '>c\rTT'], '>a\rACGT\r>b\rGG\r>c\rTT'],
    ['of CR line ends, ended with one', ['>a\rAC\r', '>b\rGG'], '>a\rAC\r>b\rGG'],
    ['of CRLF line ends', ['>a\r\nACGT', '>b\r\nGG'], '>a\r\nACGT\n>b\r\nGG'],
    // The LF is in a later window than the first CR.
    ['of CR line ends and a later LF', ['>a\rAC\rGT\nAA', '>b\rGG'], '>a\rAC\rGT\nAA\n>b\rGG'],
  ])('puts between joined inputs %s the line end of the run input', async (_, texts, joined) => {
    const { add, check } = checking();
    const ids: string[] = [];
    for (const text of texts) ids.push((await add([text])).revisionId);
    const { bytes, before, last } = await check(ids);
    expect(decoder.decode(bytes)).toBe(joined);
    // The line ends come from the last bytes of the inputs, and from their first ones up to an LF; the last input is not read.
    expect(before.every(([blob]) => blob !== last)).toBe(true);
    const { length } = texts[0]!;
    expect(before[0]!.slice(1)).toEqual([Math.floor((length - 1) / PIECE) * PIECE, length]);
  });

  it("joins no input after one whose reading ends with the reader's error, and reads none of it", async () => {
    const { add, check, reads } = checking();
    const stopped = await add(['>a\nACGT\n>b\nAC\n>c\n$$$$\n>d\nACGT\n'], 'stop.fa', [0]);
    const later = await add(['>e\nACGT\n'], 'later.fa');
    const { bytes } = await check([stopped.revisionId, later.revisionId]);
    expect(decoder.decode(bytes)).toBe('>b\nAC\n>c\n$$$$\n>d\nACGT\n');
    expect(reads.every(([blob]) => blob.size !== '>e\nACGT\n'.length)).toBe(true);
  });

  // A block that the record table was read from and that cannot be read any more: the file was changed (domain/chosen-file.ts).
  it('says that the file was changed where a block of its source cannot be read again, and InputMemoryError where the page has no memory for it', async () => {
    const unheld = new RangeError('Array buffer allocation failed');
    for (const error of [new DOMException(GONE, 'NotReadableError'), new Error('the file is gone'), unheld]) {
      const { addFile, data, reads } = checking();
      const source = changing([THREE]);
      const { revisionId } = await addFile(source.file);
      source.fail(2, error);
      reads.length = 0;
      const checked = data.checkInput(NUCLEOTIDE, [revisionId]);
      if (error === unheld) await expect(checked).rejects.toMatchObject({ name: 'InputMemoryError', cause: unheld });
      else await expect(checked).rejects.toMatchObject({ name: 'ChangedFileError', cause: error });
      // The first window, the read that failed, made again after the check, and each time the one that tells whether the browser
      // still reads that block: no more.
      expect(reads.map(([, start, end]) => [start, end])).toEqual([[0, 4], ...Array.from({ length: error === unheld ? 2 : 4 }, () => [4, 8])]);
    }
  });

  it("ends the check with the error of a later pass's read, and with the synchronous read's own where the page's read then passes", async () => {
    const unheld = new RangeError('Array buffer allocation failed');
    const gone = new DOMException(GONE, 'NotReadableError');
    const words = new DOMException('other words', 'NotReadableError');
    const passes = Math.ceil(THREE.length / PIECE);
    for (const [at, error, sync, said] of [
      [passes + 2, gone, words, { name: 'ChangedFileError', cause: gone }],
      [1, undefined, words, words],
      [2, undefined, unheld, { name: 'InputMemoryError', cause: unheld }],
    ] as const) {
      const { addFile, data } = checking({ checker: READS_ITSELF });
      const source = changing([THREE]);
      const { revisionId } = await addFile(source.file);
      source.fail(at, error, sync);
      const checked = data.checkInput(NUCLEOTIDE, [revisionId]);
      if (said instanceof Error) await expect(checked).rejects.toBe(said);
      else await expect(checked).rejects.toMatchObject(said);
      // The next check of the same source works.
      source.fail(Infinity, undefined);
      await expect(data.checkInput(NUCLEOTIDE, [revisionId])).resolves.toMatchObject({ ok: true });
    }
  });

  it.each([
    ['read ahead', {}],
    ['read by the worker', { checker: READS_ITSELF }],
    ['refused by the engine', { checker: { check: async (_: FastaReader, input: BlobSource) => (await readAhead(input), { ok: false, message: 'no' }) } }],
    ['refused before its end', { checker: { check: async () => ({ ok: false, message: 'no' }) } }],
    ['refused by an engine that read it itself', { checker: { check: async (_: FastaReader, input: BlobSource) => (readInput(input, 3), { ok: false, message: 'no' }) } }],
    ['that the engine did not read', { checker: { check: () => Promise.reject(new Error('the engine stopped')) } }],
  ] satisfies ReadonlyArray<readonly [string, Partial<DataServiceDeps>]>)('says of an input %s that its file was changed: other bytes of the same length, or fewer', async (_, overrides) => {
    for (const later of [THREE.replace('ACGT', 'ACCT'), THREE.slice(0, PIECE + 1)]) {
      let now = new Blob([THREE]);
      class Changed extends File {
        override arrayBuffer(): Promise<ArrayBuffer> {
          return now.arrayBuffer();
        }
        override slice(...range: Parameters<File['slice']>): Blob {
          return now.slice(...range);
        }
      }
      const { addFile, data } = checking(overrides);
      const { revisionId } = await addFile(new Changed([THREE], 'x.fa'));
      now = new Blob([later]);
      const said = { name: 'ChangedFileError', message: expect.stringContaining('x.fa') };
      await expect(data.checkInput(NUCLEOTIDE, [revisionId])).rejects.toMatchObject(said);
      await expect(data.buildRunInput([revisionId])).rejects.toMatchObject(said);
    }
  });

  it('reads the records left in of a source with few reads, for a check and for a run', async () => {
    const { add, data, reads, given } = checking({}, {});
    const count = 20_000;
    const revision = await add([Array.from({ length: count }, (_, i) => `>r${i}\nACGT\n`).join('')], 'x.fa', Array.from({ length: count / 2 }, (_, i) => 2 * i));
    const text = Array.from({ length: count / 2 }, (_, i) => `>r${2 * i + 1}\nACGT\n`).join('');
    reads.length = 0;
    expect(decoder.decode((await data.buildRunInput([revision.revisionId])).bytes)).toBe(text);
    expect(reads).toHaveLength(1);
    reads.length = 0;
    await data.checkInput(NUCLEOTIDE, [revision.revisionId]);
    expect(decoder.decode(given.pop()!.bytes)).toBe(text);
    expect(reads).toHaveLength(1);
  });

  // The engine is started before the input is read (review L1, 2026-12-22).
  it("reads what a failed check did not read, one window at a time, and ends with the first error of those reads, else with the check's", async () => {
    const gone = new DOMException(GONE, 'NotReadableError');
    const full = new EngineAllocationError('the engine could not allocate 31 bytes for an input');
    const unopened = new UnavailableError('LOSAT could not start its engine (WebAssembly.instantiate(): Out of memory)');
    for (const taken of [0, 1]) {
      for (const failure of [full, unopened]) {
        const { addFile, data, reads } = checking({
          checker: {
            check: async (_, input) => {
              await readAhead(input, taken);
              throw failure;
            },
          },
        });
        const source = changing([THREE]);
        const { revisionId } = await addFile(source.file);
        source.fail(3, gone);
        reads.length = 0;
        await expect(data.checkInput(NUCLEOTIDE, [revisionId])).rejects.toMatchObject({ name: 'ChangedFileError', cause: gone });
        // The block whose read failed is read once more, to tell whether the browser still reads it.
        expect(reads.map(([, start, end]) => [start, end])).toEqual([[0, 4], [4, 8], [8, 12], [8, 12]]);
        // Every read passes: the check's own failure.
        source.fail(Infinity, gone);
        reads.length = 0;
        const checked = data.checkInput(NUCLEOTIDE, [revisionId]);
        if (failure === full) await expect(checked).rejects.toMatchObject({ name: 'InputMemoryError', cause: full });
        else await expect(checked).rejects.toBe(unopened);
        expect(reads).toHaveLength(Math.ceil(THREE.length / PIECE));
      }
    }
    // Inputs that only the line ends between them take over the limit (7 and 6 bytes, and one line end, over 13).
    const { add, data } = checking({ maxInputBytes: 13, checker: { check: () => Promise.reject(full) } });
    const ids: string[] = [];
    for (const text of ['>a\nACGT', '>b\nGG\n']) ids.push((await add([text])).revisionId);
    await expect(data.checkInput(NUCLEOTIDE, ids)).rejects.toMatchObject({ name: 'InputTooLargeError' });
  });

  /**
   * A service whose checker reads the input, logs "<name> read" (the letter of its first defline), and ends when `end` says so.
   * `ask` starts the check of the inputs of those names, `until` waits for a line of the log.
   */
  async function queued(texts: readonly string[], sizes: Partial<DataServiceDeps> = { checkPieceBytes: PIECE, readChunkBytes: PIECE }) {
    const log: string[] = [];
    const ends = new Map<string, (error?: Error) => void>();
    const { add, data, reads } = checking({
      checker: {
        check: async (_, input) => {
          const name = decoder.decode(await readAhead(input)).slice(1, 2);
          log.push(`${name} read`);
          await new Promise<void>((resolve, reject) => ends.set(name, (error) => (error === undefined ? resolve() : reject(error))));
          log.push(`${name} ends`);
          return { ok: true, records: recordKeys([{ id: name, length: 4 }]) };
        },
      },
    }, sizes);
    const revisions = new Map<string, DatasetRevision>();
    for (const text of texts) revisions.set(text.slice(1, 2), await add([text]));
    reads.length = 0;
    return {
      data,
      log,
      reads,
      ask: (...names: readonly string[]) => data.checkInput(NUCLEOTIDE, names.map((name) => revisions.get(name)!.revisionId)),
      end: (name: string, error?: Error) => ends.get(name)!(error),
      drop: (name: string) => data.dropSource(revisions.get(name)!.sourceId),
      until: (line: string) => vi.waitFor(() => expect(log).toContain(line)),
    };
  }

  // Each check holds about its input in an engine of its own, and two given together would hold both.
  it('checks the inputs larger than one window one after another, in the order asked, also after one that failed; a smaller input waits for none', async () => {
    const { log, ask, end, until } = await queued(['>a\nACGT\n', '>b\nACGT\n', '>c\nACGT\n', '>d\n']);
    const failed = new Error('the check of a failed');
    const [a, b, c] = [ask('a'), ask('b'), ask('c')];
    await until('a read');
    const d = ask('d');
    await until('d read');
    end('d');
    await expect(d).resolves.toMatchObject({ ok: true });
    expect(log).toEqual(['a read', 'd read', 'd ends']);
    end('a', failed);
    await expect(a).rejects.toBe(failed);
    await until('b read');
    expect(log).not.toContain('c read');
    end('b');
    await expect(b).resolves.toMatchObject({ ok: true });
    await until('c read');
    end('c');
    await expect(c).resolves.toMatchObject({ ok: true });
  });

  it('refuses an input by its size at once, while the check of another one runs', async () => {
    const { ask, end, until } = await queued(['>a\nACGT\n', '>b\nACGT\n'], { checkPieceBytes: PIECE, readChunkBytes: PIECE, maxInputBytes: 12 });
    const a = ask('a');
    await until('a read');
    await expect(ask('a', 'b')).rejects.toMatchObject({ name: 'InputTooLargeError' });
    end('a');
    await expect(a).resolves.toMatchObject({ ok: true });
  });

  it('never reads an input whose source is dropped while its check waits, and goes on with the next one', async () => {
    const { log, reads, ask, end, drop, until } = await queued(['>a\nACGT\n', '>b\nACGT\n', '>c\nACGT\n']);
    const [a, b, c] = [ask('a'), ask('b'), ask('c')];
    const dropped = expect(b).rejects.toThrow('unknown dataset revision');
    await until('a read');
    await drop('b');
    reads.length = 0;
    end('a');
    await expect(a).resolves.toMatchObject({ ok: true });
    await dropped;
    await until('c read');
    expect(new Set(reads.map(([file]) => file)).size).toBe(1);
    end('c');
    await expect(c).resolves.toMatchObject({ ok: true });
    expect(log).toEqual(['a read', 'a ends', 'c read', 'c ends']);
  });

  /** A checker whose checks end only by their `stop`, or by `fail`, as one that reads in a worker: nothing is read here. */
  function endless() {
    const asked: Array<{ readonly source: BlobSource; readonly stop: AbortSignal; readonly fail: (error: Error) => void }> = [];
    const checker: DataServiceDeps['checker'] = {
      check: (_, source, stop) =>
        new Promise((_resolve, reject) => {
          asked.push({ source, stop: stop!, fail: reject });
          stop!.addEventListener('abort', () => reject(stop!.reason), { once: true });
        }),
    };
    return { asked, checker };
  }

  it('ends the running checks of a dropped source, of one input or of several, with the words of one that waits, and reads nothing more', async () => {
    const { asked, checker } = endless();
    const { add, data, reads } = checking({ checker }, {});
    const revisions: DatasetRevision[] = [];
    for (const text of ['>a\nACGT\n', '>b\nACGT\n', '>c\nACGT\n']) revisions.push(await add([text]));
    const [a, b, c] = revisions.map(({ revisionId }) => revisionId) as [string, string, string];
    const ofA = data.checkInput(NUCLEOTIDE, [a]);
    const ofB = data.checkInput(NUCLEOTIDE, [b]);
    const ofBoth = data.checkInput(NUCLEOTIDE, [c, b]);
    await until(() => asked.length === 3);
    reads.length = 0;
    const ended = [ofB, ofBoth].map((check) => expect(check).rejects.toThrow(`unknown dataset revision ${b}`));
    await data.dropSource(revisions[1]!.sourceId);
    await Promise.all(ended);
    expect(reads).toEqual([]);
    // The check of another source goes on.
    expect(asked.map(({ stop }) => stop.aborted)).toEqual([false, true, true]);
    const failure = new Error('the check of a failed');
    asked[0]!.fail(failure);
    await expect(ofA).rejects.toBe(failure);
    // A drop after the end of a check finds none to end.
    await data.dropSource(revisions[0]!.sourceId);
    expect(asked[0]!.stop.aborted).toBe(false);
  });

  it('lets the next large check begin when the one before is ended by the drop of its source', async () => {
    const { asked, checker } = endless();
    const { add, data } = checking({ checker });
    const [a, b] = [await add(['>a\nACGT\n']), await add(['>b\nACGT\n'])];
    const first = expect(data.checkInput(NUCLEOTIDE, [a.revisionId])).rejects.toThrow(`unknown dataset revision ${a.revisionId}`);
    const second = data.checkInput(NUCLEOTIDE, [b.revisionId]);
    await until(() => asked.length === 1);
    await data.dropSource(a.sourceId);
    await first;
    await until(() => asked.length === 2);
    const failure = new Error('the check of b failed');
    asked[1]!.fail(failure);
    await expect(second).rejects.toBe(failure);
  });

  it('reads no more of a failed check once its source is dropped', async () => {
    const { asked, checker } = endless();
    const { addFile, data, reads } = checking({ checker });
    /** Called before each read of the file. */
    let onRead = (): void => undefined;
    class Watched extends File {
      override slice(...range: Parameters<File['slice']>): Blob {
        onRead();
        return super.slice(...range);
      }
    }
    const { revisionId, sourceId } = await addFile(new Watched([THREE], 'x.fa'));
    const check = expect(data.checkInput(NUCLEOTIDE, [revisionId])).rejects.toThrow(`unknown dataset revision ${revisionId}`);
    await until(() => asked.length === 1);
    reads.length = 0;
    onRead = () => void (reads.length === 1 && data.dropSource(sourceId));
    asked[0]!.fail(new Error('the check failed'));
    await check;
    expect(reads.map(([, start, end]) => [start, end])).toEqual([[0, 4], [4, 8]]);
  });

  it("reads on from where a check in a worker says that its reads ended, and gives the page's words for memory only to a read that failed", async () => {
    const gone = new DOMException(GONE, 'NotReadableError');
    const unheld = new RangeError('Array buffer allocation failed');
    for (const readFailed of [true, false]) {
      const { asked, checker } = endless();
      const { addFile, data, reads } = checking({ checker });
      const source = changing([THREE]);
      const { revisionId } = await addFile(source.file);
      const failed = async (error: Error) => {
        const before = asked.length;
        const check = data.checkInput(NUCLEOTIDE, [revisionId]);
        check.catch(() => undefined);
        await until(() => asked.length === before + 1);
        reads.length = 0;
        const { source: told, fail } = asked.at(-1)!;
        told.unread = 2 * PIECE;
        told.failed = readFailed;
        fail(error);
        return check;
      };
      const checked = failed(unheld);
      if (readFailed) await expect(checked).rejects.toMatchObject({ name: 'InputMemoryError', cause: unheld });
      else await expect(checked).rejects.toBe(unheld);
      expect(reads[0]!.slice(1)).toEqual([2 * PIECE, 3 * PIECE]);
      expect(reads.at(-1)![2]).toBe(THREE.length);
      // The page's own read says what the file's words are.
      source.fail(1, gone);
      await expect(failed(new Error('other words'))).rejects.toMatchObject({ name: 'ChangedFileError', cause: gone });
    }
  });

  it('keeps no answer of a large check: the records of a large input do not stay for the session', async () => {
    const { data, ask, end, until } = await queued(['>a\nACGT\n']);
    const a = ask('a');
    await until('a read');
    end('a');
    await expect(a).resolves.toEqual({ ok: true, records: 1 });
    // Nothing of it is left where a check waits, runs or is kept for checkInput.
    expect(data).toMatchObject({ largeWaiting: [], largeRuns: undefined, checks: new Set(), earlyChecks: new Map() });
  });
  describe('the check of a whole source that begins with its scan', () => {
    const TWO = '>a\nACGT\n>b\nGG\n';
    /** A service whose scans and checks read their input and then wait for `scans[i]` and `checks[i]`; `log` has the order of the checks, by the letter of the first defline. */
    function beside() {
      const log: string[] = [];
      const scans: Array<(end?: { readonly error?: Error; readonly stop?: NonNullable<ScanResponse['reader_error']> }) => void> = [];
      const checks: Array<{ readonly name: string; readonly reader: FastaReader; readonly stop: AbortSignal; readonly end: (error?: Error) => void }> = [];
      const fake = new FakeScanner();
      const scanner: RecordScanner = {
        scan: async (reader, chunks, signal) => {
          const found = await fake.scan(reader, chunks);
          const end = await untilAborted(new Promise<Parameters<(typeof scans)[number]>[0]>((resolve) => scans.push(resolve)), signal);
          if (end?.error !== undefined) throw end.error;
          return end?.stop === undefined ? found : { ...(await fake.scan(reader, new File([TWO.slice(0, end.stop.offset)], 'x.fa').stream())), reader_error: end.stop };
        },
      };
      const checker: DataServiceDeps['checker'] = {
        check: async (reader, input, stop) => {
          const name = decoder.decode(await readAhead(input)).slice(1, 2);
          log.push(`${name} begins`);
          try {
            await untilAborted(new Promise<void>((resolve, reject) => checks.push({ name, reader, stop: stop!, end: (error) => (error === undefined ? resolve() : reject(error)) })), stop);
            return { ok: true, records: recordKeys([{ id: name, length: 4 }]) };
          } finally {
            log.push(`${name} ends`);
          }
        },
      };
      const { data } = service({ checkPieceBytes: PIECE, readChunkBytes: PIECE, scanner, checker });
      const add = async (text: string) => (await data.addSource(new File([text], 'x.fa'))).sourceId;
      /** Begins the scan of a source and waits until it, and the checks that should have begun by then, wait. */
      const index = async (text: string, begun = checks.length + 1) => {
        const sourceId = await add(text);
        const before = scans.length;
        const stop = new AbortController();
        const indexed = data.indexSource(sourceId, NUCLEOTIDE, undefined, stop.signal);
        indexed.catch(() => undefined);
        await until(() => scans.length === before + 1 && checks.length === begun);
        return { sourceId, indexed, stop, scanned: scans[before]!, check: checks[begun - 1]! };
      };
      const nothingLeft = () => expect(data).toMatchObject({ largeWaiting: [], largeRuns: undefined, checks: new Set(), earlyChecks: new Map() });
      return { data, log, scans, checks, add, index, nothingLeft };
    }
    const VERDICT = { ok: true, records: 1 };

    it('runs while the source is scanned, and is the one that checkInput gives, whether it ends before or after that', async () => {
      for (const first of ['check', 'scan']) {
        const { data, checks, index, nothingLeft } = beside();
        const { indexed, scanned, check } = await index(TWO);
        if (first === 'check') check.end();
        scanned();
        const { revisionId } = await indexed;
        const verdict = data.checkInput(NUCLEOTIDE, [revisionId]);
        if (first === 'scan') check.end();
        await expect(verdict).resolves.toEqual(VERDICT);
        expect(checks).toHaveLength(1);
        await settle();
        nothingLeft();
        // It is given once.
        const again = data.checkInput(NUCLEOTIDE, [revisionId]);
        await until(() => checks.length === 2);
        checks[1]!.end();
        await expect(again).resolves.toEqual(VERDICT);
      }
    });

    it.each([
      ['another reader', { ...NUCLEOTIDE, dataLoaders: false }, [], undefined],
      ['a selection of its records', NUCLEOTIDE, [1], undefined],
      ["a source whose reading ends with the reader's error", NUCLEOTIDE, [], { offset: 8, defline: true, message: 'no' }],
    ] as const)('is ended for %s, which is checked anew', async (_, reader, excluded, stop) => {
      const { data, checks, index, nothingLeft } = beside();
      const { indexed, scanned, check } = await index(TWO);
      scanned(stop === undefined ? {} : { stop });
      let { revisionId } = await indexed;
      if (excluded.length > 0) ({ revisionId } = await data.reviseDataset(revisionId, excluded));
      const verdict = data.checkInput(reader, [revisionId]);
      await until(() => checks.length === 2);
      expect(check.stop.aborted).toBe(true);
      expect(checks[1]!.reader).toEqual(reader);
      checks[1]!.end();
      await expect(verdict).resolves.toEqual(VERDICT);
      await settle();
      nothingLeft();
    });

    it('is ended when its scan fails or is stopped, when its source is dropped or scanned again, and for a run that nobody checked', async () => {
      const ends = {
        fails: ({ scanned }) => scanned({ error: new Error('no') }),
        stopped: ({ stop }) => stop.abort(new Error('no')),
        dropped: ({ sourceId }, { data }) => data.dropSource(sourceId),
        run: async ({ indexed, scanned }, { data }) => {
          scanned();
          await data.buildRunInput([(await indexed).revisionId]);
        },
      } satisfies Record<string, (given: Awaited<ReturnType<ReturnType<typeof beside>['index']>>, all: ReturnType<typeof beside>) => unknown>;
      for (const [how, end] of Object.entries(ends)) {
        const all = beside();
        const given = await all.index(TWO);
        expect(given.check.stop.aborted, how).toBe(false);
        await end(given, all);
        await until(() => given.check.stop.aborted);
        await settle();
        all.nothingLeft();
      }

      const { data, scans, checks, index } = beside();
      const first = await index(TWO);
      const second = data.indexSource(first.sourceId, NUCLEOTIDE);
      await until(() => scans.length === 2 && checks.length === 2);
      expect(first.check.stop.aborted).toBe(true);
      // The end of the first scan is not that of the second's check.
      first.scanned({ error: new Error('no') });
      await expect(first.indexed).rejects.toThrow('no');
      expect(checks[1]!.stop.aborted).toBe(false);
      scans[1]!();
      const verdict = data.checkInput(NUCLEOTIDE, [(await second).revisionId]);
      checks[1]!.end();
      await expect(verdict).resolves.toEqual(VERDICT);
      expect(checks).toHaveLength(2);
    });

    it.each(['one block', 'several blocks'])('says that the file, of %s, was changed after the check had read it and before checkInput asked', async (blocks) => {
      const { data } = service({ checkPieceBytes: PIECE, readChunkBytes: blocks === 'one block' ? 64 : PIECE, checker: { check: async (_, input) => {
        await readAhead(input);
        return { ok: true, records: recordKeys([]) };
      } } });
      const file = new DiskFile(TWO, 'x.fa');
      const { revisionId } = await data.indexSource((await data.addSource(file)).sourceId, NUCLEOTIDE);
      await settle();
      // In its first block, which the check read first.
      file.now = TWO.replace('a', 'c');
      await expect(data.checkInput(NUCLEOTIDE, [revisionId])).rejects.toMatchObject({ name: 'ChangedFileError' });
    });

    it('has the words of a dropped source once checkInput has taken it', async () => {
      const { data, index, nothingLeft } = beside();
      const { sourceId, indexed, scanned, check } = await index(TWO);
      scanned();
      const { revisionId } = await indexed;
      const verdict = data.checkInput(NUCLEOTIDE, [revisionId]);
      verdict.catch(() => undefined);
      await settle();
      await data.dropSource(sourceId);
      await expect(verdict).rejects.toThrow(`unknown dataset revision ${revisionId}`);
      expect(check.stop.aborted).toBe(true);
      await settle();
      nothingLeft();
    });

    it('takes its turn among the large inputs, and gives way to one that checkInput asked for', async () => {
      const { data, log, checks, index, nothingLeft } = beside();
      const a = await index('>a\nACGT\n');
      const b = await index('>b\nACGT\n', 1);
      const c = await index('>c\nACGT\n', 1);
      const d = await index('>d\nACGT\n', 1);
      await data.dropSource(d.sourceId);
      // The check of b's first scan is not made in its turn: that of its second is.
      data.indexSource(b.sourceId, NUCLEOTIDE).catch(() => undefined);
      await settle();
      expect(log).toEqual(['a begins']);
      c.scanned();
      const ofC = data.checkInput(NUCLEOTIDE, [(await c.indexed).revisionId]);
      await until(() => checks.length === 2);
      expect(a.check.stop.aborted).toBe(true);
      // One that was asked for too waits for it.
      a.scanned();
      const ofA = data.checkInput(NUCLEOTIDE, [(await a.indexed).revisionId]);
      await settle();
      expect(log).toEqual(['a begins', 'a ends', 'c begins']);
      checks[1]!.end();
      await expect(ofC).resolves.toEqual(VERDICT);
      await until(() => checks.length === 3);
      checks[2]!.end();
      await expect(ofA).resolves.toEqual(VERDICT);
      await until(() => checks.length === 4);
      checks[3]!.end();
      await settle();
      expect(log).toEqual(['a begins', 'a ends', 'c begins', 'c ends', 'a begins', 'a ends', 'b begins', 'b ends']);
      await data.dropSource(b.sourceId);
      nothingLeft();
    });

    it('is not stopped for another source once checkInput has taken it, and begins again where nobody has', async () => {
      const { data, log, checks, index, nothingLeft } = beside();
      const a = await index('>a\nACGT\n');
      const b = await index('>b\nACGT\n', 1);
      a.scanned();
      const ofA = data.checkInput(NUCLEOTIDE, [(await a.indexed).revisionId]);
      b.scanned();
      const ofB = data.checkInput(NUCLEOTIDE, [(await b.indexed).revisionId]);
      await settle();
      expect(a.check.stop.aborted).toBe(false);
      a.check.end();
      await expect(ofA).resolves.toEqual(VERDICT);
      await until(() => checks.length === 2);
      checks[1]!.end();
      await expect(ofB).resolves.toEqual(VERDICT);

      const c = await index('>c\nACGT\n');
      const d = await index('>d\nACGT\n', 3);
      d.scanned();
      const ofD = data.checkInput(NUCLEOTIDE, [(await d.indexed).revisionId]);
      await until(() => checks.length === 4);
      checks[3]!.end();
      await expect(ofD).resolves.toEqual(VERDICT);
      // c's begins again while its scan goes on, and ends with its source.
      await until(() => checks.length === 5);
      await data.dropSource(c.sourceId);
      await settle();
      expect(checks[4]!.stop.aborted).toBe(true);
      expect(log.slice(4)).toEqual(['c begins', 'c ends', 'd begins', 'd ends', 'c begins', 'c ends']);
      nothingLeft();
    });

    it('tells its failure only to the checkInput that took it: one before that is followed by a new check, and none is unhandled', async () => {
      const unhandled = vi.fn();
      process.on('unhandledRejection', unhandled);
      try {
        const { data, checks, index } = beside();
        const before = await index(TWO);
        before.check.end(new Error('early'));
        await settle();
        before.scanned();
        const anew = data.checkInput(NUCLEOTIDE, [(await before.indexed).revisionId]);
        await until(() => checks.length === 2);
        checks[1]!.end();
        await expect(anew).resolves.toEqual(VERDICT);

        const after = await index(TWO);
        after.scanned();
        const taken = data.checkInput(NUCLEOTIDE, [(await after.indexed).revisionId]);
        after.check.end(new Error('late'));
        await expect(taken).rejects.toThrow('late');
        expect(checks).toHaveLength(3);

        const dropped = await index(TWO);
        await data.dropSource(dropped.sourceId);
        await settle();
        await new Promise((resolve) => setTimeout(resolve));
        expect(unhandled).not.toHaveBeenCalled();
      } finally {
        process.off('unhandledRejection', unhandled);
      }
    });
  });
});
