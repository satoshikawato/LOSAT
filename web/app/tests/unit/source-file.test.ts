import { gzipSync } from 'node:zlib';
import { describe, expect, it, vi } from 'vitest';
import { blockMark, sha256Hex } from 'losat';
import type { FastaReader } from 'losat/domain';
import { ChangedFileError, changedFileMessage, currentBytes } from '../../src/domain/chosen-file';
import { DataService, type DataServiceDeps } from '../../src/infra/data/data-service';
import { compareHere, SourceFile } from '../../src/infra/data/source-file';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { DiskFile } from './support/disk-file';
import { NodeInflater } from './support/node-inflater';

const decoder = new TextDecoder();
const NUCLEOTIDE: FastaReader = { program: 'blastn', role: 'query', dataLoaders: true, parseDeflines: false };
const PARSED: FastaReader = { ...NUCLEOTIDE, parseDeflines: true };

function service(readChunkBytes?: number, deps: Partial<DataServiceDeps> = {}): DataService {
  let token = 0;
  return new DataService({
    session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker: new FakeInputChecker(),
    letters: new FakeLetterReader(),
    digest: sha256Hex,
    newToken: () => `token-${++token}`,
    ...(readChunkBytes === undefined ? {} : { readChunkBytes }),
    ...deps,
  });
}

const OLD = '>a\nACGTACGT\n>b\nGGCC\n>c\nTTTT\n';
const CHANGES = {
  'the same names and lengths': '>a\nTTTTACGT\n>b\nGGCC\n>c\nTTTT\n',
  'longer, after the records that were read': `${OLD}>d\nACGT\n`,
  longer: '>x\nGGGGGGGG\n>y\nAAAA\n>z\nCCCC\n>w\nCCCC\n',
  shorter: '>x\nGGGG\n',
};

describe('the blocks of a chosen file (blocks)', () => {
  const TEN = 'ACGTACGTAC';
  const reading = (text: string) => {
    const file = new DiskFile(text, 'q.fa');
    const reads: Array<readonly [number, number]> = [];
    const slice = file.slice.bind(file);
    file.slice = (start = 0, end = file.size) => {
      reads.push([start, end]);
      return slice(start, end);
    };
    return { file, reads, source: new SourceFile(file, 2, true) };
  };
  const taken = async (pieces: AsyncIterable<Uint8Array>) => {
    const texts: string[] = [];
    for await (const piece of pieces) texts.push(decoder.decode(piece));
    return texts;
  };

  it('are read once each, one ahead of the one given, and no further', async () => {
    const { reads, source } = reading(TEN);
    const blocks = source.blocks();
    expect(reads).toEqual([]);
    for (const [text, read] of [['AC', 2], ['GT', 3], ['AC', 4], ['GT', 5], ['AC', 5]] as const) {
      expect(decoder.decode((await blocks.next()).value as Uint8Array)).toBe(text);
      expect(reads).toHaveLength(read);
    }
    expect((await blocks.next()).done).toBe(true);
    expect(reads).toEqual([[0, 2], [2, 4], [4, 6], [6, 8], [8, 10]]);
  });

  it('give the error of the block read ahead in its turn, and to nobody where the reader ends before it', async () => {
    const { file, source } = reading(TEN);
    expect(await taken(source.blocks())).toHaveLength(5);
    file.now = 'ACGAACGTAC';
    const blocks = source.blocks();
    expect(decoder.decode((await blocks.next()).value as Uint8Array)).toBe('AC');
    // The error is there before it is asked for: no rejection is left unhandled (Vitest would end with it).
    await new Promise((resolve) => setTimeout(resolve, 5));
    await expect(blocks.next()).rejects.toBeInstanceOf(ChangedFileError);
    const left = source.blocks();
    await left.next();
    await left.return(undefined);
    await new Promise((resolve) => setTimeout(resolve, 5));
  });

  it('keep no mark of a block that was first read in a file found changed', async () => {
    const { file, source } = reading(TEN);
    await source.reader()(2, 4);
    file.now = 'TTTTTTTTTT';
    await expect(source.reader()(0, source.size)).rejects.toBeInstanceOf(ChangedFileError);
    // The edit undone: the blocks before and after the second one were never those of the file.
    file.now = TEN;
    expect(decoder.decode(await source.reader()(0, source.size))).toBe(TEN);
  });

  it('are not given of a file that grew by whole blocks after its last one', async () => {
    const { file, source } = reading(TEN);
    await source.reader()(0, source.size);
    file.now = `${TEN}GGTT`;
    await expect(source.reader()(0, source.size)).rejects.toBeInstanceOf(ChangedFileError);
  });
});

describe('the parts that a reader of the file gives (reader)', () => {
  it('are the bytes of the ranges in buffers of their own, each block read once for parts in order', async () => {
    const text = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabc';
    const blocks: number[] = [];
    class Counted extends File {
      override arrayBuffer(): Promise<ArrayBuffer> {
        blocks.push(...Array.from({ length: Math.ceil(this.size / 4) }, (_, i) => i));
        return super.arrayBuffer();
      }
      override slice(start = 0, end = this.size): Blob {
        expect(start % 4).toBe(0);
        for (let at = start; at < end; at += 4) blocks.push(at / 4);
        return super.slice(start, end);
      }
    }
    const source = new SourceFile(new Counted([text], 'x.fa'), 4, true);
    // Every way to cut the file at three places, with the second of the four parts left out.
    for (let a = 1; a < text.length; a++) {
      for (let b = a + 1; b < text.length; b++) {
        for (const c of [b + 1, b + 2, b + 7].filter((end) => end < text.length)) {
          blocks.length = 0;
          const read = source.reader();
          for (const [start, end] of [[0, a], [b, c], [c, text.length]] as const) {
            const part = await read(start, end);
            expect(decoder.decode(part)).toBe(text.slice(start, end));
            // What the caller does with a part is nothing to the next one.
            part.fill(0);
          }
          expect(new Set(blocks).size).toBe(blocks.length);
        }
      }
    }
    // Parts that go back.
    const read = source.reader();
    for (const [start, end] of [[9, 14], [2, 3], [2, 11], [0, 29], [28, 29]] as const) expect(decoder.decode(await read(start, end))).toBe(text.slice(start, end));
  });

  it('are refused where a block differs from its first reading', async () => {
    const file = new DiskFile(OLD, 'q.fa');
    const source = new SourceFile(file, 5, true);
    await source.reader()(0, source.size);
    file.now = CHANGES['the same names and lengths'];
    await expect(source.reader()(4, 6)).rejects.toBeInstanceOf(ChangedFileError);
    expect(decoder.decode(await source.reader()(21, 23))).toBe(OLD.slice(21, 23));
  });
});

it("keeps the browser's reason where a reading fails of a file that can still be read", async () => {
  const file = new DiskFile(OLD, 'q.fa');
  const source = new SourceFile(file, 5, true);
  await source.reader()(0, source.size);
  file.arrayBuffer = () => Promise.reject(new DOMException('The requested file could not be read', 'NotReadableError'));
  await expect(source.reader()(0, source.size)).rejects.toThrow('The requested file could not be read');
  file.now = CHANGES.shorter;
  await expect(source.reader()(0, source.size)).rejects.toBeInstanceOf(ChangedFileError);
});

describe.each([
  ['a file of one block', undefined],
  ['a file of several blocks', 5],
] as const)('a chosen file that changes on the disk: %s', (_, blockBytes) => {
  it.each(Object.entries(CHANGES))('is not searched, checked or read again: %s', async (_name, text) => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const { sourceId } = await data.addSource(file);
    const { revisionId } = await data.indexSource(sourceId, NUCLEOTIDE);
    expect(decoder.decode((await data.buildRunInput([revisionId])).bytes)).toBe(OLD);
    file.now = text;
    await expect(data.buildRunInput([revisionId])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    await expect(data.checkInput(NUCLEOTIDE, [revisionId])).rejects.toBeInstanceOf(ChangedFileError);
    // A browser cuts the blocks of a longer file at the size that it had: its record table is then the one before.
    if (blockBytes === undefined || !text.startsWith(OLD)) await expect(data.indexSource(sourceId, PARSED)).rejects.toBeInstanceOf(ChangedFileError);
    // The edit undone: the file is the one that was read.
    file.now = OLD;
    expect(decoder.decode((await data.buildRunInput([revisionId])).bytes)).toBe(OLD);
  });

  it('says the same where the browser refuses to read it', async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const { sourceId } = await data.addSource(file);
    const { revisionId } = await data.indexSource(sourceId, NUCLEOTIDE);
    file.refuse = true;
    await expect(data.buildRunInput([revisionId])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
  });

  it("gives the browser's reason for a file that was never read", async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    file.refuse = true;
    const { sourceId } = await data.addSource(file);
    await expect(data.indexSource(sourceId, NUCLEOTIDE)).rejects.toThrow('The object can not be found here.');
  });

  it('reads the records that are kept from the blocks that hold them', async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const { sourceId } = await data.addSource(file);
    const { revisionId } = await data.indexSource(sourceId, NUCLEOTIDE);
    const kept = await data.reviseDataset(revisionId, [1]);
    expect(decoder.decode((await data.buildRunInput([kept.revisionId])).bytes)).toBe('>a\nACGTACGT\n>c\nTTTT\n');
    file.now = CHANGES['the same names and lengths'];
    await expect(data.buildRunInput([kept.revisionId])).rejects.toBeInstanceOf(ChangedFileError);
  });
});

describe.each([
  ['a file of one block', undefined],
  ['a file of several blocks', 5],
] as const)('a file that a run does not read whole for its input: %s', (_, blockBytes) => {
  const chosen = async (data: DataService, file: File, excluded: readonly number[] = []) => {
    const { sourceId } = await data.addSource(file);
    const { revisionId } = await data.indexSource(sourceId, NUCLEOTIDE);
    return { sourceId, revisionId: excluded.length === 0 ? revisionId : (await data.reviseDataset(revisionId, excluded)).revisionId };
  };
  const refused = { name: 'ChangedFileError', message: changedFileMessage('q.fa', 'card') };

  it.each(Object.entries(CHANGES))('is read whole again for a run input built before: %s', async (_name, text) => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const { revisionId } = await chosen(data, file);
    await data.unchanged([revisionId]);
    file.now = text;
    await expect(data.unchanged([revisionId])).rejects.toMatchObject(refused);
    file.now = OLD;
    await data.unchanged([revisionId]);
    file.refuse = true;
    await expect(data.unchanged([revisionId])).rejects.toMatchObject(refused);
  });

  it.each(Object.entries(CHANGES))('is told as changed where a record is left out, or beside another file: %s', async (_name, text) => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const other = await chosen(data, new DiskFile(OLD, 'other.fa'));
    const { revisionId } = await chosen(data, file, [1]);
    const inputs = [[revisionId], [other.revisionId, revisionId], [revisionId, other.revisionId]];
    // What the building of the input leaves to a reading of its own.
    for (const input of inputs) expect(await data.buildRunInput(input)).toMatchObject({ filesUnread: true });
    expect('filesUnread' in (await data.buildRunInput([other.revisionId]))).toBe(false);
    file.now = text;
    for (const input of inputs) await expect(data.unchanged(input)).rejects.toMatchObject(refused);
  });

  it('is a .gz itself, not the text that it was unpacked to', async () => {
    const data = service(blockBytes);
    const packed = gzipSync(OLD);
    const file = new DiskFile(packed, 'q.fa.gz');
    const { sourceId, revisionId } = await chosen(data, file);
    const { bytes, filesUnread } = await data.buildRunInput([revisionId]);
    expect([decoder.decode(bytes), filesUnread]).toEqual([OLD, true]);
    const said = { name: 'ChangedFileError', message: changedFileMessage('q.fa.gz', 'card') };
    for (const now of [gzipSync(CHANGES.longer), new Uint8Array([...packed, 0])]) {
      file.now = now;
      await expect(data.unchanged([revisionId])).rejects.toMatchObject(said);
      await expect(data.compareFile(file, (await data.fileAsRead(file, sourceId))!)).rejects.toMatchObject(said);
    }
  });

  it('is read beside another one, and stops at once also where the disk does not answer', async () => {
    const data = service(blockBytes);
    const files = ['a.fa', 'b.fa'].map((name) => new DiskFile(OLD, name));
    const [first, second] = await Promise.all(files.map((file) => chosen(data, file)));
    files[0]!.hold = new Promise(() => undefined);
    const stop = new AbortController();
    const stopped = data.unchanged([first!.revisionId], stop.signal);
    await data.unchanged([second!.revisionId]);
    expect(files.map(({ streams }) => streams)).toEqual([1, 1]);
    stop.abort(new Error('nobody waits for it'));
    await expect(stopped).rejects.toThrow('nobody waits for it');
  });

  it('is given to makeblastdb with the marks of its blocks, or not at all', async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const { sourceId } = await chosen(data, file);
    const size = blockBytes ?? 8 * 1024 * 1024;
    const marks = Array.from({ length: Math.ceil(OLD.length / size) }, (_, i) => blockMark(new TextEncoder().encode(OLD.slice(i * size, (i + 1) * size))));
    const blocks = (await data.fileAsRead(file, sourceId))!;
    expect(blocks).toEqual({ blockBytes: size, marks });
    expect(file.streams).toBe(0);
    expect(await data.compareFile(file, blocks)).toEqual([]);
    // One that the page read nothing of (too large to search) is read once for them.
    expect(await data.fileAsRead(file)).toEqual(blocks);
    expect(file.streams).toBe(2);
    for (const now of [CHANGES['the same names and lengths'], CHANGES.longer, CHANGES.shorter]) {
      file.now = now;
      await expect(data.compareFile(file, blocks)).rejects.toMatchObject(refused);
    }
    // A file of another size than at the choice is refused in the first reading.
    await expect(data.fileAsRead(file)).rejects.toMatchObject(refused);
    file.refuse = true;
    await expect(data.compareFile(file, blocks)).rejects.toMatchObject(refused);
    await expect(data.fileAsRead(file)).rejects.toMatchObject(refused);
  });

  it('has no marks when the reading for them fails twice, and is named when that beside the run does', async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    file.busy = 1;
    const blocks = (await data.fileAsRead(file))!;
    file.busy = 2;
    expect(await data.fileAsRead(file)).toBeUndefined();
    file.busy = 2;
    expect(await data.compareFile(file, blocks)).toEqual(['q.fa']);
  });

  it('is read for its marks by a reading of its own, which its signal ends', async () => {
    const compareFirst = vi.fn(compareHere);
    const data = service(blockBytes, { compareFirst });
    const file = new DiskFile(OLD, 'q.fa');
    const blocks = (await data.fileAsRead(file))!;
    await data.compareFile(file, blocks);
    expect(compareFirst).toHaveBeenCalledTimes(1);
    file.hold = new Promise(() => undefined);
    const stop = new AbortController();
    const stopped = data.fileAsRead(file, undefined, stop.signal);
    stop.abort(new Error('nobody waits for it'));
    await expect(stopped).rejects.toThrow('nobody waits for it');
  });

  it('is said not to be checked when its reading fails twice while the browser still reads it', async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const { revisionId } = await chosen(data, file);
    file.busy = 1;
    expect(await data.unchanged([revisionId])).toEqual([]);
    expect(file.streams).toBe(2);
    file.busy = 2;
    expect(await data.unchanged([revisionId])).toEqual(['q.fa']);
    // A changed file is one after a failed reading too.
    file.busy = 1;
    file.now = CHANGES['the same names and lengths'];
    await expect(data.unchanged([revisionId])).rejects.toMatchObject(refused);
  });

  it('is still to be read where it was empty, of which nothing was read for the run', async () => {
    const data = service(blockBytes);
    const file = new DiskFile('', 'q.fa');
    const { revisionId } = await chosen(data, file);
    file.now = OLD;
    expect((await data.buildRunInput([revisionId])).filesUnread).toBe(true);
    await expect(data.unchanged([revisionId])).rejects.toMatchObject(refused);
  });

  it('is not read again when it is text that the page holds', async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'pasted.fa');
    const { sourceId } = await data.addSource(file, undefined, undefined, undefined, true);
    const { revisionId } = await data.indexSource(sourceId, NUCLEOTIDE);
    expect(await data.unchanged([revisionId])).toEqual([]);
    expect((await data.buildRunInput([revisionId, revisionId])).filesUnread).toBeUndefined();
    expect(file.streams).toBe(0);
  });
});

describe('currentBytes', () => {
  it('are those of the whole file as it is now', async () => {
    const file = new DiskFile('P1\nP2\n', 'ids.txt');
    for (const text of ['P1\nP2\n', 'P5\nP6\n', 'P3\nP4\nP5\n', 'P3\n']) {
      file.now = text;
      expect(decoder.decode(await currentBytes(file))).toBe(text);
    }
    file.refuse = true;
    await expect(currentBytes(file)).rejects.toThrow(changedFileMessage('ids.txt', 'field'));
  });
});
