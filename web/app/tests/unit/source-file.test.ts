import { describe, expect, it } from 'vitest';
import { sha256Hex } from 'losat';
import type { FastaReader } from 'losat/domain';
import { ChangedFileError, changedFileMessage, currentFile } from '../../src/domain/chosen-file';
import { DataService } from '../../src/infra/data/data-service';
import { SourceFile } from '../../src/infra/data/source-file';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { NodeInflater } from './support/node-inflater';

const encoder = new TextEncoder();
const decoder = new TextDecoder();
const NUCLEOTIDE: FastaReader = { program: 'blastn', role: 'query', dataLoaders: true, parseDeflines: false };
const PARSED: FastaReader = { ...NUCLEOTIDE, parseDeflines: true };

/**
 * A chosen file as Firefox gives it: `size` stays that of the choice, the whole file is read as it is on the disk now, and a
 * part is cut at the size of the choice. `refuse` makes its reads fail, as Chromium and WebKit do for a changed file.
 */
class DiskFile extends File {
  now: string;
  refuse = false;
  constructor(text: string, name: string) {
    super([text], name, { lastModified: 1 });
    this.now = text;
  }
  private read(start: number, end: number | undefined): Promise<ArrayBuffer> {
    if (this.refuse) return Promise.reject(new DOMException('The object can not be found here.', 'NotFoundError'));
    return Promise.resolve(encoder.encode(this.now).slice(start, end).buffer);
  }
  override arrayBuffer(): Promise<ArrayBuffer> {
    return this.read(0, undefined);
  }
  override slice(start = 0, end = this.size): Blob {
    const part = new Blob();
    part.arrayBuffer = () => this.read(start, Math.min(end, this.size));
    return part;
  }
}

function service(readChunkBytes?: number): DataService {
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
  });
}

const OLD = '>a\nACGTACGT\n>b\nGGCC\n>c\nTTTT\n';
const CHANGES = {
  'the same names and lengths': '>a\nTTTTACGT\n>b\nGGCC\n>c\nTTTT\n',
  'longer, after the records that were read': `${OLD}>d\nACGT\n`,
  longer: '>x\nGGGGGGGG\n>y\nAAAA\n>z\nCCCC\n>w\nCCCC\n',
  shorter: '>x\nGGGG\n',
};

describe('the pieces that a check reads of a chosen file', () => {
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

  it('are as many whole blocks as half of what may be held, each read once, and no more than the ranges need', async () => {
    const { reads, source } = reading(TEN);
    expect(await taken(source.pieces([[0, 10]], 10))).toEqual(['ACGT', 'ACGT', 'AC']);
    expect(reads.splice(0)).toEqual([[0, 4], [4, 8], [8, 10]]);
    // Ranges in the block read last are given from it, and a range ends the reading at its last block.
    expect(await taken(source.pieces([[1, 2], [2, 3], [3, 4], [7, 9]], 10))).toEqual(['C', 'G', 'T', 'TA']);
    expect(reads.splice(0)).toEqual([[0, 2], [2, 4], [6, 10]]);
    // A piece smaller than a block is a block.
    expect(await taken(source.pieces([[0, 3]], 1))).toEqual(['AC', 'G']);
  });

  it('are read one ahead of the one given, and no further', async () => {
    const { reads, source } = reading(TEN);
    const pieces = source.pieces([[0, 10]], 4);
    expect(reads).toEqual([]);
    for (const read of [2, 3, 4, 5, 5]) {
      expect((await pieces.next()).done).toBe(false);
      expect(reads).toHaveLength(read);
    }
    expect((await pieces.next()).done).toBe(true);
  });

  it('give the error of the piece read ahead in its turn, and to nobody where the reader ends before it', async () => {
    const { file, source } = reading(TEN);
    await taken(source.blocks());
    file.now = 'ACGTACGAAC';
    const pieces = source.pieces([[4, 10]], 4);
    expect(decoder.decode((await pieces.next()).value as Uint8Array)).toBe('AC');
    // The error is there before it is asked for: no rejection is left unhandled (Vitest would end with it).
    await new Promise((resolve) => setTimeout(resolve, 5));
    await expect(pieces.next()).rejects.toBeInstanceOf(ChangedFileError);
    const left = source.pieces([[4, 10]], 4);
    await left.next();
    await left.return(undefined);
    await new Promise((resolve) => setTimeout(resolve, 5));
  });

  it('end with the changed file where any block of a piece is not the one that was read first', async () => {
    const { file, source } = reading(TEN);
    expect(await taken(source.blocks())).toHaveLength(5);
    file.now = 'ACGTACGAAC';
    const pieces = source.pieces([[0, 10]], 8);
    expect(decoder.decode((await pieces.next()).value as Uint8Array)).toBe('ACGT');
    // The changed block is of the second piece, which is not given.
    await expect(pieces.next()).rejects.toBeInstanceOf(ChangedFileError);
  });

  it('keep no mark of a block that was first read in a file found changed', async () => {
    const { file, source } = reading(TEN);
    await taken(source.pieces([[2, 4]], 2));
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
    await expect(data.buildRunInput([revisionId])).rejects.toThrow(changedFileMessage('q.fa'));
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
    await expect(data.buildRunInput([revisionId])).rejects.toThrow(changedFileMessage('q.fa'));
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

describe('currentFile', () => {
  it('is the file, or the whole of it as it is now where its size changed', async () => {
    const file = new DiskFile('P1\nP2\n', 'ids.txt');
    expect(await currentFile(file)).toBe(file);
    for (const text of ['P3\nP4\nP5\n', 'P3\n']) {
      file.now = text;
      const now = await currentFile(file);
      expect([now.name, now.size, now.lastModified, await now.text()]).toEqual(['ids.txt', text.length, 1, text]);
    }
    file.refuse = true;
    await expect(currentFile(file)).rejects.toThrow(changedFileMessage('ids.txt'));
  });
});
