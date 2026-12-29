import { describe, expect, it } from 'vitest';
import { sha256Hex } from 'losat';
import type { FastaReader } from 'losat/domain';
import { ChangedFileError, changedFileMessage, currentFile } from '../../src/domain/chosen-file';
import { DataService } from '../../src/infra/data/data-service';
import { DIGESTS_AT_ONCE, SourceFile, type BlockDigests } from '../../src/infra/data/source-file';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { NodeInflater } from './support/node-inflater';
import { servedBlockDigests } from './support/hashing';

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
    blockDigests: servedBlockDigests,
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
  const reading = (text: string, digests: BlockDigests = servedBlockDigests) => {
    const file = new DiskFile(text, 'q.fa');
    const reads: Array<readonly [number, number]> = [];
    const slice = file.slice.bind(file);
    file.slice = (start = 0, end = file.size) => {
      reads.push([start, end]);
      return slice(start, end);
    };
    return { file, reads, source: new SourceFile(file, 2, digests, true) };
  };
  const taken = async (pieces: AsyncIterable<Uint8Array>) => {
    const texts: string[] = [];
    for await (const piece of pieces) texts.push(decoder.decode(piece));
    return texts;
  };

  it('are as many whole blocks as a piece holds, each read once, and no more than the ranges need', async () => {
    const { reads, source } = reading(TEN);
    expect(await taken(source.pieces([[0, 10]], 5))).toEqual(['ACGT', 'ACGT', 'AC']);
    expect(reads.splice(0)).toEqual([[0, 4], [4, 8], [8, 10]]);
    // Ranges in the block read last are given from it, and a range ends the reading at its last block.
    expect(await taken(source.pieces([[1, 2], [2, 3], [3, 4], [7, 9]], 5))).toEqual(['C', 'G', 'T', 'TA']);
    expect(reads.splice(0)).toEqual([[0, 2], [2, 4], [6, 10]]);
    // A piece smaller than a block is a block.
    expect(await taken(source.pieces([[0, 3]], 1))).toEqual(['AC', 'G']);
  });

  it('end with the changed file where any block of a piece is not the one that was read first', async () => {
    const { file, source } = reading(TEN);
    expect(await taken(source.blocks())).toHaveLength(5);
    file.now = 'ACGTACGAAC';
    const pieces = source.pieces([[0, 10]], 4);
    expect(decoder.decode((await pieces.next()).value as Uint8Array)).toBe('ACGT');
    // The changed block is of the second piece, whose digests are made while the third one is read and used.
    await pieces.next();
    await pieces.next();
    await expect(pieces.next()).rejects.toBeInstanceOf(ChangedFileError);
    // Also where the reader takes no piece after it.
    const last = source.pieces([[4, 8]], 4);
    await last.next();
    await expect(last.return(undefined)).rejects.toBeInstanceOf(ChangedFileError);
  });

  it('go to the digests once the reader asks for the next one, which is read meanwhile', async () => {
    let hold = Promise.resolve();
    const digested: number[] = [];
    const { file, reads, source } = reading(TEN, async (bytes, blockBytes) => {
      const digests = await servedBlockDigests(bytes, blockBytes);
      await hold;
      digested.push(digests.length);
      return digests;
    });
    await taken(source.blocks());
    reads.length = 0;
    digested.length = 0;
    let go = () => {};
    hold = new Promise((resolve) => (go = resolve));
    file.now = 'ACGAACGTAC';
    const pieces = source.pieces([[0, 10]], 4);
    const first = (await pieces.next()).value as Uint8Array;
    expect(decoder.decode(first)).toBe('ACGA');
    // The second piece comes while the digests of the first are held back; its buffer has moved to them.
    expect(decoder.decode((await pieces.next()).value as Uint8Array)).toBe('ACGT');
    expect(first).toHaveLength(0);
    expect(digested).toEqual([]);
    // No third one is read before they are made: the pieces in memory stay two.
    const third = pieces.next();
    third.catch(() => undefined);
    await new Promise((resolve) => setTimeout(resolve, 5));
    expect(reads).toEqual([[0, 4], [4, 8]]);
    go();
    await expect(third).rejects.toBeInstanceOf(ChangedFileError);
    expect(digested).toEqual([2]);
  });

  it('tell of a changed file only when the reader asks, however long it uses a piece', async () => {
    const { file, source } = reading(TEN);
    await taken(source.blocks());
    file.now = 'ACGAACGTAC';
    const pieces = source.pieces([[0, 10]], 4);
    await pieces.next();
    await pieces.next();
    const unhandled: unknown[] = [];
    const heard = (reason: unknown) => unhandled.push(reason);
    process.on('unhandledRejection', heard);
    // The digests of the first piece fail while the second one is used.
    await new Promise((resolve) => setTimeout(resolve, 20));
    process.off('unhandledRejection', heard);
    expect(unhandled).toEqual([]);
    await expect(pieces.next()).rejects.toBeInstanceOf(ChangedFileError);
  });

  it('of a file read whole have a few digests made at a time, and no more once one of them fails', async () => {
    let open = 0;
    let most = 0;
    let asked = 0;
    const { file, source } = reading('ACGT'.repeat(10), async (bytes, blockBytes) => {
      asked++;
      most = Math.max(most, ++open);
      await new Promise((resolve) => setTimeout(resolve, 1));
      open--;
      return servedBlockDigests(bytes, blockBytes);
    });
    expect(decoder.decode(await source.whole())).toBe('ACGT'.repeat(10));
    expect(asked).toBe(20);
    expect(most).toBe(DIGESTS_AT_ONCE);
    asked = 0;
    file.now = `T${file.now.slice(1)}`;
    await expect(source.whole()).rejects.toBeInstanceOf(ChangedFileError);
    await new Promise((resolve) => setTimeout(resolve, 20));
    expect(asked).toBeLessThan(2 * DIGESTS_AT_ONCE);
  });

  it('keep no digest that the page had no memory for: the block can be read again', async () => {
    let full = true;
    const { source } = reading(TEN, (bytes, blockBytes) => (full ? Promise.reject(new RangeError('Array buffer allocation failed')) : servedBlockDigests(bytes, blockBytes)));
    await expect(source.whole()).rejects.toMatchObject({ name: 'InputMemoryError' });
    full = false;
    expect(decoder.decode(await source.whole())).toBe(TEN);
  });
});

it("keeps the browser's reason where a reading fails of a file that can still be read", async () => {
  const file = new DiskFile(OLD, 'q.fa');
  const source = new SourceFile(file, 5, servedBlockDigests, true);
  await source.whole();
  file.arrayBuffer = () => Promise.reject(new DOMException('The requested file could not be read', 'NotReadableError'));
  await expect(source.whole()).rejects.toThrow('The requested file could not be read');
  file.now = CHANGES.shorter;
  await expect(source.whole()).rejects.toBeInstanceOf(ChangedFileError);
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
