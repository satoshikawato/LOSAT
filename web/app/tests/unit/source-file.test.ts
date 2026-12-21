import { describe, expect, it } from 'vitest';
import { sha256Hex } from 'losat';
import type { FastaReader } from 'losat/domain';
import { ChangedFileError, changedFileMessage, currentFile } from '../../src/domain/chosen-file';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeInputChecker, FakeScanner } from '../../src/infra/fake/fake-fasta';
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
  it('is a copy of the whole file as it is now, which a later change of the file does not reach', async () => {
    const file = new DiskFile('P1\nP2\n', 'ids.txt');
    for (const text of ['P1\nP2\n', 'P3\nP4\nP5\n', 'P3\n']) {
      file.now = text;
      const now = await currentFile(file);
      // The run waits in the queue: the engine reads the list, in parts, only when its turn comes.
      file.now = 'P9\nP9\nP9\nP9\n';
      expect([now.name, now.size, now.lastModified]).toEqual(['ids.txt', text.length, 1]);
      expect([await now.text(), await now.slice(0, now.size).text()]).toEqual([text, text]);
    }
    file.refuse = true;
    await expect(currentFile(file)).rejects.toThrow(changedFileMessage('ids.txt'));
  });
});
