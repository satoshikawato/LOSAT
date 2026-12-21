import { gzipSync } from 'node:zlib';
import { describe, expect, it } from 'vitest';
import { sha256Hex } from 'losat';
import type { FastaReader } from 'losat/domain';
import { ChangedFileError, changedFileMessage, currentFile } from '../../src/domain/chosen-file';
import { withUnit } from '../../src/domain/units';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeInputChecker, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { DiskFile } from './support/disk-file';
import { NodeInflater } from './support/node-inflater';

const decoder = new TextDecoder();
const NUCLEOTIDE: FastaReader = { program: 'blastn', role: 'query', dataLoaders: true, parseDeflines: false };
const PARSED: FastaReader = { ...NUCLEOTIDE, parseDeflines: true };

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
    await data.checkRunInput([revisionId]);
    file.now = text;
    await expect(data.checkRunInput([revisionId])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    await expect(data.givenFile(sourceId)).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    await expect(data.buildRunInput([revisionId])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    await expect(data.checkInput(NUCLEOTIDE, [revisionId])).rejects.toBeInstanceOf(ChangedFileError);
    // A browser cuts the blocks of a longer file at the size that it had: its record table is then the one before.
    if (blockBytes === undefined || !text.startsWith(OLD)) await expect(data.indexSource(sourceId, PARSED)).rejects.toBeInstanceOf(ChangedFileError);
    // The edit undone: the file is the one that was read.
    file.now = OLD;
    expect(decoder.decode((await data.buildRunInput([revisionId])).bytes)).toBe(OLD);
    await data.checkRunInput([revisionId]);
  });

  it('says the same where the browser refuses to read it', async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const { sourceId } = await data.addSource(file);
    const { revisionId } = await data.indexSource(sourceId, NUCLEOTIDE);
    file.refuse = 'all';
    await expect(data.buildRunInput([revisionId])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    await expect(data.checkRunInput([revisionId])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    await expect(data.givenFile(sourceId)).rejects.toBeInstanceOf(ChangedFileError);
  });

  it("gives the browser's reason and the size where it reads the file only in parts", async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const { sourceId } = await data.addSource(file);
    const { revisionId } = await data.indexSource(sourceId, NUCLEOTIDE);
    file.refuse = 'whole';
    await expect(data.buildRunInput([revisionId])).rejects.toThrow(`The browser could not read the whole file q.fa (${withUnit(OLD.length, 'bytes')}): The object can not be found here.`);
    // The check of a run input that was built before reads the file in parts.
    await data.checkRunInput([revisionId]);
  });

  it("gives the browser's reason for a file that was never read", async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    file.refuse = 'all';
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
    await expect(data.checkRunInput([kept.revisionId])).rejects.toBeInstanceOf(ChangedFileError);
  });

  it('checks the records that are kept again by the blocks that hold them, as a run input reads them', async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const { sourceId } = await data.addSource(file);
    const { revisionId } = await data.indexSource(sourceId, NUCLEOTIDE);
    const kept = await data.reviseDataset(revisionId, [1, 2]);
    // Another last record: in blocks of 5 bytes, none of those that hold the first record.
    file.now = OLD.replace('TTTT', 'AAAA');
    const read = async (): Promise<string> => decoder.decode((await data.buildRunInput([kept.revisionId])).bytes);
    if (blockBytes === undefined) {
      await expect(read()).rejects.toBeInstanceOf(ChangedFileError);
      await expect(data.checkRunInput([kept.revisionId])).rejects.toBeInstanceOf(ChangedFileError);
    } else {
      expect(await read()).toBe('>a\nACGTACGT\n');
      await data.checkRunInput([kept.revisionId]);
    }
  });

  it('is given to makeblastdb as a copy of what was read, which a later change does not reach', async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const { sourceId } = await data.addSource(file);
    await data.indexSource(sourceId, NUCLEOTIDE);
    const given = await data.givenFile(sourceId);
    file.now = CHANGES.longer;
    expect([given.name, given.size, given.lastModified]).toEqual(['q.fa', OLD.length, 1]);
    expect([await given.text(), await given.slice(3, 11).text()]).toEqual([OLD, 'ACGTACGT']);
  });

  it('a .gz is searched as it was when it was unpacked, and given to makeblastdb only while it is that file', async () => {
    const data = service(blockBytes);
    const file = new DiskFile(gzipSync(OLD), 'q.fa.gz');
    const { sourceId, name } = await data.addSource(file);
    expect(name).toBe('q.fa');
    const { revisionId } = await data.indexSource(sourceId, NUCLEOTIDE);
    const given = await data.givenFile(sourceId);
    expect([given.name, new Uint8Array(await given.arrayBuffer())]).toEqual(['q.fa.gz', new Uint8Array(gzipSync(OLD))]);
    file.now = gzipSync(CHANGES.longer);
    expect(decoder.decode((await data.buildRunInput([revisionId])).bytes)).toBe(OLD);
    await data.checkRunInput([revisionId]);
    await expect(data.givenFile(sourceId)).rejects.toThrow(changedFileMessage('q.fa.gz', 'card'));
  });
});

it('the sentence for a changed file says what to do where the form keeps it', () => {
  expect(changedFileMessage('q.fa', 'card')).toBe('The file q.fa was changed, moved or deleted after it was chosen. Remove it and choose it again.');
  expect(changedFileMessage('ids.txt', 'field')).toBe('The file ids.txt was changed, moved or deleted after it was chosen. Choose it again.');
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
    file.refuse = 'all';
    await expect(currentFile(file)).rejects.toThrow(changedFileMessage('ids.txt', 'field'));
    file.refuse = 'whole';
    await expect(currentFile(file)).rejects.toThrow(`The browser could not read the whole file ids.txt (${withUnit(6, 'bytes')}): The object can not be found here.`);
  });

  it('says that a file that was empty when it was chosen was changed where the browser refuses to read it', async () => {
    const file = new DiskFile('', 'ids.txt');
    file.refuse = 'all';
    await expect(currentFile(file)).rejects.toThrow(changedFileMessage('ids.txt', 'field'));
  });
});
