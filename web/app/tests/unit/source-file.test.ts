import { gzipSync } from 'node:zlib';
import { describe, expect, it } from 'vitest';
import { blockDigest, sha256Hex } from 'losat';
import type { FastaReader } from 'losat/domain';
import type { FileInflater } from 'losat/ports';
import { ChangedFileError, changedFileMessage, currentFile } from '../../src/domain/chosen-file';
import { withUnit } from '../../src/domain/units';
import { DataService } from '../../src/infra/data/data-service';
import { SourceFile } from '../../src/infra/data/source-file';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeInputChecker, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { DiskFile } from './support/disk-file';
import { NodeInflater } from './support/node-inflater';

const decoder = new TextDecoder();
const NUCLEOTIDE: FastaReader = { program: 'blastn', role: 'query', dataLoaders: true, parseDeflines: false };
const PARSED: FastaReader = { ...NUCLEOTIDE, parseDeflines: true };

function service(readChunkBytes?: number, inflater: FileInflater = new NodeInflater()): DataService {
  let token = 0;
  return new DataService({
    session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater,
    checker: new FakeInputChecker(),
    digest: sha256Hex,
    newToken: () => `token-${++token}`,
    ...(readChunkBytes === undefined ? {} : { readChunkBytes }),
  });
}

/** The check of a run input that is used again: at the press, then beside the run. */
const recheck = async (data: DataService, revisionIds: readonly string[]): Promise<void> => data.checkFiles(await data.checkRunInput(revisionIds));
/** `Make database`: at the press, then beside the run. */
const given = async (data: DataService, sourceId: string): Promise<void> => data.checkFiles([await data.givenFile(sourceId)]);

/** Counts the readings of `file`'s bytes: of the whole file, of a part of it, as a stream or at once. */
function readsOf(file: DiskFile): { n: number } {
  const reads = { n: 0 };
  const counted = (blob: Blob): Blob => {
    const whole = blob.arrayBuffer.bind(blob);
    const stream = blob.stream.bind(blob);
    blob.arrayBuffer = () => (reads.n++, whole());
    blob.stream = () => (reads.n++, stream());
    return blob;
  };
  const slice = file.slice.bind(file);
  counted(file);
  file.slice = (start, end) => counted(slice(start, end));
  return reads;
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
  it.each(Object.entries(CHANGES))('is not searched, checked or read again, also once the edit is undone, until it is chosen again: %s', async (_name, text) => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const { sourceId } = await data.addSource(file);
    const { revisionId } = await data.indexSource(sourceId, NUCLEOTIDE);
    expect(decoder.decode((await data.buildRunInput([revisionId])).bytes)).toBe(OLD);
    await recheck(data, [revisionId]);
    await given(data, sourceId);
    const before = await data.givenFile(sourceId);
    file.now = text;
    await expect(recheck(data, [revisionId])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    await expect(given(data, sourceId)).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    // The change came after the press.
    await expect(data.checkFiles([before])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    await expect(data.buildRunInput([revisionId])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    await expect(data.checkInput(NUCLEOTIDE, [revisionId])).rejects.toBeInstanceOf(ChangedFileError);
    await expect(data.indexSource(sourceId, PARSED)).rejects.toBeInstanceOf(ChangedFileError);
    // The edit undone: the file found changed is still refused, as Chromium and WebKit refuse it by its time.
    file.now = OLD;
    await expect(data.buildRunInput([revisionId])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    await expect(recheck(data, [revisionId])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    await expect(given(data, sourceId)).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    await expect(data.indexSource(sourceId, PARSED)).rejects.toBeInstanceOf(ChangedFileError);
    // Chosen again: a new source of it.
    const again = await data.addSource(file);
    const chosen = await data.indexSource(again.sourceId, NUCLEOTIDE);
    expect(decoder.decode((await data.buildRunInput([chosen.revisionId])).bytes)).toBe(OLD);
    await recheck(data, [chosen.revisionId]);
    await given(data, again.sourceId);
  });

  it('is checked at the press by its first block, whole where that is all of it', async () => {
    const data = service(blockBytes);
    const blocks = (bytes: number) => Array.from({ length: Math.ceil(OLD.length / bytes) }, (_, i) => blockDigest(new TextEncoder().encode(OLD.slice(i * bytes, (i + 1) * bytes))));
    const chosen = async () => {
      const file = new DiskFile(OLD, 'q.fa');
      const { sourceId } = await data.addSource(file);
      const { revisionId } = await data.indexSource(sourceId, NUCLEOTIDE);
      return { file, sourceId, revisionId };
    };
    const { file, sourceId, revisionId } = await chosen();
    const read = { file, sourceId, blocks: { blockBytes: blockBytes ?? 8 * 1024 * 1024, digests: blocks(blockBytes ?? OLD.length) } };
    expect(await data.givenFile(sourceId)).toEqual(read);
    expect(await data.checkRunInput([revisionId])).toEqual(blockBytes === undefined ? [] : [read]);
    for (const [name, text, seen] of [
      ['in the first block', OLD.replace('>a', '>x'), true],
      ['after it', OLD.replace('TTTT', 'AAAA'), blockBytes === undefined],
      ['longer', `${OLD}>d\nACGT\n`, blockBytes === undefined],
    ] as const) {
      // Each case on a file of its own: one found changed is not read again.
      for (const press of ['run', 'make'] as const) {
        const { file, sourceId, revisionId } = await chosen();
        file.now = text;
        const pressed = press === 'run' ? data.checkRunInput([revisionId]) : data.givenFile(sourceId);
        if (seen) await expect(pressed, `${name}: ${press}`).rejects.toThrow(changedFileMessage('q.fa', 'card'));
        else await pressed;
      }
    }
  });

  it('is given with the digests of blocks that nobody has read yet', async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const { sourceId } = await data.addSource(file);
    const { blocks } = await data.givenFile(sourceId);
    expect(blocks!.digests).toHaveLength(Math.ceil(OLD.length / blocks!.blockBytes));
    await data.indexSource(sourceId, NUCLEOTIDE);
    expect((await data.givenFile(sourceId)).blocks).toEqual(blocks);
    file.now = CHANGES['the same names and lengths'];
    await expect(data.indexSource(sourceId, PARSED)).rejects.toBeInstanceOf(ChangedFileError);
  });

  it('says the same where the browser refuses to read it, and refuses it still where the browser reads it again', async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const chosen = async () => {
      const { sourceId } = await data.addSource(file);
      const { revisionId } = await data.indexSource(sourceId, NUCLEOTIDE);
      return { sourceId, revisionId, asRead: await data.givenFile(sourceId) };
    };
    // Two cards of the file: one refused at the press, one beside the run.
    const pressed = await chosen();
    const beside = await chosen();
    file.refuse = 'all';
    await expect(data.buildRunInput([pressed.revisionId])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    await expect(data.checkRunInput([pressed.revisionId])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    await expect(data.givenFile(pressed.sourceId)).rejects.toBeInstanceOf(ChangedFileError);
    // Beside the run, where the whole file is read as a stream.
    await expect(data.checkFiles([beside.asRead])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    // Chromium and WebKit read it again once its time is that of the choice: it stays refused until it is chosen again.
    file.refuse = 'no';
    for (const { sourceId, revisionId, asRead } of [pressed, beside]) {
      await expect(data.buildRunInput([revisionId])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
      await expect(data.checkFiles([asRead])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
      await expect(data.givenFile(sourceId)).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    }
    await given(data, (await chosen()).sourceId);
  });

  it('is changed where it was cut after it was chosen, before its first reading', async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const { sourceId } = await data.addSource(file);
    file.now = OLD.slice(0, 10);
    await expect(data.indexSource(sourceId, NUCLEOTIDE)).rejects.toThrow(changedFileMessage('q.fa', 'card'));
  });

  it("gives the browser's reason and the size where it reads the file only in parts", async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const { sourceId } = await data.addSource(file);
    const { revisionId } = await data.indexSource(sourceId, NUCLEOTIDE);
    file.refuse = 'whole';
    await expect(data.buildRunInput([revisionId])).rejects.toThrow(`The browser could not read the whole file q.fa (${withUnit(OLD.length, 'bytes')}): The object can not be found here.`);
    // The check of a run input that was built before reads a large file in parts (the browsers read one of one block whole).
    if (blockBytes !== undefined) await recheck(data, [revisionId]);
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
    await expect(recheck(data, [kept.revisionId])).rejects.toBeInstanceOf(ChangedFileError);
    // The last record is in the blocks after the left-out one.
    file.now = OLD.replace('TTTT', 'AAAA');
    await expect(recheck(data, [kept.revisionId])).rejects.toBeInstanceOf(ChangedFileError);
  });

  it('with records left out, is read whole beside the run, which another record left out that changed fails', async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const { sourceId } = await data.addSource(file);
    const { revisionId } = await data.indexSource(sourceId, NUCLEOTIDE);
    const kept = await data.reviseDataset(revisionId, [1, 2]);
    // Another last record: in blocks of 5 bytes, none of those that hold the first record, which the run reads.
    file.now = OLD.replace('TTTT', 'AAAA');
    if (blockBytes === undefined) {
      await expect(data.buildRunInput([kept.revisionId])).rejects.toBeInstanceOf(ChangedFileError);
    } else {
      const { bytes, toCheck } = await data.buildRunInput([kept.revisionId]);
      expect(decoder.decode(bytes)).toBe('>a\nACGTACGT\n');
      await expect(data.checkFiles(toCheck ?? [])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    }
    await expect(recheck(data, [kept.revisionId])).rejects.toBeInstanceOf(ChangedFileError);
  });

  it('is not read again once the check beside a run found it changed, until it is chosen again', async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const reads = readsOf(file);
    const { sourceId } = await data.addSource(file);
    await data.indexSource(sourceId, NUCLEOTIDE);
    const asRead = await data.givenFile(sourceId);
    file.now = `${OLD}>d\nACGT\n`;
    // In blocks of 5 bytes, "Make database" at the press reads the first block, which is the same.
    if (blockBytes !== undefined) await data.givenFile(sourceId);
    await expect(data.checkFiles([asRead])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    // The edit undone: the next press is refused at once, without a reading.
    file.now = OLD;
    reads.n = 0;
    await expect(data.givenFile(sourceId)).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    await expect(data.checkFiles([asRead])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    expect(reads.n).toBe(0);
    const again = await data.addSource(file);
    await data.indexSource(again.sourceId, NUCLEOTIDE);
    await given(data, again.sourceId);
  });

  it('is still checked beside the run once its card is gone', async () => {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const { sourceId } = await data.addSource(file);
    await data.indexSource(sourceId, NUCLEOTIDE);
    const asRead = await data.givenFile(sourceId);
    await data.dropSource(sourceId);
    await data.checkFiles([asRead]);
    file.now = CHANGES['longer, after the records that were read'];
    await expect(data.checkFiles([asRead])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
  });

  it('a .gz is searched as it was when it was unpacked, while it is that file, as makeblastdb is given it', async () => {
    const data = service(blockBytes);
    const file = new DiskFile(gzipSync(OLD), 'q.fa.gz');
    const { sourceId, name } = await data.addSource(file);
    expect(name).toBe('q.fa');
    const { revisionId } = await data.indexSource(sourceId, NUCLEOTIDE);
    const asRead = await data.givenFile(sourceId);
    expect(asRead.file).toBe(file);
    await data.checkFiles([asRead]);
    // The search reads what was unpacked, and the .gz again: its first block at the press (the whole of it, where that is all of
    // it), the whole of it beside the run.
    const rest = blockBytes === undefined ? [] : [asRead];
    const first = await data.buildRunInput([revisionId]);
    expect([decoder.decode(first.bytes), first.toCheck ?? []]).toEqual([OLD, rest]);
    expect(await data.checkRunInput([revisionId])).toEqual(rest);
    await data.checkFiles(rest);
    file.now = gzipSync(CHANGES.longer);
    // The gzip header (bytes 0 to 9) is the same: in blocks of 5 bytes the press passes, and the check beside the run fails.
    const press = data.buildRunInput([revisionId]);
    if (blockBytes === undefined) await expect(press).rejects.toThrow(changedFileMessage('q.fa.gz', 'card'));
    else await expect(press.then(({ toCheck }) => data.checkFiles(toCheck!))).rejects.toThrow(changedFileMessage('q.fa.gz', 'card'));
    await expect(recheck(data, [revisionId])).rejects.toThrow(changedFileMessage('q.fa.gz', 'card'));
    await expect(given(data, sourceId)).rejects.toThrow(changedFileMessage('q.fa.gz', 'card'));
  });
});

/**
 * NodeInflater with at most `places` inflations at once, as the engine's (MAX_INFLATIONS in losat's reactor/inflater.ts): a file
 * waits for its turn before any byte of it is read. `most` is the most that ran at once.
 */
function fewAtOnce(places: number): { readonly inflater: FileInflater; readonly most: () => number } {
  const node = new NodeInflater();
  const waiting: Array<() => void> = [];
  let open = 0;
  let most = 0;
  return {
    most: () => most,
    inflater: {
      open: async (name, sink) => {
        while (open >= places) await new Promise<void>((resolve) => waiting.push(resolve));
        open++;
        most = Math.max(most, open);
        let held = true;
        const leave = () => {
          if (!held) return;
          held = false;
          open--;
          waiting.shift()?.();
        };
        const inflation = await node.open(name, sink);
        if (inflation === undefined) {
          leave();
          return undefined;
        }
        return {
          ...inflation,
          end: () => inflation.end().finally(leave),
          cancel: () => inflation.cancel().finally(leave),
        };
      },
    },
  };
}

// WPUB-BIGFA (#2152, #2154): a .gz is unpacked in one pass with the scan of its records, at most 8 at a time. The pass reads
// the file through its SourceFile, so that "Make database" on the file as given is checked against the bytes that the pass read.
it('many .gz files given at once, unpacked a few at a time with their scan, go to makeblastdb only while they are the files that were read', async () => {
  const { inflater, most } = fewAtOnce(3);
  const data = service(5, inflater);
  const texts = Array.from({ length: 12 }, (_, i) => `>s${i}\n${'ACGT'.repeat(i + 1)}\n`);
  const files = texts.map((text, i) => new DiskFile(gzipSync(text), `s${i}.fa.gz`));
  const reads = files.map((file) => {
    const count = { n: 0 };
    const slice = file.slice.bind(file);
    file.slice = (start, end) => {
      count.n++;
      return slice(start, end);
    };
    return count;
  });
  const sources = await Promise.all(files.map((file) => data.addSource(file, NUCLEOTIDE)));
  expect(most()).toBe(3);
  // s9 changes after its pass, before anything else reads it, and after its first block.
  const s9 = files[9]!.now;
  files[9]!.now = gzipSync(`>s9\n${'TTTT'.repeat(10)}\n`);
  const revisions: string[] = [];
  for (const [i, { sourceId, name }] of sources.entries()) {
    expect(name).toBe(`s${i}.fa`);
    const { revisionId, records } = await data.indexSource(sourceId, NUCLEOTIDE);
    expect(records.map((record) => record.id)).toEqual([`s${i}`]);
    revisions.push(revisionId);
    if (i === 9) {
      await expect(given(data, sourceId)).rejects.toThrow(changedFileMessage('s9.fa.gz', 'card'));
      // Undone, it stays refused until it is chosen again.
      files[9]!.now = s9;
      await expect(data.givenFile(sourceId)).rejects.toThrow(changedFileMessage('s9.fa.gz', 'card'));
      continue;
    }
    const bytes = files[i]!.now as Uint8Array;
    const digests = Array.from({ length: Math.ceil(bytes.length / 5) }, (_, b) => blockDigest(bytes.subarray(b * 5, (b + 1) * 5)));
    const before = reads[i]!.n;
    expect((await data.givenFile(sourceId)).blocks).toEqual({ blockBytes: 5, digests });
    // At the press only the first block is read again: the digests of the others are those of the pass.
    expect(reads[i]!.n - before).toBe(1);
  }
  // s4 changes after its first block, and the browser refuses to read s7 (Chromium, WebKit).
  files[4]!.now = gzipSync(`>s4\n${'TTTT'.repeat(5)}\n`);
  files[7]!.refuse = 'all';
  for (const [i, { sourceId }] of sources.entries()) {
    if (i === 4 || i === 9) await expect(given(data, sourceId)).rejects.toThrow(changedFileMessage(`s${i}.fa.gz`, 'card'));
    else if (i === 7) await expect(data.givenFile(sourceId)).rejects.toThrow(changedFileMessage('s7.fa.gz', 'card'));
    else await given(data, sourceId);
  }
  // Their searches read what was unpacked, while the .gz is the file that was read, as "Make database" does.
  expect(decoder.decode((await data.buildRunInput([revisions[3]!, revisions[5]!])).bytes)).toBe(texts[3]! + texts[5]!);
  for (const i of [4, 7, 9]) await expect(data.buildRunInput([revisions[i]!]), `s${i}`).rejects.toThrow(changedFileMessage(`s${i}.fa.gz`, 'card'));
});

it('the sentence for a changed file says what to do where the form keeps it', () => {
  expect(changedFileMessage('q.fa', 'card')).toBe('The file q.fa was changed, moved or deleted after it was chosen. Remove it and choose it again.');
  expect(changedFileMessage('ids.txt', 'field')).toBe('The file ids.txt was changed, moved or deleted after it was chosen. Choose it again.');
});

it('a large file is read one block ahead of its reader', async () => {
  const file = new DiskFile(OLD, 'q.fa');
  const starts: Array<number | undefined> = [];
  const slice = file.slice.bind(file);
  file.slice = (start, end) => {
    starts.push(start);
    return slice(start, end);
  };
  const seen: string[] = [];
  const read: number[] = [];
  for await (const block of new SourceFile(file, 10, true).blocks((bytes) => read.push(bytes))) {
    seen.push(decoder.decode(block));
    expect(starts).toEqual([0, 10, 20].slice(0, seen.length + 1));
  }
  expect([seen.join(''), read]).toEqual([OLD, [10, 20, OLD.length]]);
});

it('a reader that stops leaves the failure of the block read ahead to nobody', async () => {
  const file = new DiskFile(OLD, 'q.fa');
  const asRead = await new SourceFile(file, 5, true).asRead();
  // The second block (bytes 5 to 9) changes: it fails while the reader, which took the first one, has stopped.
  file.now = OLD.replace('ACGTACGT', 'ACGTTCGT');
  const unhandled: unknown[] = [];
  const note = (reason: unknown) => unhandled.push(reason);
  process.on('unhandledRejection', note);
  try {
    for await (const block of SourceFile.of(asRead).blocks()) {
      expect(decoder.decode(block)).toBe(OLD.slice(0, 5));
      break;
    }
    await new Promise((resolve) => setTimeout(resolve, 20));
  } finally {
    process.off('unhandledRejection', note);
  }
  expect(unhandled).toEqual([]);
});

describe('the records that are kept of a file (record a: bytes 0 to 11, b: 12 to 19, c: 20 to 27)', () => {
  async function kept(excluded: readonly number[], blockBytes = 5) {
    const data = service(blockBytes);
    const file = new DiskFile(OLD, 'q.fa');
    const { sourceId } = await data.addSource(file);
    const { revisionId } = await data.indexSource(sourceId, NUCLEOTIDE);
    return { data, file, revisionId: (await data.reviseDataset(revisionId, excluded)).revisionId };
  }

  it('are checked at the press by the first block that holds them (blocks of 5 bytes), and the whole file beside the run', async () => {
    const left = await kept([0]);
    // The first block holds only record a, which the run input does not hold: the press passes, the check beside the run fails.
    left.file.now = OLD.replace('>a', '>x');
    const rest = await left.data.checkRunInput([left.revisionId]);
    await expect(left.data.checkFiles(rest)).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    // Record b starts in the third block.
    const read = await kept([0]);
    read.file.now = OLD.replace('>b', '>x');
    await expect(read.data.checkRunInput([read.revisionId])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
  });

  it('are read whole beside the run at the first press too, which tells a file that grew apart (Firefox cuts its blocks)', async () => {
    const { data, file, revisionId } = await kept([1]);
    file.now = `${OLD}>d\nACGT\n`;
    const { bytes, toCheck } = await data.buildRunInput([revisionId]);
    expect(decoder.decode(bytes)).toBe('>a\nACGTACGT\n>c\nTTTT\n');
    await expect(data.checkFiles(toCheck ?? [])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
    await expect(data.buildRunInput([revisionId])).rejects.toThrow(changedFileMessage('q.fa', 'card'));
  });

  it('where none is kept, the file is not read', async () => {
    const { data, file, revisionId } = await kept([0, 1, 2]);
    file.refuse = 'all';
    expect(await data.checkRunInput([revisionId])).toEqual([]);
  });

  it('read each block that they touch once, where two of them share it', async () => {
    // In blocks of 8, b and c share the third block (bytes 16 to 23).
    const { data, file, revisionId } = await kept([0], 8);
    let reads = 0;
    const slice = file.slice.bind(file);
    file.slice = (start, end) => {
      reads++;
      return slice(start, end);
    };
    const counted = async <T>(read: () => Promise<T>): Promise<[T, number]> => {
      reads = 0;
      const value = await read();
      return [value, reads];
    };
    const [input, built] = await counted(() => data.buildRunInput([revisionId]));
    expect([decoder.decode(input.bytes), built]).toEqual(['>b\nGGCC\n>c\nTTTT\n', 3]);
    const [rest, pressed] = await counted(() => data.checkRunInput([revisionId]));
    expect([pressed, rest]).toEqual([1, input.toCheck]);
    // Beside the run, the whole file as one stream: no part of it.
    expect((await counted(() => data.checkFiles(rest)))[1]).toBe(0);
  });
});

it('is changed where it now ends at the end of a block', async () => {
  const data = service(5);
  const file = new DiskFile(OLD, 'q.fa');
  const { sourceId } = await data.addSource(file);
  await data.indexSource(sourceId, NUCLEOTIDE);
  const asRead = await data.givenFile(sourceId);
  // Its card gone, each check reads the file anew (a kept source's file found changed is not read again).
  await data.dropSource(sourceId);
  for (const cut of [0, 5, 10, 25]) {
    file.now = OLD.slice(0, cut);
    await expect(data.checkFiles([asRead]), `${cut} bytes`).rejects.toThrow(changedFileMessage('q.fa', 'card'));
  }
  file.now = OLD;
  await data.checkFiles([asRead]);
});

it('is checked beside the run by its length alone where the page read none of it (a file too large to search)', async () => {
  const data = service(5);
  const file = new DiskFile(OLD, 'big.fa');
  await data.checkFiles([{ file }]);
  // The engine reads it as the browser gives it: the bytes of the same length are its input.
  file.now = OLD.replace('>a', '>x');
  await data.checkFiles([{ file }]);
  for (const now of [`${OLD}>d\nACGT\n`, OLD.slice(0, 20), '']) {
    file.now = now;
    await expect(data.checkFiles([{ file }]), `${now.length} bytes`).rejects.toThrow(changedFileMessage('big.fa', 'card'));
  }
});

it('reads the file again beside a run into a buffer that the stream hands back, not a new one for each part', async () => {
  // A new buffer for each part of the stream (64 KiB in Firefox) held about 150 MB more in Firefox for a file of 948 MB (FF14).
  const data = service(5);
  const file = new DiskFile(OLD, 'q.fa');
  const { sourceId } = await data.addSource(file);
  const { revisionId } = await data.indexSource(sourceId, NUCLEOTIDE);
  const kept = (await data.reviseDataset(revisionId, [0])).revisionId;
  // "Make database" of the file, and a search of records b and c of it.
  const asRead = [await data.givenFile(sourceId), ...(await data.checkRunInput([kept]))];
  expect(asRead).toHaveLength(2);
  file.buffers.given = file.buffers.none = 0;
  await data.checkFiles(asRead);
  // The whole file each time: 4 parts of 7 bytes and its end.
  expect(file.buffers).toEqual({ given: 2 * (4 + 1), none: 0 });
});

it('stops reading the file as a stream at the first block that changed', async () => {
  const file = new DiskFile(OLD, 'q.fa');
  const asRead = await new SourceFile(file, 5, true).asRead();
  file.now = OLD.replace('>a', '>x');
  const bytes = new TextEncoder().encode(file.now);
  let pulled = 0;
  let cancelled = false;
  // A stream that reads 7 bytes each time that it is asked for more, and that is not one of bytes (it gives its own parts).
  file.stream = () =>
    new ReadableStream<Uint8Array<ArrayBuffer>>(
      {
        pull: (controller) => {
          const at = 7 * pulled++;
          if (at >= bytes.length) return controller.close();
          controller.enqueue(bytes.slice(at, at + 7));
        },
        cancel: () => {
          cancelled = true;
        },
      },
      { highWaterMark: 0 },
    );
  await expect(SourceFile.of(asRead).unchanged()).rejects.toThrow(changedFileMessage('q.fa', 'card'));
  expect([pulled, cancelled]).toEqual([1, true]);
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
