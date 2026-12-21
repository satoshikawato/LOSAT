// The digests of a file's blocks (source-file.ts) cost the time of reading each byte once more: a file that LOSAT unpacked is in
// memory and cannot change, so none is made of it.
import { expect, it, vi } from 'vitest';
import { blockDigest } from 'losat';
import { SourceFile } from '../../src/infra/data/source-file';

vi.mock('losat', async (importOriginal) => {
  const losat = await importOriginal<typeof import('losat')>();
  return { ...losat, blockDigest: vi.fn(losat.blockDigest) };
});

it('makes the digests of the blocks of a file on the disk, and none of a file that LOSAT unpacked', async () => {
  const file = new File(['>a\nACGTACGT\n>b\nGGCC\n'], 'q.fa');
  const made: number[] = [];
  for (const onDisk of [false, true]) {
    vi.mocked(blockDigest).mockClear();
    const read = new SourceFile(file, 5, onDisk);
    for await (const block of read.blocks()) void block;
    await read.whole();
    await read.ranges([[3, 11]]);
    await read.unchanged();
    made.push(vi.mocked(blockDigest).mock.calls.length);
  }
  // Four blocks, read four times; the range is in three of them.
  expect(made).toEqual([0, 15]);
});
