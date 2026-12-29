// A run input that comes out shorter than its ranges is LOSAT's failure and never searched: the engine accepts any records of
// an assembled input (runtime.ts), so nothing after DataService.buildRunInput would notice it.
import { isUnavailable, sha256Hex } from 'losat';
import { expect, it, vi } from 'vitest';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { NodeInflater } from './support/node-inflater';

vi.mock('../../src/infra/data/run-input', async (importOriginal) => {
  const real = await importOriginal<typeof import('../../src/infra/data/run-input')>();
  return { ...real, readWhole: async (...given: Parameters<typeof real.readWhole>) => (await real.readWhole(...given)).slice(0, 8) };
});

it("refuses a run input that lacks bytes, as LOSAT's own failure", async () => {
  let token = 0;
  const data = new DataService({
    session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker: new FakeInputChecker(),
    letters: new FakeLetterReader(),
    digest: sha256Hex,
    newToken: () => `token-${++token}`,
  });
  const index = async (text: string) => {
    const { sourceId } = await data.addSource(new File([text], 'x.fa'));
    return (await data.indexSource(sourceId, { program: 'blastn', role: 'query', dataLoaders: true, parseDeflines: false })).revisionId;
  };
  const [a, b] = [await index('>a\nACGT\n'), await index('>b\nGG\n')];
  expect((await data.buildRunInput([a])).bytes).toHaveLength(8);
  const refused = await data.buildRunInput([a, b]).catch((error: unknown) => error);
  expect(isUnavailable(refused)).toBe(true);
  expect(refused).toMatchObject({ message: 'LOSAT put together 8 of the 14 bytes of the input' });
});
