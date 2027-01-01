// A run input that comes out shorter than its ranges is LOSAT's failure and never searched: the engine accepts any records of
// an assembled input (runtime.ts), so nothing after DataService.buildRunInput would notice it.
import { isUnavailable } from 'losat';
import { expect, it, vi } from 'vitest';
import { testData } from './support/services';

vi.mock('../../src/infra/data/run-input', async (importOriginal) => {
  const real = await importOriginal<typeof import('../../src/infra/data/run-input')>();
  return { ...real, readWhole: async (...given: Parameters<typeof real.readWhole>) => (await real.readWhole(...given)).slice(0, 8) };
});

it("refuses a run input that lacks bytes, as LOSAT's own failure", async () => {
  const data = testData();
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
