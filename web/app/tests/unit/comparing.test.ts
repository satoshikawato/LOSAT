// The compare workers (infra/data-worker/comparing.ts) over pairs of endpoints in place of workers.
import { expect, it } from 'vitest';
import { COMPARE_METHODS, type CompareService } from '../../src/infra/data-worker/compare-service';
import { comparingOver, MAX_COMPARES } from '../../src/infra/data-worker/comparing';
import { serveRpc } from '../../src/infra/data-worker/rpc';
import { endpointPair } from './support/hashing';
import { settle } from './support/wait';

const read = { blockBytes: 8, marks: [] };
const never = new File([], 'share.fa');
const local = new File([], 'local.fa');

function workers(service: CompareService = { compare: (file) => (file.name === never.name ? new Promise(() => undefined) : Promise.resolve([file.name])) }) {
  const counts = { started: 0, ended: 0 };
  const compare = comparingOver(() => {
    counts.started++;
    const { ends, stop } = endpointPair();
    serveRpc(ends[1], service, COMPARE_METHODS);
    return Object.assign(ends[0], {
      terminate: () => {
        counts.ended++;
        stop();
      },
    });
  });
  return { compare, counts };
}

it('keeps a worker for the next reading', async () => {
  const { compare, counts } = workers();
  for (let i = 0; i < 3; i++) expect(await compare(local, read)).toEqual([local.name]);
  expect(counts).toEqual({ started: 1, ended: 0 });
});

it('ends the worker of a reading that is stopped, and takes a new one for the next', async () => {
  const { compare, counts } = workers();
  const stop = new AbortController();
  const hung = Array.from({ length: MAX_COMPARES }, () => compare(never, read, stop.signal));
  const next = compare(local, read);
  await settle();
  stop.abort(new Error('cancelled'));
  for (const reading of hung) await expect(reading).rejects.toThrow('cancelled');
  expect(await next).toEqual([local.name]);
  expect(counts).toEqual({ started: MAX_COMPARES + 1, ended: MAX_COMPARES });
});

it('takes a new worker after a reading that failed', async () => {
  let calls = 0;
  const { compare, counts } = workers({ compare: async () => (calls++ === 0 ? Promise.reject(new RangeError('no memory')) : []) });
  await expect(compare(local, read)).rejects.toThrow('no memory');
  expect(await compare(local, read)).toEqual([]);
  expect(counts).toEqual({ started: 2, ended: 1 });
});

it('starts no worker for a reading that is stopped at once', async () => {
  const { compare, counts } = workers();
  const stop = new AbortController();
  const stopped = compare(never, read, stop.signal);
  stop.abort(new Error('cancelled'));
  await expect(stopped).rejects.toThrow('cancelled');
  expect(await compare(local, read)).toEqual([local.name]);
  expect(counts).toEqual({ started: 1, ended: 0 });
});

it('ends the idle workers with one whose reading failed', async () => {
  const { compare, counts } = workers({ compare: (file) => (file.name === never.name ? settle().then(() => Promise.reject(new RangeError('no memory'))) : Promise.resolve([])) });
  const failing = compare(never, read);
  await compare(local, read);
  await expect(failing).rejects.toThrow('no memory');
  expect(counts).toEqual({ started: 2, ended: 2 });
});
