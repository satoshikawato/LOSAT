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
  const comparing = comparingOver(() => {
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
  return { ...comparing, counts };
}

it('keeps a worker for the next reading', async () => {
  const { compare, counts } = workers();
  for (let i = 0; i < 3; i++) expect(await compare(local, read)).toEqual([local.name]);
  expect(counts).toEqual({ started: 1, ended: 0 });
});

it('ends the worker of a reading that is stopped, and starts another in its place', async () => {
  const { compare, counts } = workers();
  const stop = new AbortController();
  const hung = Array.from({ length: MAX_COMPARES }, () => compare(never, read, stop.signal));
  const next = compare(local, read);
  await settle();
  stop.abort(new Error('cancelled'));
  for (const reading of hung) await expect(reading).rejects.toThrow('cancelled');
  expect(await next).toEqual([local.name]);
  expect(counts).toEqual({ started: 2 * MAX_COMPARES, ended: MAX_COMPARES });
});

it('keeps the idle worker when another reading is stopped, and has as many ready as before', async () => {
  const { compare, compareFirst, prepare, counts } = workers();
  prepare();
  const stop = new AbortController();
  const hung = compareFirst(never, read, stop.signal);
  await settle();
  stop.abort(new Error('cancelled'));
  await expect(hung).rejects.toThrow('cancelled');
  expect(counts).toEqual({ started: MAX_COMPARES + 1, ended: 1 });
  await Promise.all(Array.from({ length: MAX_COMPARES }, () => compare(local, read)));
  expect(counts).toEqual({ started: MAX_COMPARES + 1, ended: 1 });
});

it('starts none in the place of a stopped one where as many are ready', async () => {
  const { compareFirst, prepare, counts } = workers();
  const stop = new AbortController();
  const hung = compareFirst(never, read, stop.signal);
  await settle();
  prepare();
  stop.abort(new Error('cancelled'));
  await expect(hung).rejects.toThrow('cancelled');
  expect(counts).toEqual({ started: MAX_COMPARES + 1, ended: 1 });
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

it('takes a reading that is stopped while it waits out of the line', async () => {
  const { compare } = workers();
  const running = new AbortController();
  const hung = Array.from({ length: MAX_COMPARES }, () => compare(never, read, running.signal));
  const stop = new AbortController();
  const waiting = compare(never, read, stop.signal);
  stop.abort(new Error('left'));
  await expect(waiting).rejects.toThrow('left');
  running.abort(new Error('cancelled'));
  await Promise.allSettled(hung);
  // Every place is free again: one that the stopped reading had taken with it would be missing here.
  const last = new AbortController();
  const others = Array.from({ length: MAX_COMPARES - 1 }, () => compare(never, read, last.signal));
  expect(await compare(local, read)).toEqual([local.name]);
  last.abort(new Error('done'));
  await Promise.allSettled(others);
});

it('has a place for the first readings of files beside those of the runs', async () => {
  const { compare, compareFirst } = workers();
  const stop = new AbortController();
  const long = [compareFirst(never, read, stop.signal), compareFirst(local, read)];
  for (let i = 0; i < 3; i++) expect(await Promise.all([compare(local, read), compare(local, read)])).toEqual([[local.name], [local.name]]);
  let ended = false;
  void long[1]!.then(() => (ended = true));
  await settle();
  expect(ended).toBe(false);
  stop.abort(new Error('removed'));
  await expect(long[0]).rejects.toThrow('removed');
  expect(await long[1]).toEqual([local.name]);
});

it('takes the workers that were ready before', async () => {
  const { compare, prepare, counts } = workers();
  prepare();
  expect(counts.started).toBe(MAX_COMPARES);
  await Promise.all(Array.from({ length: MAX_COMPARES }, () => compare(local, read)));
  expect(counts).toEqual({ started: MAX_COMPARES, ended: 0 });
});
