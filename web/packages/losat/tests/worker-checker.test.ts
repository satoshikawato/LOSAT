// WorkerInputChecker (src/infra/reactor/worker-checker.ts): a check of an input in a worker of its own, which is ended on every
// way out: the verdict, a refusal, each failure and the caller's abort. With fake workers; the worker's side is
// check-worker.test.ts, and the browsers run the real one (web/app/tests/e2e).
import { describe, expect, it } from 'vitest';
import type { FastaReader } from '../src/domain/dataset.ts';
import { EngineAllocationError, EngineStoppedError, isOutOfMemory } from '../src/infra/reactor/abi.ts';
import { ReactorInputChecker } from '../src/infra/reactor/checker.ts';
import { BlobRanges, BlobSource } from '../src/infra/reactor/input-source.ts';
import { MAX_CHECKS, WorkerInputChecker, type CheckAnswer, type CheckCommand, type SourceChecker } from '../src/infra/reactor/worker-checker.ts';
import type { LifeLocks } from '../src/infra/worker-life.ts';
import { isUnavailable, UnavailableError } from '../src/ports/engine.ts';

const READER: FastaReader = { program: 'blastn', role: 'query', dataLoaders: false, parseDeflines: false };
const MODULE = {} as WebAssembly.Module;
const UNREAD = 'LOSAT could not start its engine (the browser could not pass a message, which can happen when memory runs out)';
const DROPPED = new Error('the source was dropped');

class FakeWorker {
  readonly posted: CheckCommand[] = [];
  terminated = 0;
  onmessage: ((event: MessageEvent<CheckAnswer | null>) => void) | null = null;
  onerror: ((event: ErrorEvent) => void) | null = null;
  onmessageerror: (() => void) | null = null;

  constructor(private readonly refusal?: unknown) {}

  postMessage(command: CheckCommand): void {
    if (this.refusal !== undefined) throw this.refusal;
    this.posted.push(command);
  }

  terminate(): void {
    this.terminated++;
  }

  answer(answer: CheckAnswer | null): void {
    this.onmessage?.({ data: answer } as MessageEvent<CheckAnswer>);
  }

  /** An error event, whose default is to be prevented; without a message, that of a script that does not load. */
  error(message?: string): boolean {
    let prevented = false;
    this.onerror?.({ ...(message === undefined ? {} : { message }), preventDefault: () => (prevented = true) } as unknown as ErrorEvent);
    return prevented;
  }

  /** Ended, once, and nothing that it sends is heard. */
  get ended(): boolean {
    return this.terminated === 1 && this.onmessage === null && this.onerror === null && this.onmessageerror === null;
  }
}

/** Locks that a test releases: a request waits until its name is released, or its signal is given. */
class FakeLocks implements LifeLocks {
  readonly waiting = new Map<string, () => unknown>();

  request(name: string, { signal }: { readonly signal?: AbortSignal }, callback: () => unknown): Promise<unknown> {
    return new Promise((resolve, reject) => {
      this.waiting.set(name, () => resolve(callback()));
      signal?.addEventListener('abort', () => {
        this.waiting.delete(name);
        reject(signal.reason);
      });
    });
  }
}

const source = () => new BlobSource(new BlobRanges([{ blob: new Blob(['>a\nACGT\n']), start: 0, end: 8 }], 4), () => new Uint8Array());
const rejection = (promise: Promise<unknown>) => promise.then((value) => Promise.reject(new Error(`resolved: ${JSON.stringify(value)}`)), (error: unknown) => error);
/** Lets every promise that can settle now settle. */
const settled = () => new Promise((resolve) => setTimeout(resolve, 0));

/** A checker whose workers are `workers`, in order, and then new ones; `created` are those that it started. */
function checkerOf(workers: FakeWorker[] = [], module = async () => MODULE) {
  const created: FakeWorker[] = [];
  const locks = new FakeLocks();
  const createWorker = () => {
    const worker = workers[created.length] ?? new FakeWorker();
    created.push(worker);
    return worker as unknown as Worker;
  };
  return { checker: new WorkerInputChecker(module, createWorker, locks), created, locks };
}

/** A check whose worker has its command. */
async function begun(worker = new FakeWorker(), stop?: AbortSignal) {
  const { checker, locks } = checkerOf([worker]);
  const input = source();
  const check = checker.check(READER, input, stop);
  check.catch(() => undefined);
  await settled();
  return { worker, check, input, locks };
}

describe('WorkerInputChecker', () => {
  it('has the form of ReactorInputChecker, which reads a source on its own thread', () => {
    const checkers: SourceChecker[] = [checkerOf().checker, new ReactorInputChecker(() => Promise.reject(new Error('unused')))];
    expect(checkers).toHaveLength(2);
  });

  it('gives a worker of its own the module and the ranges, and ends it with the verdict', async () => {
    const { worker, check, input, locks } = await begun();
    const { columns } = input.ranges;
    expect(worker.posted).toEqual([{ reader: READER, module: MODULE, ranges: columns, windowBytes: 4 }]);
    expect(worker.posted[0]!.module).toBe(MODULE);
    worker.answer({ type: 'started', lifeLock: 'life' });
    expect([...locks.waiting.keys()]).toEqual(['life']);
    expect(worker.terminated).toBe(0);
    worker.answer({ type: 'checked', check: { ok: true, records: { count: 2 }, readerError: 'the reader stopped' } });
    expect(worker.ended).toBe(true);
    // Nothing waits for its lock any more.
    expect(locks.waiting.size).toBe(0);
    expect(await check).toEqual({ ok: true, records: { count: 2 }, readerError: 'the reader stopped' });
  });

  it("gives the engine's refusal of the input as the verdict", async () => {
    const { worker, check } = await begun();
    worker.answer({ type: 'started' });
    worker.answer({ type: 'checked', check: { ok: false, message: 'query record 1 is refused' } });
    expect(worker.ended).toBe(true);
    expect(await check).toEqual({ ok: false, message: 'query record 1 is refused' });
  });

  it('fails with the error of a read, and tells on the source that it was one and where it began', async () => {
    const { worker, check, input } = await begun();
    worker.answer({ type: 'started' });
    worker.answer({ type: 'failed', name: 'NotReadableError', message: 'gone', outOfMemory: false, unread: 4, readFailed: true });
    expect(worker.ended).toBe(true);
    expect(await rejection(check)).toMatchObject({ name: 'NotReadableError', message: 'gone' });
    expect(input).toMatchObject({ unread: 4, failed: true });
  });

  it('gives an error the class by which its readers know it', async () => {
    const failed = async (name: string, outOfMemory = false) => {
      const { worker, check, input } = await begun();
      worker.answer({ type: 'started' });
      worker.answer({ type: 'failed', name, message: `of ${name}`, outOfMemory, unread: 8, readFailed: false });
      expect(worker.ended).toBe(true);
      expect(input).toMatchObject({ unread: 8, failed: false });
      const error = await rejection(check);
      expect(error).toMatchObject({ name, message: `of ${name}` });
      return error;
    };
    const full = await failed('EngineStoppedError', true);
    expect(full).toBeInstanceOf(EngineStoppedError);
    expect(isOutOfMemory(full)).toBe(true);
    const stopped = await failed('EngineStoppedError');
    expect(stopped).toBeInstanceOf(EngineStoppedError);
    expect(isOutOfMemory(stopped)).toBe(false);
    const allocation = await failed('EngineAllocationError', true);
    expect(allocation).toBeInstanceOf(EngineAllocationError);
    expect(isOutOfMemory(allocation)).toBe(true);
    expect(await failed('RangeError')).toBeInstanceOf(RangeError);
    expect(isUnavailable(await failed('UnavailableError'))).toBe(true);
    const other = await failed('EngineAnswerError');
    expect(isOutOfMemory(other) || isUnavailable(other) || other instanceof RangeError).toBe(false);
  });

  it('is unavailable when the script of the worker does not load', async () => {
    const { worker, check } = await begun();
    expect(worker.error()).toBe(true);
    expect(worker.ended).toBe(true);
    const error = await rejection(check);
    expect(isUnavailable(error)).toBe(true);
    expect(error).toMatchObject({ message: 'LOSAT could not start its engine (its script did not load)' });
  });

  it('fails as a stopped engine when the worker fails after its start', async () => {
    for (const [message, words] of [['Uncaught Error: x', 'Uncaught Error: x'], [undefined, 'an error without a message']] as const) {
      const { worker, check } = await begun();
      worker.answer({ type: 'started' });
      expect(worker.error(message)).toBe(true);
      expect(worker.ended).toBe(true);
      const error = await rejection(check);
      expect(error).toBeInstanceOf(EngineStoppedError);
      expect(error).toMatchObject({ message: `The engine stopped: ${words}`, outOfMemory: false });
    }
  });

  it('fails as a stopped engine when the browser ends the worker without an event: its lock is free then', async () => {
    const { worker, check, locks } = await begun();
    worker.answer({ type: 'started', lifeLock: 'life' });
    locks.waiting.get('life')!();
    expect(worker.ended).toBe(true);
    const error = await rejection(check);
    expect(error).toBeInstanceOf(EngineStoppedError);
    expect(error).toMatchObject({ message: 'The engine stopped: the browser ended its worker' });
  });

  it.each<[string, (worker: FakeWorker) => void]>([
    ['the worker cannot read its command', (worker) => worker.answer({ type: 'unread' })],
    ['a message of the worker cannot be read, as Chromium says it', (worker) => worker.answer(null)],
    ['a message of the worker cannot be read, as WebKit says it', (worker) => worker.onmessageerror?.()],
  ])('is unavailable when %s', async (_, lose) => {
    for (const started of [false, true]) {
      const { worker, check } = await begun();
      if (started) worker.answer({ type: 'started' });
      lose(worker);
      expect(worker.ended).toBe(true);
      const error = await rejection(check);
      expect(isUnavailable(error)).toBe(true);
      expect(error).toMatchObject({ message: UNREAD });
    }
  });

  it('is unavailable when the command cannot be posted, and ends the worker', async () => {
    const { worker, check } = await begun(new FakeWorker(new DOMException('Data cannot be cloned, out of memory.', 'DataCloneError')));
    expect(worker.ended).toBe(true);
    const error = await rejection(check);
    expect(isUnavailable(error)).toBe(true);
    expect(error).toMatchObject({ message: 'LOSAT could not start its engine (Data cannot be cloned, out of memory.)' });
  });

  it('is unavailable when no worker can be made or the module does not load, without a worker; the next check goes on', async () => {
    const refused = new WorkerInputChecker(async () => MODULE, () => {
      throw new DOMException('refused', 'SecurityError');
    }, undefined);
    expect(await rejection(refused.check(READER, source()))).toMatchObject({ name: 'UnavailableError', message: 'LOSAT could not start its engine (refused)' });

    const words = new UnavailableError('LOSAT could not download its engine file');
    const reasons: unknown[] = [words, new Error('no module')];
    const { checker, created } = checkerOf([], () => (reasons.length > 0 ? Promise.reject(reasons.shift()) : Promise.resolve(MODULE)));
    expect(await rejection(checker.check(READER, source()))).toBe(words);
    expect(await rejection(checker.check(READER, source()))).toMatchObject({ name: 'UnavailableError', message: 'LOSAT could not start its engine (no module)' });
    expect(created).toEqual([]);
    const next = checker.check(READER, source());
    await settled();
    created[0]!.answer({ type: 'checked', check: { ok: true, records: { count: 1 } } });
    expect(await next).toEqual({ ok: true, records: { count: 1 } });
  });

  it('ends the worker as soon as the check is aborted, before its script runs and during the check, and rejects with the reason', async () => {
    for (const started of [false, true]) {
      const stop = new AbortController();
      const { worker, check, input, locks } = await begun(new FakeWorker(), stop.signal);
      if (started) worker.answer({ type: 'started', lifeLock: 'life' });
      expect(worker.terminated).toBe(0);
      stop.abort(DROPPED);
      expect(worker.ended).toBe(true);
      expect(locks.waiting.size).toBe(0);
      expect(await rejection(check)).toBe(DROPPED);
      expect(input).toMatchObject({ unread: 0, failed: false });
    }
  });

  it('does nothing at an abort after the answer', async () => {
    const stop = new AbortController();
    const { worker, check } = await begun(new FakeWorker(), stop.signal);
    worker.answer({ type: 'started', lifeLock: 'life' });
    worker.answer({ type: 'checked', check: { ok: true, records: { count: 1 } } });
    stop.abort(DROPPED);
    expect(await check).toEqual({ ok: true, records: { count: 1 } });
    expect(worker.ended).toBe(true);
  });

  it('starts no worker for a check that is aborted before: at its call, or while the module loads', async () => {
    let load!: { resolve: (module: WebAssembly.Module) => void; reject: (error: unknown) => void };
    const { checker, created } = checkerOf([], () => new Promise((resolve, reject) => (load = { resolve, reject })));
    expect(await rejection(checker.check(READER, source(), AbortSignal.abort(DROPPED)))).toBe(DROPPED);
    expect(load).toBeUndefined();
    for (const settle of [() => load.resolve(MODULE), () => load.reject(new Error('no module'))]) {
      const stop = new AbortController();
      const check = rejection(checker.check(READER, source(), stop.signal));
      await settled();
      stop.abort(DROPPED);
      settle();
      expect(await check).toBe(DROPPED);
    }
    expect(created).toEqual([]);
  });

  it('starts a worker once the script of the one before it runs or has failed; an aborted check leaves the queue', async () => {
    const { checker, created } = checkerOf();
    const stop = new AbortController();
    const checks = [undefined, undefined, stop.signal, undefined].map((signal) => checker.check(READER, source(), signal));
    const failures = [rejection(checks[1]!), rejection(checks[2]!)];
    await settled();
    expect(created).toHaveLength(1);
    created[0]!.answer({ type: 'started' });
    await settled();
    // The first check goes on beside the second one's start.
    expect(created).toHaveLength(2);
    expect(created[0]!.terminated).toBe(0);
    stop.abort(DROPPED);
    expect(await failures[1]).toBe(DROPPED);
    expect(created).toHaveLength(2);
    created[1]!.error();
    expect(isUnavailable(await failures[0])).toBe(true);
    await settled();
    expect(created).toHaveLength(3);
    for (const worker of [created[0]!, created[2]!]) worker.answer({ type: 'checked', check: { ok: true, records: { count: 1 } } });
    expect(await Promise.all([checks[0], checks[3]])).toEqual([{ ok: true, records: { count: 1 } }, { ok: true, records: { count: 1 } }]);
    expect(created.map((worker) => worker.ended)).toEqual([true, true, true]);
  });

  it(`has at most ${MAX_CHECKS} workers at once; a check that ends in any way, and one that waits and is aborted, holds no other back`, async () => {
    const { checker, created } = checkerOf();
    const waits = new AbortController();
    const checks = Array.from({ length: MAX_CHECKS + 3 }, (_, i) => checker.check(READER, source(), i === MAX_CHECKS ? waits.signal : undefined));
    const ends = Promise.allSettled(checks);
    const started = async () => {
      await settled();
      for (let i = 0; i < created.length; i++) {
        if (created[i]!.terminated === 0) created[i]!.answer({ type: 'started' });
        await settled();
      }
    };
    await started();
    expect(created).toHaveLength(MAX_CHECKS);
    waits.abort(DROPPED);
    expect(await rejection(checks[MAX_CHECKS]!)).toBe(DROPPED);
    expect(created).toHaveLength(MAX_CHECKS);
    created[3]!.answer({ type: 'failed', name: 'Error', message: 'x', outOfMemory: false, unread: 0, readFailed: false });
    await started();
    expect(created).toHaveLength(MAX_CHECKS + 1);
    created[0]!.answer({ type: 'checked', check: { ok: false, message: 'refused' } });
    await started();
    expect(created).toHaveLength(MAX_CHECKS + 2);
    for (const worker of created) if (worker.terminated === 0) worker.answer({ type: 'checked', check: { ok: true, records: { count: 1 } } });
    expect((await ends).filter(({ status }) => status === 'rejected')).toHaveLength(2);
    expect(created.every((worker) => worker.ended)).toBe(true);
  });

  it('answers 200 checks asked for together, each of its own worker, one start after the other', async () => {
    const { checker, created } = checkerOf();
    const checks = Array.from({ length: 200 }, () => checker.check(READER, source()));
    for (let i = 0; i < checks.length; i++) {
      await settled();
      expect(created).toHaveLength(i + 1);
      created[i]!.answer({ type: 'started' });
      created[i]!.answer({ type: 'checked', check: { ok: true, records: { count: i } } });
    }
    expect(await Promise.all(checks)).toEqual(checks.map((_, i) => ({ ok: true, records: { count: i } })));
    expect(created).toHaveLength(200);
    expect(created.every((worker) => worker.ended)).toBe(true);
  });
});
