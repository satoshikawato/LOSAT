// WorkerInputChecker (src/infra/reactor/worker-checker.ts): the checks of inputs in workers that take one after another, and how
// each worker ends: with each failure and the caller's abort, and without a check that waits. With fake workers; the worker's
// side is check-worker.test.ts, and the browsers run the real one (web/app/tests/e2e).
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { FastaReader } from '../src/domain/dataset.ts';
import { loadInWorker } from '../src/infra/engine-worker/module-loader.ts';
import { EngineAllocationError, EngineStoppedError, isOutOfMemory } from '../src/infra/reactor/abi.ts';
import { ReactorInputChecker } from '../src/infra/reactor/checker.ts';
import { DOWNLOAD_STALL_MS } from '../src/infra/reactor/download.ts';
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
  started = false;
  /** How many checks it has answered. */
  answered = 0;
  onmessage: ((event: MessageEvent<CheckAnswer | null>) => void) | null = null;
  onerror: ((event: ErrorEvent) => void) | null = null;
  onmessageerror: (() => void) | null = null;

  /** Whether it says that it begins a check that it is given; a worker that has ended unseen does not. */
  begins = true;

  /** `refusal`: what the browser throws at a post of a command of the type `refused`. */
  constructor(private readonly refusal?: unknown, private readonly refused: CheckCommand['type'] = 'check') {}

  postMessage(command: CheckCommand): void {
    if (this.refusal !== undefined && command.type === this.refused) throw this.refusal;
    this.posted.push(command);
    if (command.type === 'check' && this.begins) this.answer({ type: 'begun' });
  }

  /** The checks that it was given. */
  get checks(): number {
    return this.posted.filter(({ type }) => type === 'check').length;
  }

  terminate(): void {
    this.terminated++;
  }

  /** Whether it has a check to answer. */
  get busy(): boolean {
    return this.terminated === 0 && this.checks > this.answered;
  }

  answer(answer: CheckAnswer | null): void {
    if (answer?.type === 'started') this.started = true;
    if (answer?.type === 'checked') this.answered++;
    this.onmessage?.({ data: answer } as MessageEvent<CheckAnswer>);
  }

  /** Its script runs, and it holds a lock of its own. */
  start(): void {
    this.answer({ type: 'started', lifeLock: `life ${everyWorker.indexOf(this)}` });
  }

  /** The verdict on an input of `count` records. */
  accept(count = 1, grown = false): void {
    this.answer({ type: 'checked', check: { ok: true, records: { count } }, grown, unread: 0 });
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

const everyWorker: FakeWorker[] = [];
/** Fails the starts that go on: workers start one after the other, those of other checkers too. */
async function endStarts(): Promise<void> {
  for (let worker: FakeWorker | undefined; (worker = everyWorker.find(({ started, terminated }) => !started && terminated === 0)) !== undefined; ) {
    worker.error();
    await settled();
  }
  everyWorker.length = 0;
}
afterEach(endStarts);

/** A checker whose workers are `workers`, in order, and then new ones; `created` are those that it started. */
function checkerOf(workers: FakeWorker[] = [], module = async () => MODULE, without?: 'without Web Locks') {
  const created: FakeWorker[] = [];
  const locks = new FakeLocks();
  const createWorker = () => {
    const worker = workers[created.length] ?? new FakeWorker();
    created.push(worker);
    everyWorker.push(worker);
    return worker as unknown as Worker;
  };
  if (without !== undefined) vi.stubGlobal('navigator', {});
  const checker = new WorkerInputChecker(module, createWorker, without === undefined ? locks : undefined);
  vi.unstubAllGlobals();
  return { checker, created, locks };
}

/** A check whose worker starts; with `started`, its script runs, and it has the check. */
async function begun({ worker = new FakeWorker(), stop, started = true }: { worker?: FakeWorker; stop?: AbortSignal; started?: boolean } = {}) {
  await endStarts();
  const { checker, locks, created } = checkerOf([worker]);
  const input = source();
  const check = checker.check(READER, input, stop);
  check.catch(() => undefined);
  await settled();
  if (started) worker.answer({ type: 'started', lifeLock: 'life' });
  await settled();
  return { worker, check, input, locks, checker, created };
}

/** After a worker was lost: one other has started, which takes the next check. */
async function replaced({ checker, created }: { readonly checker: WorkerInputChecker; readonly created: readonly FakeWorker[] }): Promise<void> {
  await settled();
  expect(created).toHaveLength(2);
  const fresh = created[1]!;
  fresh.answer({ type: 'started', lifeLock: 'of the next' });
  await settled();
  const next = checker.check(READER, source());
  expect(fresh.checks).toBe(1);
  fresh.accept(5);
  expect(await next).toEqual({ ok: true, records: { count: 5 } });
  expect(fresh.terminated).toBe(0);
  await settled();
  expect(created).toHaveLength(2);
}

describe('WorkerInputChecker', () => {
  it('has the form of ReactorInputChecker, which reads a source on its own thread', () => {
    const checkers: SourceChecker[] = [checkerOf().checker, new ReactorInputChecker(() => Promise.reject(new Error('unused')))];
    expect(checkers).toHaveLength(2);
  });

  it('gives a worker the module, then the ranges of one check after another, and keeps it', async () => {
    const { worker, check, input, locks, checker, created } = await begun({ started: false });
    const { columns } = input.ranges;
    expect(worker.posted).toEqual([{ type: 'open', module: MODULE }]);
    expect(worker.posted[0]).toHaveProperty('module', MODULE);
    worker.answer({ type: 'started', lifeLock: 'life' });
    await settled();
    expect(worker.posted.slice(1)).toEqual([{ type: 'check', reader: READER, ranges: columns, windowBytes: 4, shared: expect.any(SharedArrayBuffer) }]);
    expect([...locks.waiting.keys()]).toEqual(['life']);
    worker.answer({ type: 'checked', check: { ok: true, records: { count: 2 }, readerError: 'the reader stopped' }, grown: false, unread: 0 });
    expect(await check).toEqual({ ok: true, records: { count: 2 }, readerError: 'the reader stopped' });
    const refused = checker.check({ ...READER, role: 'subject' }, source());
    // It is ready: no wait.
    expect(worker.posted[2]).toMatchObject({ type: 'check', reader: { role: 'subject' } });
    worker.answer({ type: 'checked', check: { ok: false, message: 'subject record 1 is refused' }, grown: false, unread: 0 });
    expect(await refused).toEqual({ ok: false, message: 'subject record 1 is refused' });
    const last = checker.check(READER, source());
    worker.accept(3);
    expect(await last).toEqual({ ok: true, records: { count: 3 } });
    await settled();
    expect(created).toHaveLength(1);
    expect(worker.terminated).toBe(0);
    expect([...locks.waiting.keys()]).toEqual(['life']);
  });

  it("says after a verdict how far this thread read the input: as far as the worker's engine asked", async () => {
    const { worker, checker } = await begun();
    worker.accept();
    for (const unread of [8, 4, 0]) {
      const input = source();
      const check = checker.check(READER, input);
      worker.answer({ type: 'checked', check: { ok: false, message: 'refused' }, grown: false, unread });
      await check;
      expect(input.unread).toBe(unread);
    }
  });

  it("reads the input ahead by the read of its ranges, not by the Blob's own, and fails with its error", async () => {
    const { worker, checker } = await begun();
    worker.accept();
    const text = '>a\nACGTACGT\n';
    const changed = new Error('the file was changed');
    const blob = new Blob([text]);
    vi.spyOn(blob, 'slice').mockImplementation(() => { throw new Error("the Blob's own read"); });
    const read = async (start: number, end: number) => {
      if (start >= 4) throw changed;
      return new TextEncoder().encode(text.slice(start, end));
    };
    const input = new BlobSource(new BlobRanges([{ blob, start: 0, end: text.length, read }], 4));
    const check = checker.check(READER, input);
    const { shared } = worker.posted.at(-1) as Extract<CheckCommand, { type: 'check' }>;
    await vi.waitFor(() => expect([...new Int32Array(shared!, 0, 2)]).toEqual([1, 2]));
    worker.answer({ type: 'failed', name: 'Error', message: 'the input could not be read', outOfMemory: false, unread: 4, readFailed: true });
    expect(await rejection(check)).toBe(changed);
    expect(input).toMatchObject({ unread: 4, failed: true });
  });

  it('ends a worker whose engine has grown when no check waits, and has a new one ready', async () => {
    const state = await begun();
    state.worker.accept(1, true);
    expect(state.worker.ended).toBe(true);
    // Nothing waits for its lock any more.
    expect(state.locks.waiting.size).toBe(0);
    expect(await state.check).toEqual({ ok: true, records: { count: 1 } });
    await replaced(state);
  });

  it('gives a worker whose engine has grown the checks that wait, and ends it after them', async () => {
    const { worker, check, checker, created } = await begun();
    const waits = [checker.check(READER, source()), checker.check(READER, source())];
    await settled();
    expect(created).toHaveLength(2);
    worker.accept(1, true);
    worker.accept(2, true);
    expect(worker.checks).toBe(3);
    expect(worker.terminated).toBe(0);
    worker.accept(3, true);
    expect(worker.ended).toBe(true);
    expect((await Promise.all([check, ...waits])).map((answer) => answer.ok && answer.records.count)).toEqual([1, 2, 3]);
    // The one that started meanwhile is the next that is ready.
    created[1]!.start();
    await settled();
    expect(created).toHaveLength(2);
    expect(created[1]!.terminated).toBe(0);
  });

  it('has a worker ready for the first check when it was prepared, once', async () => {
    const { checker, created } = checkerOf();
    checker.prepare();
    checker.prepare();
    await settled();
    expect(created).toHaveLength(1);
    created[0]!.start();
    await settled();
    checker.prepare();
    const check = checker.check(READER, source());
    expect(created[0]!.checks).toBe(1);
    created[0]!.accept();
    expect(await check).toMatchObject({ ok: true });
    await settled();
    expect(created).toHaveLength(1);
  });

  it('fails no check when the worker that it was to have ready does not start; the next check starts one', async () => {
    const { checker, created } = checkerOf();
    checker.prepare();
    await settled();
    created[0]!.error();
    await settled();
    expect(created).toHaveLength(1);
    const check = checker.check(READER, source());
    await settled();
    expect(created).toHaveLength(2);
    created[1]!.start();
    await settled();
    created[1]!.accept();
    expect(await check).toMatchObject({ ok: true });
  });

  it.each<[string, (worker: FakeWorker, locks: FakeLocks) => void]>([
    ['the browser ends it', (_, locks) => locks.waiting.get('life')!()],
    ['it has an error', (worker) => worker.error('Uncaught Error: x')],
    ['it cannot read a message', (worker) => worker.answer({ type: 'unread' })],
  ])('drops a worker without a check when %s: no check fails, and the next one starts a worker', async (_, lose) => {
    const { worker, check, checker, created, locks } = await begun();
    worker.accept();
    expect(await check).toMatchObject({ ok: true });
    lose(worker, locks);
    expect(worker.ended).toBe(true);
    // Not at once: the browser may have no memory for it.
    await settled();
    expect(created).toHaveLength(1);
    const next = checker.check(READER, source());
    await settled();
    expect(created).toHaveLength(2);
    created[1]!.answer({ type: 'started', lifeLock: 'of the next' });
    await settled();
    created[1]!.accept(2);
    expect(await next).toEqual({ ok: true, records: { count: 2 } });
    // It stays, as after any check.
    expect(created[1]!.terminated).toBe(0);
  });

  it('drops the worker without a check while others have one: the first of them that is free stays', async () => {
    const { worker, check, checker, created, locks } = await begun();
    const beside = checker.check(READER, source());
    await settled();
    created[1]!.answer({ type: 'started', lifeLock: 'beside' });
    await settled();
    worker.accept(1);
    expect(await check).toMatchObject({ ok: true });
    locks.waiting.get('life')!();
    await settled();
    expect(created.map(({ terminated }) => terminated)).toEqual([1, 0]);
    created[1]!.accept(2);
    expect(await beside).toEqual({ ok: true, records: { count: 2 } });
    await settled();
    expect(created.map(({ terminated }) => terminated)).toEqual([1, 0]);
  });

  describe.each<[string, 'without Web Locks' | undefined, CheckAnswer]>([
    ['the worker could take no lock', undefined, { type: 'started' }],
    ['the checker has no Web Locks', 'without Web Locks', { type: 'started', lifeLock: 'life' }],
  ])('where the end of a worker is not seen, as %s', (_, without, started) => {

    it('keeps no worker without a check, one that was prepared too', async () => {
      const { checker, created } = checkerOf([], undefined, without);
      checker.prepare();
      await settled();
      created[0]!.answer(started);
      await settled();
      expect(created).toHaveLength(1);
      expect(created[0]!.ended).toBe(true);
      for (let count = 1; count < 4; count++) {
        const check = checker.check(READER, source());
        await settled();
        expect(created).toHaveLength(count + 1);
        created[count]!.answer(started);
        await settled();
        created[count]!.accept(count);
        expect(await check).toEqual({ ok: true, records: { count } });
        expect(created[count]!.ended).toBe(true);
        await settled();
        expect(created).toHaveLength(count + 1);
      }
    });

    it('gives a worker the checks that wait, and starts another one after a failure only for those', async () => {
      const { checker, created } = checkerOf([], undefined, without);
      const checks = Array.from({ length: 3 }, () => checker.check(READER, source()));
      const failure = rejection(checks[1]!);
      await settled();
      created[0]!.answer(started);
      await settled();
      created[0]!.accept(1);
      created[0]!.error('Uncaught Error: x');
      expect(await failure).toBeInstanceOf(EngineStoppedError);
      await settled();
      // The start of the second goes on.
      expect(created).toHaveLength(2);
      created[1]!.answer(started);
      await settled();
      created[1]!.error('Uncaught Error: y');
      expect(await rejection(checks[2]!)).toBeInstanceOf(EngineStoppedError);
      expect(await checks[0]).toEqual({ ok: true, records: { count: 1 } });
      await settled();
      expect(created).toHaveLength(2);
      expect(created.every((worker) => worker.ended)).toBe(true);
    });
  });

  it('fails with the error of a read, and tells on the source that it was one and where it began', async () => {
    const state = await begun();
    const { worker, check, input } = state;
    worker.answer({ type: 'failed', name: 'NotReadableError', message: 'gone', outOfMemory: false, unread: 4, readFailed: true });
    expect(worker.ended).toBe(true);
    expect(await rejection(check)).toMatchObject({ name: 'NotReadableError', message: 'gone' });
    expect(input).toMatchObject({ unread: 4, failed: true });
    await replaced(state);
  });

  it('gives an error the class by which its readers know it', async () => {
    const failed = async (name: string, outOfMemory = false) => {
      const { worker, check, input } = await begun();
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
    const { worker, check, created } = await begun({ started: false });
    expect(worker.error()).toBe(true);
    expect(worker.ended).toBe(true);
    const error = await rejection(check);
    expect(isUnavailable(error)).toBe(true);
    expect(error).toMatchObject({ message: 'LOSAT could not start its engine (its script did not load)' });
    // Not again and again: the next check asks.
    await settled();
    expect(created).toHaveLength(1);
  });

  it('fails as a stopped engine when the worker fails after its start', async () => {
    for (const [message, words] of [['Uncaught Error: x', 'Uncaught Error: x'], [undefined, 'an error without a message']] as const) {
      const state = await begun();
      const { worker, check } = state;
      expect(worker.error(message)).toBe(true);
      expect(worker.ended).toBe(true);
      const error = await rejection(check);
      expect(error).toBeInstanceOf(EngineStoppedError);
      expect(error).toMatchObject({ message: `The engine stopped: ${words}`, outOfMemory: false });
      await replaced(state);
    }
  });

  it('fails as a stopped engine when the browser ends the worker without an event: its lock is free then', async () => {
    const state = await begun();
    const { worker, check, locks } = state;
    locks.waiting.get('life')!();
    expect(worker.ended).toBe(true);
    const error = await rejection(check);
    expect(error).toBeInstanceOf(EngineStoppedError);
    expect(error).toMatchObject({ message: 'The engine stopped: the browser ended its worker' });
    await replaced(state);
  });

  it.each<[string, (worker: FakeWorker) => void]>([
    ['the worker cannot read its command', (worker) => worker.answer({ type: 'unread' })],
    ['a message of the worker cannot be read, as Chromium says it', (worker) => worker.answer(null)],
    ['a message of the worker cannot be read, as WebKit says it', (worker) => worker.onmessageerror?.()],
  ])('is unavailable when %s', async (_, lose) => {
    for (const started of [false, true]) {
      const { worker, check } = await begun({ started });
      lose(worker);
      expect(worker.ended).toBe(true);
      const error = await rejection(check);
      expect(isUnavailable(error)).toBe(true);
      expect(error).toMatchObject({ message: UNREAD });
    }
  });

  it.each(['open', 'check'] as const)('is unavailable when the command "%s" cannot be posted, and ends the worker', async (refused) => {
    const { worker, check } = await begun({ worker: new FakeWorker(new DOMException('Data cannot be cloned, out of memory.', 'DataCloneError'), refused) });
    expect(worker.ended).toBe(true);
    const error = await rejection(check);
    expect(isUnavailable(error)).toBe(true);
    expect(error).toMatchObject({ message: 'LOSAT could not start its engine (Data cannot be cloned, out of memory.)' });
  });

  describe('reads the input ahead for the worker', () => {
    const TEXT = '>a\nACGT\n>b\nTTTT\n';
    const text = () => new BlobSource(new BlobRanges([{ blob: new Blob([TEXT]), start: 0, end: TEXT.length }], 4));
    /** The memory that the worker got with its last check. */
    const sharedOf = (worker: FakeWorker) => (worker.posted.at(-1) as Extract<CheckCommand, { type: 'check' }>).shared!;
    /** What the two windows hold, and their words: 1 once one is read, 2 where its read failed. */
    const held = (shared: SharedArrayBuffer) => ({ windows: new TextDecoder().decode(new Uint8Array(shared).slice(64)), words: [...new Int32Array(shared, 0, 2)] });
    const read = (shared: SharedArrayBuffer, windows: string) => vi.waitFor(() => expect(held(shared)).toEqual({ windows, words: [1, 1] }));

    it('the first two windows with the check, and each that it asks for, until its verdict', async () => {
      const { worker, checker } = await begun();
      worker.accept();
      const check = checker.check(READER, text());
      const shared = sharedOf(worker);
      await read(shared, TEXT.slice(0, 8));
      worker.answer({ type: 'read', slot: 0, window: 8 });
      await read(shared, TEXT.slice(8, 12) + TEXT.slice(4, 8));
      worker.accept(2);
      expect(await check).toEqual({ ok: true, records: { count: 2 } });
      // One that comes late changes nothing.
      worker.answer({ type: 'read', slot: 1, window: 12 });
      await settled();
      expect(held(shared).windows).toBe(TEXT.slice(8, 12) + TEXT.slice(4, 8));
      // The next check has memory of its own.
      checker.check(READER, text()).catch(() => undefined);
      expect(sharedOf(worker)).not.toBe(shared);
      await read(sharedOf(worker), TEXT.slice(0, 8));
      expect(worker.terminated).toBe(0);
    });

    it('and fails with the error of its own read, at the byte where that began', async () => {
      const { worker, checker } = await begun();
      worker.accept();
      const gone = new DOMException('The file was changed', 'NotReadableError');
      const failing = { slice: () => ({ arrayBuffer: () => Promise.reject(gone) }) } as unknown as Blob;
      const input = new BlobSource(new BlobRanges([{ blob: new Blob([TEXT]), start: 0, end: 6 }, { blob: failing, start: 0, end: 9 }], 4));
      const check = rejection(checker.check(READER, input));
      await vi.waitFor(() => expect(held(sharedOf(worker)).words).toEqual([1, 2]));
      worker.answer({ type: 'failed', name: 'Error', message: 'the input could not be read', outOfMemory: false, unread: 4, readFailed: true });
      expect(await check).toBe(gone);
      expect(input).toMatchObject({ unread: 6, failed: true });
      expect(worker.ended).toBe(true);
    });

    it('for another worker anew, when the first ended before it began, and no more for the first', async () => {
      const { worker, checker, created, locks } = await begun();
      worker.accept();
      worker.begins = false;
      const arrayBuffer = vi.fn(() => new Promise<ArrayBuffer>(() => undefined));
      const check = checker.check(READER, new BlobSource(new BlobRanges([{ blob: { slice: () => ({ arrayBuffer }) } as unknown as Blob, start: 0, end: 9 }], 4)));
      check.catch(() => undefined);
      await settled();
      expect(arrayBuffer).toHaveBeenCalledTimes(1);
      const first = sharedOf(worker);
      locks.waiting.get('life')!();
      await settled();
      created[1]!.start();
      await settled();
      expect(sharedOf(created[1]!)).not.toBe(first);
      expect(arrayBuffer).toHaveBeenCalledTimes(2);
      created[1]!.accept(3);
      expect(await check).toEqual({ ok: true, records: { count: 3 } });
    });

    it.each(['abort', 'end', 'post'] as const)('and reads no more once the check has ended by itself: %s', async (how) => {
      const stop = new AbortController();
      const worker = new FakeWorker(how === 'post' ? new DOMException('no memory', 'DataCloneError') : undefined);
      const { checker } = checkerOf([worker]);
      let give: () => void = () => undefined;
      const arrayBuffer = vi.fn(() => new Promise<ArrayBuffer>((resolve) => (give = () => resolve(new ArrayBuffer(4)))));
      const check = checker.check(READER, new BlobSource(new BlobRanges([{ blob: { slice: () => ({ arrayBuffer }) } as unknown as Blob, start: 0, end: 9 }], 4)), stop.signal);
      check.catch(() => undefined);
      await settled();
      worker.start();
      await settled();
      expect(arrayBuffer).toHaveBeenCalledTimes(how === 'post' ? 0 : 1);
      if (how === 'abort') stop.abort(DROPPED);
      if (how === 'end') checker.end();
      give();
      await settled();
      expect(arrayBuffer).toHaveBeenCalledTimes(how === 'post' ? 0 : 1);
      await rejection(check);
    });

    it('unless the page can share no memory: then the worker reads it', async () => {
      const { worker, checker } = await begun();
      worker.accept();
      vi.stubGlobal('crossOriginIsolated', false);
      const input = text();
      const check = checker.check(READER, input);
      vi.unstubAllGlobals();
      expect(worker.posted.at(-1)).toEqual({ type: 'check', reader: READER, ranges: input.ranges.columns, windowBytes: 4 });
      // The worker's own read failed: its error, as it came.
      worker.answer({ type: 'failed', name: 'NotReadableError', message: 'gone', outOfMemory: false, unread: 4, readFailed: true });
      expect(await rejection(check)).toMatchObject({ name: 'NotReadableError', message: 'gone' });
      expect(input).toMatchObject({ unread: 4, failed: true });
    });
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
    created[0]!.start();
    await settled();
    created[0]!.accept();
    expect(await next).toEqual({ ok: true, records: { count: 1 } });
  });

  it('ends the worker as soon as its check is aborted, and rejects with the reason', async () => {
    const stop = new AbortController();
    const state = await begun({ stop: stop.signal });
    const { worker, check, input, locks } = state;
    expect(worker.terminated).toBe(0);
    stop.abort(DROPPED);
    expect(worker.ended).toBe(true);
    expect(locks.waiting.size).toBe(0);
    expect(await rejection(check)).toBe(DROPPED);
    expect(input).toMatchObject({ unread: 0, failed: false });
    await replaced(state);
  });

  it('leaves the worker that starts alone when the check is aborted before it was given: it is ready for the next', async () => {
    const stop = new AbortController();
    const { worker, check, input, checker, created } = await begun({ stop: stop.signal, started: false });
    stop.abort(DROPPED);
    expect(await rejection(check)).toBe(DROPPED);
    expect(input).toMatchObject({ unread: 0, failed: false });
    worker.start();
    await settled();
    expect(worker.checks).toBe(0);
    expect(worker.terminated).toBe(0);
    const next = checker.check(READER, source());
    worker.accept();
    expect(await next).toMatchObject({ ok: true });
    expect(created).toHaveLength(1);
  });

  describe('while a worker starts whose script gets no answer', () => {
    const LATE = 'LOSAT could not start its engine (its script did not run within 30 seconds)';
    const timers = () => vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    const pass = (ms: number) => vi.advanceTimersByTimeAsync(ms);
    beforeEach(endStarts);
    afterEach(() => void vi.useRealTimers());

    it('fails the checks that wait at the limit, as a part of LOSAT that is not there, and the next check starts another', async () => {
      timers();
      const { checker, created } = checkerOf();
      const failures = Array.from({ length: 3 }, () => rejection(checker.check(READER, source())));
      let told = 0;
      for (const failure of failures) void failure.then(() => told++);
      await pass(DOWNLOAD_STALL_MS - 1);
      expect([told, created.length, created[0]!.terminated]).toEqual([0, 1, 0]);
      await pass(1);
      expect(created[0]!.ended).toBe(true);
      for (const failure of failures) {
        const error = await failure;
        expect(isUnavailable(error)).toBe(true);
        expect(error).toMatchObject({ message: LATE });
      }
      expect(created).toHaveLength(1);
      const next = checker.check(READER, source());
      await pass(0);
      expect(created).toHaveLength(2);
      created[1]!.start();
      await pass(0);
      // A worker that has started has no limit.
      await pass(10 * DOWNLOAD_STALL_MS);
      expect(created[1]!.terminated).toBe(0);
      created[1]!.accept(2);
      expect(await next).toEqual({ ok: true, records: { count: 2 } });
    });

    it('leaves the checks that wait to the other workers at the limit', async () => {
      const { worker, check, checker, created } = await begun();
      timers();
      const waits = checker.check(READER, source());
      await pass(DOWNLOAD_STALL_MS);
      expect(created[1]!.ended).toBe(true);
      worker.accept(1);
      worker.accept(2);
      expect(await Promise.all([check, waits])).toEqual([{ ok: true, records: { count: 1 } }, { ok: true, records: { count: 2 } }]);
      expect(created).toHaveLength(2);
    });

    it('starts another at once for the check after an aborted one, which gets the checks that wait too', async () => {
      timers();
      const { checker, created } = checkerOf();
      const stop = new AbortController();
      const aborted = rejection(checker.check(READER, source(), stop.signal));
      const waits = checker.check(READER, source());
      await pass(1000);
      stop.abort(DROPPED);
      expect(await aborted).toBe(DROPPED);
      const next = checker.check(READER, source());
      await pass(0);
      expect(created).toHaveLength(2);
      expect(created[0]!.ended).toBe(true);
      created[1]!.start();
      await pass(0);
      created[1]!.accept(1);
      created[1]!.accept(2);
      expect(await Promise.all([waits, next])).toEqual([{ ok: true, records: { count: 1 } }, { ok: true, records: { count: 2 } }]);
    });

    it('starts the other workers of this thread once the limit is over, a module loader too', async () => {
      timers();
      const { checker } = checkerOf();
      const failure = rejection(checker.check(READER, source()));
      await pass(0);
      const loader = { posted: 0, postMessage() { this.posted++; }, terminate() {}, onmessage: null as ((event: unknown) => void) | null };
      const loading = loadInWorker({ url: '/x', sha256: '', size: 0, artifactSha256: '' }, 'not started', undefined, () => loader as unknown as Worker);
      await pass(DOWNLOAD_STALL_MS - 1);
      expect(loader.posted).toBe(0);
      await pass(1);
      expect(loader.posted).toBe(1);
      loader.onmessage!({ data: { type: 'checked' } });
      await loading;
      expect(isUnavailable(await failure)).toBe(true);
    });
  });

  it.each<[string, (worker: FakeWorker, locks: FakeLocks) => void]>([
    ['the browser had ended', (worker, locks) => locks.waiting.get(`life ${everyWorker.indexOf(worker)}`)!()],
    ['had failed', (worker) => worker.error('Uncaught Error: x')],
  ])('gives the check of an idle worker that %s to another one, once', async (_, lose) => {
    await endStarts();
    const { checker, created, locks } = checkerOf();
    const start = async (i: number) => {
      await settled();
      expect(created).toHaveLength(i + 1);
      created[i]!.start();
      await settled();
    };
    checker.prepare();
    await start(0);
    // Ended, which the checker has not seen yet.
    created[0]!.begins = false;
    const input = source();
    const check = checker.check(READER, input);
    expect(created[0]!.checks).toBe(1);
    lose(created[0]!, locks);
    expect(created[0]!.ended).toBe(true);
    await start(1);
    expect(created[1]!.posted[1]).toEqual({ type: 'check', reader: READER, ranges: input.ranges.columns, windowBytes: 4, shared: expect.any(SharedArrayBuffer) });
    created[1]!.accept(3);
    expect(await check).toEqual({ ok: true, records: { count: 3 } });

    created[1]!.begins = false;
    const twice = rejection(checker.check(READER, source()));
    lose(created[1]!, locks);
    await settled();
    expect(created).toHaveLength(3);
    created[2]!.begins = false;
    created[2]!.start();
    await settled();
    expect(created[2]!.checks).toBe(1);
    lose(created[2]!, locks);
    expect(await twice).toBeInstanceOf(EngineStoppedError);
  });

  it('gives the check of an idle worker that had ended to one that is ready meanwhile, and lets it be aborted', async () => {
    const { worker, check, checker, created, locks } = await begun();
    const beside = checker.check(READER, source());
    await settled();
    created[1]!.start();
    await settled();
    worker.accept();
    await check;
    worker.begins = false;
    const stop = new AbortController();
    const given = rejection(checker.check(READER, source(), stop.signal));
    created[1]!.accept(2);
    await beside;
    // The second worker is the ready one now.
    locks.waiting.get('life')!();
    expect(created[1]!.checks).toBe(2);
    stop.abort(DROPPED);
    expect(await given).toBe(DROPPED);
    expect(created[1]!.ended).toBe(true);
  });

  it('starts a worker for the checks that wait when one whose end is not seen fails and none starts', async () => {
    await endStarts();
    const { checker, created } = checkerOf([], undefined, 'without Web Locks');
    const failure = rejection(checker.check(READER, source()));
    const waits = checker.check(READER, source());
    await settled();
    created[0]!.start();
    await settled();
    // The start for the second check fails, which leaves it to the first worker.
    created[1]!.error();
    await settled();
    expect(created).toHaveLength(2);
    created[0]!.error('Uncaught Error: x');
    expect(await failure).toBeInstanceOf(EngineStoppedError);
    await settled();
    expect(created).toHaveLength(3);
    created[2]!.start();
    await settled();
    created[2]!.accept(2);
    expect(await waits).toEqual({ ok: true, records: { count: 2 } });
  });

  it('ends every worker with `end`, and rejects the checks that run, that wait and that are asked for later', async () => {
    const { worker, check, checker, created, locks } = await begun();
    const second = checker.check(READER, source());
    await settled();
    created[1]!.start();
    await settled();
    const waits = checker.check(READER, source());
    await settled();
    created[1]!.accept(2);
    await second;
    created[1]!.accept(3);
    await waits;
    const asked = [checker.check(READER, source()), checker.check(READER, source())];
    await settled();
    // One with a check, the ready one with another, and one that starts.
    expect(created).toHaveLength(3);
    checker.end();
    checker.end();
    for (const failed of [check, ...asked, checker.check(READER, source())]) {
      const error = await rejection(failed);
      expect(isUnavailable(error)).toBe(true);
      expect(error).toMatchObject({ message: 'The checker of the inputs was ended' });
    }
    checker.prepare();
    await settled();
    expect(created).toHaveLength(3);
    expect(created.every(({ ended }) => ended)).toBe(true);
    expect(locks.waiting.size).toBe(0);
    expect(worker.ended).toBe(true);
  });

  it('ends an idle worker with `end`, and a start whose module still loads', async () => {
    const { worker, check, checker } = await begun();
    worker.accept();
    await check;
    checker.end();
    expect(worker.ended).toBe(true);
    let load!: (module: WebAssembly.Module) => void;
    const loading = checkerOf([], () => new Promise((resolve) => (load = resolve)));
    const waits = rejection(loading.checker.check(READER, source()));
    loading.checker.end();
    expect(isUnavailable(await waits)).toBe(true);
    load(MODULE);
    await settled();
    expect(loading.created).toEqual([]);
  });

  it('does nothing at an abort after the answer', async () => {
    const stop = new AbortController();
    const { worker, check, checker } = await begun({ stop: stop.signal });
    worker.accept();
    const next = checker.check(READER, source());
    stop.abort(DROPPED);
    expect(await check).toEqual({ ok: true, records: { count: 1 } });
    expect(worker.terminated).toBe(0);
    worker.accept(2);
    expect(await next).toEqual({ ok: true, records: { count: 2 } });
  });

  it('gives no worker a check that is aborted before: at its call, or while the module loads', async () => {
    let load!: { resolve: (module: WebAssembly.Module) => void; reject: (error: unknown) => void };
    const { checker, created } = checkerOf([], () => new Promise((resolve, reject) => (load = { resolve, reject })));
    expect(await rejection(checker.check(READER, source(), AbortSignal.abort(DROPPED)))).toBe(DROPPED);
    expect(load).toBeUndefined();
    for (const settle of [() => load.reject(new Error('no module')), () => load.resolve(MODULE)]) {
      expect(created).toEqual([]);
      const stop = new AbortController();
      const check = rejection(checker.check(READER, source(), stop.signal));
      await settled();
      stop.abort(DROPPED);
      // Without the load's end, and before its failure.
      expect(await check).toBe(DROPPED);
      settle();
      await settled();
    }
    // The start that was asked for goes on, for the next check.
    expect(created).toHaveLength(1);
    created[0]!.start();
    await settled();
    expect(created[0]!.checks).toBe(0);
  });

  it('starts a worker once the script of the one before it runs or has failed; an aborted check leaves the queue', async () => {
    const { checker, created } = checkerOf();
    const stop = new AbortController();
    const checks = [undefined, undefined, stop.signal, undefined].map((signal) => checker.check(READER, source(), signal));
    const failures = [rejection(checks[0]!), rejection(checks[2]!)];
    await settled();
    expect(created).toHaveLength(1);
    // Without another worker the failure of a start is that of the first check that waits.
    created[0]!.error();
    expect(isUnavailable(await failures[0])).toBe(true);
    await settled();
    expect(created).toHaveLength(2);
    created[1]!.start();
    await settled();
    // The second check goes on beside the next start.
    expect(created).toHaveLength(3);
    expect(created[1]!.checks).toBe(1);
    stop.abort(DROPPED);
    expect(await failures[1]).toBe(DROPPED);
    expect(created).toHaveLength(3);
    created[2]!.start();
    await settled();
    for (const worker of [created[1]!, created[2]!]) worker.accept();
    expect(await Promise.all([checks[1], checks[3]])).toEqual([{ ok: true, records: { count: 1 } }, { ok: true, records: { count: 1 } }]);
    // One of the two stays.
    expect(created.map((worker) => worker.terminated)).toEqual([1, 0, 1]);
    expect(created[2]!.ended).toBe(true);
  });

  it('leaves the checks that wait to the other workers when a start fails', async () => {
    const { worker, check, checker, created } = await begun();
    const waits = [checker.check(READER, source()), checker.check(READER, source())];
    await settled();
    created[1]!.error();
    await settled();
    expect(created).toHaveLength(2);
    worker.accept(1);
    // The one that is left is tried again.
    await settled();
    expect(created).toHaveLength(3);
    created[2]!.error();
    await settled();
    worker.accept(2);
    worker.accept(3);
    expect((await Promise.all([check, ...waits])).map((answer) => answer.ok && answer.records.count)).toEqual([1, 2, 3]);
    expect(created).toHaveLength(3);
  });

  it('tells each of the checks that wait when no worker starts', async () => {
    const { checker, created } = checkerOf();
    const failures = Array.from({ length: 3 }, () => rejection(checker.check(READER, source())));
    for (let i = 0; i < 3; i++) {
      await settled();
      expect(created).toHaveLength(i + 1);
      created[i]!.error();
      expect(isUnavailable(await failures[i])).toBe(true);
    }
    await settled();
    expect(created).toHaveLength(3);
  });

  it('answers a small check beside a large one, however long that takes', async () => {
    const { worker, check, checker, created } = await begun();
    const small = checker.check(READER, source());
    await settled();
    created[1]!.start();
    await settled();
    created[1]!.accept(2);
    expect(await small).toEqual({ ok: true, records: { count: 2 } });
    for (let count = 3; count < 6; count++) {
      const next = checker.check(READER, source());
      created[1]!.accept(count);
      expect(await next).toEqual({ ok: true, records: { count } });
    }
    expect(worker.checks).toBe(1);
    worker.accept(1, true);
    expect(await check).toEqual({ ok: true, records: { count: 1 } });
    await settled();
    expect(created.map(({ terminated }) => terminated)).toEqual([1, 0]);
  });

  it(`has at most ${MAX_CHECKS} workers at once; a check that ends in any way, and one that waits and is aborted, holds no other back`, async () => {
    const { checker, created } = checkerOf();
    const waits = new AbortController();
    const checks = Array.from({ length: MAX_CHECKS + 3 }, (_, i) => checker.check(READER, source(), i === MAX_CHECKS ? waits.signal : undefined));
    const ends = Promise.allSettled(checks);
    const start = async () => {
      for (let i = 0; i < created.length; i++) {
        if (created[i]!.terminated === 0 && !created[i]!.started) created[i]!.start();
        await settled();
      }
    };
    await settled();
    await start();
    expect(created).toHaveLength(MAX_CHECKS);
    waits.abort(DROPPED);
    expect(await rejection(checks[MAX_CHECKS]!)).toBe(DROPPED);
    expect(created).toHaveLength(MAX_CHECKS);
    created[3]!.answer({ type: 'failed', name: 'Error', message: 'x', outOfMemory: false, unread: 0, readFailed: false });
    await settled();
    await start();
    expect(created).toHaveLength(MAX_CHECKS + 1);
    created[0]!.answer({ type: 'checked', check: { ok: false, message: 'refused' }, grown: false, unread: 0 });
    await settled();
    expect(created).toHaveLength(MAX_CHECKS + 1);
    expect(created[0]!.checks).toBe(2);
    for (const worker of created) while (worker.busy) worker.accept();
    expect((await ends).filter(({ status }) => status === 'rejected')).toHaveLength(2);
    await settled();
    expect(created).toHaveLength(MAX_CHECKS + 1);
    expect(created.filter((worker) => worker.terminated === 0)).toHaveLength(1);
    expect(created.filter((worker) => worker.ended)).toHaveLength(MAX_CHECKS);
  });

  it.each([[200, 1], [30, 4], [10, 6], [1, MAX_CHECKS]])('answers 200 checks asked for together; while each worker ends %i of them in the time of a start, %i workers start', async (inAStart, starts) => {
    const { checker, created } = checkerOf();
    const checks = Array.from({ length: 200 }, () => checker.check(READER, source()));
    await settled();
    let given = 0;
    while (given < checks.length) {
      const before = given;
      const next = created.find(({ started }) => !started);
      next?.start();
      await settled();
      for (let i = 0; i < inAStart; i++) for (const worker of created) if (worker.busy) worker.accept(given++);
      expect(given).toBeGreaterThan(before);
      await settled();
    }
    const counts = (await Promise.all(checks)).map((answer) => (answer.ok ? answer.records.count : -1));
    expect(counts.sort((a, b) => a - b)).toEqual(checks.map((_, i) => i));
    expect(created.filter(({ started }) => started)).toHaveLength(starts);
    // One stays, or starts.
    expect(created.filter(({ terminated }) => terminated === 0).length).toBeLessThanOrEqual(2);
  });
});
