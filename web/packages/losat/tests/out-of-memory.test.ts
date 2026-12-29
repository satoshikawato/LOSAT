// What an instance says when an input needs more memory than there is (line WPUB, item WPUB-BIGFA, 2026-12-21): the host tells
// it from every other failure by `isOutOfMemory`, so that LOSAT Web can say what to do with such an input. A file of very many
// records does so below the largest input: its record table can be too large for the engine's memory (before ABI
// version 23, whose answer gives the records as columns, the answer was one text, too long for a string of Chromium from about 3
// million reads or 1.8 million proteins on).
import { afterEach, describe, expect, it, vi } from 'vitest';
import { EngineAllocationError, EngineCallError, EngineStoppedError, isOutOfMemory, ReactorAbi, type AbiExports } from '../src/infra/reactor/abi.ts';
import { ReactorInputChecker } from '../src/infra/reactor/checker.ts';
import { Places } from '../src/infra/reactor/places.ts';
import { MAX_SCANS, ReactorScanner } from '../src/infra/reactor/scanner.ts';
import { UnavailableError } from '../src/ports/engine.ts';
import { answer as answerOf, keyFrames, send } from './support/record-frames.ts';
import { recordKeys } from '../src/domain/dataset.ts';

const READER = { program: 'blastn', role: 'subject', dataLoaders: true, parseDeflines: false } as const;
const INPUT = new TextEncoder().encode('>a\nACGT\n');

/**
 * An engine whose scan and register answer `answer` after the frames of records `frames`, unless its memory is `full` or they stop
 * it with `trap` on its standard error.
 */
function engine({
  answer = '{"handle":7,"record_count":0}',
  frames = [],
  full = false,
  trap,
}: { answer?: string; frames?: readonly Uint8Array[]; full?: boolean; trap?: string } = {}) {
  const memory = new WebAssembly.Memory({ initial: 1 });
  const released: number[] = [];
  const ref: { abi?: ReactorAbi } = {};
  const says = () => {
    if (trap !== undefined) throw new WebAssembly.RuntimeError('unreachable');
    send(memory, 1024, ref.abi!.emit, answerOf(answer, frames));
    return 7;
  };
  const exports = {
    memory,
    losat_web2_alloc: () => (full ? 0 : 64),
    losat_web2_dealloc: () => 0,
    losat_web2_register: says,
    losat_web2_release: (handle: number) => (released.push(handle), 0),
    losat_web2_scan_begin: () => 3,
    losat_web2_scan_chunk: () => 0,
    losat_web2_scan_end: says,
  };
  ref.abi = new ReactorAbi(exports as unknown as AbiExports, () => trap ?? '');
  return { abi: ref.abi, released };
}

const check = (abi: ReactorAbi) => new ReactorInputChecker(async () => abi).check(READER, INPUT);
async function* input() {
  yield INPUT;
}
const scan = (abi: ReactorAbi) => new ReactorScanner(async () => abi).scan(READER, input());
const failure = (work: Promise<unknown>): Promise<unknown> =>
  work.then(
    () => undefined,
    (error: unknown) => error,
  );

afterEach(() => vi.restoreAllMocks());

describe('Places', () => {
  it('gives the place that is left to the first who waits, and once however often it is left', async () => {
    const places = new Places(1);
    const leave = await places.take();
    const taken: string[] = [];
    const waits = ['a', 'b'].map((name) => places.take().then((left) => (taken.push(name), left)));
    leave();
    leave();
    const leaveA = await waits[0]!;
    expect(taken).toEqual(['a']);
    leaveA();
    (await waits[1]!)();
    expect(taken).toEqual(['a', 'b']);
  });

  it('gives a place without a wait only while one is free', async () => {
    const places = new Places(1);
    const leave = places.takeFree()!;
    expect(places.takeFree()).toBeUndefined();
    const next = places.take();
    leave();
    // It is handed to the one who waits, not free.
    expect(places.takeFree()).toBeUndefined();
    (await next)();
    leave();
    places.takeFree()!();
  });

  it('lets one who waits leave the queue once its signal is given, so that the place goes to the next, also when handed over then', async () => {
    const places = new Places(1);
    const leave = await places.take();
    const stops = [new AbortController(), new AbortController()];
    const taken: string[] = [];
    const take = (name: string, signal?: AbortSignal) => places.take(signal).then((left) => (taken.push(name), left));
    const stopped = failure(take('a', stops[0]!.signal));
    const handed = failure(take('b', stops[1]!.signal));
    const next = take('c');
    stops[0]!.abort(new Error('a is no longer wanted'));
    expect(await stopped).toEqual(new Error('a is no longer wanted'));
    // The place is left to b, and b's signal is given before b has it: it goes on to c.
    leave();
    stops[1]!.abort(new Error('b is no longer wanted'));
    expect(await handed).toEqual(new Error('b is no longer wanted'));
    const leaveC = await next;
    expect(taken).toEqual(['c']);
    // One whose signal was given before it asks takes no place.
    expect(await failure(places.take(stops[0]!.signal))).toEqual(new Error('a is no longer wanted'));
    leaveC();
    (await places.take())();
    expect(taken).toEqual(['c']);
  });
});

describe('ReactorScanner', () => {
  it('scans each input on an instance of its own: one that runs out of memory leaves the others as they were', async () => {
    const instances = [engine({ trap: 'memory allocation of 9 bytes failed' }), engine()];
    let opened = 0;
    const scanner = new ReactorScanner(async () => instances[opened++]!.abi);
    // The second scan has begun when the first one stops, and goes on after it.
    let go = (): void => undefined;
    const stopped = new Promise<void>((resolve) => (go = resolve));
    const full = failure(scanner.scan(READER, input())).finally(go);
    const fits = scanner.scan(
      READER,
      (async function* () {
        yield INPUT;
        await stopped;
        yield INPUT;
      })(),
    );
    expect(isOutOfMemory(await full)).toBe(true);
    expect(await fits).toMatchObject({ records: { count: 0 } });
    expect(opened).toBe(2);
  });

  it('runs a number of scans at once: a further one waits until one ends, fails or is given no more chunks', async () => {
    let opened = 0;
    const scanner = new ReactorScanner(async () => (opened++, engine().abi));
    const ends: Array<(error?: Error) => void> = [];
    const held = () =>
      scanner.scan(
        READER,
        (async function* () {
          yield INPUT;
          await new Promise<void>((resolve, reject) => ends.push((error) => (error === undefined ? resolve() : reject(error))));
        })(),
      );
    const scans = Array.from({ length: MAX_SCANS + 2 }, () => failure(held()));
    const running = (count: number) => vi.waitFor(() => expect(ends).toHaveLength(count));
    await running(MAX_SCANS);
    expect(opened).toBe(MAX_SCANS);
    ends[0]!();
    await running(MAX_SCANS + 1);
    ends[1]!(new Error('no longer wanted'));
    await running(MAX_SCANS + 2);
    expect(opened).toBe(MAX_SCANS + 2);
    for (const end of ends) end();
    expect(await Promise.all(scans)).toEqual([undefined, new Error('no longer wanted'), ...Array<undefined>(MAX_SCANS).fill(undefined)]);
  });

  it('lets a scan that waits for its place leave the queue once its signal is given: it opens nothing, and the next one gets the place', async () => {
    let opened = 0;
    const scanner = new ReactorScanner(async () => (opened++, engine().abi));
    const ends: Array<() => void> = [];
    const held = () =>
      scanner.scan(
        READER,
        (async function* () {
          yield INPUT;
          await new Promise<void>((resolve) => ends.push(resolve));
        })(),
      );
    const running = Array.from({ length: MAX_SCANS }, held);
    await vi.waitFor(() => expect(ends).toHaveLength(MAX_SCANS));
    const stop = new AbortController();
    let pulled = 0;
    let returned = 0;
    const chunks: AsyncIterable<Uint8Array> = {
      [Symbol.asyncIterator]: () => ({
        next: async () => (pulled++, { done: true, value: undefined }),
        return: async () => (returned++, { done: true, value: undefined }),
      }),
    };
    const stopped = failure(scanner.scan(READER, chunks, stop.signal));
    const after = held();
    stop.abort(new DOMException('no longer wanted', 'AbortError'));
    // At once: every place is still held.
    expect(await stopped).toMatchObject({ name: 'AbortError', message: 'no longer wanted' });
    expect([pulled, returned, opened]).toEqual([0, 1, MAX_SCANS]);
    ends[0]!();
    await vi.waitFor(() => expect(ends).toHaveLength(MAX_SCANS + 1));
    for (const end of ends) end();
    await Promise.all([...running, after]);
    expect(opened).toBe(MAX_SCANS + 1);
  });

  it('opens no instance for a read that was stopped while it waited for its place, and lets the chunks go when it stops before them', async () => {
    let opened = 0;
    const scanner = new ReactorScanner(async () => (opened++, engine().abi));
    const stopped = new DOMException('no longer wanted', 'AbortError');
    let returned = 0;
    const chunks = (next: () => Promise<IteratorResult<Uint8Array>>): AsyncIterable<Uint8Array> => ({
      [Symbol.asyncIterator]: () => ({ next, return: async () => (returned++, { done: true, value: undefined }) }),
    });
    expect(await failure(scanner.scan(READER, chunks(() => Promise.reject(stopped))))).toBe(stopped);
    expect(opened).toBe(0);
    // Chunks that failed are not let go again, as in `for await`.
    expect(returned).toBe(0);
    // A scan that stops with chunks still to come lets them go: here its instance cannot be opened.
    const refused = new ReactorScanner(() => Promise.reject(new RangeError('Out of memory')));
    expect(await failure(refused.scan(READER, chunks(async () => ({ done: false, value: INPUT }))))).toBeInstanceOf(UnavailableError);
    expect(returned).toBe(1);
    // Chunks that cannot give their iterator take no place: the scans after them still run.
    const broken: AsyncIterable<Uint8Array> = {
      [Symbol.asyncIterator]: () => {
        throw new TypeError('no iterator');
      },
    };
    for (let i = 0; i < MAX_SCANS; i++) expect(await failure(scanner.scan(READER, broken))).toBeInstanceOf(TypeError);
    await scanner.scan(READER, input());
    expect(opened).toBe(1);
  });
});

describe('An instance that cannot be opened', () => {
  it('is a failure of LOSAT, not of the input, in the scan and in the check', async () => {
    const refused = new RangeError('WebAssembly.instantiate(): Out of memory: Cannot allocate Wasm memory for new instance');
    const open = () => Promise.reject(refused);
    for (const work of [new ReactorScanner(open).scan(READER, input()), new ReactorInputChecker(open).check(READER, INPUT)]) {
      const error = await failure(work);
      expect(error).toBeInstanceOf(UnavailableError);
      expect(error).toMatchObject({ message: `LOSAT could not start its engine (${refused.message})`, cause: refused });
      expect(isOutOfMemory(error)).toBe(false);
    }
    // A module that could not be loaded says so already.
    const unloaded = new UnavailableError('LOSAT could not download its engine file losat-web-serial.wasm.gzip (network error)');
    expect(await failure(new ReactorInputChecker(() => Promise.reject(unloaded)).check(READER, INPUT))).toBe(unloaded);
  });
});

describe('isOutOfMemory', () => {
  it.each([
    ['an allocation that failed', 'memory allocation of 1610612736 bytes failed'],
    ['an allocation that no 32-bit memory can hold', "thread '<unnamed>' panicked at library/alloc/src/raw_vec.rs:28:5:\ncapacity overflow"],
  ])('is true of an engine that stopped at %s, in the check and in the scan', async (_, trap) => {
    for (const work of [check, scan]) {
      const error = await failure(work(engine({ trap }).abi));
      expect(error).toBeInstanceOf(EngineStoppedError);
      expect((error as Error).message).toMatch(/^The engine stopped \(it ran out of memory\): /);
      expect(isOutOfMemory(error)).toBe(true);
    }
  });

  it('is false of an engine that stopped for another reason, of a refusal and of any other error', async () => {
    const error = await failure(check(engine({ trap: "thread '<unnamed>' panicked at src/lib.rs:1:1:\nno memory of it" }).abi));
    expect(error).toBeInstanceOf(EngineStoppedError);
    expect(isOutOfMemory(error)).toBe(false);
    for (const other of [new EngineCallError('it says no'), new EngineStoppedError('trap'), new Error('memory allocation of 1 bytes failed'), undefined]) {
      expect(isOutOfMemory(other)).toBe(false);
    }
  });

  it('is true of an input that finds no place in the memory', async () => {
    const error = await failure(check(engine({ full: true }).abi));
    expect(error).toBeInstanceOf(EngineAllocationError);
    expect(isOutOfMemory(error)).toBe(true);
  });

  it('is true of an answer whose parts the browser cannot keep, which stops no instance', async () => {
    for (const work of [check, scan]) {
      const { abi } = engine();
      vi.spyOn(Uint8Array.prototype, 'slice').mockImplementationOnce(() => {
        throw new RangeError('Array buffer allocation failed');
      });
      const error = await failure(work(abi));
      expect(error).toMatchObject({ name: 'EngineAllocationError', message: "the browser could not hold the engine's answer of 29 bytes" });
      expect(isOutOfMemory(error)).toBe(true);
      expect(abi.stoppedBy).toBeUndefined();
      vi.restoreAllMocks();
    }
  });

  it('is true of an answer whose frames of records the browser cannot keep, and the handle of register goes back', async () => {
    const frames = keyFrames([{ id: 'a', length: 4 }]);
    for (const work of [check, scan]) {
      const { abi, released } = engine({ answer: '{"handle":7,"record_count":1}', frames });
      vi.spyOn(Uint8Array.prototype, 'slice').mockImplementationOnce(() => {
        throw new RangeError('Array buffer allocation failed');
      });
      const error = await failure(work(abi));
      expect(error).toMatchObject({ name: 'EngineAllocationError', message: "the browser could not hold the engine's answer of 18 bytes of records" });
      expect(isOutOfMemory(error)).toBe(true);
      expect(abi.stoppedBy).toBeUndefined();
      expect(released).toEqual(work === check ? [7] : []);
      vi.restoreAllMocks();
    }
  });

  it('is true of an answer that the browser cannot hold: an empty text for it (Chromium), or an error (Firefox)', async () => {
    const decodings: ReadonlyArray<() => string> = [
      () => '',
      () => {
        throw new Error('NS_ERROR_OUT_OF_MEMORY');
      },
    ];
    for (const decode of decodings) {
      vi.spyOn(TextDecoder.prototype, 'decode').mockImplementation(decode);
      const checked = engine();
      for (const error of [await failure(check(checked.abi)), await failure(scan(engine().abi))]) {
        expect(error).toMatchObject({ name: 'EngineAllocationError', message: "the browser could not hold the engine's answer of 29 bytes" });
        expect(isOutOfMemory(error)).toBe(true);
      }
      // The engine's copy of the input is given back.
      expect(checked.released).toEqual([7]);
      vi.restoreAllMocks();
    }
    // JSON.parse may run out of memory too; an answer that is no JSON is a fault of the engine.
    vi.spyOn(JSON, 'parse').mockImplementationOnce(() => {
      throw new RangeError('Out of memory');
    });
    expect(isOutOfMemory(await failure(check(engine().abi)))).toBe(true);
    expect(await failure(check(engine({ answer: '{"handle":' }).abi))).toBeInstanceOf(SyntaxError);
    // So it is after a check that ends well.
    const accepted = engine();
    expect(await check(accepted.abi)).toEqual({ ok: true, records: recordKeys([]) });
    // And a column of records that the browser cannot make: the ends of the IDs, found in their bytes.
    vi.spyOn(Uint8Array.prototype, 'indexOf').mockImplementation(() => {
      throw new RangeError('Array buffer allocation failed');
    });
    const columns = engine({ answer: '{"handle":7,"record_count":1}', frames: keyFrames([{ id: 'a', length: 4 }]) });
    expect(await failure(check(columns.abi))).toMatchObject({ name: 'EngineAllocationError', message: "the browser could not hold the engine's answer of 18 bytes of records" });
    expect(columns.released).toEqual([7]);
    expect(accepted.released).toEqual([7]);
  });
});
