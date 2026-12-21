// What an instance says when an input needs more memory than there is (line WPUB, item WPUB-BIGFA, 2026-12-21): the host tells
// it from every other failure by `isOutOfMemory`, so that LOSAT Web can say what to do with such an input. A file of very many
// short records does so below the largest input: its record table is one answer, too long for a string of the browser from about
// 5 million records on in Chromium, and too large for the engine's memory at 13 million.
import { afterEach, describe, expect, it, vi } from 'vitest';
import { EngineAllocationError, EngineCallError, EngineStoppedError, isOutOfMemory, ReactorAbi, type AbiExports } from '../src/infra/reactor/abi.ts';
import { ReactorInputChecker } from '../src/infra/reactor/checker.ts';
import { ReactorScanner } from '../src/infra/reactor/scanner.ts';

const READER = { program: 'blastn', role: 'subject', dataLoaders: true, parseDeflines: false } as const;
const INPUT = new TextEncoder().encode('>a\nACGT\n');

/** An engine whose scan and register answer `answer`, unless its memory is `full` or they stop it with `trap` on its standard error. */
function engine({ answer = '{"handle":7,"records":[]}', full = false, trap }: { answer?: string; full?: boolean; trap?: string } = {}) {
  const memory = new WebAssembly.Memory({ initial: 1 });
  const released: number[] = [];
  const ref: { abi?: ReactorAbi } = {};
  const says = () => {
    if (trap !== undefined) throw new WebAssembly.RuntimeError('unreachable');
    const bytes = new TextEncoder().encode(answer);
    new Uint8Array(memory.buffer).set(bytes, 1024);
    ref.abi!.emit(2, 1024, bytes.length);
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
const scan = (abi: ReactorAbi) =>
  new ReactorScanner(async () => abi).scan(
    READER,
    (async function* () {
      yield INPUT;
    })(),
  );
const failure = (work: Promise<unknown>): Promise<unknown> =>
  work.then(
    () => undefined,
    (error: unknown) => error,
  );

afterEach(() => vi.restoreAllMocks());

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
        expect(error).toMatchObject({ name: 'EngineAllocationError', message: "the browser could not hold the engine's answer of 25 bytes" });
        expect(isOutOfMemory(error)).toBe(true);
      }
      // The engine's copy of the input is given back.
      expect(checked.released).toEqual([7]);
      vi.restoreAllMocks();
    }
    // So it is after a check that ends well.
    const accepted = engine();
    expect(await check(accepted.abi)).toEqual({ ok: true, records: [] });
    expect(accepted.released).toEqual([7]);
  });
});
