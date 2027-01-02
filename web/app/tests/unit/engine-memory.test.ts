// The engine's memory above 2 GiB and the maximum of the shared memory (plan TD-7,
// docs/web/abi_v2.md §3 and §6): the shared memory steps down to a maximum that the
// browser provides; the ABI binding and the WASI imports take pointers as unsigned values.
// With LOSAT_WEB_REACTORS, the serial reactor also runs one search per program with its
// heap above 2 GiB and gives the bytes of an ordinary instance.
import { createHash } from 'node:crypto';
import { mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { Worker as NodeWorker } from 'node:worker_threads';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { engineBuildName, instantiateSerial } from 'losat';
import { OUTPUT_FORMATS, recordKeys } from 'losat/domain';
import { findReactors } from '../../build/reactors';
import { readReactors, sha256Hex } from '../../../packages/losat/build/reactors';
import { MemoryKeeper } from '../../../packages/losat/src/infra/engine-worker/memory-keeper';
import { EngineSignals, SIGNAL_BYTES } from '../../../packages/losat/src/infra/engine-worker/signals';
import { ReactorAbi, ROLE_QUERY, ROLE_SUBJECT, type AbiExports } from '../../../packages/losat/src/infra/reactor/abi';
import type { RunOutputSink } from 'losat/ports';
import { answer, keyFrames } from '../../../packages/losat/tests/support/record-frames';
import {
  candidateMaximums,
  createSharedMemory,
  endWaits,
  growToMaximum,
  STEP_DOWN_PAGES,
  WAIT_TABLE_ADDRESS,
  WAIT_TABLE_SLOTS,
  WAITS_ENDING_ADDRESS,
} from '../../../packages/losat/src/infra/reactor/shared-memory';
import { hostImports } from '../../../packages/losat/src/infra/reactor/instance';
import { createWasi, unsignedImports } from '../../../packages/losat/src/infra/reactor/wasi';
import { engineSession, NodeEngine } from './support/node-engine';

const PAGE = 65_536;
const TWO_GIB = 2 ** 31;
/** A Wasm i32 as JavaScript receives it. */
const signed = (value: number) => value | 0;

describe('createSharedMemory', () => {
  const DECLARED = { initial: 23, maximum: 65_535, shared: true };

  /**
   * An engine that provides at most `limit` pages. `refuses`: `new WebAssembly.Memory`
   * throws above the limit (JavaScriptCore). Otherwise the memory is created with its
   * initial pages only and cannot grow (V8 without guard regions).
   */
  function engine(limit: number, refuses: boolean) {
    const tried: number[] = [];
    const create = (descriptor: WebAssembly.MemoryDescriptor) => {
      tried.push(descriptor.maximum!);
      if (descriptor.maximum! > limit && refuses) throw new RangeError('Out of memory');
      let pages = descriptor.initial;
      return {
        descriptor,
        get pages() {
          return pages;
        },
        grow(delta: number) {
          if (descriptor.maximum! > limit) throw new RangeError('Unable to grow instance memory');
          pages += delta;
          return pages - delta;
        },
      } as unknown as WebAssembly.Memory;
    };
    return { tried, create };
  }
  const pagesOf = (memory: WebAssembly.Memory) => (memory as unknown as { pages: number }).pages;
  const descriptorOf = (memory: WebAssembly.Memory) => (memory as unknown as { descriptor: WebAssembly.MemoryDescriptor }).descriptor;

  it('tries the declared maximum, then 3, 2, 1.5 and 1 GiB', () => {
    expect(candidateMaximums(DECLARED)).toEqual([65_535, 49_152, 32_768, 24_576, 16_384]);
    expect(STEP_DOWN_PAGES).toEqual([49_152, 32_768, 24_576, 16_384]);
    // A module built before the limit was lifted: its 1 GiB only, as before.
    expect(candidateMaximums({ ...DECLARED, maximum: 16_384 })).toEqual([16_384]);
    // Never less than the module's initial size.
    expect(candidateMaximums({ ...DECLARED, initial: 30_000 })).toEqual([65_535, 49_152, 32_768]);
    expect(() => candidateMaximums({ initial: 23, shared: true })).toThrow(/declares no maximum/);
  });

  for (const refuses of [true, false]) {
    describe(refuses ? 'an engine that refuses a maximum it cannot reserve' : 'an engine that creates a memory that cannot grow', () => {
      it('uses the declared maximum when the engine provides it', () => {
        const { tried, create } = engine(65_535, refuses);
        const { memory, maximumPages } = createSharedMemory(DECLARED, create);
        expect(maximumPages).toBe(65_535);
        expect(tried).toEqual([65_535]);
        // One page short of the initial size, then that page: the module finds its initial size.
        expect(descriptorOf(memory)).toEqual({ initial: 22, maximum: 65_535, shared: true });
        expect(pagesOf(memory)).toBe(23);
      });

      it('steps down to the largest maximum that the engine provides', () => {
        const { tried, create } = engine(40_000, refuses);
        const { memory, maximumPages } = createSharedMemory(DECLARED, create);
        expect(maximumPages).toBe(32_768);
        expect(tried).toEqual([65_535, 49_152, 32_768]);
        expect(pagesOf(memory)).toBe(23);
      });

      it('fails below 1 GiB, so that the search runs on the serial module as before', () => {
        const { tried, create } = engine(16_383, refuses);
        expect(() => createSharedMemory(DECLARED, create)).toThrow(/^the browser could not reserve 1 GiB of shared memory \(/);
        expect(tried).toEqual([65_535, 49_152, 32_768, 24_576, 16_384]);
        const old = engine(16_383, refuses);
        expect(() => createSharedMemory({ ...DECLARED, maximum: 16_384 }, old.create)).toThrow(/could not reserve 1 GiB/);
        expect(old.tried).toEqual([16_384]);
      });
    });
  }

  it('creates a real shared memory of the initial size', () => {
    const { memory, maximumPages } = createSharedMemory({ initial: 3, maximum: 8, shared: true });
    expect(maximumPages).toBe(8);
    expect(memory.buffer).toBeInstanceOf(SharedArrayBuffer);
    expect(memory.buffer.byteLength).toBe(3 * PAGE);
    expect(memory.grow(5)).toBe(3);
    expect(() => memory.grow(1)).toThrow(RangeError);
  });
});

describe('growToMaximum', () => {
  /**
   * A shared memory of `pages` (of at most `maximum`). Before each grow of the host, a thread
   * grows it by the next of `meanwhile`; `refuses`: the browser cannot give more pages.
   */
  function memoryOf(pages: number, maximum: number, meanwhile: number[] = [], refuses = false) {
    const grows: number[] = [];
    const memory = {
      get buffer() {
        return { byteLength: pages * PAGE };
      },
      grow(delta: number) {
        pages += meanwhile.shift() ?? 0;
        if (refuses || pages + delta > maximum) throw new RangeError('WebAssembly.Memory.grow would exceed the maximum');
        grows.push(delta);
        pages += delta;
        return pages - delta;
      },
    };
    return { shared: { memory: memory as unknown as WebAssembly.Memory, maximumPages: maximum }, pages: () => pages, grows };
  }

  it('grows a memory to its maximum', () => {
    const memory = new WebAssembly.Memory({ initial: 1, maximum: 6, shared: true });
    growToMaximum({ memory, maximumPages: 6 });
    expect(memory.buffer.byteLength).toBe(6 * PAGE);
    const fake = memoryOf(23, 65_535);
    growToMaximum(fake.shared);
    expect(fake.grows).toEqual([65_512]);
    expect(fake.pages()).toBe(65_535);
  });

  it('reads the size again when a thread grew the memory meanwhile', () => {
    const fake = memoryOf(23, 65_535, [5]);
    growToMaximum(fake.shared);
    expect(fake.grows).toEqual([65_507]);
    expect(fake.pages()).toBe(65_535);
  });

  it('leaves a memory at its maximum, or one that the browser cannot grow, as it is', () => {
    const full = memoryOf(65_535, 65_535);
    growToMaximum(full.shared);
    expect(full.grows).toEqual([]);
    const refused = memoryOf(23, 65_535, [], true);
    expect(() => growToMaximum(refused.shared)).not.toThrow();
    expect(refused.pages()).toBe(23);
  });
});

describe('endWaits', () => {
  const ENDING = WAITS_ENDING_ADDRESS / 4;
  const TABLE = WAIT_TABLE_ADDRESS / 4;

  it("uses the cells of the shared-memory guard's waits", () => {
    const guard = createRequire(import.meta.url)('../../../../LOSAT/tests/wasi_shared_memory.js') as Record<string, number>;
    expect([WAITS_ENDING_ADDRESS, WAIT_TABLE_ADDRESS, WAIT_TABLE_SLOTS]).toEqual([guard['WAITS_ENDING'], guard['WAIT_TABLE'], guard['WAIT_SLOTS']]);
  });

  it('sets WAITS_ENDING and wakes each wait recorded in the table, until the table is empty', async () => {
    const memory = new WebAssembly.Memory({ initial: 1, maximum: 1, shared: true });
    const view = new Int32Array(memory.buffer);
    // Two threads that wait as the guard's waits do: record the address plus 1, wait without a timeout, clear it.
    const waiter = (slot: number, address: number) =>
      new NodeWorker(
        `const { workerData, parentPort } = require('node:worker_threads');
         const view = new Int32Array(workerData.buffer);
         Atomics.store(view, workerData.table + workerData.slot, workerData.address + 1);
         const result = Atomics.wait(view, workerData.address >> 2, 0);
         Atomics.store(view, workerData.table + workerData.slot, 0);
         parentPort.postMessage(result);`,
        { eval: true, workerData: { buffer: memory.buffer, table: TABLE, slot, address } },
      );
    const workers = [waiter(3, 4096), waiter(9, 8192)];
    const woken = workers.map((worker) => new Promise((resolve) => worker.once('message', resolve)));
    while (Atomics.load(view, TABLE + 3) === 0 || Atomics.load(view, TABLE + 9) === 0) await new Promise((resolve) => setTimeout(resolve, 5));
    await new Promise((resolve) => setTimeout(resolve, 20));
    endWaits(memory);
    expect(await Promise.all(woken)).toEqual(['ok', 'ok']);
    expect(Atomics.load(view, ENDING)).toBe(1);
    expect([...view.subarray(TABLE, TABLE + WAIT_TABLE_SLOTS)].every((cell) => cell === 0)).toBe(true);
    await Promise.all(workers.map((worker) => worker.terminate()));
  });

  it('stops after its deadline when a recorded wait does not go, and leaves a memory without the cells as it is', () => {
    const memory = new WebAssembly.Memory({ initial: 1, maximum: 1, shared: true });
    Atomics.store(new Int32Array(memory.buffer), TABLE, 4097);
    const start = performance.now();
    endWaits(memory, 30);
    expect(performance.now() - start).toBeGreaterThanOrEqual(29);
    const plain = new WebAssembly.Memory({ initial: 1, maximum: 1 });
    endWaits(plain);
    expect(new Int32Array(plain.buffer)[ENDING]).toBe(0);
  });

  it('operates on relocated .bss guard cells without touching low stack memory [0..1024)', async () => {
    const bssBase = 1_048_576;
    const memory = new WebAssembly.Memory({ initial: 20, maximum: 20, shared: true });
    const view = new Int32Array(memory.buffer);
    const bssTable = (bssBase + WAIT_TABLE_ADDRESS) / 4;
    const bssEnding = (bssBase + WAITS_ENDING_ADDRESS) / 4;
    const worker = new NodeWorker(
      `const { workerData, parentPort } = require('node:worker_threads');
       const view = new Int32Array(workerData.buffer);
       Atomics.store(view, workerData.table + 5, workerData.address + 1);
       const result = Atomics.wait(view, workerData.address >> 2, 0);
       Atomics.store(view, workerData.table + 5, 0);
       parentPort.postMessage(result);`,
      { eval: true, workerData: { buffer: memory.buffer, table: bssTable, address: 4096 } },
    );
    const woken = new Promise((resolve) => worker.once('message', resolve));
    while (Atomics.load(view, bssTable + 5) === 0) await new Promise((resolve) => setTimeout(resolve, 5));
    await new Promise((resolve) => setTimeout(resolve, 20));
    endWaits(memory, undefined, bssBase);
    expect(await woken).toBe('ok');
    expect(Atomics.load(view, bssEnding)).toBe(1);
    expect([...new Uint8Array(memory.buffer, 0, 1024)].every((b) => b === 0)).toBe(true);
    await worker.terminate();
  });
});

describe('readReactors', () => {
  /** The directory of two small modules, each with the custom sections `custom` (name, letters) at its end. */
  function minimalReactorsDir(cellsBase?: number, custom: ReadonlyArray<readonly [string, string]> = []): string {
    const uleb = (v: number): number[] => {
      const out: number[] = [];
      do {
        const b = v & 0x7f;
        v = Math.floor(v / 128);
        out.push(b | (v ? 0x80 : 0));
      } while (v);
      return out;
    };
    const sleb = (v: number): number[] => {
      const out: number[] = [];
      for (;;) {
        const b = v & 0x7f;
        v >>= 7;
        const done = (v === 0 && (b & 0x40) === 0) || (v === -1 && (b & 0x40) !== 0);
        out.push(b | (done ? 0 : 0x80));
        if (done) return out;
      }
    };
    const str = (s: string) => {
      const b = [...new TextEncoder().encode(s)];
      return [...uleb(b.length), ...b];
    };
    const sec = (id: number, payload: number[]) => [id, ...uleb(payload.length), ...payload];
    const customs = custom.flatMap(([name, letters]) => sec(0, [...str(name), ...new TextEncoder().encode(letters)]));
    const serial = new Uint8Array([0, 0x61, 0x73, 0x6d, 1, 0, 0, 0, ...customs]);
    const exportsList = [[...str('grow'), 0, 1]];
    if (cellsBase !== undefined) exportsList.push([...str('__losat_wasm_guard_cells'), 3, 0]);
    const threads = new Uint8Array([
      0, 0x61, 0x73, 0x6d, 1, 0, 0, 0,
      ...sec(1, [2, 0x60, 0, 1, 0x7f, 0x60, 1, 0x7f, 1, 0x7f]),
      ...sec(2, [
        2,
        ...str('env'), ...str('memory'), 2, 3, ...uleb(20), ...uleb(64),
        ...str('wasi_snapshot_preview1'), ...str('sched_yield'), 0, 0,
      ]),
      ...sec(3, [1, 1]),
      ...(cellsBase === undefined ? [] : sec(6, [1, 0x7f, 0, 0x41, ...sleb(cellsBase), 0x0b])),
      ...sec(7, [exportsList.length, ...exportsList.flat()]),
      ...sec(10, [1, 6, 0, 0x20, 0, 0x40, 0, 0x0b]),
      ...customs,
    ]);
    const dir = mkdtempSync(join(tmpdir(), 'losat-read-reactors-'));
    writeFileSync(join(dir, 'losat-web-serial.wasm'), serial);
    writeFileSync(join(dir, 'losat-web-threads.wasm'), threads);
    writeFileSync(
      join(dir, 'artifacts.json'),
      JSON.stringify({ artifacts: { serial: { sha256: sha256Hex(serial) }, threads: { sha256: sha256Hex(threads) } } }),
    );
    return dir;
  }

  it('refuses a threaded reactor without a __losat_wasm_guard_cells reservation at or above 1 MiB', () => {
    for (const bad of [undefined, 65_536]) {
      const dir = minimalReactorsDir(bad);
      try {
        expect(() => readReactors(dir)).toThrow(/lacks a __losat_wasm_guard_cells reservation at or above 1048576 bytes/);
      } finally {
        rmSync(dir, { recursive: true, force: true });
      }
    }
    const okDir = minimalReactorsDir(1_048_576);
    try {
      const built = readReactors(okDir);
      expect(built.threads.sha256).not.toBe(built.threads.artifactSha256);
    } finally {
      rmSync(okDir, { recursive: true, force: true });
    }
  });

  it('refuses a module whose sections cannot be read, and names its file', () => {
    const refuses = (tail: number[], why: string) => {
      const dir = mkdtempSync(join(tmpdir(), 'losat-read-reactors-'));
      const serial = new Uint8Array([0, 0x61, 0x73, 0x6d, 1, 0, 0, 0, ...tail]);
      writeFileSync(join(dir, 'losat-web-serial.wasm'), serial);
      writeFileSync(join(dir, 'artifacts.json'), JSON.stringify({ artifacts: { serial: { sha256: sha256Hex(serial) } } }));
      try {
        expect(() => readReactors(dir)).toThrow(`${join(dir, 'losat-web-serial.wasm')}: ${why}`);
      } finally {
        rmSync(dir, { recursive: true, force: true });
      }
    };
    refuses([0, 9, 1, 0x61], 'a section is longer than the module');
    refuses([0, 0], 'the length of a section cannot be read');
    refuses([0, ...new Array<number>(200).fill(0x80), 0, 0, 2, 1, 0x78], 'the length of a section cannot be read');
  });

  // The names of the functions are 5 % of the download, and no engine reads them to run a module.
  it('leaves the function names out of both modules, and nothing else', () => {
    // A name section of more than 127 bytes (a length of two bytes) between two others; the producers' bytes hold the word too.
    const others = [['producers', 'name'], ['target_features', 'x'.repeat(200)]] as const;
    const read = (custom: ReadonlyArray<readonly [string, string]>) => {
      const dir = minimalReactorsDir(1_048_576, custom);
      try {
        return readReactors(dir);
      } finally {
        rmSync(dir, { recursive: true, force: true });
      }
    };
    const plain = read(others);
    const named = read([others[0], ['name', 'f'.repeat(300)], others[1]]);
    for (const kind of ['serial', 'threads'] as const) {
      expect(Buffer.from(named[kind].bytes).equals(Buffer.from(plain[kind].bytes)), kind).toBe(true);
      expect(named[kind].sha256).toBe(sha256Hex(named[kind].bytes));
      expect(named[kind].artifactSha256).not.toBe(plain[kind].artifactSha256);
    }
    expect(plain.serial).toMatchObject({ sha256: plain.serial.artifactSha256 });
    expect(plain.serial.transform).toBeUndefined();
    expect(named.serial.transform).toBe('function names left out');
    expect(named.threads.transform).toBe(`${plain.threads.transform}; function names left out`);
    // The engine's name in a run's record says "guarded" of the threaded module only.
    const asset = (kind: 'serial' | 'threads') => ({ ...named[kind], url: '/engine', size: named[kind].bytes.length });
    expect(engineBuildName('serial', asset('serial'))).toBe(`losat-web-serial.wasm sha256:${named.serial.artifactSha256.slice(0, 16)}`);
    expect(engineBuildName('threads', asset('threads'))).toBe(`losat-web-threads.wasm sha256:${named.threads.artifactSha256.slice(0, 16)} (shared-memory guard)`);
  });
});

describe('MemoryKeeper', () => {
  afterEach(() => {
    vi.unstubAllGlobals();
  });

  function keeperSignals() {
    vi.stubGlobal(
      'BroadcastChannel',
      class {
        constructor() {
          throw new DOMException('The operation is insecure.', 'SecurityError');
        }
      },
    );
    const buffer = new SharedArrayBuffer(SIGNAL_BYTES);
    const signals = new EngineSignals(buffer);
    const host = signals.nextHost();
    return { buffer, signals, host };
  }

  it('grows the memory to its maximum when asked on the shared buffer, and answers there', async () => {
    const keeper = new MemoryKeeper();
    const memory = new WebAssembly.Memory({ initial: 1, maximum: 6, shared: true });
    const { buffer, signals, host } = keeperSignals();
    try {
      expect(keeper.receive({ type: 'keep', memory, maximumPages: 6, signals: buffer, host })).toEqual({ type: 'ready' });
      expect(await signals.grow()).toBe(true);
      expect(memory.buffer.byteLength).toBe(6 * PAGE);
      // and ended the waits of the memory's threads (endWaits).
      expect(Atomics.load(new Int32Array(memory.buffer), WAITS_ENDING_ADDRESS / 4)).toBe(1);
    } finally {
      signals.close();
    }
  });

  it('ignores a grow request once a newer host has taken over', async () => {
    const keeper = new MemoryKeeper();
    const memory = new WebAssembly.Memory({ initial: 1, maximum: 6, shared: true });
    const { buffer, signals, host } = keeperSignals();
    try {
      expect(keeper.receive({ type: 'keep', memory, maximumPages: 6, signals: buffer, host })).toEqual({ type: 'ready' });
      signals.nextHost();
      const growPromise = signals.grow();
      await new Promise((resolve) => setTimeout(resolve, 20));
      expect(memory.buffer.byteLength).toBe(1 * PAGE);
      signals.close();
      expect(await growPromise).toBe(false);
    } finally {
      signals.close();
    }
  });

  it('answers also when the grow throws: the Gateway ends the runtime only on the answer', async () => {
    const keeper = new MemoryKeeper();
    const broken = {
      get buffer(): ArrayBuffer {
        throw new Error('not readable');
      },
    } as unknown as WebAssembly.Memory;
    const { buffer, signals, host } = keeperSignals();
    try {
      keeper.receive({ type: 'keep', memory: broken, maximumPages: 6, signals: buffer, host });
      expect(await signals.grow()).toBe(true);
    } finally {
      signals.close();
    }
  });
});

describe('pointers of 2 GiB or more', () => {
  /** 2 GiB and four pages: untouched pages take address space only. */
  const bigMemory = () => new WebAssembly.Memory({ initial: TWO_GIB / PAGE + 4 });

  it('passes i32 arguments of the WASI imports on as unsigned values, and i64 arguments unchanged', () => {
    const seen: unknown[][] = [];
    const imports = unsignedImports({
      clock_time_get: (...args: unknown[]) => {
        seen.push(args);
        return 0;
      },
      proc_exit: (...args: unknown[]) => void seen.push(args),
      not_a_function: 1,
    }) as Record<string, (...args: Array<number | bigint>) => unknown>;
    expect(Object.keys(imports)).toEqual(['clock_time_get', 'proc_exit']);
    expect(imports['clock_time_get']!(1, 1n, signed(0x8000_0008))).toBe(0);
    imports['proc_exit']!(-1);
    expect(seen).toEqual([[1, 1n, 0x8000_0008], [0xffff_ffff]]);
  });

  it('the WASI shim writes the clock, random bytes and standard error through high pointers', () => {
    const memory = bigMemory();
    const wasi = createWasi();
    wasi.bind({ exports: { memory } } as unknown as WebAssembly.Instance);
    const imports = wasi.imports as Record<string, (...args: Array<number | bigint>) => number>;
    const bytes = () => new Uint8Array(memory.buffer);
    const view = () => new DataView(memory.buffer);
    const time = TWO_GIB + 8;
    expect(imports['clock_time_get']!(1, 1n, signed(time))).toBe(0);
    expect(view().getBigUint64(time, true)).toBeGreaterThan(0n);

    // random_get: 64 bytes at the pointer, and nothing where a negative start would land.
    const random = TWO_GIB + 4096;
    const wrong = memory.buffer.byteLength + signed(random);
    imports['random_get']!(signed(random), 64);
    expect(bytes().subarray(random, random + 64).some((b) => b !== 0)).toBe(true);
    expect(bytes().subarray(wrong, wrong + 64).every((b) => b === 0)).toBe(true);

    // fd_write to standard error: the iovec, its buffer and the result are all high.
    const text = new TextEncoder().encode('memory allocation of 8 bytes failed\n');
    const iovec = TWO_GIB + 2 * PAGE;
    const buffer = iovec + 64;
    const written = iovec + 32;
    bytes().set(text, buffer);
    view().setUint32(iovec, buffer, true);
    view().setUint32(iovec + 4, text.length, true);
    expect(imports['fd_write']!(2, signed(iovec), 1, signed(written))).toBe(0);
    expect(view().getUint32(written, true)).toBe(text.length);
    expect(wasi.output()).toBe('memory allocation of 8 bytes failed\n');
  });

  it('the ABI binding writes inputs to, and reads responses and errors from, high addresses', () => {
    const memory = bigMemory();
    const input = TWO_GIB + 1024;
    const read = TWO_GIB + 3 * PAGE;
    const response = TWO_GIB + PAGE;
    const failure = TWO_GIB + 2 * PAGE;
    // The small JSON on stream 2 and the record's ID and length on stream 16 (ABI v2 §5, version 23).
    const sent = answer('{"handle": 7, "record_count": 1}', keyFrames([{ id: 'a', length: 4 }]));
    const message = new TextEncoder().encode('LOSAT query error');
    const calls: number[][] = [];
    const ref: { abi?: ReactorAbi } = {};
    const exports = {
      memory,
      losat_web2_alloc: () => signed(input),
      losat_web2_dealloc: (ptr: number, len: number) => {
        calls.push([ptr, len]);
        return 0;
      },
      losat_web2_register: (programPtr: number, programLen: number, role: number, dataLoaders: number, parseDeflines: number, len: number) => {
        calls.push([programPtr, programLen, role, dataLoaders, parseDeflines, len]);
        expect(ref.abi!.inputRead(0, 0, signed(read), len)).toBe(0);
        for (const [stream, bytes] of sent) {
          new Uint8Array(memory.buffer, response, bytes.length).set(bytes);
          ref.abi!.emit(stream, signed(response), bytes.length);
        }
        return 7;
      },
      losat_web2_release: () => 0,
      losat_web2_validate: () => -1,
      losat_web2_last_error_ptr: () => {
        new Uint8Array(memory.buffer, failure, message.length).set(message);
        return signed(failure);
      },
      losat_web2_last_error_len: () => message.length,
    } as unknown as AbiExports;
    ref.abi = new ReactorAbi(exports);
    expect(signed(input)).toBeLessThan(0);
    expect(ref.abi.register('blastn', 1, true, false, new Uint8Array([62, 97, 10, 65]))).toEqual({ handle: 7, records: recordKeys([{ id: 'a', length: 4 }]) });
    // The input's bytes are at the unsigned address that the engine read them to, and the argument at its own.
    expect([...new Uint8Array(memory.buffer, read, 4)]).toEqual([62, 97, 10, 65]);
    expect(new TextDecoder().decode(new Uint8Array(memory.buffer, input, 6))).toBe('blastn');
    // The engine receives the pointers it gave; as i32 they are the same bits.
    expect(calls[0]!.map(signed)).toEqual([signed(input), 6, 1, 1, 0, 4]);
    expect(ref.abi.validate(['blastn'])).toEqual({ ok: false, message: 'LOSAT query error' });
  });
});

// --- the built reactors (LOSAT_WEB_REACTORS) ---------------------------------------------------

const reactors = findReactors();
const LOSAT = resolve(import.meta.dirname, '../../../../LOSAT');
const sha256 = (bytes: Uint8Array) => createHash('sha256').update(bytes).digest('hex');

describe.skipIf(reactors === undefined)('the serial reactor with its heap above 2 GiB', () => {
  const module = reactors === undefined ? undefined : new WebAssembly.Module(reactors.serial.bytes as BufferSource);

  /**
   * An instance as instantiateSerial makes it, whose memory then grows past 2 GiB and whose
   * free memory below that is used up, so that every allocation of the search is high.
   */
  async function highInstance(): Promise<{ abi: ReactorAbi; exports: AbiExports }> {
    const wasi = createWasi();
    const bound: { abi?: ReactorAbi } = {};
    const instance = await WebAssembly.instantiate(module!, {
      ...hostImports(() => bound.abi!),
      wasi_snapshot_preview1: wasi.imports,
    });
    const exports = instance.exports as unknown as AbiExports;
    const abi = new ReactorAbi(exports, () => wasi.output());
    bound.abi = abi;
    wasi.initialize(instance);
    exports.memory.grow(TWO_GIB / PAGE + 1024 - exports.memory.buffer.byteLength / PAGE);
    for (const size of [PAGE, 4096, 256, 16]) {
      for (let i = 0; i < 100_000; i++) {
        const ptr = exports.losat_web2_alloc(size) >>> 0;
        if (ptr === 0) throw new Error(`the engine could not allocate ${size} bytes`);
        if (ptr >= TWO_GIB) {
          exports.losat_web2_dealloc(ptr, size);
          break;
        }
      }
    }
    return { abi, exports };
  }

  /** One search per program of LOSAT Web: V-BR cells of LOSAT/tests/outfmt0_manifest.tsv (run from LOSAT/). */
  const CASES = [
    { id: 'compact.blastn', argv: ['blastn', '-task', 'blastn'], query: 'tests/fasta/blastn_parity_compact.fasta', subject: 'tests/fasta/blastn_parity_compact.fasta' },
    { id: 'width.blastp', argv: ['blastp'], query: 'tests/fasta/outfmt0/pwidth_q.faa', subject: 'tests/fasta/outfmt0/pwidth_s.faa' },
    { id: 'width.tblastn', argv: ['tblastn'], query: 'tests/fasta/outfmt0/twidth_q.faa', subject: 'tests/fasta/outfmt0/twidth_s.fna' },
    { id: 'tblastx.multi', argv: ['tblastx'], query: 'tests/fasta/outfmt0/tblastx_multi_query.fasta', subject: 'tests/fasta/outfmt0/tblastx_multi_subject.fasta' },
  ] as const;

  /** SHA-256 and length of every stream of one search. */
  function search(abi: ReactorAbi, testCase: (typeof CASES)[number]): Record<number, { sha256: string; bytes: number }> {
    const [program, ...options] = testCase.argv;
    const query = abi.register(program, ROLE_QUERY, true, false, readFileSync(resolve(LOSAT, testCase.query)));
    const subject = abi.register(program, ROLE_SUBJECT, true, false, readFileSync(resolve(LOSAT, testCase.subject)));
    const streams = new Map<number, Uint8Array[]>();
    const argv = [program, '-query', testCase.query, '-subject', testCase.subject, ...options, '-num_threads', '1'];
    abi.run(argv, query.handle, subject.handle, (stream, bytes) => streams.set(stream, [...(streams.get(stream) ?? []), bytes.slice()]));
    abi.release(query.handle);
    abi.release(subject.handle);
    const out: Record<number, { sha256: string; bytes: number }> = {};
    for (const [stream, chunks] of streams) {
      const joined = Buffer.concat(chunks);
      out[stream] = { sha256: sha256(joined), bytes: joined.length };
    }
    return out;
  }

  for (const testCase of CASES) {
    it(`${testCase.id}: every stream is the ordinary instance's`, async () => {
      const ordinary = search((await instantiateSerial(module!)).abi, testCase);
      const { abi, exports } = await highInstance();
      expect(exports.losat_web2_alloc(16) >>> 0).toBeGreaterThanOrEqual(TWO_GIB);
      const high = search(abi, testCase);
      for (const format of OUTPUT_FORMATS) expect(ordinary[format]?.bytes, `${testCase.id} outfmt ${format}`).toBeGreaterThan(0);
      expect(high).toEqual(ordinary);
      expect(abi.memoryBytes()).toBeGreaterThan(TWO_GIB);
    }, 60_000);
  }

  // The engine takes the memory of the records while it reads the input: no refusal comes before it.
  describe('an input whose records do not fit in the memory', () => {
    /** Leaves the engine 16 MiB that it can still take of the 4 GiB. */
    const fill = ({ memory }: AbiExports) => memory.grow(65_536 - 256 - memory.buffer.byteLength / PAGE);
    const exportsOf = (abi: ReactorAbi) => (abi as unknown as { exports: AbiExports }).exports;
    const large = `>large\n${'ACGT'.repeat(16 * 1024 * 1024)}\n`;
    const small = '>small\nACGTTGCAAGGCTTACGGATCCATTGCAGTACCGATTGCATGCCAGT\n';

    it('needs more memory, says a check of it; the next check works', async () => {
      let opened = 0;
      // The checks that begin with the scans get no engine, and a run's input ends them: those below are asked for.
      let scanning = true;
      const { data } = engineSession(reactors!.serial.bytes, async () => {
        if (scanning) throw new Error('no engine yet');
        const { abi } = await instantiateSerial(module!);
        if (opened++ === 0) fill(exportsOf(abi));
        return abi;
      });
      const reader = { program: 'blastn', role: 'subject', dataLoaders: true, parseDeflines: false } as const;
      const ids: string[] = [];
      for (const text of [large, small]) ids.push((await data.indexSource((await data.addSource(new File([text], 'x.fna'))).sourceId, reader)).revisionId);
      for (const id of ids) await data.buildRunInput([id]);
      scanning = false;
      await expect(data.checkInput(reader, [ids[0]!])).rejects.toMatchObject({
        name: 'InputMemoryError',
        message: 'This input needs more memory than the browser can give.',
        cause: { name: 'EngineStoppedError', outOfMemory: true },
      });
      await expect(data.checkInput(reader, [ids[1]!])).resolves.toEqual({ ok: true, records: 1 });
      await expect(data.checkInput(reader, [ids[0]!])).resolves.toEqual({ ok: true, records: 1 });
      expect(opened).toBe(3);
    }, 60_000);

    it('ends its run with the words of every run that is out of memory; the next run works', async () => {
      const engine = new NodeEngine(module!);
      const input = (id: string, text: string) => ({ revisionIds: [id], bytes: new TextEncoder().encode(text), sha256: id, records: recordKeys([{ id, length: text.split('\n')[1]!.length }]) });
      const run = (subject: ReturnType<typeof input>) => {
        const streams = new Map<number, number>();
        const output: RunOutputSink = {
          postMessage: (message) => {
            if (message.type === 'chunk') streams.set(message.stream, (streams.get(message.stream) ?? 0) + message.bytes.length);
          },
        };
        const argv = ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-outfmt', '6'];
        return engine.run({ runId: 'r', requestedThreads: 1, argv, query: input('small', small), subject }, output, () => undefined).then(() => streams);
      };
      expect((await run(input('small', small))).get(6)).toBeGreaterThan(0);
      fill(exportsOf((engine as unknown as { runtime: { loaded: { instance: { abi: ReactorAbi } } } }).runtime.loaded.instance.abi));
      await expect(run(input('large', large))).rejects.toThrow(/^The engine stopped \(it ran out of memory\): /);
      expect((await run(input('small', small))).get(6)).toBeGreaterThan(0);
    }, 60_000);
  });
});
