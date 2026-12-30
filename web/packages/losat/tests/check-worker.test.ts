// The worker of checks (src/infra/reactor/check-worker.ts): what it says at its start, and its answer to a command. With a
// stubbed worker scope, synchronous read and engine, and with the serial reactor of LOSAT_WEB_REACTORS where it is given.
import { existsSync, readFileSync } from 'node:fs';
import { join } from 'node:path';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { FastaReader } from '../src/domain/dataset.ts';
import type { CheckAnswer, CheckCommand } from '../src/infra/reactor/worker-checker.ts';

const engine = vi.hoisted(() => ({ instantiate: undefined as ((module: unknown) => Promise<unknown>) | undefined }));
vi.mock('../src/infra/reactor/instance.ts', async (importOriginal) => {
  const real = await importOriginal<typeof import('../src/infra/reactor/instance.ts')>();
  return { ...real, instantiateSerial: (module: WebAssembly.Module) => engine.instantiate!(module) };
});

const REACTORS = process.env['LOSAT_WEB_REACTORS'];
const SERIAL = REACTORS === undefined ? undefined : join(REACTORS, 'losat-web-serial.wasm');
const READER: FastaReader = { program: 'blastn', role: 'query', dataLoaders: false, parseDeflines: false };
const MODULE = {} as WebAssembly.Module;
const TEXT = '>a\nACGTACGTACGT\n>b\nACGTTTTT\n';

/** What happened, in order. */
let log: string[];
let scope: {
  posted: CheckAnswer[];
  onmessage: ((event: MessageEvent<CheckCommand | null>) => void) | null;
  onmessageerror: (() => void) | null;
  postMessage(message: CheckAnswer): void;
};

/** A Blob of `text` that the stubbed FileReaderSync reads; `fail` is thrown by its reads. */
function blobOf(text: string, fail?: unknown): Blob {
  const bytes = new TextEncoder().encode(text);
  return { slice: (start: number, end: number) => ({ bytes: bytes.slice(start, end), fail }) } as unknown as Blob;
}

const commandOf = (blob: Blob, length: number): Extract<CheckCommand, { type: 'check' }> => ({
  type: 'check',
  reader: READER,
  ranges: { blobs: [blob], blobAt: new Uint32Array(1), starts: new Float64Array(1), ends: new Float64Array([length]) },
  windowBytes: 1024,
});

/** Starts the worker's script anew, with its first command; `locks` are its navigator.locks. */
async function start(locks: unknown = { request: async (name: string, _: unknown, held: () => unknown) => (log.push(`lock ${name}`), held()) }, module = MODULE): Promise<void> {
  vi.stubGlobal('navigator', { locks });
  vi.resetModules();
  await import('../src/infra/reactor/check-worker.ts');
  scope.onmessage?.({ data: { type: 'open', module } } as MessageEvent<CheckCommand>);
}

/** What the worker answers to `command`, which it gets, as its caller sends it, after it said that it runs; it says first that it begins. */
async function ask(command: CheckCommand): Promise<CheckAnswer> {
  await vi.waitFor(() => expect(scope.posted[0]).toMatchObject({ type: 'started' }));
  const before = scope.posted.length;
  scope.onmessage?.({ data: command } as MessageEvent<CheckCommand>);
  await vi.waitFor(() => expect(scope.posted).toHaveLength(before + 2));
  expect(scope.posted[before]).toEqual({ type: 'begun' });
  return scope.posted[before + 1]!;
}

beforeEach(() => {
  log = [];
  scope = {
    posted: [],
    onmessage: null,
    onmessageerror: null,
    postMessage(message) {
      log.push(message.type);
      this.posted.push(message);
    },
  };
  vi.stubGlobal('self', scope);
  vi.stubGlobal(
    'FileReaderSync',
    class {
      readAsArrayBuffer({ bytes, fail }: { bytes: Uint8Array; fail?: unknown }): ArrayBufferLike {
        if (fail !== undefined) throw fail;
        return bytes.buffer;
      }
    },
  );
});
afterEach(() => {
  engine.instantiate = undefined;
  vi.unstubAllGlobals();
});

describe("a check's worker", () => {
  it('holds a lock of its own before it says so and before the engine reads, and answers with the number of records alone', async () => {
    const read: string[] = [];
    const modules: unknown[] = [];
    engine.instantiate = async (module) => {
      modules.push(module);
      return {
        abi: {
          register: (program: string, role: number, dataLoaders: boolean, parseDeflines: boolean, input: { size: number; read(offset: number, into: Uint8Array): void }) => {
            log.push('register');
            const bytes = new Uint8Array(input.size);
            input.read(0, bytes);
            read.push(new TextDecoder().decode(bytes));
            return { handle: 1, records: { count: 2, idBytes: new Uint8Array(4), idEnds: new Float64Array(2), lengths: new Float64Array(2) }, readerError: 'the reader stopped' };
          },
          release: () => log.push('release'),
          memoryBytes: () => memory,
        },
      };
    };
    let memory = 100;
    await start();
    const answer = await ask(commandOf(blobOf(TEXT), TEXT.length));
    const { lifeLock } = scope.posted[0] as { lifeLock: string };
    expect(lifeLock).toMatch(/^losat-web:check-life:[-0-9a-f]{36}$/);
    expect(log).toEqual([`lock ${lifeLock}`, 'started', 'begun', 'register', 'release', 'checked']);
    expect(modules).toEqual([MODULE]);
    expect(read).toEqual([TEXT]);
    const check = { ok: true, records: { count: 2 }, readerError: 'the reader stopped' };
    expect(answer).toEqual({ type: 'checked', check, grown: false, unread: 0 });
    // The next checks are of the same engine; it says once its memory is larger than when it opened.
    memory = 101;
    expect(await ask(commandOf(blobOf('>c\nAC\n'), 6))).toEqual({ type: 'checked', check, grown: true, unread: 0 });
    expect(modules).toEqual([MODULE]);
    expect(read).toEqual([TEXT, '>c\nAC\n']);
  });

  it.each([
    ['there are no Web Locks', {}],
    ['the browser refuses the lock', { request: () => Promise.reject(new DOMException('refused', 'SecurityError')) }],
  ])('names no lock where %s, and checks', async (_, locks) => {
    engine.instantiate = () => Promise.reject(new Error('no memory for an instance'));
    await start(locks);
    const answer = await ask(commandOf(blobOf(TEXT), TEXT.length));
    expect(scope.posted[0]).toEqual({ type: 'started' });
    // An instance that cannot be opened: LOSAT's failure, with nothing read.
    expect(answer).toEqual({
      type: 'failed',
      name: 'UnavailableError',
      message: 'LOSAT could not start its engine (no memory for an instance)',
      outOfMemory: false,
      unread: 0,
      readFailed: false,
    });
  });

  it('tells a refusal of the input, a stop for want of memory and a failed read apart', async () => {
    const answerTo = async (blob: Blob, register: (abi: typeof import('../src/infra/reactor/abi.ts'), input: { read(offset: number, into: Uint8Array): void }) => never) => {
      scope.posted = [];
      engine.instantiate = async () => {
        // Of the modules that this start loaded, whose errors the worker knows.
        const abi = await import('../src/infra/reactor/abi.ts');
        return { abi: { register: (...args: unknown[]) => register(abi, args[4] as never), memoryBytes: () => 100 } };
      };
      await start();
      return ask(commandOf(blob, TEXT.length));
    };
    expect(await answerTo(blobOf(TEXT), (abi) => { throw new abi.EngineCallError('query record 1 is refused'); })).toEqual({
      type: 'checked',
      check: { ok: false, message: 'query record 1 is refused' },
      grown: false,
      unread: 0,
    });
    const full = (abi: typeof import('../src/infra/reactor/abi.ts'), input: { read(offset: number, into: Uint8Array): void }): never => {
      input.read(0, new Uint8Array(3));
      throw new abi.EngineStoppedError('The engine stopped (it ran out of memory)', { outOfMemory: true });
    };
    expect(await answerTo(blobOf(TEXT), full)).toEqual({
      type: 'failed',
      name: 'EngineStoppedError',
      message: 'The engine stopped (it ran out of memory)',
      outOfMemory: true,
      unread: 0,
      readFailed: false,
    });
    const gone = new DOMException('The requested file could not be read', 'NotReadableError');
    expect(await answerTo(blobOf(TEXT, gone), (_, input) => { input.read(5, new Uint8Array(3)); throw new Error('read'); })).toEqual({
      type: 'failed',
      name: 'NotReadableError',
      message: 'The requested file could not be read',
      outOfMemory: false,
      unread: 0,
      readFailed: true,
    });
  });

  it('reads the input from the memory that it shares with its caller, where it gets one, and asks that for the windows', async () => {
    const HEADER_BYTES = 64;
    const slot = 8;
    const command = { ...commandOf(blobOf(TEXT, new Error('read by the worker')), TEXT.length), windowBytes: slot };
    const read = new Uint8Array(TEXT.length);
    /** The caller's side: it has each window in the memory by the time that the engine needs it, but the one from `gone` on. */
    const callerOf = (gone = Infinity) => {
      const shared = new SharedArrayBuffer(HEADER_BYTES + 2 * slot);
      const fill = (at: number, window: number) => {
        new Uint8Array(shared, HEADER_BYTES + at * slot, slot).set(new TextEncoder().encode(TEXT).subarray(window, window + slot));
        new Int32Array(shared)[at] = window === gone ? 2 : 1;
      };
      fill(0, 0);
      fill(1, slot);
      const { postMessage } = scope;
      scope.postMessage = function (message) {
        if (message.type !== 'read') return postMessage.call(this, message);
        log.push(`read ${message.window} into ${message.slot}`);
        fill(message.slot, message.window);
      };
      return shared;
    };
    const { EngineAnswerError } = await import('../src/infra/reactor/abi.ts');
    engine.instantiate = async () => ({
      abi: {
        register: (...args: unknown[]) => {
          (args[4] as { read(offset: number, into: Uint8Array): void }).read(0, read);
          throw new EngineAnswerError('after the read');
        },
        memoryBytes: () => 100,
      },
    });
    await start();
    log = [];
    expect(await ask({ ...command, shared: callerOf() })).toMatchObject({ type: 'failed', message: 'after the read', unread: TEXT.length, readFailed: false });
    expect(new TextDecoder().decode(read)).toBe(TEXT);
    expect(log).toEqual(['begun', 'read 16 into 0', 'read 24 into 1', 'failed']);
    expect(await ask({ ...command, shared: callerOf(16) })).toMatchObject({ type: 'failed', unread: 16, readFailed: true });
    // A verdict that needs only the beginning says so: the caller has the rest to read.
    engine.instantiate = async () => {
      // Of the modules that this start loaded, whose errors the worker knows.
      const { EngineCallError } = await import('../src/infra/reactor/abi.ts');
      return {
        abi: {
          register: (...args: unknown[]) => {
            (args[4] as { read(offset: number, into: Uint8Array): void }).read(0, new Uint8Array(3));
            throw new EngineCallError('refused');
          },
          memoryBytes: () => 100,
        },
      };
    };
    await start();
    expect(await ask({ ...command, shared: callerOf() })).toEqual({ type: 'checked', check: { ok: false, message: 'refused' }, grown: false, unread: slot });
  });

  it('takes ranges that it cannot hold for a read that failed', async () => {
    await start();
    const command = commandOf(blobOf(TEXT), TEXT.length);
    const ends = { get length(): number { throw new RangeError('Array buffer allocation failed'); }, map: () => ends };
    expect(await ask({ ...command, ranges: { ...command.ranges, ends: ends as unknown as Float64Array } })).toEqual({
      type: 'failed',
      name: 'RangeError',
      message: 'Array buffer allocation failed',
      outOfMemory: false,
      unread: 0,
      readFailed: true,
    });
  });

  it.each(['started', 'begun', 'failed'] as const)('throws what the browser says of a post of "%s" that it refused, as an error event for its caller', async (refused) => {
    const full = new DOMException('the message could not be cloned', 'DataCloneError');
    const { postMessage } = scope;
    scope.postMessage = function (message) {
      if (message.type === refused) throw full;
      postMessage.call(this, message);
    };
    engine.instantiate = () => Promise.reject(new Error('no memory for an instance'));
    const later = vi.spyOn(globalThis, 'setTimeout').mockReturnValue(0 as never);
    try {
      await start();
      scope.onmessage?.({ data: commandOf(blobOf(TEXT), TEXT.length) } as MessageEvent<CheckCommand>);
      await vi.waitFor(() => expect(later).toHaveBeenCalledOnce());
      expect(later.mock.calls[0]![0]).toThrow(full);
    } finally {
      later.mockRestore();
    }
  });

  it('says that it could not read its command, as either event', async () => {
    await start();
    await vi.waitFor(() => expect(scope.posted).toHaveLength(1));
    scope.onmessageerror?.();
    scope.onmessage?.({ data: null } as MessageEvent<null>);
    expect(scope.posted.slice(1)).toEqual([{ type: 'unread' }, { type: 'unread' }]);
  });

  it.skipIf(SERIAL === undefined || !existsSync(SERIAL))('checks an input on the serial reactor: its records, and its refusal in the words of the engine', async () => {
    const module = await WebAssembly.compile(readFileSync(SERIAL!));
    engine.instantiate = async (compiled) => {
      const instance = await vi.importActual<typeof import('../src/infra/reactor/instance.ts')>('../src/infra/reactor/instance.ts');
      return instance.instantiateSerial(compiled as WebAssembly.Module);
    };
    await start(undefined, module);
    expect(await ask(commandOf(blobOf(TEXT), TEXT.length))).toEqual({ type: 'checked', check: { ok: true, records: { count: 2 } }, grown: false, unread: 0 });
    const id = 'NC_000001\n';
    const refused = await ask({ ...commandOf(blobOf(id), id.length), reader: { ...READER, dataLoaders: true } });
    expect(refused).toEqual({ type: 'checked', check: { ok: false, message: expect.stringMatching(/^the first line of the query \("NC_000001"\) is not a defline/) }, grown: false, unread: 0 });
    const large = `>c\n${'ACGTTGCA'.repeat(500_000)}\n`;
    expect(await ask({ ...commandOf(blobOf(large), large.length), windowBytes: 1 << 24 })).toEqual({ type: 'checked', check: { ok: true, records: { count: 1 } }, grown: true, unread: 0 });
  });
});
