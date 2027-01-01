// Pure parts of the engine runtime: the thread and renewal policy, the check of an engine
// module before it is compiled, and the message of an instance that stopped. With
// LOSAT_WEB_REACTORS, the module check also runs on the built reactors, and the
// RecordScanner contract and the inflation of compressed sources run against the serial
// reactor in Node.
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import { constants as zlib, gzipSync, zstdCompressSync } from 'node:zlib';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import {
  instantiateSerial,
  loadReactor,
  ReactorInflater,
  ReactorInputChecker,
  ReactorLetterReader,
  ReactorScanner,
  reopening,
  sha256Hex,
  toProgramDescription,
  ROLE_SUBJECT,
} from 'losat';
import { INFLATED_TOO_LARGE, InputMismatchError, type EngineDownloadProgress, type InputSource } from 'losat/ports';
import { parseToolDescription, recordAt, recordId, recordKeyList, recordKeys } from 'losat/domain';
import { findReactors } from '../../build/reactors';
import { BLAST_FORMATTER_USAGE_ORDER, MAKEBLASTDB_USAGE_ORDER, MASKING_USAGE_ORDER, WINDOWMASKER_USAGE_ORDER } from '../../src/domain/tools';
import { ABI_VERSION, EngineStoppedError, ReactorAbi, stopMessage, type AbiExports } from '../../../packages/losat/src/infra/reactor/abi';
import { ABI_EXPORTS, inspectReactor } from '../../../packages/losat/src/infra/reactor/artifact';
import { EngineDownload } from '../../../packages/losat/src/infra/reactor/download';
import { DataService } from '../../src/infra/data/data-service';
import { inflateFile } from '../../src/infra/data/inflate';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { PROGRAMS } from '../../src/domain/programs';
import {
  AUTO_MANY_THREADS_FROM_BYTES,
  AUTO_MAX_THREADS,
  AUTO_SERIAL_BELOW_BYTES,
  AUTO_SMALL_MAX_THREADS,
  chooseThreads,
  DEFAULT_RENEWAL,
  renewalReason,
} from '../../../packages/losat/src/infra/engine-worker/policy';
import { engineVersion } from '../../../packages/losat/build/build';
import { inputPieces } from '../../../packages/losat/src/infra/engine-worker/input-pieces';
import { InstanceUse } from '../../../packages/losat/src/infra/engine-worker/instance-use';
import { EngineRuntime } from '../../../packages/losat/src/infra/engine-worker/runtime';
import { warmUp, warmUpInputs } from '../../../packages/losat/src/infra/engine-worker/warm-up';
import { settle } from './support/wait';

// The runtime's calls of the warm-up are counted; the warm-up itself runs as it is.
vi.mock('../../../packages/losat/src/infra/engine-worker/warm-up', async (importOriginal) => {
  const actual = await importOriginal<typeof import('../../../packages/losat/src/infra/engine-worker/warm-up')>();
  return { ...actual, warmUp: vi.fn(actual.warmUp) };
});
import { RECORD_SCANNER_CASES } from '../contract/record-scanner.contract';

/** A tool's `-xmlhelp` as FakeEngine's files hold it: 0.0.0 for the crate's version, so that a new version leaves the files as they are. */
function withoutVersion(xml: string): string {
  expect(xml).toContain(`<version>${engineVersion()}</version>`);
  return xml.replaceAll(engineVersion(), '0.0.0');
}

describe('chooseThreads', () => {
  it('keeps an explicit request', () => {
    expect(chooseThreads(1, 10 ** 9, 16)).toBe(1);
    expect(chooseThreads(4, 10, 2)).toBe(4);
  });

  it('runs Auto serially below the size threshold', () => {
    expect(chooseThreads('auto', AUTO_SERIAL_BELOW_BYTES - 1, 16)).toBe(1);
  });

  it('runs Auto with up to half the logical processors from the threshold on, within the maximum', () => {
    expect(chooseThreads('auto', AUTO_SERIAL_BELOW_BYTES, 8)).toBe(4);
    expect(chooseThreads('auto', AUTO_MANY_THREADS_FROM_BYTES, 32)).toBe(16);
    expect(chooseThreads('auto', AUTO_MANY_THREADS_FROM_BYTES, 64)).toBe(AUTO_MAX_THREADS);
    expect(chooseThreads('auto', AUTO_MANY_THREADS_FROM_BYTES, 256)).toBe(AUTO_MAX_THREADS);
    expect(chooseThreads('auto', AUTO_SERIAL_BELOW_BYTES, 1)).toBe(1);
    // A browser that does not report the processors.
    expect(chooseThreads('auto', AUTO_SERIAL_BELOW_BYTES, 0)).toBe(1);
  });

  it('runs Auto on fewer threads below the size from which many threads pay', () => {
    expect(chooseThreads('auto', AUTO_MANY_THREADS_FROM_BYTES - 1, 64)).toBe(AUTO_SMALL_MAX_THREADS);
    expect(chooseThreads('auto', AUTO_SERIAL_BELOW_BYTES, 64)).toBe(AUTO_SMALL_MAX_THREADS);
    expect(chooseThreads('auto', AUTO_MANY_THREADS_FROM_BYTES - 1, 8)).toBe(4);
  });
});

describe('renewalReason', () => {
  it('renews at the high-water mark of the linear memory', () => {
    expect(renewalReason({ linearBytesAfter: DEFAULT_RENEWAL.highWaterBytes - 1, instanceRuns: 1 }, DEFAULT_RENEWAL)).toBeUndefined();
    expect(renewalReason({ linearBytesAfter: DEFAULT_RENEWAL.highWaterBytes, instanceRuns: 1 }, DEFAULT_RENEWAL)).toMatch(/memory reached/);
  });

  it('renews after a maximum number of searches when one is set, and by default never for the count', () => {
    const limits = { ...DEFAULT_RENEWAL, maxRuns: 3 };
    expect(renewalReason({ linearBytesAfter: 0, instanceRuns: 2 }, limits)).toBeUndefined();
    expect(renewalReason({ linearBytesAfter: 0, instanceRuns: 3 }, limits)).toMatch(/ran 3 searches/);
    expect(renewalReason({ linearBytesAfter: 0, instanceRuns: 1_000_000 }, DEFAULT_RENEWAL)).toBeUndefined();
  });
});

// --- a minimal module encoder for inspectReactor ---------------------------------------------

const uleb = (value: number): number[] => {
  const out: number[] = [];
  do {
    const byte = value & 0x7f;
    value = Math.floor(value / 128);
    out.push(byte | (value ? 0x80 : 0));
  } while (value);
  return out;
};
const name = (text: string) => {
  const bytes = [...new TextEncoder().encode(text)];
  return [...uleb(bytes.length), ...bytes];
};
const vector = (items: number[][]) => [...uleb(items.length), ...items.flat()];
const section = (id: number, bytes: number[]) => [id, ...uleb(bytes.length), ...bytes];

interface ModuleSpec {
  readonly exports?: readonly string[];
  /** Imported function names (module.field) of type () -> i32. */
  readonly functionImports?: readonly string[];
  /** env.memory: [flags, initial, maximum?] with flag bit 0 = has maximum, bit 1 = shared. */
  readonly importedMemory?: readonly number[];
  readonly ownMemory?: readonly number[];
  /** Raw global entries for section 6, e.g. [0x7f, 0, 0x41, ...sleb, 0x0b]. */
  readonly globals?: readonly (readonly number[])[];
  /** Extra raw export entries [nameBytes..., kind, indexBytes...]. */
  readonly extraExports?: readonly (readonly number[])[];
  /** What every function returns (0 to 63); 0 by default. */
  readonly returns?: number;
}

/** A module whose functions all have type () -> i32 and return 0 (or `returns`). */
function moduleBytes(spec: ModuleSpec): Uint8Array {
  const functionImports = spec.functionImports ?? [];
  const exports = spec.exports ?? [];
  const functions = exports.filter((e) => e !== 'memory');
  const imports = functionImports.map((full) => {
    const [module, field] = full.split('.');
    return [...name(module!), ...name(field!), 0, 0];
  });
  if (spec.importedMemory !== undefined) imports.push([...name('env'), ...name('memory'), 2, ...spec.importedMemory.flatMap(uleb)]);
  const offset = functionImports.length;
  const exportEntries = [
    ...exports.map((e) => (e === 'memory' ? [...name(e), 2, 0] : [...name(e), 0, ...uleb(offset + functions.indexOf(e))])),
    ...(spec.extraExports ?? []).map((entry) => [...entry]),
  ];
  return new Uint8Array([
    0, 0x61, 0x73, 0x6d, 1, 0, 0, 0,
    ...section(1, [1, 0x60, 0, 1, 0x7f]),
    ...(imports.length > 0 ? section(2, vector(imports)) : []),
    ...section(3, vector(functions.map(() => [0]))),
    ...(spec.ownMemory !== undefined ? section(5, [1, ...spec.ownMemory.flatMap(uleb)]) : []),
    ...(spec.globals !== undefined ? section(6, vector(spec.globals.map((g) => [...g]))) : []),
    ...section(7, vector(exportEntries)),
    ...section(10, vector(functions.map(() => [4, 0, 0x41, spec.returns ?? 0, 0x0b]))),
  ]);
}

const SERIAL: ModuleSpec = { exports: ABI_EXPORTS, ownMemory: [1, 17, 16384] };
const THREADED: ModuleSpec = {
  exports: [...ABI_EXPORTS, 'wasi_thread_start'],
  functionImports: ['wasi.thread-spawn'],
  importedMemory: [3, 17, 16384],
};

describe('inspectReactor', () => {
  it('finds a serial reactor and its own memory', () => {
    const bytes = moduleBytes(SERIAL);
    expect(WebAssembly.validate(bytes as BufferSource)).toBe(true);
    expect(inspectReactor(bytes)).toEqual({ kind: 'serial-reactor', memory: { initial: 17, maximum: 16384, shared: false } });
  });

  it('finds a threaded reactor and the maximum of the shared memory it imports', () => {
    const bytes = moduleBytes(THREADED);
    expect(inspectReactor(bytes)).toEqual({ kind: 'threaded-reactor', memory: { initial: 17, maximum: 16384, shared: true } });
  });

  it('rejects a module without every ABI v2 export', () => {
    expect(() => inspectReactor(moduleBytes({ ...SERIAL, exports: ABI_EXPORTS.filter((e) => e !== 'losat_web2_run') }))).toThrow(
      'the engine module lacks the exports losat_web2_run',
    );
  });

  it('rejects a threaded module without a shared memory with a maximum, or without wasi_thread_start', () => {
    expect(() => inspectReactor(moduleBytes({ ...THREADED, importedMemory: [2, 17] }))).toThrow(/one shared memory with a maximum/);
    expect(() => inspectReactor(moduleBytes({ ...THREADED, exports: ABI_EXPORTS }))).toThrow(/lacks wasi_thread_start/);
  });

  it('rejects bytes that are not a WebAssembly module', () => {
    expect(() => inspectReactor(new TextEncoder().encode('<!doctype html>'))).toThrow('the engine file is not a WebAssembly module');
  });

  it('reads __losat_wasm_guard_cells on a threaded reactor and leaves serial globals untouched', () => {
    // Extended-const (i32.const 1; i32.const 2; i32.add; end) in a serial reactor is accepted.
    const serialExtended = moduleBytes({ ...SERIAL, globals: [[0x7f, 0, 0x41, 1, 0x41, 2, 0x6a, 0x0b]] });
    expect(WebAssembly.validate(serialExtended as BufferSource)).toBe(true);
    expect(inspectReactor(serialExtended)).toEqual({ kind: 'serial-reactor', memory: { initial: 17, maximum: 16384, shared: false } });
    // 1,048,576 (2^20) in signed LEB128 = [0x80, 0x80, 0xc0, 0x00].
    const guardExport = [...name('__losat_wasm_guard_cells'), 3, 0];
    const withGuard = moduleBytes({
      ...THREADED,
      importedMemory: [3, 20, 16384],
      globals: [[0x7f, 0, 0x41, 0x80, 0x80, 0xc0, 0x00, 0x0b]],
      extraExports: [guardExport],
    });
    expect(WebAssembly.validate(withGuard as BufferSource)).toBe(true);
    expect(inspectReactor(withGuard)).toEqual({
      kind: 'threaded-reactor',
      memory: { initial: 20, maximum: 16384, shared: true },
      guardCellsBase: 1_048_576,
    });
    // Misaligned (1028 = [0x84, 0x08]) or non-global export is rejected.
    const misaligned = moduleBytes({
      ...THREADED,
      importedMemory: [3, 20, 16384],
      globals: [[0x7f, 0, 0x41, 0x84, 0x08, 0x0b]],
      extraExports: [guardExport],
    });
    expect(() => inspectReactor(misaligned)).toThrow('the threaded engine module has an invalid __losat_wasm_guard_cells export');
    const wrongKind = moduleBytes({ ...THREADED, extraExports: [[...name('__losat_wasm_guard_cells'), 0, 0]] });
    expect(() => inspectReactor(wrongKind)).toThrow('the threaded engine module has an invalid __losat_wasm_guard_cells export');
  });
});

describe('loadReactor', () => {
  // The build serves each module gzip-compressed (the package's engineFile; record DW-58 of docs/losat_web_gui_plan.md).
  const bytes = moduleBytes(SERIAL);
  const file = gzipSync(bytes, { level: 9 });
  const asset = { url: '/engine/serial.wasm.gzip', sha256: createHash('sha256').update(bytes).digest('hex'), size: bytes.length, artifactSha256: 'a'.repeat(64) };
  const serve = (type: string, status = 200, body: Uint8Array = file, headers: Readonly<Record<string, string>> = {}) =>
    vi.stubGlobal('fetch', async () => new Response(status === 200 ? (body as BufferSource) : null, { status, headers: { 'Content-Type': type, ...headers } }));
  /** A response whose body comes in `chunks`. */
  const serveChunks = (chunks: readonly Uint8Array[]) => {
    const body = new ReadableStream<Uint8Array>({
      start(controller) {
        for (const chunk of chunks) controller.enqueue(chunk.slice());
        controller.close();
      },
    });
    vi.stubGlobal('fetch', async () => new Response(body, { headers: { 'Content-Type': 'application/gzip' } }));
  };
  afterEach(() => {
    vi.unstubAllGlobals();
    vi.restoreAllMocks();
  });

  // Whatever type the server gives the file (the site's `_headers` gives application/gzip), the module is decompressed
  // and compiles while it arrives.
  it.each(['application/gzip', 'application/octet-stream'])(
    'decompresses a file served as %s, compiles the module while it arrives and returns it after the SHA-256 check',
    async (type) => {
      serve(type);
      const streaming = vi.spyOn(WebAssembly, 'compileStreaming');
      const loaded = await loadReactor(asset);
      expect(streaming).toHaveBeenCalledTimes(1);
      expect(loaded.module).toBeInstanceOf(WebAssembly.Module);
      expect(loaded.artifact.kind).toBe('serial-reactor');
    },
  );

  it('refuses bytes of another SHA-256 even when they compile', async () => {
    serve('application/gzip');
    await expect(loadReactor({ ...asset, sha256: 'b'.repeat(64) })).rejects.toMatchObject({
      name: 'UnavailableError',
      message: `LOSAT could not load its engine file /engine/serial.wasm.gzip: it is not the one of this release (SHA-256 ${asset.sha256})`,
    });
  });

  it('refuses a file that decompresses to another module, with the SHA-256 of that module', async () => {
    const other = moduleBytes(THREADED);
    serve('application/gzip', 200, gzipSync(other));
    await expect(loadReactor(asset)).rejects.toMatchObject({
      name: 'UnavailableError',
      message: `LOSAT could not load its engine file /engine/serial.wasm.gzip: it is not the one of this release (SHA-256 ${createHash('sha256').update(other).digest('hex')})`,
    });
  });

  it('refuses a plain module: it does not decompress', async () => {
    serve('application/wasm', 200, bytes);
    const streaming = vi.spyOn(WebAssembly, 'compileStreaming');
    await expect(loadReactor(asset)).rejects.toMatchObject({
      name: 'UnavailableError',
      message: 'LOSAT could not load its engine file /engine/serial.wasm.gzip: it is not the one of this release (it does not decompress as gzip)',
    });
    expect(streaming).toHaveBeenCalledTimes(1);
  });

  // A server that marks the file `Content-Encoding: gzip` (a server or a header rule that labels the stored file so)
  // makes the browser decompress it: the page gets the plain module, and the message names the header.
  it.each(['gzip', 'br'])('names the cause when the file came with Content-Encoding: %s', async (encoding) => {
    serve('application/wasm', 200, bytes, { 'Content-Encoding': encoding });
    await expect(loadReactor(asset)).rejects.toMatchObject({
      name: 'UnavailableError',
      message: `LOSAT could not load its engine file /engine/serial.wasm.gzip: it was served with Content-Encoding: ${encoding}, so the browser had decompressed it already (serve the file as stored, without Content-Encoding)`,
    });
  });

  // A server may compress the file again for the transfer: the browser undoes that, and the file loads.
  it('loads a file that the server compressed again with Content-Encoding', async () => {
    serve('application/gzip', 200, file, { 'Content-Encoding': 'gzip' });
    const loaded = await loadReactor(asset);
    expect(loaded.artifact.kind).toBe('serial-reactor');
  });

  it('refuses a file whose gzip data ends early', async () => {
    serveChunks([file.subarray(0, file.length - 9)]);
    await expect(loadReactor(asset)).rejects.toMatchObject({
      name: 'UnavailableError',
      message: 'LOSAT could not load its engine file /engine/serial.wasm.gzip: it is not the one of this release (it does not decompress as gzip)',
    });
  });

  it('says so in a browser without DecompressionStream, before it fetches the file', async () => {
    const fetched = vi.fn(async () => new Response(file as BufferSource));
    vi.stubGlobal('fetch', fetched);
    vi.stubGlobal('DecompressionStream', undefined);
    await expect(loadReactor(asset)).rejects.toMatchObject({
      name: 'UnavailableError',
      message: 'LOSAT could not load its engine file /engine/serial.wasm.gzip: this browser cannot decompress gzip (it has no DecompressionStream)',
    });
    expect(fetched).not.toHaveBeenCalled();
  });

  // Line WQA's sweep, D1 (2026-11-19): a file that could not be downloaded is LOSAT's failure, named with its URL and why;
  // the browser's own words for a network error ("Failed to fetch") named no file.
  it('reports a response that is not OK', async () => {
    serve('text/plain', 404);
    await expect(loadReactor(asset)).rejects.toMatchObject({
      name: 'UnavailableError',
      message: 'LOSAT could not download its engine file /engine/serial.wasm.gzip (HTTP 404)',
    });
  });

  // The module is read into a buffer of the release's module size (instance.ts, moduleBytes): a longer or shorter module
  // is refused with the SHA-256 of what came, not of the buffer.
  it.each([
    ['longer', [bytes, bytes.subarray(0, 5), Uint8Array.of(1, 2, 3)]],
    ['shorter', [bytes.subarray(0, 7)]],
  ])('refuses a %s module with the SHA-256 of what came', async (_, parts) => {
    const came = Buffer.concat(parts);
    const gz = gzipSync(came);
    serveChunks([gz.subarray(0, 5), gz.subarray(5, 20), gz.subarray(20)]);
    await expect(loadReactor(asset)).rejects.toMatchObject({
      name: 'UnavailableError',
      message: `LOSAT could not load its engine file /engine/serial.wasm.gzip: it is not the one of this release (SHA-256 ${createHash('sha256').update(came).digest('hex')})`,
    });
  });
});

// A download that stops is asked again (download.ts). The clock is the test's own (setTimeout, clearTimeout and
// performance.now only), so no test waits for the limit or for a pause.
describe('loadReactor, when the download stops', () => {
  const bytes = moduleBytes(SERIAL);
  const file = gzipSync(bytes, { level: 9 });
  const asset = { url: '/engine/serial.wasm.gzip', sha256: createHash('sha256').update(bytes).digest('hex'), size: bytes.length, artifactSha256: 'a'.repeat(64) };
  const HALF = 40;
  const LIMIT = 30_000;
  /** A request; `at`, the time of the test's clock. */
  type Asked = { readonly range: string | null; readonly cache: RequestCache | undefined; readonly signal: AbortSignal; readonly at: number };
  type Body = ReadableStreamDefaultController<Uint8Array>;
  type Answer = (asked: Asked) => Response | Promise<Response>;

  /** Serves the n-th request with the n-th answer; returns what was asked. */
  function serveInTurn(...answers: readonly Answer[]): Asked[] {
    const asked: Asked[] = [];
    vi.stubGlobal('fetch', async (_url: string, init: RequestInit = {}) => {
      const request = { range: new Headers(init.headers).get('Range'), cache: init.cache, signal: init.signal!, at: performance.now() };
      const answer = answers[asked.length];
      asked.push(request);
      if (answer === undefined) throw new Error('one request too many');
      return answer(request);
    });
    return asked;
  }
  /** A body that `write` feeds; the end of its request ends it, as in a browser. */
  const answer =
    (write: (body: Body) => void, init: ResponseInit = {}): Answer =>
    ({ signal }) =>
      new Response(
        new ReadableStream<Uint8Array>({
          start(body) {
            signal.addEventListener('abort', () => body.error(signal.reason));
            write(body);
          },
        }),
        init,
      );
  /** `part`, and then nothing. */
  const stops = (part: Uint8Array) => answer((body) => body.enqueue(part.slice()));
  const whole = (part: Uint8Array, init: ResponseInit = {}) =>
    answer((body) => {
      // In two chunks, so that a chunk ends inside what the first request brought.
      body.enqueue(part.slice(0, 7));
      body.enqueue(part.slice(7));
      body.close();
    }, init);
  const rest = (from: number, contentRange: string | undefined = `bytes ${from}-${file.length - 1}/${file.length}`) =>
    whole(file.subarray(from), { status: 206, headers: contentRange === '' ? {} : { 'Content-Range': contentRange } });
  /** A request that fails at once, in the words of the browser. */
  const refused: Answer = () => {
    throw new TypeError('Failed to fetch');
  };
  const missing: Answer = () => new Response(null, { status: 404 });
  const never: Answer = ({ signal }) => new Promise((_, reject) => signal.addEventListener('abort', () => reject(signal.reason as Error)));

  /** Waits, without moving the clock (vi.waitUntil would), until `count` timers are set. */
  async function timers(count: number): Promise<void> {
    while (vi.getTimerCount() !== count) await new Promise((resolve) => setImmediate(resolve));
  }
  /** Moves the clock by `ms` once the download waits for something; what came before is read first. */
  async function pass(ms: number): Promise<void> {
    await timers(1);
    for (let i = 0; i < 20; i++) await new Promise((resolve) => setImmediate(resolve));
    await vi.advanceTimersByTimeAsync(ms);
  }

  beforeEach(() => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout', 'performance'], now: 0 });
  });
  afterEach(() => {
    expect(vi.getTimerCount()).toBe(0);
    vi.useRealTimers();
    vi.unstubAllGlobals();
  });

  // The rest is asked from the last byte that came (a range from the end of the file would be refused).
  it.each<[string, Answer]>([
    ['a 206 with the rest', rest(HALF - 1)],
    ['a 206 whose Content-Range the page may not see (another origin)', rest(HALF - 1, '')],
    ['a 200 with the whole file', whole(file)],
  ])('gives up a body without data for 30 seconds and goes on with %s', async (_, second) => {
    const asked = serveInTurn(stops(file.subarray(0, HALF)), second);
    const loading = loadReactor(asset);
    await pass(LIMIT - 1);
    expect(asked).toHaveLength(1);
    await pass(1);
    expect((await loading).artifact.kind).toBe('serial-reactor');
    expect(asked.map((request) => request.range)).toEqual([null, `bytes=${HALF - 1}-`]);
    expect(asked[0]!.signal.aborted).toBe(true);
  });

  /** `part`, and then an error of the connection. */
  const breaks = (part: Uint8Array) =>
    answer((body) => {
      body.enqueue(part.slice());
      // After the bytes were read: an error drops what is still queued.
      setImmediate(() => setImmediate(() => body.error(new TypeError('network error'))));
    });

  it('asks again when the connection breaks, also right after the last byte', async () => {
    const asked = serveInTurn(breaks(file), rest(file.length - 1));
    expect((await loadReactor(asset)).artifact.kind).toBe('serial-reactor');
    expect(asked.map((request) => request.range)).toEqual([null, `bytes=${file.length - 1}-`]);
  });

  // A browser may give the end of a broken connection as the end of the body.
  describe('when the body ends before the end of the file', () => {
    const length = { 'Content-Length': String(file.length) };
    /** An answer as a page of another origin gets it. */
    const foreign =
      (made: Answer): Answer =>
      async (request) =>
        Object.defineProperty(await made(request), 'type', { value: 'cors' });

    it('asks for the rest at once, also when that ends early', async () => {
      const short = whole(file.subarray(HALF - 1, 60), { status: 206, headers: { 'Content-Range': `bytes ${HALF - 1}-${file.length - 1}/${file.length}` } });
      const asked = serveInTurn(whole(file.subarray(0, HALF), { headers: length }), short, rest(59));
      expect((await loadReactor(asset)).artifact.kind).toBe('serial-reactor');
      expect(asked.map((request) => request.range)).toEqual([null, `bytes=${HALF - 1}-`, 'bytes=59-']);
    });

    it('takes the length of the file from the rest where the first answer had none', async () => {
      const short = whole(file.subarray(HALF - 1, 60), { status: 206, headers: { 'Content-Range': `bytes ${HALF - 1}-${file.length - 1}/${file.length}` } });
      const asked = serveInTurn(breaks(file.subarray(0, HALF)), short, rest(59));
      expect((await loadReactor(asset)).artifact.kind).toBe('serial-reactor');
      expect(asked.map((request) => request.range)).toEqual([null, `bytes=${HALF - 1}-`, 'bytes=59-']);
    });

    it('fails after three requests in a row without a new byte, as a download', async () => {
      const short = whole(file.subarray(0, HALF), { headers: length });
      const asked = serveInTurn(short, short, short, short);
      const failed = expect(loadReactor(asset)).rejects.toThrow('LOSAT could not download its engine file /engine/serial.wasm.gzip (network error)');
      await pass(2000);
      await pass(8000);
      await failed;
      expect(asked).toHaveLength(4);
    });

    // Its length may be that of a body with a Content-Encoding that the page does not see.
    it('takes the end where a file of another origin ends each time, and checks what came', async () => {
      const longer = { headers: { 'Content-Length': String(file.length + 23) } };
      const last = foreign(rest(file.length - 1, ''));
      const asked = serveInTurn(foreign(whole(file, longer)), last, last, last);
      const loading = loadReactor(asset);
      await pass(2000);
      await pass(8000);
      expect((await loading).artifact.kind).toBe('serial-reactor');
      expect(asked).toHaveLength(4);

      const half = foreign(whole(file.subarray(0, HALF), { headers: length }));
      serveInTurn(half, half, half, half);
      const failed = expect(loadReactor(asset)).rejects.toThrow('it does not decompress as gzip');
      await pass(2000);
      await pass(8000);
      await failed;
    });
  });

  it('asks for the whole file when no answer came', async () => {
    const asked = serveInTurn(never, whole(file));
    const loading = loadReactor(asset);
    await pass(LIMIT);
    expect((await loading).artifact.kind).toBe('serial-reactor');
    expect(asked.map((request) => request.range)).toEqual([null, null]);
  });

  // The offset of a decompressed body is not one of the file that the server has.
  it('asks for the whole file when the body came with a Content-Encoding', async () => {
    const asked = serveInTurn(
      answer((body) => body.enqueue(file.slice(0, HALF)), { headers: { 'Content-Encoding': 'gzip' } }),
      whole(file, { headers: { 'Content-Encoding': 'gzip' } }),
    );
    const loading = loadReactor(asset);
    await pass(LIMIT);
    expect((await loading).artifact.kind).toBe('serial-reactor');
    expect(asked.map((request) => request.range)).toEqual([null, null]);
  });

  it('fails after three requests without data, and says so', async () => {
    const asked = serveInTurn(never, never, never);
    const loading = loadReactor(asset);
    const failed = expect(loading).rejects.toMatchObject({
      name: 'UnavailableError',
      message: 'LOSAT could not download its engine file /engine/serial.wasm.gzip (no data for 30 seconds)',
    });
    for (let i = 0; i < 3; i++) await pass(LIMIT);
    await failed;
    expect(asked).toHaveLength(3);
    expect(asked.every((request) => request.signal.aborted)).toBe(true);
  });

  // The browser's own words for it name no file (line WQA's sweep, D1, 2026-11-19).
  it('asks again two and ten seconds after a request that fails at once, then reports a network error with the file', async () => {
    const asked = serveInTurn(refused, refused, refused);
    const failed = expect(loadReactor(asset)).rejects.toMatchObject({
      name: 'UnavailableError',
      message: 'LOSAT could not download its engine file /engine/serial.wasm.gzip (network error)',
    });
    await pass(1999);
    expect(asked).toHaveLength(1);
    await pass(1);
    expect(asked).toHaveLength(2);
    await pass(7999);
    expect(asked).toHaveLength(2);
    await pass(1);
    await failed;
    expect(asked.map((request) => request.at)).toEqual([0, 2000, 10_000]);
  });

  it('goes on after a connection that was gone for some seconds in the middle of the file', async () => {
    const asked = serveInTurn(breaks(file.subarray(0, HALF)), refused, refused, rest(HALF - 1));
    const loading = loadReactor(asset);
    await pass(2000);
    await pass(8000);
    expect((await loading).artifact.kind).toBe('serial-reactor');
    // The first one after new bytes at once.
    expect(asked.map((request) => request.at)).toEqual([0, 0, 2000, 10_000]);
  });

  it('counts the pause from the start of the request: one that stood still for 30 seconds is followed at once', async () => {
    const asked = serveInTurn(never, refused, whole(file));
    const loading = loadReactor(asset);
    await pass(LIMIT);
    await pass(8000);
    expect((await loading).artifact.kind).toBe('serial-reactor');
    expect(asked.map((request) => request.at)).toEqual([0, LIMIT, LIMIT + 8000]);
  });

  it('ends the pause when the download is cancelled', async () => {
    const asked = serveInTurn(refused);
    const { body } = new EngineDownload(asset);
    const reader = body.getReader();
    const read = reader.read();
    await pass(1000);
    await reader.cancel();
    expect((await read).done).toBe(true);
    expect(vi.getTimerCount()).toBe(0);
    await vi.advanceTimersByTimeAsync(LIMIT);
    expect(asked).toHaveLength(1);
  });

  it('asks for nothing after a cancel that comes just as the pause ends', async () => {
    for (let after = 0; after < 12; after++) {
      const asked = serveInTurn(refused, never);
      const { body } = new EngineDownload(asset);
      const reader = body.getReader();
      const read = reader.read();
      await timers(1);
      vi.advanceTimersByTime(2000);
      for (let i = 0; i < after; i++) await Promise.resolve();
      await reader.cancel();
      expect((await read).done).toBe(true);
      await new Promise((resolve) => setImmediate(resolve));
      // No request, or one that the cancel ended.
      expect(asked.slice(1).filter(({ signal }) => !signal.aborted), `${after} microtasks after the pause`).toEqual([]);
    }
  });

  // The bytes of the first request that a second one repeats are not new.
  it('fails after three requests in a row without a new byte, also after one that brought some', async () => {
    const asked = serveInTurn(stops(file.subarray(0, HALF)), never, stops(file.subarray(0, HALF)), never);
    const failed = expect(loadReactor(asset)).rejects.toThrow('(no data for 30 seconds)');
    for (let i = 0; i < 4; i++) await pass(LIMIT);
    await failed;
    expect(asked).toHaveLength(4);
  });

  it('goes on after any number of stops, each after new bytes', async () => {
    const part = (from: number, to: number): Answer =>
      answer((body) => body.enqueue(file.slice(from, to)), { status: 206, headers: { 'Content-Range': `bytes ${from}-${file.length - 1}/${file.length}` } });
    const asked = serveInTurn(stops(file.subarray(0, 20)), part(19, 40), part(39, 60), part(59, 80), rest(79));
    const loading = loadReactor(asset);
    for (let i = 0; i < 4; i++) await pass(LIMIT);
    expect((await loading).artifact.kind).toBe('serial-reactor');
    expect(asked.map((request) => request.range)).toEqual([null, 'bytes=19-', 'bytes=39-', 'bytes=59-', 'bytes=79-']);
  });

  describe('tells how much of the file came', () => {
    /** Reads what came, without moving the clock. */
    const read = async () => {
      for (let i = 0; i < 20; i++) await new Promise((resolve) => setImmediate(resolve));
    };
    it.each<[string, HeadersInit, number | undefined]>([
      ['of its Content-Length', { 'Content-Length': String(file.length) }, file.length],
      ['alone, without one', {}, undefined],
      ['alone, when the body is encoded', { 'Content-Length': '7', 'Content-Encoding': 'br' }, undefined],
    ])('first after a second, then every 250 ms while more comes: %s', async (_, headers, total) => {
      let body!: Body;
      serveInTurn(answer((opened) => (body = opened), { headers }));
      const told: EngineDownloadProgress[] = [];
      const loading = loadReactor(asset, { onProgress: (progress) => told.push(progress) });
      const come = async (from: number, to: number) => {
        body.enqueue(file.slice(from, to));
        await read();
      };
      const of = (bytes: number) => (total === undefined ? { bytes } : { bytes, total });
      await read();
      await come(0, 10);
      await vi.advanceTimersByTimeAsync(999);
      expect(told).toEqual([]);
      await vi.advanceTimersByTimeAsync(1);
      expect(told).toEqual([of(10)]);
      await come(10, 20);
      await come(20, 30);
      expect(told).toHaveLength(1);
      await vi.advanceTimersByTimeAsync(250);
      expect(told).toEqual([of(10), of(30)]);
      // Nothing came for a while: the next bytes are told at once.
      await vi.advanceTimersByTimeAsync(1000);
      expect(told).toHaveLength(2);
      await come(30, 40);
      await vi.advanceTimersByTimeAsync(0);
      expect(told).toEqual([of(10), of(30), of(40)]);
      await come(40, file.length);
      body.close();
      expect((await loading).artifact.kind).toBe('serial-reactor');
      expect(told).toHaveLength(3);
    });

    it('that nothing came, that the file was asked again, and no more that once bytes come', async () => {
      let body!: Body;
      const slow = (init: ResponseInit) => answer((opened) => (body = opened), init);
      serveInTurn(
        never,
        never,
        slow({ headers: { 'Content-Length': String(file.length) } }),
        slow({ status: 206, headers: { 'Content-Range': `bytes ${HALF - 1}-${file.length - 1}/${file.length}` } }),
      );
      const told: EngineDownloadProgress[] = [];
      const loading = loadReactor(asset, { onProgress: (progress) => told.push(progress) });
      await read();
      await vi.advanceTimersByTimeAsync(1000);
      expect(told).toEqual([{ bytes: 0 }]);
      await vi.advanceTimersByTimeAsync(LIMIT - 1000);
      await vi.advanceTimersByTimeAsync(LIMIT);
      // Told once for the two requests.
      expect(told).toEqual([{ bytes: 0 }, { bytes: 0, askedAgain: true }]);
      body.enqueue(file.slice(0, HALF));
      await read();
      await vi.advanceTimersByTimeAsync(1);
      const half = { bytes: HALF, total: file.length };
      expect(told.slice(2)).toEqual([half]);
      await vi.advanceTimersByTimeAsync(LIMIT);
      expect(told.slice(3)).toEqual([{ ...half, askedAgain: true }]);
      body.enqueue(file.slice(HALF - 1, 60));
      await read();
      await vi.advanceTimersByTimeAsync(250);
      expect(told.slice(4)).toEqual([{ bytes: 60, total: file.length }]);
      body.enqueue(file.slice(60));
      body.close();
      expect((await loading).artifact.kind).toBe('serial-reactor');
    });

    it('nothing of a file that comes within a second', async () => {
      serveInTurn(whole(file));
      const onProgress = vi.fn();
      await loadReactor(asset, { onProgress });
      expect(onProgress).not.toHaveBeenCalled();
    });

    it('without losing a byte when `onProgress` throws', async () => {
      let body!: Body;
      const asked = serveInTurn(answer((opened) => (body = opened)));
      const onProgress = vi.fn(() => {
        throw new Error('the page failed');
      });
      const loading = loadReactor(asset, { onProgress });
      await read();
      for (const [from, to] of [[0, 10], [10, 30], [30, file.length]] as const) {
        body.enqueue(file.slice(from, to));
        await read();
        await expect(vi.advanceTimersByTimeAsync(1000)).rejects.toThrow('the page failed');
      }
      body.close();
      expect((await loading).artifact.kind).toBe('serial-reactor');
      expect(onProgress).toHaveBeenCalledTimes(3);
      expect(asked).toHaveLength(1);
    });

    // Whichever step of the download the cancel meets: before the first word, and when the next one may be told at once.
    it.each([0, 2000])('no more once it is cancelled, %i ms from its start', async (after) => {
      for (let steps = 0; steps < 30; steps++) {
        let body!: Body;
        serveInTurn(answer((opened) => (body = opened)));
        const onProgress = vi.fn();
        const reader = new EngineDownload(asset, { onProgress }).body.getReader();
        await read();
        await vi.advanceTimersByTimeAsync(after);
        const told = onProgress.mock.calls.length;
        expect(told).toBe(after === 0 ? 0 : 1);
        body.enqueue(file.slice(0, 10));
        for (let step = 0; step < steps; step++) await Promise.resolve();
        await reader.cancel();
        await read();
        expect(vi.getTimerCount()).toBe(0);
        expect(onProgress).toHaveBeenCalledTimes(told);
      }
    });

    it('no more once the download failed', async () => {
      serveInTurn(never, missing, missing);
      const failed = expect(loadReactor(asset, { onProgress: () => undefined })).rejects.toThrow('(HTTP 404)');
      await read();
      await vi.advanceTimersByTimeAsync(LIMIT);
      await failed;
    });
  });

  it('does not ask again while a slow body still comes', async () => {
    let body!: Body;
    const asked = serveInTurn(answer((opened) => (body = opened)));
    const loading = loadReactor(asset);
    for (let at = 0; at < file.length; at += 30) {
      await pass(LIMIT - 1);
      body.enqueue(file.slice(at, at + 30));
    }
    await pass(LIMIT - 1);
    body.close();
    expect((await loading).artifact.kind).toBe('serial-reactor');
    expect(asked).toHaveLength(1);
  });

  it.each<[string, readonly Answer[], string]>([
    ['HTTP 404, also past the cache,', [missing, missing], 'HTTP 404'],
    ['a part that starts elsewhere', [rest(HALF - 1, `bytes 0-${file.length - 1}/${file.length}`)], 'HTTP 206'],
  ])('%s ends the download', async (_, next, why) => {
    const asked = serveInTurn(stops(file.subarray(0, HALF)), ...next);
    const failed = expect(loadReactor(asset)).rejects.toMatchObject({ message: `LOSAT could not download its engine file /engine/serial.wasm.gzip (${why})` });
    await pass(LIMIT);
    await failed;
    expect(asked).toHaveLength(1 + next.length);
  });

  // losat.app gives a missing engine file with the `immutable` of the files that are there (public/_headers).
  it('asks past the HTTP cache of the browser after a refusal, which may be a kept one', async () => {
    const asked = serveInTurn(missing, whole(file));
    expect((await loadReactor(asset)).artifact.kind).toBe('serial-reactor');
    expect(asked.map(({ cache }) => cache)).toEqual(['default', 'reload']);
    // The rest of a file is asked in the same way.
    const again = serveInTurn(stops(file.subarray(0, HALF)), missing, rest(HALF - 1));
    const loading = loadReactor(asset);
    await pass(LIMIT);
    expect((await loading).artifact.kind).toBe('serial-reactor');
    expect(again.map(({ cache, range }) => [cache, range])).toEqual([
      ['default', null],
      ['default', `bytes=${HALF - 1}-`],
      ['reload', `bytes=${HALF - 1}-`],
    ]);
  });

  it('asks twice for a file that is not there, and once for another one', async () => {
    const asked = serveInTurn(missing, missing);
    await expect(loadReactor(asset)).rejects.toThrow('(HTTP 404)');
    expect(asked).toHaveLength(2);
    const other = serveInTurn(whole(file));
    await expect(loadReactor({ ...asset, sha256: 'b'.repeat(64) })).rejects.toThrow('it is not the one of this release (SHA-256');
    expect(other).toHaveLength(1);
  });

  // Data that does not decompress ends the download that still runs: its request and its timer.
  it('ends the request when the file is refused before its end', async () => {
    const asked = serveInTurn(stops(bytes));
    await expect(loadReactor(asset)).rejects.toThrow('it does not decompress as gzip');
    await timers(0);
    expect(asked).toHaveLength(1);
    expect(asked[0]!.signal.aborted).toBe(true);
  });
});

describe('reopening', () => {
  /** An opener whose n-th call gives the n-th of `outcomes`. */
  function opener(...outcomes: readonly (ReactorAbi | Error)[]) {
    const open = vi.fn(async () => {
      const outcome = outcomes[open.mock.calls.length - 1]!;
      await settle();
      if (outcome instanceof Error) throw outcome;
      return outcome;
    });
    return open;
  }
  const reactor = () => ({ stoppedBy: undefined }) as { stoppedBy: string | undefined } as unknown as ReactorAbi;

  it('gives the calls that wait for one opening its failure, and opens again for a later call', async () => {
    const abi = reactor();
    const open = opener(new Error('network error'), abi);
    const current = reopening(open);
    const waiting = [current(), current(), current()];
    for (const call of waiting) await expect(call).rejects.toThrow('network error');
    expect(open).toHaveBeenCalledTimes(1);
    expect(await Promise.all([current(), current()])).toEqual([abi, abi]);
    expect(await current()).toBe(abi);
    expect(open).toHaveBeenCalledTimes(2);
  });

  it('opens once for the calls that find it stopped, and gives them the failure of that opening', async () => {
    const [first, second] = [reactor(), reactor()];
    const open = opener(first, new Error('no memory'), second);
    const current = reopening(open);
    expect(await current()).toBe(first);
    Object.assign(first, { stoppedBy: 'unreachable' });
    const waiting = [current(), current()];
    for (const call of waiting) await expect(call).rejects.toThrow('no memory');
    expect(open).toHaveBeenCalledTimes(2);
    expect(await current()).toBe(second);
  });
});

describe('EngineRuntime.prepare', () => {
  // A serial module whose ABI version export returns the host's version, as a reactor's does.
  function setup(use?: InstanceUse) {
    const calls = { serial: 0, threads: 0 };
    const runtime = new EngineRuntime({
      serial: async () => {
        calls.serial++;
        return WebAssembly.compile(moduleBytes({ ...SERIAL, returns: ABI_VERSION }) as BufferSource);
      },
      threads: async () => {
        calls.threads++;
        throw new Error('unused');
      },
      builds: { serial: 'serial', threads: 'threads' },
      use,
    });
    return { runtime, calls };
  }

  it('starts the serial instance for one thread, once', async () => {
    const { runtime, calls } = setup();
    await runtime.prepare(1);
    await runtime.prepare(1);
    expect(calls.serial).toBe(1);
  });

  it('keeps a working instance of the other module, which a queued search may still use', async () => {
    const { runtime, calls } = setup();
    await runtime.prepare(1);
    await runtime.prepare(4);
    expect(calls).toEqual({ serial: 1, threads: 0 });
  });

  it('warms up once per argv, ignores a warm-up that the instance cannot run, and keeps the instance', async () => {
    const { runtime, calls } = setup();
    vi.mocked(warmUp).mockClear();
    const argv = ['tblastx', '-query', 'q.fa', '-subject', 's.fa'];
    // The module's exports only return 2: the warm-up's register finds no response.
    await runtime.prepare(1, argv);
    await runtime.prepare(1, [...argv]);
    await runtime.prepare(1, [...argv, '-seg', 'no']);
    await runtime.prepare(1);
    expect(vi.mocked(warmUp).mock.calls.map(([, called]) => called)).toEqual([argv, [...argv, '-seg', 'no']]);
    expect(vi.mocked(warmUp).mock.results.map((result) => result.value)).toEqual([false, false]);
    expect(calls.serial).toBe(1);
  });

  it('starts no instance once the Gateway ends the runtime', async () => {
    const use = InstanceUse.create();
    const { runtime, calls } = setup(use);
    expect(use.retire()).toBe(false);
    // The keeper of a second threaded instance would answer on the Gateway's channel for its memory.
    await expect(runtime.prepare(4)).rejects.toThrow('the runtime is ending');
    await expect(runtime.prepare(1)).rejects.toThrow('the runtime is ending');
    expect(calls).toEqual({ serial: 0, threads: 0 });
  });

  it('records that the threaded engine cannot start, and then prepares the serial one', async () => {
    const { runtime, calls } = setup();
    // Node is not cross-origin isolated: the threaded instance cannot start.
    await expect(runtime.prepare(4)).rejects.toThrow(/cross-origin isolated/);
    await runtime.prepare(4);
    expect(calls).toEqual({ serial: 1, threads: 0 });
  });

  // Line WQA, D49b: such a browser (Firefox before 145) was told "this page cannot share memory with the engine worker".
  it('gives a browser without Atomics.waitAsync its own reason, and then prepares the serial engine', async () => {
    const { runtime, calls } = setup();
    const atomics = Atomics as { waitAsync?: unknown };
    const waitAsync = atomics.waitAsync;
    vi.stubGlobal('crossOriginIsolated', true);
    vi.stubGlobal('Worker', class {});
    atomics.waitAsync = undefined;
    try {
      await expect(runtime.prepare(4)).rejects.toThrow(
        'this browser version cannot run a search on several threads; a newer version can',
      );
      await runtime.prepare(4);
      expect(calls).toEqual({ serial: 1, threads: 0 });
    } finally {
      atomics.waitAsync = waitAsync;
      vi.unstubAllGlobals();
    }
  });
});

describe('stopMessage', () => {
  it('reports the last line that the engine wrote, and the trap', () => {
    expect(stopMessage(new Error('unreachable'), 'thread main panicked at src/x.rs\nindex out of bounds\n')).toBe(
      'The engine stopped: index out of bounds (unreachable)',
    );
    expect(stopMessage(new Error('unreachable'), '')).toBe('The engine stopped: unreachable');
  });

  it('says when the engine ran out of memory', () => {
    expect(stopMessage(new Error('unreachable'), 'memory allocation of 1048576 bytes failed\n')).toBe(
      'The engine stopped (it ran out of memory): memory allocation of 1048576 bytes failed (unreachable)',
    );
  });
});

describe('ReactorAbi', () => {
  /** Exports whose describe and register send their JSON response in chunks of `chunk` bytes. */
  function fakeReactor(response: string, chunk: number) {
    const memory = new WebAssembly.Memory({ initial: 2 });
    let next = 1024;
    const released: number[] = [];
    const ended: number[] = [];
    const bytes = new TextEncoder().encode(response);
    const ref: { abi?: ReactorAbi } = {};
    const send = () => {
      for (let offset = 0; offset < bytes.length; offset += chunk) {
        const part = bytes.subarray(offset, offset + chunk);
        new Uint8Array(memory.buffer, 60_000, part.length).set(part);
        ref.abi!.emit(2, 60_000, part.length);
      }
    };
    const exports = {
      memory,
      losat_web2_alloc: (len: number) => {
        const ptr = next;
        next += len;
        return ptr;
      },
      losat_web2_dealloc: () => 0,
      losat_web2_describe: () => {
        send();
        return 0;
      },
      losat_web2_register: () => {
        send();
        return 7;
      },
      losat_web2_release: (handle: number) => {
        released.push(handle);
        return 0;
      },
      losat_web2_inflate_begin: () => {
        send();
        return 5;
      },
      // Inflated bytes on stream 5, and a stream that inflation never sends.
      losat_web2_inflate_chunk: () => {
        new Uint8Array(memory.buffer, 60_000, 3).set([1, 2, 3]);
        ref.abi!.emit(5, 60_000, 3);
        ref.abi!.emit(6, 60_000, 1);
        return 0;
      },
      losat_web2_inflate_end: (handle: number) => {
        ended.push(handle);
        return 0;
      },
    } as unknown as AbiExports;
    ref.abi = new ReactorAbi(exports);
    return { abi: ref.abi, released, ended };
  }

  it('joins a response that the engine sends in several chunks (1 MiB each in the adapter)', () => {
    const response = JSON.stringify({ program: 'blastn', formats: [0, 6, 7], parameters: [{ flag: '-x', help: 'h'.repeat(5000), takes_value: true }] });
    const { abi } = fakeReactor(response, 1000);
    expect(abi.describe('blastn')).toEqual(JSON.parse(response));
  });

  it('releases a registered handle whose response cannot be read', () => {
    const { abi, released } = fakeReactor('{"handle": 7, "record_count": ', 4);
    expect(() => abi.register('blastn', 1, true, false, new Uint8Array([62, 115]))).toThrow(SyntaxError);
    expect(released).toEqual([7]);
  });

  /**
   * Instances that answer `inflate_begin` for a `.gz` name with the gzip response, as a list: each
   * records the handles its `inflate_end` was called with, the `trapAt`-th instance opened
   * (counting from 0) traps in `inflate_chunk` and the `beginTrapAt`-th in `inflate_begin`.
   */
  function fakeInstances(trapAt?: number, beginTrapAt?: number) {
    const opened: Array<{ readonly abi: ReactorAbi; readonly ended: number[] }> = [];
    const open = async () => {
      const trap = opened.length === trapAt;
      const beginTrap = opened.length === beginTrapAt;
      const ended: number[] = [];
      const memory = new WebAssembly.Memory({ initial: 2 });
      let next = 1024;
      let handles = 0;
      const ref: { abi?: ReactorAbi } = {};
      const put = (bytes: Uint8Array, stream: number) => {
        new Uint8Array(memory.buffer, 60_000, bytes.length).set(bytes);
        ref.abi!.emit(stream, 60_000, bytes.length);
      };
      const exports = {
        memory,
        losat_web2_alloc: (len: number) => {
          const ptr = next;
          next += len;
          return ptr;
        },
        losat_web2_dealloc: () => 0,
        losat_web2_inflate_begin: (ptr: number, len: number) => {
          if (beginTrap) throw new WebAssembly.RuntimeError('unreachable');
          // The engine's name rule, for `.gz` only.
          if (!/\.gz$/i.test(new TextDecoder().decode(new Uint8Array(memory.buffer, ptr, len)))) return 0;
          put(new TextEncoder().encode('{"compression":"gzip","plain_name":"a.fa"}'), 2);
          return ++handles;
        },
        losat_web2_inflate_chunk: () => {
          if (trap) throw new WebAssembly.RuntimeError('unreachable');
          put(new TextEncoder().encode('>a\nACGT\n'), 5);
          return 0;
        },
        losat_web2_inflate_end: (handle: number) => {
          ended.push(handle);
          return 0;
        },
      } as unknown as AbiExports;
      ref.abi = new ReactorAbi(exports);
      opened.push({ abi: ref.abi, ended });
      return ref.abi;
    };
    return { opened, open };
  }

  it('opens an instance for each file, none of them the shared one, and lets it go at the end of its inflation', async () => {
    const { opened, open } = fakeInstances();
    const shared = reopening(open);
    const inflater = new ReactorInflater(shared, open);
    const a = await inflateFile(new File([new Uint8Array([0x1f, 0x8b])], 'a.fa.gz'), inflater);
    const b = await inflateFile(new File([new Uint8Array([0x1f, 0x8b])], 'b.fa.gz'), inflater);
    expect(await a.text()).toBe('>a\nACGT\n');
    expect(await b.text()).toBe('>a\nACGT\n');
    // The shared instance (0) only read the name rule, twice, and ended what it began; each file ran on a new one.
    expect(opened.map((instance) => instance.ended)).toEqual([[1, 2], [1], [1]]);
    expect(new Set(opened.map((instance) => instance.abi)).size).toBe(3);
    // A plain name opens no instance, and a failed or cancelled inflation lets its instance go as well.
    await inflateFile(new File(['>a\n'], 'plain.fa'), inflater);
    expect(opened).toHaveLength(3);
    const open1 = await inflater.open('c.fa.gz', () => undefined);
    await open1!.cancel();
    expect(opened.map((instance) => instance.ended)).toEqual([[1, 2, 3], [1], [1], [1]]);
    await expect(open1!.push(new Uint8Array([1]))).rejects.toThrow('the inflation has ended');
  });

  it('runs at most 8 inflations at once: further files wait in their order until one ends, fails or is cancelled', async () => {
    const { opened, open } = fakeInstances(1);
    let failOpen = false;
    const inflater = new ReactorInflater(
      reopening(open),
      async () => (failOpen ? Promise.reject(new Error('no memory for a new instance')) : open()),
    );
    const begun: string[] = [];
    const ask = async (name: string) => {
      const inflation = await inflater.open(name, () => undefined);
      begun.push(name);
      return inflation!;
    };
    const asked = Array.from({ length: 13 }, (_, i) => ask(`f${i}.fa.gz`));
    await settle();
    expect(begun).toEqual(['f0', 'f1', 'f2', 'f3', 'f4', 'f5', 'f6', 'f7'].map((name) => `${name}.fa.gz`));
    // The shared instance and the 8 of the files.
    expect(opened).toHaveLength(9);
    // A plain name waits for nothing.
    expect(await inflater.open('plain.fa', () => undefined)).toBeUndefined();
    // f0 is on the instance that traps.
    await expect((await asked[0]!).push(new Uint8Array([1]))).rejects.toThrow(EngineStoppedError);
    await settle();
    expect(begun.slice(8)).toEqual(['f8.fa.gz']);
    await (await asked[0]!).cancel();
    await (await asked[1]!).end();
    await (await asked[2]!).cancel();
    await (await asked[2]!).cancel();
    await settle();
    expect(begun.slice(8)).toEqual(['f8.fa.gz', 'f9.fa.gz', 'f10.fa.gz']);
    // An instance that does not open leaves its place too.
    failOpen = true;
    await (await asked[3]!).end();
    await expect(asked[11]).rejects.toThrow('no memory for a new instance');
    await expect(asked[12]).rejects.toThrow('no memory for a new instance');
    failOpen = false;
    const last = await ask('last.fa.gz');
    await expect((async () => (await asked[4]!).end())()).resolves.toBeUndefined();
    await last.end();
  });

  it('stops the inflation of an instance that traps, ends none on it, and leaves the other inflations and the shared instance as they were', async () => {
    // Instance 0 is the shared one; the first inflation's instance (1) traps in `inflate_chunk`.
    const { opened, open } = fakeInstances(1);
    const shared = reopening(open);
    const inflater = new ReactorInflater(shared, open);
    const first = await inflater.open('a.fa.gz', () => undefined);
    const second = await inflater.open('b.fa.gz', () => undefined);
    await expect(first!.push(new Uint8Array([1]))).rejects.toThrow(EngineStoppedError);
    // Its instance is dead (ABI v2: no call after a trap) and is not called again.
    await first!.cancel();
    await expect(first!.push(new Uint8Array([1]))).rejects.toThrow('the inflation has ended');
    expect(opened.map((instance) => instance.ended)).toEqual([[1, 2], [], []]);
    // The other inflation runs on its own instance and goes on.
    await second!.push(new Uint8Array([1]));
    await second!.end();
    expect(opened.map((instance) => instance.ended)).toEqual([[1, 2], [], [1]]);
    // The shared instance still works, and the next file opens a new instance.
    expect(opened[0]!.abi.stoppedBy).toBeUndefined();
    const file = await inflateFile(new File([new Uint8Array([0x1f, 0x8b])], 'c.fa.gz'), inflater);
    expect(await file.text()).toBe('>a\nACGT\n');
    expect(opened).toHaveLength(4);
  });

  it('refuses the file whose name-rule call traps the shared instance, and the next file reopens the shared instance', async () => {
    // Instance 0, the first shared one, traps in `inflate_begin`; `reopening` replaces it at its next use.
    const { opened, open } = fakeInstances(undefined, 0);
    const inflater = new ReactorInflater(reopening(open), open);
    await expect(inflater.open('a.fa.gz', () => undefined)).rejects.toThrow(EngineStoppedError);
    expect(opened).toHaveLength(1);
    expect(opened[0]!.abi.stoppedBy).toBeDefined();
    const file = await inflateFile(new File([new Uint8Array([0x1f, 0x8b])], 'b.fa.gz'), inflater);
    expect(await file.text()).toBe('>a\nACGT\n');
    // A new shared instance (1) read the name rule and ended it; the file ran on instance 2.
    expect(opened.map((instance) => instance.ended)).toEqual([[], [1], [1]]);
  });

  it('reads the inflate response, gives stream 5 of a chunk to its sink only, and ends an inflation whose response cannot be read', () => {
    const { abi, ended } = fakeReactor('{"compression":"zstd","plain_name":"a.fa"}', 7);
    expect(abi.inflateBegin('a.fa.zst')).toEqual({ handle: 5, compression: 'zstd', plainName: 'a.fa' });
    const received: number[][] = [];
    abi.inflateChunk(5, new Uint8Array([9]), (bytes) => received.push([...bytes]));
    expect(received).toEqual([[1, 2, 3]]);
    expect(ended).toEqual([]);
    const broken = fakeReactor('{"compression":', 4);
    expect(() => broken.abi.inflateBegin('a.fa.zst')).toThrow(SyntaxError);
    expect(broken.ended).toEqual([5]);
  });
});

// --- the built reactors (LOSAT_WEB_REACTORS) ---------------------------------------------------

const reactors = findReactors();

describe.skipIf(reactors === undefined)('the built reactors', () => {
  it('are the two reactor kinds, with the shared memory that the threaded build declares (plan TD-7)', () => {
    expect(inspectReactor(reactors!.serial.bytes).kind).toBe('serial-reactor');
    const threaded = inspectReactor(reactors!.threads.bytes);
    expect(threaded).toMatchObject({ kind: 'threaded-reactor', memory: { shared: true } });
    expect(threaded.guardCellsBase).toBeGreaterThanOrEqual(1_048_576);
    // The maximum that build_reactors.py recorded: 65,535 pages, or 16,384 in a build from
    // before the 1 GiB limit was lifted (plan DW-28).
    const recorded = JSON.parse(readFileSync(`${reactors!.dir}/artifacts.json`, 'utf8')) as {
      artifacts: { threads: { memory: { maximum: number } } };
    };
    expect(threaded.memory.maximum).toBe(recorded.artifacts.threads.memory.maximum);
    expect([16_384, 65_535]).toContain(threaded.memory.maximum);
    // The served modules are the artifacts without their function names, the threaded one with the shared-memory guard.
    const sha256 = (path: string) => createHash('sha256').update(readFileSync(path)).digest('hex');
    for (const kind of ['serial', 'threads'] as const) {
      expect(sha256(`${reactors!.dir}/losat-web-${kind}.wasm`)).toBe(reactors![kind].artifactSha256);
      expect(reactors![kind].sha256).not.toBe(reactors![kind].artifactSha256);
      expect(reactors![kind].transform).toMatch(/function names left out$/);
      expect(WebAssembly.Module.customSections(new WebAssembly.Module(reactors![kind].bytes as BufferSource), 'name')).toEqual([]);
    }
  });
});

describe.skipIf(reactors === undefined)('responses of more than 1 MiB from the serial reactor', () => {
  // 140,000 records: every column of the scan and of register (stream 16) but the count letters (560,000 bytes) is more
  // than 1 MiB, so the engine sends it in several frames (ABI v2 §5). Record i has 32 + i % 5 letters, so a column whose frames are joined out of place shows.
  const COUNT = 140_000;
  const entries = Array.from({ length: COUNT }, (_, i) => `>record_${i} description ${i}\n${'ACGT'.repeat(8)}${'A'.repeat(i % 5)}\n`);
  const fasta = new TextEncoder().encode(entries.join(''));

  it('scans and registers thousands of records', async () => {
    const instance = await instantiateSerial(new WebAssembly.Module(reactors!.serial.bytes as BufferSource));
    const scanner = new ReactorScanner(async () => instance.abi);
    const scan = await scanner.scan({ program: 'blastn', role: 'subject', dataLoaders: true, parseDeflines: false }, (async function* () {
      yield fasta;
    })());
    const { records } = scan;
    expect(records.count).toBe(COUNT);
    expect(recordAt(records, COUNT - 1)).toEqual({
      index: COUNT - 1,
      id: `record_${COUNT - 1}`,
      header_offset: fasta.length - entries[COUNT - 1]!.length,
      // Its 36 letters and LF follow the defline.
      sequence_offset: fasta.length - 37,
      end_offset: fasta.length,
      length: 36,
      residue_counts: { A: 12, C: 8, G: 8, T: 8 },
    });
    let offset = 0;
    let wrong: number | undefined;
    for (let i = 0; i < COUNT && wrong === undefined; i++) {
      const length = 32 + (i % 5);
      const ordered =
        recordId(records, i) === `record_${i}` &&
        records.lengths[i] === length &&
        records.headerOffsets[i] === offset &&
        records.endOffsets[i] === offset + entries[i]!.length &&
        records.countEnds[i] === 4 * (i + 1) &&
        records.countValues[4 * i] === 8 + (i % 5);
      if (!ordered) wrong = i;
      offset += entries[i]!.length;
    }
    expect(wrong).toBeUndefined();
    const registered = instance.abi.register('blastn', 1, true, false, fasta);
    expect(registered.records.count).toBe(COUNT);
    expect(recordKeyList(registered.records).findIndex(({ id, length }, i) => id !== `record_${i}` || length !== 32 + (i % 5))).toBe(-1);
    instance.abi.release(registered.handle);
  }, 60_000);

  it('accepts register records for assembled inputs and returns readRecords, while rejecting non-assembled mismatches (D17)', async () => {
    const mod = new WebAssembly.Module(reactors!.serial.bytes as BufferSource);
    const runtime = new EngineRuntime({
      serial: async () => mod,
      threads: async () => {
        throw new Error('unused');
      },
      builds: { serial: 'serial', threads: 'threads' },
      use: undefined,
    });
    const encoder = new TextEncoder();
    const queryBytes = encoder.encode('>q1\nACGTTGCAACGTACGTACGT\n>q2\nTTTTTTTTCCCCCCCCGGGG\n');
    const subjectBytes = encoder.encode('>s1\nACGTTGCAACGTACGTACGT\n');
    const staleTable = recordKeys([
      { id: 'q1', length: 20 },
      { id: 'q2', length: 99 },
    ]);
    const runWith = async (assembled: boolean) => {
      const sink = { postMessage: () => undefined };
      return await runtime.run(
        {
          type: 'run',
          generation: 1,
          runId: assembled ? 'r-assembled' : 'r-plain',
          program: 'blastn',
          argv: ['blastn', '-query', 'q.fa', '-subject', 's.fa'],
          threads: 1,
          query: { pieces: inputPieces(queryBytes, 7), records: staleTable, key: 'q', ...(assembled ? { assembled: true } : {}) },
          subject: { pieces: inputPieces(subjectBytes, 7), records: recordKeys([{ id: 's1', length: 20 }]), key: 's' },
        },
        sink,
        () => undefined,
      );
    };
    await expect(runWith(false)).rejects.toBeInstanceOf(InputMismatchError);
    const result = await runWith(true);
    expect(recordKeyList(result.readRecords!.query!)).toEqual([
      { id: 'q1', length: 20 },
      { id: 'q2', length: 20 },
    ]);
    expect(Object.keys(result.readRecords!)).toEqual(['query']);
  }, 60_000);
});

describe.skipIf(reactors === undefined)('RecordScanner contract: the serial reactor in Node', () => {
  const module = reactors === undefined ? undefined : new WebAssembly.Module(reactors.serial.bytes as BufferSource);
  const scanner = new ReactorScanner(async () => (await instantiateSerial(module!)).abi);
  for (const contractCase of RECORD_SCANNER_CASES) {
    it(contractCase.name, async () => {
      await contractCase.run({ scanner });
    });
  }
});

describe.skipIf(reactors === undefined)('the serial reactor scans with the NCBI reader kinds', () => {
  const scanner = new ReactorScanner(async () => (await instantiateSerial(new WebAssembly.Module(reactors!.serial.bytes as BufferSource))).abi);
  const bytes = () => (async function* () {
    yield new TextEncoder().encode('>a desc\nACGT\n>b\nACGTAC\n');
  })();

  // Kinds 1 (nucleotide flags) and 2 (protein flags) are real since S9 (abi_v2.md §4, §9); the scan takes the
  // engine's reader of a program's input since ABI version 8 (line WQA's D13, 2026-11-20).
  it.each([
    ['blastn', 'query'],
    ['blastp', 'subject'],
  ] as const)("scans a small input with the reader of %s's %s", async (program, role) => {
    const scan = await scanner.scan({ program, role, dataLoaders: true, parseDeflines: false }, bytes());
    expect(recordKeyList(scan.records).map((r) => r.id)).toEqual(['a', 'b']);
    expect(Array.from(scan.records.lengths)).toEqual([4, 6]);
  });

  it('scans opposite-molecule -parse_deflines records with NCBI lengths only when parseDeflines is on', async () => {
    const repo = new URL('../../../../LOSAT/tests/fasta/outfmt0/pd_mol/', import.meta.url);
    const sp = readFileSync(new URL('s_sp_nucx_bn.fa', repo));
    const ti = readFileSync(new URL('s_ti_prot.fa', repo));
    const chunksOf = (data: Uint8Array) =>
      (async function* () {
        yield data;
      })();
    const spOff = await scanner.scan({ program: 'blastn', role: 'subject', dataLoaders: true, parseDeflines: false }, chunksOf(sp));
    const spOn = await scanner.scan({ program: 'blastn', role: 'subject', dataLoaders: true, parseDeflines: true }, chunksOf(sp));
    expect(Array.from(spOff.records.lengths)).toEqual([287]);
    expect(Array.from(spOn.records.lengths)).toEqual([300]);
    const tiOff = await scanner.scan({ program: 'blastp', role: 'subject', dataLoaders: true, parseDeflines: false }, chunksOf(ti));
    const tiOn = await scanner.scan({ program: 'blastp', role: 'subject', dataLoaders: true, parseDeflines: true }, chunksOf(ti));
    expect(Array.from(tiOff.records.lengths)).toEqual([150, 110]);
    expect(Array.from(tiOn.records.lengths)).toEqual([107, 110]);
  });
});

describe.skipIf(reactors === undefined)('the serial reactor answers the search form', () => {
  const open = async () => (await instantiateSerial(new WebAssembly.Module(reactors!.serial.bytes as BufferSource))).abi;

  // FakeEngine's describe.json is a copy of the reactor's describe. After an engine change
  // to an option, its help or its default, `vitest run tests/unit/engine-runtime.test.ts -u`
  // (with LOSAT_WEB_REACTORS) writes it again.
  it("FakeEngine's describe.json is the reactor's describe of every program", async () => {
    const abi = await open();
    const described = Object.fromEntries(PROGRAMS.map(({ id }) => [id, abi.describe(id)]));
    await expect(`${JSON.stringify(described, null, 1)}\n`).toMatchFileSnapshot('../../src/infra/fake/describe.json');
  });

  it("FakeEngine's windowmasker-xmlhelp.json is the reactor's windowmasker -xmlhelp", async () => {
    const abi = await open();
    const chunks: Uint8Array[] = [];
    const status = abi.tool(['windowmasker', '-xmlhelp'], {
      stdout: (bytes) => chunks.push(bytes.slice()),
      stderr: () => undefined,
      file: () => undefined,
    });
    expect(status).toBe(0);
    const xml = Buffer.concat(chunks).toString('utf8');
    await expect(`${JSON.stringify({ xml: withoutVersion(xml) })}\n`).toMatchFileSnapshot('../../src/infra/fake/windowmasker-xmlhelp.json');
    const parsed = parseToolDescription(xml);
    const flags = new Set(parsed.parameters.map((param) => param.flag));
    for (const flag of WINDOWMASKER_USAGE_ORDER) expect(flags, flag).toContain(flag);
  });

  it("FakeEngine's blast_formatter-xmlhelp.json is the reactor's blast_formatter -xmlhelp", async () => {
    const abi = await open();
    const chunks: Uint8Array[] = [];
    const status = abi.tool(['blast_formatter', '-xmlhelp'], {
      stdout: (bytes) => chunks.push(bytes.slice()),
      stderr: () => undefined,
      file: () => undefined,
    });
    expect(status).toBe(0);
    const xml = Buffer.concat(chunks).toString('utf8');
    await expect(`${JSON.stringify({ xml: withoutVersion(xml) })}\n`).toMatchFileSnapshot('../../src/infra/fake/blast_formatter-xmlhelp.json');
    const parsed = parseToolDescription(xml);
    const flags = new Set(parsed.parameters.map((param) => param.flag));
    for (const flag of BLAST_FORMATTER_USAGE_ORDER) expect(flags, flag).toContain(flag);
  });

  for (const tool of ['dustmasker', 'segmasker', 'convert2blastmask'] as const) {
    it(`FakeEngine's ${tool}-xmlhelp.json is the reactor's ${tool} -xmlhelp`, async () => {
      const abi = await open();
      const chunks: Uint8Array[] = [];
      const status = abi.tool([tool, '-xmlhelp'], {
        stdout: (bytes) => chunks.push(bytes.slice()),
        stderr: () => undefined,
        file: () => undefined,
      });
      expect(status).toBe(0);
      const xml = Buffer.concat(chunks).toString('utf8');
      await expect(`${JSON.stringify({ xml: withoutVersion(xml) })}\n`).toMatchFileSnapshot(`../../src/infra/fake/${tool}-xmlhelp.json`);
      const flags = new Set(parseToolDescription(xml).parameters.map((param) => param.flag));
      for (const flag of MASKING_USAGE_ORDER[tool]) expect(flags, flag).toContain(flag);
    });
  }

  it("FakeEngine's makeblastdb-xmlhelp.json is the reactor's makeblastdb -xmlhelp", async () => {
    const abi = await open();
    const chunks: Uint8Array[] = [];
    const status = abi.tool(['makeblastdb', '-xmlhelp'], {
      stdout: (bytes) => chunks.push(bytes.slice()),
      stderr: () => undefined,
      file: () => undefined,
    });
    expect(status).toBe(0);
    const xml = Buffer.concat(chunks).toString('utf8');
    await expect(`${JSON.stringify({ xml: withoutVersion(xml) })}\n`).toMatchFileSnapshot('../../src/infra/fake/makeblastdb-xmlhelp.json');
    const parsed = parseToolDescription(xml);
    const flags = new Set(parsed.parameters.map((param) => param.flag));
    for (const flag of MAKEBLASTDB_USAGE_ORDER) expect(flags, flag).toContain(flag);
  });

  it('every field of the search form is an option that the engine describes', async () => {
    const abi = await open();
    for (const program of PROGRAMS) {
      const described = new Set(toProgramDescription(abi.describe(program.id)).parameters.map((option) => option.flag));
      for (const section of program.sections) {
        for (const field of section.fields) expect(described, `${program.id} ${field.flag}`).toContain(field.flag);
      }
    }
  });

  // The linear memory of an instance cannot shrink: a check on the shared one left up to 4 GiB beside the search (line WPUB, 2026-12-21).
  it('checks an input on the instance that it is given: a new one holds no memory of the check before', async () => {
    const grown: Array<() => number> = [];
    const checker = new ReactorInputChecker(async () => {
      const abi = await open();
      grown.push(() => abi.memoryBytes());
      return abi;
    });
    const reader = { program: 'blastn', role: 'subject', dataLoaders: true, parseDeflines: false } as const;
    expect(await checker.check(reader, new TextEncoder().encode(`>a\n${'ACGT'.repeat(2_000_000)}\n`))).toMatchObject({ ok: true });
    expect(await checker.check(reader, new TextEncoder().encode('>a\nACGT\n'))).toMatchObject({ ok: true });
    expect(grown).toHaveLength(2);
    expect(grown[0]!()).toBeGreaterThan(16_000_000);
    expect(grown[1]!()).toBeLessThan(8_000_000);
  });

  // In steps of a few pages it grew 25,000 times for 2 GB, and WebKit's check took a third longer (line WPUB-BIGFA, 2026-12-30).
  it('has the memory for its inputs before it reads them, and grows none for a short one, also after a long one', async () => {
    const abi = await open();
    /** `read` with sources of these texts: the bytes of the memory before it, at each read of a source, and after it. */
    const sizes = (texts: readonly string[], read: (sources: InputSource[]) => ReadonlyArray<{ readonly handle: number } | undefined>): readonly number[] => {
      const at = [abi.memoryBytes()];
      const sources = texts.map((text) => {
        const bytes = new TextEncoder().encode(text);
        return {
          size: bytes.length,
          read: (offset: number, into: Uint8Array) => {
            into.set(bytes.subarray(offset, offset + into.length));
            at.push(abi.memoryBytes());
          },
        };
      });
      for (const registered of read(sources)) abi.release(registered!.handle);
      return [...at, abi.memoryBytes()];
    };
    const alone = (text: string) => sizes([text], ([input]) => [abi.register('blastn', ROLE_SUBJECT, true, false, input!)]);
    const short = `>a\n${'ACGT'.repeat(250)}\n`;
    const [opened, ...later] = alone(short);
    expect(new Set(later)).toEqual(new Set([opened]));
    const long = `>a\n${'ACGT'.repeat(8_000_000)}\n`;
    const [before, first] = alone(long);
    expect(first! - before!).toBeGreaterThan(0.9 * long.length);
    // One that is not over it finds its memory there.
    const [grown, ...again] = alone(long);
    expect(new Set(again)).toEqual(new Set([grown]));
    expect(new Set(alone(short))).toEqual(new Set([grown]));
    // Two together: there is memory for both before the first read.
    const [held, both] = sizes([long.repeat(2), long.replace('>a', '>b').repeat(2)], ([query, subject]) => {
      const inputs = abi.registerInputs(['blastn', '-query', 'q.fa', '-subject', 's.fa'], query!, subject!);
      return [inputs.query, inputs.subject];
    });
    const together = 0.9 * 4 * long.length;
    expect(held!).toBeLessThan(together);
    expect(both!).toBeGreaterThan(together);
  });

  it("checks an input with the engine's register: the verdict and the message", async () => {
    const checker = new ReactorInputChecker(open);
    const reader = (program: 'blastn' | 'blastp' | 'tblastx', role: 'query' | 'subject', dataLoaders = true, parseDeflines = false) => ({
      program,
      role,
      dataLoaders,
      parseDeflines,
    });
    expect(await checker.check(reader('blastn', 'query'), new TextEncoder().encode('>a\nACGT\n>b\nACGT\n'))).toEqual({
      ok: true,
      records: recordKeys([
        { id: 'a', length: 4 },
        { id: 'b', length: 4 },
      ]),
    });
    // The engine's register reads with NCBI's reader (abi_v2.md §4), which accepts what the
    // bio reader of ABI v1 refused: its records and lengths are the reader's (it stores
    // the four residues of ACLGT in a nucleotide query and of MK-LV in a protein subject).
    expect(await checker.check(reader('blastn', 'query'), new TextEncoder().encode('>a\nACGT\n>b\nACLGT\n'))).toEqual({
      ok: true,
      records: recordKeys([
        { id: 'a', length: 4 },
        { id: 'b', length: 4 },
      ]),
    });
    expect(await checker.check(reader('blastp', 'subject'), new TextEncoder().encode('>p\nMK-LV\n'))).toEqual({
      ok: true,
      records: recordKeys([{ id: 'p', length: 4 }]),
    });
    // A gap line's letters are the record's, as the CLI reads them (line WQA's D13 (a), 2026-11-20).
    expect(await checker.check(reader('blastp', 'subject'), new TextEncoder().encode('>p\nMK\n>?10\nMK\n'))).toEqual({
      ok: true,
      records: recordKeys([{ id: 'p', length: 14 }]),
    });
    // A first line that NCBI may read as a Seq-id is refused in the CLI's words with the data loaders on (D13 (c)),
    // and read as data with them off (`DATA_LOADERS=none`, D16).
    const seqId = await checker.check(reader('tblastx', 'query'), new TextEncoder().encode('AB123456\nACGT\n'));
    expect(seqId).toEqual({
      ok: false,
      message:
        'the first line of the query ("AB123456") is not a defline and may be a sequence identifier that NCBI BLAST+ fetches through a data loader (from GenBank or a BLAST database), which is not supported by LOSAT\'s TBLASTX (start the query with a \'>\' defline, or set DATA_LOADERS=none in the [BLAST] section of .ncbirc)',
    });
    expect(await checker.check(reader('blastp', 'query', false), new TextEncoder().encode('2HHB\nMKLV\n'))).toEqual({
      ok: true,
      records: recordKeys([{ id: '', length: 7 }]),
    });
  });
});

describe.skipIf(reactors === undefined)('the warm-up on the serial reactor', () => {
  const open = async () => (await instantiateSerial(new WebAssembly.Module(reactors!.serial.bytes as BufferSource))).abi;
  // Streams 0, 6 and 7 (the three output formats) of one search on an instance.
  const search = (abi: ReactorAbi, argv: readonly string[], query: Uint8Array, subject: Uint8Array) => {
    const q = abi.register(argv[0]!, 0, true, false, query).handle;
    const s = abi.register(argv[0]!, 1, true, false, subject).handle;
    const out: Record<number, string> = { 0: '', 6: '', 7: '' };
    const decoder = new TextDecoder();
    abi.run(argv, q, s, (stream, bytes) => {
      if (stream in out) out[stream] += decoder.decode(bytes);
    });
    abi.release(q);
    abi.release(s);
    return out;
  };

  for (const program of PROGRAMS) {
    it(`${program.id}: runs on the built-in sequences, which have hits, and leaves the next search as on a new instance`, async () => {
      const argv = [program.id, '-query', 'query.fa', '-subject', 'subject.fa'];
      const inputs = warmUpInputs(program.id);
      const fresh = search(await open(), [...argv, '-num_threads', '1'], inputs.query, inputs.subject);
      // A hit for each of the three blocks.
      expect(fresh[6]!.trim().split('\n').length).toBeGreaterThanOrEqual(3);
      const abi = await open();
      // A region of the user's input is left out of the warm-up's argv.
      expect(warmUp(abi, [...argv, '-query_loc', '5000-6000'])).toBe(true);
      expect(search(abi, [...argv, '-num_threads', '1'], inputs.query, inputs.subject)).toEqual(fresh);
    });
  }

  // line WQA's sweep, D7, 2026-11-19: the warm-up of a -parse_deflines search reads its inputs together, as the search
  // does; the built-in query and subject have IDs of their own, so no record is both.
  it('warms up a -parse_deflines search of every program', async () => {
    const abi = await open();
    for (const program of PROGRAMS) {
      expect(warmUp(abi, [program.id, '-query', 'query.fa', '-subject', 'subject.fa', '-parse_deflines']), program.id).toBe(true);
    }
    expect(abi.stoppedBy).toBeUndefined();
  });

  it('reports an argv that the engine refuses, and the instance still runs searches', async () => {
    const abi = await open();
    expect(warmUp(abi, ['blastn', '-query', 'q.fa', '-subject', 's.fa', '-word_size', '-1'])).toBe(false);
    expect(abi.stoppedBy).toBeUndefined();
    expect(warmUp(abi, ['blastn', '-query', 'q.fa', '-subject', 's.fa'])).toBe(true);
  });
});

describe.skipIf(reactors === undefined)("the serial reactor inflates sources with the command line's decoders", () => {
  const module = reactors === undefined ? undefined : new WebAssembly.Module(reactors.serial.bytes as BufferSource);
  const instantiate = async () => (await instantiateSerial(module!)).abi;
  const inflater = new ReactorInflater(reopening(instantiate), instantiate);
  const decoder = new TextDecoder();
  const A = '>a one\nACGT\n';
  const B = '>b two\nGGCC\nTT\n';
  // pzstd output: a skippable frame, then one frame of `>a\nACGT…` and `>b\nTTTT…`.
  const PZSTD =
    'UCpNGAQAAAA/AAAAKLUv/QRYlQEAhAI+YQpBQ0dUQUFBQ0NDR0dHVFRUCj5iClRUVFRHR0dHQ0NDQ0FBQUEKAgCYibw/ZwTZFtvJ';
  const AB_TEXT = '>a\nACGTACGTACGTACGTACGTACGTAAAACCCGGGTTT\n>b\nTTTTGGGGCCCCAAAATTTTGGGGCCCCAAAA\n';
  // `bzip2 -9c` of A, then of B: two bzip2 streams one after the other (as pbzip2 or `cat` writes them).
  const TWO_BZIP2 =
    'QlpoOTFBWSZTWa6jEEsAAAHfAAAQQAAAASiABAAiAaAAMQDTTQQBppoCaYaTyXi7kinChIV1GIJYQlpoOTFBWSZTWf/ayGYAAAJfgAAQQAAAAQiABAAQAISAIAAiDRppoQAwKKwKAaT5+LuSKcKEh/7WQzA=';
  const sentence = (name: string, suffix: string, format: string, fault: string) =>
    `'${name}' is named ${suffix} but is not ${format} data (${fault}); LOSAT reads a file named ${suffix} through ${format}`;
  const inflated = async (bytes: Uint8Array | string, name: string) => {
    const file = await inflateFile(new File([bytes as BlobPart], name), inflater);
    return { name: file.name, text: decoder.decode(await file.arrayBuffer()) };
  };
  const failure = async (bytes: Uint8Array | string, name: string) => {
    try {
      await inflateFile(new File([bytes as BlobPart], name), inflater);
    } catch (error) {
      return (error as Error).message;
    }
    throw new Error(`${name} was inflated`);
  };

  it('keeps a plain name as it is, and inflates every member and frame under the plain name', async () => {
    expect(await inflated(A, 'a.fa')).toEqual({ name: 'a.fa', text: A });
    expect(await inflated(Buffer.concat([gzipSync(A), gzipSync(B)]), 'two.fa.GZ')).toEqual({ name: 'two.fa', text: A + B });
    expect(await inflated(Buffer.concat([zstdCompressSync(A), zstdCompressSync(B)]), 'two.fa.zst')).toEqual({ name: 'two.fa', text: A + B });
    expect(await inflated(Buffer.from(PZSTD, 'base64'), 'p.fa.zst')).toEqual({ name: 'p.fa', text: AB_TEXT });
    expect(await inflated(Buffer.from(TWO_BZIP2, 'base64'), 'two.fa.Bz2')).toEqual({ name: 'two.fa', text: A + B });
    expect(await inflated(gzipSync(''), '.gz')).toEqual({ name: 'input', text: '' });
  });

  it('inflates a file of several 1 MiB slices into several 8 MiB parts', async () => {
    // 17 MiB of bytes that do not compress (xorshift32): each compressed file holds more than 16 slices.
    let state = 2463534242;
    const bytes = new Uint8Array(17 * 1024 * 1024 + 5).map(() => {
      state ^= state << 13;
      state ^= state >>> 17;
      state ^= state << 5;
      return state & 0xff;
    });
    const MIB = 1024 * 1024;
    for (const [suffix, pack] of [
      ['gz', gzipSync],
      ['zst', zstdCompressSync],
    ] as const) {
      const packed = pack(bytes);
      expect(packed.length).toBeGreaterThan(16 * MIB);
      // The sizes of the Blobs made while the file inflates: its parts.
      const parts: number[] = [];
      const RealBlob = globalThis.Blob;
      vi.stubGlobal(
        'Blob',
        class extends RealBlob {
          constructor(blobParts?: BlobPart[], options?: BlobPropertyBag) {
            super(blobParts, options);
            parts.push(this.size);
          }
        },
      );
      let file: File;
      try {
        file = await inflateFile(new File([packed as BlobPart], `big.fa.${suffix}`), inflater);
      } finally {
        vi.unstubAllGlobals();
      }
      expect(file.name).toBe('big.fa');
      expect(Buffer.compare(new Uint8Array(await file.arrayBuffer()), bytes)).toBe(0);
      // Parts of 8 MiB and at most one engine chunk more (emit.rs CHUNK, 1 MiB), the last one with the
      // rest: two or three parts for these 17 MiB, as the chunks fall.
      expect(parts.reduce((sum, size) => sum + size, 0)).toBe(bytes.length);
      expect(parts.length).toBeGreaterThanOrEqual(2);
      for (const size of parts.slice(0, -1)) {
        expect(size).toBeGreaterThanOrEqual(8 * MIB);
        expect(size).toBeLessThanOrEqual(9 * MIB);
      }
      expect(parts.at(-1)).toBeGreaterThan(0);
      expect(parts.at(-1)).toBeLessThanOrEqual(9 * MIB);
    }
  }, 60_000);

  it("refuses a damaged, cut, mislabelled or empty file with the command line's sentence, and goes on", async () => {
    const text = Array.from({ length: 300 }, (_, i) => `>r${i}\n${'ACGTTGCAAGTC'.repeat(30)}\n`).join('');
    const checked = Buffer.from(zstdCompressSync(text, { params: { [zlib.ZSTD_c_checksumFlag]: 1 } }));
    checked[checked.length - 1]! ^= 1;
    expect(await failure(checked, 'bad.fa.zst')).toBe(sentence('bad.fa.zst', '.zst', 'zstd', "a zstd frame's checksum does not match its data"));
    const gz = gzipSync(text);
    expect(await failure(gz.subarray(0, gz.length >> 1), 'cut.fa.gz')).toBe(sentence('cut.fa.gz', '.gz', 'gzip', 'incomplete deflate stream'));
    expect(await failure(A, 'text.fa.gz')).toBe(sentence('text.fa.gz', '.gz', 'gzip', 'invalid gzip header'));
    expect(await failure('', 'e.fa.gz')).toBe(sentence('e.fa.gz', '.gz', 'gzip', 'the file is empty'));
    expect(await failure('', 'e.fa.zst')).toBe(sentence('e.fa.zst', '.zst', 'zstd', 'the file is empty'));
    expect(await failure(A, 'a.fa.bz2')).toBe(sentence('a.fa.bz2', '.bz2', 'bzip2', 'bzip2: bz2 header missing'));
    expect(await inflated(gzipSync(A), 'after.fa.gz')).toEqual({ name: 'after.fa', text: A });
  });

  it('reads a compressed source in one pass with its scan as in two: the records, the reader errors, the name and the size', async () => {
    const reader = { program: 'blastn', role: 'subject', dataLoaders: false, parseDeflines: false } as const;
    const many = Array.from({ length: 30_000 }, (_, i) => `>r${i} title ${i * 7919}\n${'ACGTTGCAAGTC'.repeat(1 + (i % 20))}\n`).join('');
    const read = async (file: File, onePass: boolean) => {
      let token = 0;
      const data = new DataService({
        session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
        scanner: new ReactorScanner(instantiate),
        inflater,
        checker: new ReactorInputChecker(instantiate),
        letters: new ReactorLetterReader(instantiate),
        digest: sha256Hex,
        newToken: () => `token-${++token}`,
      });
      const shares: number[] = [];
      try {
        const source = onePass ? await data.addSource(file, reader, (now) => shares.push(now)) : await data.addSource(file);
        return { shares, outcome: { source, base: await data.indexSource(source.sourceId, reader) } };
      } catch (error) {
        return { shares, outcome: (error as Error).message };
      }
    };
    const gz = gzipSync(many);
    for (const [name, bytes] of [
      ['many.fa.gz', gz],
      ['many.fa.zst', zstdCompressSync(many)],
      ['two.fa.bz2', Buffer.from(TWO_BZIP2, 'base64')],
      ['members.fa.gz', Buffer.concat([gzipSync(many), gzipSync(B)])],
      ['frames.fa.zst', Buffer.concat([zstdCompressSync(A), zstdCompressSync(many)])],
      ['cut.fa.gz', gz.subarray(0, gz.length >> 1)],
      ['text.fa.gz', Buffer.from(A)],
      ['bare.fa.gz', gzipSync('\n\nACGT\n')],
      ['id.fa.gz', gzipSync('AB000001.1\n')],
      ['later.fa.gz', gzipSync(`${A}>\n${many}`)],
      ['empty.fa.gz', gzipSync('')],
    ] as const) {
      const file = new File([bytes as BlobPart], name);
      const one = await read(file, true);
      expect(one.outcome, name).toEqual((await read(file, false)).outcome);
      if (typeof one.outcome !== 'string') expect(one.shares.at(-1), name).toBe(bytes.length);
    }
    expect((await read(new File([gz as BlobPart], 'many.fa.gz'), true)).outcome).toMatchObject({ source: { name: 'many.fa', size: many.length } });
  });

  it('stops a downloaded Example set past its limit of inflated bytes, and goes on', async () => {
    const big = new File([gzipSync('>r\n' + 'ACGT'.repeat(1 << 20))], 'set.fna.gz');
    await expect(inflateFile(big, inflater, 1_000_000)).rejects.toMatchObject({ name: INFLATED_TOO_LARGE });
    expect((await inflateFile(big, inflater, 5 * 1024 * 1024)).size).toBe(3 + 4 * (1 << 20));
    expect(await inflated(gzipSync(A), 'after.fa.gz')).toEqual({ name: 'after.fa', text: A });
  });

  it("grows the linear memory of an instance by less than 1.5 windows when a zstd file's frame declares a window W", async () => {
    // A frame of window 32 MiB (windowLog 25, header Window_Descriptor checked below) over 40 MiB of
    // bytes that do not compress. The decoder's ring buffer is reserved at the frame's window
    // (ruzstd `DecodeBuffer::reset`, at the first frame as at later ones: LOSAT/src/blastinput/compressed.rs
    // `ZstdFrames::step`); where it grows by doubling instead, each step allocates the larger buffer
    // while the smaller lives, a Wasm allocator cannot reuse the smaller regions for it, and the
    // memory ends near 2 W, which no instance gives back. The reserved buffer is W and a little over; the
    // 8 MiB slice of the file that inflateFile hands the engine at once adds to it.
    const MIB = 1024 * 1024;
    const W = 32 * MIB;
    let state = 2463534242;
    const bytes = new Uint8Array(40 * MIB).map(() => {
      state ^= state << 13;
      state ^= state >>> 17;
      state ^= state << 5;
      return state & 0xff;
    });
    const packed = zstdCompressSync(bytes, { params: { [zlib.ZSTD_c_windowLog]: 25 } });
    // Window_Descriptor (byte 5 without Single_Segment_Flag): exponent 15 above 2^10, no mantissa.
    expect(packed[4]! & 0x20).toBe(0);
    expect(1 << (10 + (packed[5]! >> 3))).toBe(W);
    const instances: ReactorAbi[] = [];
    const instantiate = async () => {
      const { abi } = await instantiateSerial(module!);
      instances.push(abi);
      return abi;
    };
    const own = new ReactorInflater(reopening(instantiate), instantiate);
    const file = await inflateFile(new File([packed as BlobPart], 'w.fa.zst'), own);
    expect(file.size).toBe(bytes.length);
    // Instance 0 is the shared one (the name rule); instance 1 inflated the file.
    expect(instances).toHaveLength(2);
    const grown = instances[1]!.memoryBytes() - instances[0]!.memoryBytes();
    expect(grown).toBeGreaterThan(W);
    expect(grown).toBeLessThan(1.5 * W);
  }, 60_000);
});
