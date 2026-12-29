// Loading and instantiating the engine modules (docs/web/abi_v2.md §2-§3).
import { failureText } from '../../domain/failure.js';
import { isUnavailable, UnavailableError } from '../../ports/engine.js';
import { sha256Hex } from '../digest.js';
import { ABI_VERSION, ReactorAbi, type AbiExports } from './abi.js';
import { inspectReactor, type ReactorArtifact } from './artifact.js';
import type { ReactorAsset } from './assets.js';
import type { RunDirectory } from './run-directory.js';
import { createWasi, type WasiContext } from './wasi.js';

export interface CompiledReactor {
  readonly module: WebAssembly.Module;
  readonly artifact: ReactorArtifact;
}

export interface ReactorInstance {
  readonly abi: ReactorAbi;
  readonly wasi: WasiContext;
}

export async function compileReactor(bytes: Uint8Array): Promise<CompiledReactor> {
  const artifact = inspectReactor(bytes);
  return { module: await WebAssembly.compile(bytes as BufferSource), artifact };
}

/**
 * Fetches and compiles a module of this build. Each module is served compressed with gzip (build/reactors.ts,
 * engineFile: LOSAT Web's build writes `engine/losat-web-<kind>-<digest>.wasm.gzip`, this package carries
 * `reactors/losat-web-<kind>.wasm.gzip`; a static host takes no file over 25 MiB, record DW-58 of
 * docs/losat_web_gui_plan.md), and every module loads this one way: the response body passes
 * `DecompressionStream('gzip')`, one branch of the module compiles while it arrives
 * (`WebAssembly.compileStreaming`) and the other checks its SHA-256. The module is returned only after
 * the check, so nothing instantiates other bytes. Every browser that has DecompressionStream for gzip
 * (Chrome and Edge 80, Firefox 113, Safari 16.4) has compileStreaming (Chrome 60, Edge 16, Firefox 58,
 * Safari 15; MDN's browser-compat-data, 2026-12-20), so no module compiles from a whole buffer; a
 * browser without DecompressionStream gets an UnavailableError that says so, before the file is fetched.
 * The server must not mark the file `Content-Encoding: gzip`: the browser would decompress it first, and
 * the module would not decompress here; the UnavailableError then names that header
 * (web/tools/check_deploy_headers.mjs checks a deployed site for it). A browser that
 * keeps compiled code keys it by the response's URL; the response compiled here is built from the
 * decompressed stream, so it has none, and no code-cache hit was seen for the earlier `.wasm` form
 * either, from the page or from a loader worker (module-loader.ts; Playwright's Chromium, line NP
 * WW4k, 2026-11-29, probes cc1-cc3). The engine URLs carry their digest and are served `immutable`
 * (public/_headers), so a later visit reads the file from the browser's HTTP cache. A file that cannot
 * be downloaded or is not this release's is an UnavailableError that names the file and why: the
 * browser's own words for a network error ("Failed to fetch", "NetworkError when attempting to fetch
 * resource.", "Load failed") named no file and read as a fault of the inputs that the module was loaded
 * to read (line WQA's sweep, D1, 2026-11-19).
 */
export async function loadReactor(asset: ReactorAsset): Promise<CompiledReactor> {
  if (typeof DecompressionStream !== 'function') {
    throw new UnavailableError(`LOSAT could not load its engine file ${asset.url}: this browser cannot decompress gzip (it has no DecompressionStream)`);
  }
  const response = await fetchAsset(asset);
  const { module, failure } = decompress(asset, response);
  const [forCompile, forCheck] = module.tee();
  const compiling = WebAssembly.compileStreaming(new Response(forCompile, { headers: { 'Content-Type': 'application/wasm' } }));
  // Reported below, after the digest check, which comes first.
  compiling.catch(() => undefined);
  const artifact = inspectReactor(await checkedBytes(asset, forCheck, failure));
  return { module: await compiling, artifact };
}

async function fetchAsset(asset: ReactorAsset): Promise<Response> {
  const response = await fetch(asset.url).catch((error: unknown) => {
    throw notDownloaded(asset, 'network error', error);
  });
  if (!response.ok) throw notDownloaded(asset, `HTTP ${response.status}`);
  return response;
}

/**
 * The module of `response`: its body through `DecompressionStream('gzip')`. `failure` names why reading the module
 * failed: the download's own error, which reaches the module's readers through the decompression, or data that does
 * not decompress as gzip: a file that the server marked with `Content-Encoding` (which the browser decompressed
 * already, so the message names the header), or a file that is not gzip data of a module (a plain module).
 */
function decompress(
  asset: ReactorAsset,
  response: Response,
): { readonly module: ReadableStream<Uint8Array>; readonly failure: (error: unknown) => UnavailableError } {
  const encoding = response.headers.get('Content-Encoding');
  let downloadFailed: UnavailableError | undefined;
  const reader = response.body?.getReader();
  const download = new ReadableStream<Uint8Array<ArrayBuffer>>({
    async pull(controller) {
      // A connection that ends before the body has, also after the headers came.
      const chunk = await reader?.read().catch((error: unknown) => {
        downloadFailed = notDownloaded(asset, 'network error', error);
        throw downloadFailed;
      });
      if (chunk === undefined || chunk.done) controller.close();
      else controller.enqueue(chunk.value);
    },
    cancel: (reason) => reader?.cancel(reason),
  });
  return {
    module: download.pipeThrough(new DecompressionStream('gzip')),
    failure: (error) =>
      downloadFailed ??
      new UnavailableError(
        encoding !== null && encoding.trim().toLowerCase() !== 'identity'
          ? `LOSAT could not load its engine file ${asset.url}: it was served with Content-Encoding: ${encoding}, so the browser had decompressed it already (serve the file as stored, without Content-Encoding)`
          : `LOSAT could not load its engine file ${asset.url}: it is not the one of this release (it does not decompress as gzip)`,
        { cause: error },
      ),
  };
}

async function checkedBytes(asset: ReactorAsset, module: ReadableStream<Uint8Array>, failure: (error: unknown) => UnavailableError): Promise<Uint8Array> {
  const bytes = await moduleBytes(asset, module, failure);
  const digest = await sha256Hex(bytes);
  if (digest !== asset.sha256) {
    throw new UnavailableError(`LOSAT could not load its engine file ${asset.url}: it is not the one of this release (SHA-256 ${digest})`);
  }
  return bytes;
}

/**
 * The decompressed module, read chunk by chunk into one buffer of the release's module size (`asset.size`), which grows
 * only for a longer module (one that the SHA-256 check then refuses). Read with `arrayBuffer()`, the copy that
 * `Response.clone()` made of the `.wasm` form came later in a Firefox worker: both modules were ready 0.69 s from the
 * start against 0.62 s read so (line NP WW4k, 2026-11-29, WW/ww4k/probe p6).
 */
async function moduleBytes(asset: ReactorAsset, module: ReadableStream<Uint8Array>, failure: (error: unknown) => UnavailableError): Promise<Uint8Array> {
  let bytes = new Uint8Array(asset.size);
  let length = 0;
  const reader = module.getReader();
  for (;;) {
    const { done, value } = await reader.read().catch((error: unknown) => {
      throw failure(error);
    });
    if (done) return bytes.subarray(0, length);
    if (length + value.byteLength > bytes.length) {
      const larger = new Uint8Array(Math.max(length + value.byteLength, 2 * bytes.length));
      larger.set(bytes.subarray(0, length));
      bytes = larger;
    }
    bytes.set(value, length);
    length += value.byteLength;
  }
}

function notDownloaded(asset: ReactorAsset, why: string, cause?: unknown): UnavailableError {
  return new UnavailableError(`LOSAT could not download its engine file ${asset.url} (${why})`, cause === undefined ? undefined : { cause });
}

/** Imports that are neither WASI nor the shared memory: `losat_host.emit` and `losat_host.input_read` (ABI v2 §3), of the instance's binding. */
export function hostImports(abi: () => Pick<ReactorAbi, 'emit' | 'inputRead'>): WebAssembly.Imports {
  return {
    losat_host: {
      emit: (stream: number, ptr: number, len: number) => abi().emit(stream, ptr, len),
      input_read: (input: number, offset: number, ptr: number, len: number) => abi().inputRead(input, offset, ptr, len),
    },
  };
}

function checkVersion(abi: ReactorAbi): ReactorAbi {
  const version = abi.abiVersion();
  if (version !== ABI_VERSION) throw new Error(`the engine module has ABI version ${version}; LOSAT needs version ${ABI_VERSION}`);
  return abi;
}

/**
 * Instantiates the serial module and runs its `_initialize`; `directory`, the run's working directory of the instance
 * (run-directory.ts), if it has one.
 */
export async function instantiateSerial(module: WebAssembly.Module, directory?: RunDirectory): Promise<ReactorInstance> {
  const wasi = createWasi(directory);
  const bound: { abi?: ReactorAbi } = {};
  const instance = await WebAssembly.instantiate(module, {
    ...hostImports(() => bound.abi!),
    wasi_snapshot_preview1: wasi.imports,
  });
  const exports = instance.exports as unknown as AbiExports;
  const abi = new ReactorAbi(exports, () => wasi.output());
  bound.abi = abi;
  wasi.initialize(instance);
  return { abi: checkVersion(abi), wasi };
}

/**
 * Opens a reactor on first use, and again after it failed to open or stopped (a trap
 * leaves it unusable). The returned function gives the current one.
 */
export function reopening(open: () => Promise<ReactorAbi>): () => Promise<ReactorAbi> {
  let current: Promise<ReactorAbi> | undefined;
  return async () => {
    if (current === undefined) {
      current = open();
      return current;
    }
    const pending = current;
    const abi = await pending.catch(() => undefined);
    if (abi !== undefined && abi.stoppedBy === undefined) return abi;
    // Only the first caller that sees the failure opens a new one.
    if (current === pending) current = open();
    return current;
  };
}

/**
 * What `open` gives for the scan or the check of one input: an instance, or the module for a check's worker. One that cannot be
 * opened is a failure of LOSAT, not of the input (UnavailableError, which the page asks again): a tab without memory for a new
 * instance refuses it whatever the input (Chromium, 250 compressed files of 43 bytes at once: "WebAssembly.instantiate(): Out of
 * memory: Cannot allocate Wasm memory for new instance", line WPUB, 2026-12-21). A module that could not be loaded is an
 * UnavailableError already.
 */
export async function openInstance<T>(open: () => Promise<T>): Promise<T> {
  try {
    return await open();
  } catch (error) {
    throw engineNotStarted(error);
  }
}

/** The failure of an engine that could not start because of `error`: itself when it is an UnavailableError. */
export function engineNotStarted(error: unknown): Error {
  if (isUnavailable(error)) return error;
  return new UnavailableError(`LOSAT could not start its engine (${failureText(error).message})`, { cause: error });
}

/**
 * Instantiates the threaded module on the thread that calls the exports (the Engine
 * worker), with the shared memory and the `wasi.thread-spawn` of a ThreadHost, and runs
 * its `_initialize`; `directory`, the run's working directory that the instance's threads
 * share (run-directory.ts), if it has one.
 */
export async function instantiateThreadedMain(
  module: WebAssembly.Module,
  memory: WebAssembly.Memory,
  spawn: (startArg: number) => number,
  directory?: RunDirectory,
): Promise<ReactorInstance> {
  const wasi = createWasi(directory);
  const bound: { abi?: ReactorAbi } = {};
  const instance = await WebAssembly.instantiate(module, {
    ...hostImports(() => bound.abi!),
    env: { memory },
    wasi: { 'thread-spawn': spawn },
    wasi_snapshot_preview1: wasi.imports,
  });
  const abi = new ReactorAbi(instance.exports as unknown as AbiExports, () => wasi.output());
  bound.abi = abi;
  wasi.initialize(instance);
  return { abi: checkVersion(abi), wasi };
}

/**
 * Instantiates the threaded module for one thread (a thread worker). The instance shares
 * the memory; it must not run `_initialize`, and its `losat_host` imports are never called
 * (the engine formats, and reads the inputs, on the calling thread, ABI v2 §3, §5), so calling one is an error.
 */
export async function instantiateThread(
  module: WebAssembly.Module,
  memory: WebAssembly.Memory,
  wasi: WasiContext,
): Promise<{ readonly start: (tid: number, startArg: number) => void }> {
  const instance = await WebAssembly.instantiate(module, {
    ...hostImports(() => {
      throw new Error('losat_host is not available on a thread of the search pool');
    }),
    env: { memory },
    wasi: { 'thread-spawn': () => -1 },
    wasi_snapshot_preview1: wasi.imports,
  });
  wasi.bind(instance);
  const start = instance.exports['wasi_thread_start'];
  if (typeof start !== 'function') throw new Error('the threaded engine module lacks wasi_thread_start');
  // The instance is prepared before its thread exists, so it may be older than the memory
  // the engine grew for that thread's stack and TLS. In the Node host of the same ABI
  // (LOSAT/tests/wasi_thread_host.js), such a worker's view of the memory still ended below
  // them and the thread's first atomic store trapped "memory access out of bounds" in about
  // 0.3 % of runs of one 16-thread check; memory.grow(0) updates the worker's view. Not
  // measured in a browser (docs/evidence/wasm_oob_20261025/). Later atomic accesses are
  // covered by the build's guard (web/app/build/reactors.ts, docs/evidence/wasm_oob_20261101/).
  return {
    start: (tid, startArg) => {
      memory.grow(0);
      (start as (tid: number, arg: number) => void)(tid, startArg);
    },
  };
}
