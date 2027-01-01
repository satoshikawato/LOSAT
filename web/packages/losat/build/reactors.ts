// The engine reactors (docs/web/abi_v2.md §2) as web/adapter/tools/build_reactors.py writes them:
// the directory holds losat-web-serial.wasm, losat-web-threads.wasm and artifacts.json, the
// record of their SHA-256 and of the build's identity (plan TD-6). Both LOSAT Web's build
// (web/app/build/reactors.ts, `LOSAT_WEB_REACTORS`) and this package's build (build/build.ts) read
// them here, so that both serve the same bytes.
//
// The threaded module is served with the shared-memory guard of the Node host
// (LOSAT/tests/wasi_shared_memory.js, applied by LOSAT/tests/wasi_thread_host.js before it
// compiles the module): V8 (Node, and Chromium in S09) can run a bulk memory operation
// against stale bounds after another thread grew the shared memory. The guard is the same
// function, so the browsers run the bytes that V-ABI runs; it changes no search code. A build
// stops rather than serve an unguarded threaded module: the guard throws on an encoding that it
// declines, and a module in which it finds nothing to guard is refused here. An artifact that is
// guarded already (it carries the guard's record) is served as it is, once that guard verifies.
// The guard also lets the waits of the module end with their worker: WebKit never ends a worker
// whose thread waits without a timeout, and keeps its shared memory, so each wait records its
// address, and once the keeper ends the waits (src/infra/reactor/shared-memory.ts endWaits) they
// wait in slices with a call of the module's import sched_yield between them. It can do so only
// in a module that imports sched_yield, so a threaded module without that import is refused here.
//
// Both modules are served without their name section (withoutNames): the names of the functions, which no
// engine reads to run a module and which are 5 % of the download. The artifact keeps them: a stack trace of the served
// module gives a function's number, wasm-function[N], which is the number of the same function in the artifact of that
// `artifactSha256` (the guard adds its functions after the others).
//
// Both builds serve each module as the file that engineFile makes of it: the module compressed with
// gzip (`.wasm.gzip`), which the loader decompresses (src/infra/reactor/instance.ts, loadReactor). A
// static host takes no file over 25 MiB, and both modules are larger (record DW-58 of
// docs/losat_web_gui_plan.md).
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { join, resolve } from 'node:path';
import { constants, gzipSync } from 'node:zlib';

interface Guarded {
  readonly bytes: Uint8Array;
  /** The operations that this call guarded (0 for an artifact that is guarded already). */
  readonly fill: number;
  readonly copy: number;
  readonly grow: number;
  readonly atomic: number;
  /** The guard's record in the module, or null when it found nothing to guard. */
  readonly record: {
    readonly version: number;
    readonly fill: number;
    readonly copy: number;
    readonly grow: number;
    readonly atomic: number;
    readonly cells_base?: number;
  } | null;
}

/** The guard of LOSAT/tests/wasi_shared_memory.js, loaded only for a build with the engine. */
function guardSharedMemory(bytes: Uint8Array): Guarded & { readonly slicesWaits: boolean } {
  const guard = createRequire(import.meta.url)('../../../../LOSAT/tests/wasi_shared_memory.js') as {
    guardSharedMemory: (bytes: Uint8Array) => Guarded;
    verifyGuarded(bytes: Uint8Array): unknown;
    slicesWaits(bytes: Uint8Array): boolean;
  };
  const guarded = guard.guardSharedMemory(bytes);
  // The guard returns an artifact that carries its record as it is, so the record is checked here.
  if (guarded.record !== null) guard.verifyGuarded(guarded.bytes);
  return { ...guarded, slicesWaits: guard.slicesWaits(guarded.bytes) };
}

export const REACTORS_ENV = 'LOSAT_WEB_REACTORS';
export const REACTOR_KINDS = ['serial', 'threads'] as const;
export type ReactorKind = (typeof REACTOR_KINDS)[number];

export interface ReactorBytes {
  /** The bytes that a build serves. */
  readonly bytes: Uint8Array;
  /** SHA-256 of the served bytes. */
  readonly sha256: string;
  /** SHA-256 of the artifact of build_reactors.py (artifacts.json). */
  readonly artifactSha256: string;
  /** What was done to the artifact, if anything: the shared-memory guard first, then the names left out. */
  readonly transform?: string;
}

export interface ReactorBuild {
  readonly dir: string;
  readonly serial: ReactorBytes;
  readonly threads: ReactorBytes;
}

const NAMES_LEFT_OUT = 'function names left out';

/**
 * The module without its name section (the custom section `name`: the names of its functions, which a WebAssembly
 * engine shows in a stack trace); every other section keeps its bytes. A module without one is returned as it is.
 */
function withoutNames(module: Buffer): Buffer {
  const kept = [module.subarray(0, 8)];
  let at = 8;
  const length = (): number => {
    let value = 0;
    // An unsigned number of 32 bits: at most 5 bytes.
    for (let scale = 1; scale <= 128 ** 4 && at < module.length; scale *= 128) {
      const byte = module.readUInt8(at++);
      value += (byte & 127) * scale;
      if (byte < 128) return value;
    }
    throw new Error('the length of a section cannot be read');
  };
  while (at < module.length) {
    const start = at;
    const id = module.readUInt8(at++);
    const size = length();
    const end = at + size;
    if (end > module.length) throw new Error('a section is longer than the module');
    let named = false;
    if (id === 0) {
      const letters = length();
      named = module.toString('utf8', at, at + letters) === 'name';
    }
    if (!named) kept.push(module.subarray(start, end));
    at = end;
  }
  const bytes = Buffer.concat(kept);
  return bytes.length === module.length ? module : bytes;
}

/** The reactors of build_reactors.py's output directory `dir`, without their function names, the threaded one guarded. */
export function readReactors(dir: string): ReactorBuild {
  const at = resolve(dir);
  const record = JSON.parse(readFileSync(join(at, 'artifacts.json'), 'utf8')) as {
    artifacts?: Record<string, { sha256?: string }>;
  };
  const file = (kind: ReactorKind): ReactorBytes => {
    const path = join(at, `losat-web-${kind}.wasm`);
    const artifact = readFileSync(path);
    const artifactSha256 = sha256Hex(artifact);
    const recorded = record.artifacts?.[kind]?.sha256;
    if (artifactSha256 !== recorded) {
      throw new Error(`${path}: its SHA-256 ${artifactSha256} is not the one in artifacts.json (${String(recorded)})`);
    }
    let module: Buffer;
    try {
      module = withoutNames(artifact);
    } catch (error) {
      throw new Error(`${path}: ${(error as Error).message}`, { cause: error });
    }
    const leftOut = module === artifact ? [] : [NAMES_LEFT_OUT];
    if (kind === 'serial') {
      return { bytes: module, sha256: sha256Hex(module), artifactSha256, ...(leftOut.length === 0 ? {} : { transform: NAMES_LEFT_OUT }) };
    }
    const guarded = guardSharedMemory(module);
    if (guarded.record === null) throw new Error(`${path}: the shared-memory guard found no memory.fill, memory.copy, memory.grow or atomic instruction to guard`);
    if (!guarded.slicesWaits) {
      throw new Error(`${path}: the threaded module does not import wasi_snapshot_preview1.sched_yield, so its waits would not end when the page ends their worker`);
    }
    if (guarded.record.cells_base === undefined || guarded.record.cells_base < 1_048_576) {
      throw new Error(
        `${path}: the threaded module lacks a __losat_wasm_guard_cells reservation at or above 1048576 bytes (cells_base=${String(guarded.record.cells_base)})`,
      );
    }
    const where = guarded.fill + guarded.copy + guarded.grow + guarded.atomic === 0 ? 'in the artifact' : 'LOSAT/tests/wasi_shared_memory.js';
    return {
      bytes: guarded.bytes,
      sha256: sha256Hex(guarded.bytes),
      artifactSha256,
      transform: [
        `shared-memory guard (${where}: ${guarded.record.fill} fills, ${guarded.record.copy} copies, ${guarded.record.grow} grows, ${guarded.record.atomic} atomics)`,
        ...leftOut,
      ].join('; '),
    };
  };
  return { dir: at, serial: file('serial'), threads: file('threads') };
}

/** The reactors named by LOSAT_WEB_REACTORS, or undefined when it is not set. */
export function reactorsFromEnv(env: NodeJS.ProcessEnv = process.env): ReactorBuild | undefined {
  const value = env[REACTORS_ENV];
  return value === undefined || value === '' ? undefined : readReactors(value);
}

export interface EngineFile extends ReactorBytes {
  /**
   * The file's name: losat-web-<kind>.wasm.gzip (this package), or losat-web-<kind>-<16 hex of `sha256`>.wasm.gzip
   * with `digest` (LOSAT Web, which serves its engine files as immutable under names that change with the module).
   */
  readonly name: string;
  /** The file's bytes: the module (`bytes`, whose SHA-256 is `sha256`) compressed with gzip -9, when first read. */
  readonly file: Uint8Array;
}

/**
 * The engine file of a module: gzip at level 9 (Node's zlib), with no file name and modification time 0 in its header
 * (Node writes none), and the header's operating-system byte set to 255 ("unknown", RFC 1952 §2.3.1), which zlib
 * otherwise takes from the system it was built for. So the file depends on no time, name or system; only another zlib
 * could compress the same module otherwise, and the name, the SHA-256 check and what compiles stay the module's. The
 * module is compressed when `file` is first read (about 0.7 s for each module), not for a caller that needs only the
 * name and the digests. The name ends in `.gzip`, not `.gz`: Vite's development and preview file server (sirv) and
 * Apache's common `AddEncoding x-gzip .gz` mark a `.gz` file `Content-Encoding: gzip`, and the browser would then
 * decompress the file before the loader does; neither knows `.gzip` (record DW-58 of docs/losat_web_gui_plan.md).
 */
export function engineFile(kind: ReactorKind, module: ReactorBytes, options: { readonly digest?: boolean } = {}): EngineFile {
  let file: Uint8Array | undefined;
  return {
    ...module,
    name: options.digest === true ? `losat-web-${kind}-${module.sha256.slice(0, 16)}.wasm.gzip` : `losat-web-${kind}.wasm.gzip`,
    get file(): Uint8Array {
      if (file === undefined) {
        file = gzipSync(module.bytes, { level: constants.Z_BEST_COMPRESSION });
        file[9] = 255;
      }
      return file;
    },
  };
}

export function sha256Hex(bytes: Uint8Array): string {
  return createHash('sha256').update(bytes).digest('hex');
}
