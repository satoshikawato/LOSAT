// WASI preview1 for the engine modules, from @bjorn3/browser_wasi_shim (the shim that
// gbdraw uses; the version is pinned in package.json). The reactors get no arguments, an
// environment of `TZ` and the `BLASTDB` of the run's command line when it sets one (docs/web/abi_v2.md
// §3; line NP WW4l R2, 2026-11-29): the browser's time zone as a POSIX rule
// (time-zone.ts; line NP WW4b1, D-WW4b-2, 2026-11-27), made when the engine reads its
// environment, which it does at the start of each run (`environment`; line NP WW4b1 R2,
// finding 5, 2026-11-28: a zone that the user changes between two runs of one instance is the
// second run's), the run's working directory preopened as
// `/work`, with the files that the argv names (run-directory.ts; none for most runs, so that a
// file the run does not have is missing as on the command line; read-only for a search,
// writable for a tool), an empty standard input, and standard output and error kept in a small
// buffer. The engine's warnings do not go there (they are ABI stream 3);
// the buffer holds what the engine writes when it stops, such as a panic message, so that
// the host can report it.
//
// The shim uses its pointer arguments as they arrive. JavaScript receives a Wasm i32 as a
// signed number, so a pointer of 2 GiB or more is negative there: the shim's DataView
// accesses then throw, and its `random_get` (`subarray` with a negative start) writes
// somewhere else. Every i32 parameter of WASI preview1 is unsigned (pointer, size,
// descriptor, flags), so the imports pass each one on as its unsigned value; the i64
// parameters are BigInt and pass unchanged.
import { ConsoleStdout, File as WasiFile, OpenFile, WASI } from '@bjorn3/browser_wasi_shim';
import type { RunDirectory } from './run-directory.js';
import { posixTimeZone } from './time-zone.js';

/** How much of the engine's standard output and error is kept. */
const LOG_BYTES = 64 * 1024;

export interface WasiContext {
  /** The `wasi_snapshot_preview1` imports. */
  readonly imports: WebAssembly.ModuleImports;
  /** Binds a thread's instance of the threaded module, which must not run `_initialize`. */
  bind(instance: WebAssembly.Instance): void;
  /** Binds a reactor instance and runs its `_initialize` once (ABI v2 §2). */
  initialize(instance: WebAssembly.Instance): void;
  /** What the engine wrote to its standard output and error, last bytes first kept. */
  output(): string;
  /** Forgets what the engine wrote so far. */
  clear(): void;
}

type WasiInstance = WASI['inst'] & { exports: { _initialize?: () => unknown } };

type WasiFunction = (...args: Array<number | bigint>) => unknown;

/**
 * The environment of the engine when it reads it (WASI's `environ_sizes_get`): `TZ`, the browser's time zone at that
 * moment as a POSIX rule for that year (time-zone.ts), and the `BLASTDB` of the run's command line when it sets one
 * (`directory`'s, RunDirectory.blastdb). The engine reads it at the start of each run (docs/web/abi_v2.md §3), so a
 * run's dates are in the zone of its start, and its search path is its command's.
 */
function environment(directory: RunDirectory | undefined): string[] {
  const blastdb = directory?.blastdb;
  return blastdb === undefined ? [`TZ=${posixTimeZone()}`] : [`TZ=${posixTimeZone()}`, `BLASTDB=${blastdb}`];
}

/** The imports with every i32 argument passed on as an unsigned value. */
export function unsignedImports(imports: Record<string, unknown>): WebAssembly.ModuleImports {
  const wrapped: Record<string, WasiFunction> = {};
  for (const [name, value] of Object.entries(imports)) {
    if (typeof value !== 'function') continue;
    const call = value as WasiFunction;
    wrapped[name] = (...args) => {
      for (let i = 0; i < args.length; i++) {
        const arg = args[i];
        if (typeof arg === 'number') args[i] = arg >>> 0;
      }
      return call(...args);
    };
  }
  return wrapped as WebAssembly.ModuleImports;
}

/**
 * The WASI of one instance; `directory`, the run's working directory of the instance (run-directory.ts), which the
 * threads of a threaded instance share. Without it, the instance has no preopened directory.
 */
export function createWasi(directory?: RunDirectory): WasiContext {
  let log = new Uint8Array(0);
  const keep = (bytes: Uint8Array) => {
    const joined = new Uint8Array(log.length + bytes.length);
    joined.set(log);
    joined.set(bytes, log.length);
    log = joined.length > LOG_BYTES ? joined.slice(joined.length - LOG_BYTES) : joined;
  };
  const output = new ConsoleStdout(keep);
  const stdin = new OpenFile(new WasiFile(new Uint8Array(0), { readonly: true }));
  // The shim logs its calls to the console unless debug is off.
  const wasi = new WASI([], environment(directory), [stdin, output, output], { debug: false });
  const memory = () => (wasi.inst as unknown as { exports: { memory: WebAssembly.Memory } }).exports.memory;
  const base = { ...(wasi.wasiImport as Record<string, WasiFunction>) };
  // The engine asks for the sizes, then for the entries: the environment is made at the first, so that the second
  // writes what the sizes count (the shim's `environ_get` writes `wasi.env`).
  const sizes = base['environ_sizes_get']!;
  base['environ_sizes_get'] = (...args) => {
    wasi.env = environment(directory);
    return sizes(...args);
  };
  const imports = base as WebAssembly.ModuleImports;
  return {
    imports: unsignedImports(directory === undefined ? imports : directory.imports(imports, memory)),
    bind(instance) {
      wasi.inst = instance as unknown as WasiInstance;
    },
    initialize(instance) {
      wasi.initialize(instance as unknown as WasiInstance);
    },
    output: () => new TextDecoder().decode(log),
    clear: () => {
      log = new Uint8Array(0);
    },
  };
}
