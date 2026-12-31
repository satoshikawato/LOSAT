// Reads the kind and the memory limits of an engine module from its bytes, before it is
// compiled (docs/web/abi_v2.md §2-§4). The JavaScript API does not expose the limits of
// an imported memory, and the threaded host must create the shared memory with a maximum
// that is not larger than the one the module declares (plan TD-7; shared-memory.ts).

export type ReactorKind = 'serial-reactor' | 'threaded-reactor';

export interface MemoryLimits {
  /** In 64 KiB pages. */
  readonly initial: number;
  readonly maximum?: number;
  readonly shared: boolean;
}

export interface ReactorArtifact {
  readonly kind: ReactorKind;
  readonly memory: MemoryLimits;
  /** Base address of the `.bss` guard cells (`__losat_wasm_guard_cells`), when exported. */
  readonly guardCellsBase?: number;
}

const GUARD_CELLS_EXPORT = '__losat_wasm_guard_cells';
const GUARD_CELLS_BYTES = 576;

/** The exports that both reactors must have (ABI v2 §4). */
export const ABI_EXPORTS: readonly string[] = Object.freeze([
  '_initialize',
  'memory',
  'losat_web2_abi_version',
  'losat_web2_alloc',
  'losat_web2_dealloc',
  'losat_web2_last_error_ptr',
  'losat_web2_last_error_len',
  'losat_web2_describe',
  'losat_web2_start',
  'losat_web2_validate',
  'losat_web2_strategy',
  'losat_web2_register',
  'losat_web2_register_inputs',
  'losat_web2_release',
  'losat_web2_scan_begin',
  'losat_web2_scan_chunk',
  'losat_web2_scan_end',
  'losat_web2_letters_begin',
  'losat_web2_letters_chunk',
  'losat_web2_letters_end',
  'losat_web2_inflate_begin',
  'losat_web2_inflate_chunk',
  'losat_web2_inflate_end',
  'losat_web2_run',
  'losat_web2_tool',
  'losat_web2_file_begin',
  'losat_web2_file_chunk',
  'losat_web2_file_end',
  'losat_web2_file_release',
]);

class Reader {
  position = 0;
  constructor(private readonly bytes: Uint8Array) {}

  get done(): boolean {
    return this.position >= this.bytes.length;
  }

  byte(): number {
    if (this.position >= this.bytes.length) throw new Error('the engine module is truncated');
    return this.bytes[this.position++]!;
  }

  u32(): number {
    let value = 0;
    for (let shift = 0; shift < 35; shift += 7) {
      const byte = this.byte();
      value += (byte & 0x7f) * 2 ** shift;
      if ((byte & 0x80) === 0) return value;
    }
    throw new Error('the engine module has an invalid integer');
  }

  name(): string {
    const length = this.u32();
    const start = this.position;
    this.position += length;
    if (this.position > this.bytes.length) throw new Error('the engine module is truncated');
    return new TextDecoder().decode(this.bytes.subarray(start, this.position));
  }

  limits(): MemoryLimits {
    const flags = this.u32();
    if (flags & ~0x3) throw new Error('the engine module uses memory limits that LOSAT does not support');
    const initial = this.u32();
    const maximum = flags & 0x1 ? this.u32() : undefined;
    return { initial, ...(maximum === undefined ? {} : { maximum }), shared: (flags & 0x2) !== 0 };
  }

  skip(length: number): void {
    this.position += length;
  }

  s32(): number {
    let result = 0;
    let shift = 0;
    for (let i = 0; i < 5; i++) {
      const byte = this.byte();
      result |= (byte & 0x7f) << shift;
      shift += 7;
      if ((byte & 0x80) === 0) {
        if (shift < 32 && (byte & 0x40) !== 0) result |= ~0 << shift;
        return result;
      }
    }
    throw new Error('the engine module has an invalid signed integer');
  }

  signed(): void {
    for (let i = 0; i < 10; i++) {
      if ((this.byte() & 0x80) === 0) return;
    }
    throw new Error('the engine module has an invalid LEB128 integer');
  }

  constExpr(): number | undefined {
    const op = this.byte();
    let i32Value: number | undefined;
    if (op === 0x41) i32Value = this.s32() >>> 0;
    else if (op === 0x42 || op === 0xd0) this.signed();
    else if (op === 0x43 || op === 0x44) this.skip(op === 0x43 ? 4 : 8);
    else if (op === 0x23 || op === 0xd2) this.u32();
    else if (op === 0xfd && this.u32() === 12) this.skip(16);
    else throw new Error('the engine module uses a global initializer that LOSAT does not support');
    if (this.byte() !== 0x0b) throw new Error('the engine module has an invalid global initializer');
    return i32Value;
  }
}

/** Checks that `bytes` is an ABI v2 reactor and returns its kind and memory limits. */
export function inspectReactor(bytes: Uint8Array): ReactorArtifact {
  const header = [0x00, 0x61, 0x73, 0x6d, 0x01, 0x00, 0x00, 0x00];
  if (bytes.length < 8 || header.some((value, i) => bytes[i] !== value)) {
    throw new Error('the engine file is not a WebAssembly module');
  }
  const reader = new Reader(bytes);
  reader.skip(8);
  const functionImports = new Set<string>();
  const exports = new Set<string>();
  let importedGlobals = 0;
  let globalsSlice: Uint8Array | undefined;
  let exportedGuardGlobal: { readonly kind: number; readonly index: number } | undefined;
  let imported: MemoryLimits | undefined;
  let own: MemoryLimits | undefined;
  while (!reader.done) {
    const id = reader.byte();
    const size = reader.u32();
    const end = reader.position + size;
    if (id === 2) {
      const count = reader.u32();
      for (let i = 0; i < count; i++) {
        const module = reader.name();
        const field = reader.name();
        const kind = reader.byte();
        if (kind === 0) {
          reader.u32();
          functionImports.add(`${module}.${field}`);
        } else if (kind === 1) {
          reader.byte();
          reader.limits();
        } else if (kind === 2) {
          if (module !== 'env' || field !== 'memory') throw new Error(`the engine module imports memory ${module}.${field}`);
          imported = reader.limits();
        } else if (kind === 3) {
          reader.byte();
          reader.byte();
          importedGlobals++;
        } else {
          throw new Error(`the engine module has an import of kind ${kind}`);
        }
      }
    } else if (id === 5) {
      const count = reader.u32();
      if (count !== 1) throw new Error('the engine module must define one memory');
      own = reader.limits();
    } else if (id === 6) {
      if (end > bytes.length) throw new Error('the engine module is truncated');
      globalsSlice = bytes.subarray(reader.position, end);
    } else if (id === 7) {
      const count = reader.u32();
      for (let i = 0; i < count; i++) {
        const name = reader.name();
        exports.add(name);
        const kind = reader.byte();
        const index = reader.u32();
        if (name === GUARD_CELLS_EXPORT) exportedGuardGlobal = { kind, index };
      }
    }
    reader.position = end;
  }
  const missing = ABI_EXPORTS.filter((name) => !exports.has(name));
  if (missing.length > 0) throw new Error(`the engine module lacks the exports ${missing.join(', ')}`);
  const threaded = functionImports.has('wasi.thread-spawn');
  if (threaded) {
    if (imported === undefined || !imported.shared || imported.maximum === undefined || own !== undefined) {
      throw new Error('the threaded engine module must import one shared memory with a maximum');
    }
    if (!exports.has('wasi_thread_start')) throw new Error('the threaded engine module lacks wasi_thread_start');
    let guardCellsBase: number | undefined;
    if (exportedGuardGlobal !== undefined) {
      let g: { readonly valtype: number; readonly mutability: number; readonly constI32: number | undefined } | undefined;
      if (exportedGuardGlobal.kind === 3 && exportedGuardGlobal.index >= importedGlobals && globalsSlice !== undefined) {
        const targetIndex = exportedGuardGlobal.index - importedGlobals;
        const gr = new Reader(globalsSlice);
        const count = gr.u32();
        if (targetIndex < count) {
          for (let i = 0; i <= targetIndex; i++) {
            const valtype = gr.byte();
            const mutability = gr.byte();
            const constI32 = gr.constExpr();
            if (i === targetIndex) g = { valtype, mutability, constI32 };
          }
        }
      }
      if (
        g === undefined ||
        g.valtype !== 0x7f ||
        g.mutability !== 0 ||
        g.constI32 === undefined ||
        g.constI32 < 1024 ||
        (g.constI32 & 63) !== 0 ||
        g.constI32 + GUARD_CELLS_BYTES > imported.initial * 65_536
      ) {
        throw new Error(`the threaded engine module has an invalid ${GUARD_CELLS_EXPORT} export`);
      }
      guardCellsBase = g.constI32;
    }
    return {
      kind: 'threaded-reactor',
      memory: imported,
      ...(guardCellsBase === undefined ? {} : { guardCellsBase }),
    };
  }
  if (own === undefined || own.shared || imported !== undefined || exports.has('wasi_thread_start')) {
    throw new Error('the serial engine module must define one memory that is not shared');
  }
  return { kind: 'serial-reactor', memory: own };
}
