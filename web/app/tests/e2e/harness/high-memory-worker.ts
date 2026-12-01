// The threaded reactor with its heap above 2 GiB (plan TD-7; docs/web/abi_v2.md §3, §6), in
// a worker of its own, as the Engine worker is. It runs each search twice with the
// application's modules (createSharedMemory, ThreadHost and its thread workers, the WASI
// imports, ReactorAbi): once on the shared memory as the Engine worker creates it, and
// once on a memory that starts above 2 GiB and whose free memory below that is used up,
// so that the search's allocations, its thread stacks and every pointer that crosses the
// ABI and WASI are high. The page compares the two.
import { ENGINE_ASSETS } from 'virtual:losat-engine';
import { loadReactor, sha256Hex, type MemoryLimits } from 'losat';
import { InstanceUse } from '../../../../packages/losat/src/infra/engine-worker/instance-use';
import { ThreadHost } from '../../../../packages/losat/src/infra/engine-worker/thread-host';
import { ReactorAbi, ROLE_QUERY, ROLE_SUBJECT, type AbiExports } from '../../../../packages/losat/src/infra/reactor/abi';
import { createSharedMemory } from '../../../../packages/losat/src/infra/reactor/shared-memory';
import { createWasi } from '../../../../packages/losat/src/infra/reactor/wasi';
import type { HighMemoryCase, HighMemoryEvent, HighMemoryMode, HighMemoryRequest, HighMemoryResult } from './protocol';

const PAGE = 65_536;
const TWO_GIB = 2 ** 31;
/** The initial size of the high memory: 2 GiB and 64 MiB. */
const HIGH_INITIAL_PAGES = TWO_GIB / PAGE + 1024;

const scope = self as unknown as {
  postMessage(message: HighMemoryEvent, transfer?: Transferable[]): void;
  onmessage: ((event: MessageEvent<HighMemoryRequest>) => void) | null;
};

/** Uses up the free memory below 2 GiB; returns the first pointer above it. */
function fillLow(exports: AbiExports): number {
  let high = 0;
  for (const size of [PAGE, 4096, 256, 16]) {
    for (let i = 0; i < 100_000; i++) {
      const ptr = exports.losat_web2_alloc(size) >>> 0;
      if (ptr === 0) throw new Error(`the engine could not allocate ${size} bytes`);
      if (ptr >= TWO_GIB) {
        exports.losat_web2_dealloc(ptr, size);
        high = ptr;
        break;
      }
    }
  }
  return high;
}

async function runMode(
  mode: 'normal' | 'high',
  module: WebAssembly.Module,
  limits: MemoryLimits,
  request: HighMemoryRequest,
): Promise<HighMemoryMode> {
  const step = (id: string, search = false) => scope.postMessage({ type: 'step', id, search });
  step(`${mode}: the threaded reactor to start on its shared memory, with ${request.threads - 1} thread workers`);
  const { memory, maximumPages } = createSharedMemory(limits);
  const host = new ThreadHost({
    module,
    memory,
    maximumPages,
    // As the Engine worker links its thread workers and the keeper to the page (engine-worker.ts).
    main: {
      link: () => {
        const channel = new MessageChannel();
        scope.postMessage({ type: 'link', port: channel.port2 }, [channel.port2]);
        return channel.port1;
      },
      fault: (fault) => scope.postMessage({ type: 'fault', message: fault.message }),
    },
    use: InstanceUse.create(),
  });
  try {
    // As instantiateThreadedMain, keeping the exports for fillLow.
    const wasi = createWasi();
    const bound: { abi?: ReactorAbi } = {};
    const instance = await WebAssembly.instantiate(module, {
      losat_host: { emit: (stream: number, ptr: number, len: number) => bound.abi!.emit(stream, ptr, len) },
      env: { memory },
      wasi: { 'thread-spawn': host.spawn },
      wasi_snapshot_preview1: wasi.imports,
    });
    const exports = instance.exports as unknown as AbiExports;
    const abi = new ReactorAbi(exports, () => wasi.output());
    bound.abi = abi;
    wasi.initialize(instance);
    await host.prepare(request.threads - 1);
    const initialBytes = abi.memoryBytes();
    const firstHighPointer = initialBytes > TWO_GIB ? fillLow(exports) : 0;
    const outputs: HighMemoryCase[] = [];
    for (const [index, search] of request.cases.entries()) {
      step(`${mode} ${search.program} (case ${index + 1} of ${request.cases.length})`, true);
      // As runtime.run: every thread worker ready before a run, also those whose thread of the
      // previous run is still returning (the ThreadHost has one set; a spawn does not wait for those).
      await host.prepare(request.threads - 1);
      const query = abi.register(search.program, ROLE_QUERY, true, false, search.query);
      const subject = abi.register(search.program, ROLE_SUBJECT, true, false, search.subject);
      const streams = new Map<number, Uint8Array[]>();
      abi.run([...search.argv, '-num_threads', String(request.threads)], query.handle, subject.handle, (stream, bytes) =>
        streams.set(stream, [...(streams.get(stream) ?? []), bytes.slice()]),
      );
      abi.release(query.handle);
      abi.release(subject.handle);
      const sha256: Record<number, string> = {};
      const bytes: Record<number, number> = {};
      for (const [stream, chunks] of streams) {
        const joined = new Uint8Array(chunks.reduce((total, chunk) => total + chunk.length, 0));
        let offset = 0;
        for (const chunk of chunks) {
          joined.set(chunk, offset);
          offset += chunk.length;
        }
        sha256[stream] = await sha256Hex(joined);
        bytes[stream] = joined.length;
      }
      outputs.push({ program: search.program, sha256, bytes });
    }
    return { maximumPages, initialBytes, firstHighPointer, linearBytes: abi.memoryBytes(), outputs };
  } finally {
    host.terminate();
  }
}

async function run(request: HighMemoryRequest): Promise<HighMemoryResult> {
  if (ENGINE_ASSETS === null) throw new Error('the harness was built without the engine (LOSAT_WEB_REACTORS)');
  scope.postMessage({ type: 'step', id: 'the threaded reactor to load', search: false });
  const { module, artifact } = await loadReactor(ENGINE_ASSETS.threads);
  const declaredPages = artifact.memory.maximum!;
  const normal = await runMode('normal', module, artifact.memory, request);
  const high = await runMode('high', module, { ...artifact.memory, initial: HIGH_INITIAL_PAGES }, request);
  return { declaredPages, normal, high };
}

scope.onmessage = (event) => {
  void run(event.data).then(
    (result) => scope.postMessage({ type: 'result', result }),
    (error: unknown) => scope.postMessage({ type: 'error', message: error instanceof Error ? error.message : String(error) }),
  );
};
