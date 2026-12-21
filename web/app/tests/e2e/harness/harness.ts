// Contract harness page for the E2E tests. Playwright builds it in memory and serves it
// under /__harness/; it is never part of the application build. It runs the contract
// suites in real browser workers:
// - the BlockStore contract against OPFS and memory in a dedicated worker;
// - the run output contract with the writer in a separate worker (the Engine worker's
//   place) and the real Data worker of the application as the receiver;
// and, with the engine (engine.ts, S09), searches through the application, the contract
// suites against the real reactor and Engine worker, and the runtime checks.
// First, so that each worker that the page starts is traced (workers.ts).
import './workers';
import type { OutputStream, RunOutputSink } from 'losat/ports';
import { startDataWorker } from '../../../src/infra/data-worker/gateway';
import * as engine from './engine';
import type { StorageBackend } from '../../../src/ports/data';
import { resultLine, runCases, type CaseResult } from '../../contract/contract';
import { RUN_OUTPUT_CASES, type RemoteWriter } from '../../contract/run-output.contract';
import { pageUnavailable, type BlockStorePageMessage, type BlockStoreWorkerMessage, type EngineDoubleCommand, type EngineDoubleReply } from './protocol';

export interface Harness {
  blockStore(backend: 'opfs' | 'memory'): Promise<CaseResult[]>;
  runOutput(): Promise<{ readonly backend: StorageBackend; readonly results: CaseResult[] }>;
  readonly engine: typeof engine;
}

declare global {
  interface Window {
    losatHarness?: Harness;
    /**
     * Exposed by Playwright where it can set the origin's storage quota (Chromium): sets it in bytes, or resets it
     * (null). Without it, the cases that need the quota do not run (`pageUnavailable`).
     */
    setStorageQuota?: (bytes: number | null) => Promise<void>;
  }
}

/**
 * Makes the origin's storage refuse more data. The quota is set to zero rather than to
 * the current usage, because `navigator.storage.estimate()` can lag behind the usage that
 * Chromium checks, which would leave room for more data.
 */
async function exhaust(): Promise<void> {
  await window.setStorageQuota!(0);
}

function logResult(label: string, result: CaseResult): void {
  console.log(resultLine(label, result));
}

/** A quota of about `bytes` more than the origin uses now (its estimate may lag: RunOutputEnv `limit`). */
async function limit(bytes: number): Promise<void> {
  const { usage = 0 } = await navigator.storage.estimate();
  await window.setStorageQuota!(usage + bytes);
}

async function restore(): Promise<void> {
  await window.setStorageQuota!(null);
}

function blockStore(backend: 'opfs' | 'memory'): Promise<CaseResult[]> {
  const worker = new Worker(new URL('./block-store-worker.ts', import.meta.url), { type: 'module' });
  const post = (message: BlockStorePageMessage) => worker.postMessage(message);
  return new Promise((resolve, reject) => {
    worker.onerror = (event) => reject(new Error(`the block store worker failed: ${event.message}`));
    worker.onmessage = (event: MessageEvent<BlockStoreWorkerMessage>) => {
      const message = event.data;
      if (message.type === 'results') {
        worker.terminate();
        resolve(message.results);
        return;
      }
      if (message.type === 'progress') {
        logResult(backend, message.result);
        return;
      }
      const change = message.type === 'quota' ? window.setStorageQuota!(message.bytes) : message.type === 'exhaust' ? exhaust() : restore();
      void change.then(() => post({ type: 'done', id: message.id }));
    };
    post({ type: 'start', backend, unavailable: pageUnavailable() });
  });
}

/** The page side of the engine double worker. */
class EngineDouble {
  private readonly worker = new Worker(new URL('./engine-double-worker.ts', import.meta.url), { type: 'module' });
  private readonly pending = new Map<number, { resolve(value: number | undefined): void; reject(error: Error): void }>();
  private readonly outputs = new Map<number, RunOutputSink>();
  private nextId = 0;

  constructor() {
    this.worker.onmessage = (event: MessageEvent<EngineDoubleReply>) => {
      const reply = event.data;
      if ('type' in reply) {
        const transfer = reply.message.type === 'chunk' ? [reply.message.bytes.buffer] : [];
        this.outputs.get(reply.writer)?.postMessage(reply.message, transfer);
        return;
      }
      const call = this.pending.get(reply.id);
      this.pending.delete(reply.id);
      if (reply.ok) {
        call?.resolve(reply.value);
      } else {
        const error = new Error(reply.message);
        error.name = reply.name;
        call?.reject(error);
      }
    };
  }

  async writer(output: RunOutputSink): Promise<RemoteWriter> {
    const writer = (await this.call({ type: 'open' }))!;
    this.outputs.set(writer, output);
    return {
      write: async (stream: OutputStream, bytes: Uint8Array) => {
        await this.call({ type: 'write', writer, stream, bytes });
      },
      end: async () => {
        await this.call({ type: 'end', writer });
      },
      post: async (message: unknown) => {
        await this.call({ type: 'post', writer, message });
      },
    };
  }

  terminate(): void {
    this.worker.terminate();
  }

  private call(command: DistributiveOmit<EngineDoubleCommand, 'id'>, transfer: Transferable[] = []) {
    const id = ++this.nextId;
    return new Promise<number | undefined>((resolve, reject) => {
      this.pending.set(id, { resolve, reject });
      this.worker.postMessage({ ...command, id }, transfer);
    });
  }
}

type DistributiveOmit<T, K extends PropertyKey> = T extends unknown ? Omit<T, K> : never;

async function runOutput(): Promise<{ backend: StorageBackend; results: CaseResult[] }> {
  // One Data worker serves every case; the cases use distinct run ids.
  const data = startDataWorker();
  const engine = new EngineDouble();
  try {
    const backend = (await data.storageInfo()).backend;
    const results = await runCases(
      RUN_OUTPUT_CASES,
      () => ({
        data,
        writer: (output: RunOutputSink) => engine.writer(output),
        usage: async () => (await data.storageInfo()).sessionBytes,
        exhaust,
        limit,
        restore,
      }),
      { onResult: (result) => logResult('run output', result), unavailable: pageUnavailable() },
    );
    return { backend, results };
  } finally {
    engine.terminate();
  }
}

window.losatHarness = { blockStore, runOutput, engine };
