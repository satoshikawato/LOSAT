// The synchronous read of a Blob that a browser's dedicated workers have and Node lacks (`FileReaderSync`), for the unit tests
// (vite.config.ts, `setupFiles`): a thread reads the Blob while this one waits.
import { Worker } from 'node:worker_threads';

/** What a read of a part gives instead of its bytes (`failRead`), and what the synchronous read throws for it. */
const failures = new WeakMap<Blob, unknown>();

/**
 * Makes the reads of `part` fail, as a browser's reads of a file that was changed or removed: the page's with `error`, unless it
 * is undefined, and the synchronous one with `sync`, by default another object with other words.
 */
export function failRead(part: Blob, error: unknown, sync: unknown = new DOMException('the synchronous read failed', 'NotReadableError')): Blob {
  if (error !== undefined) part.arrayBuffer = () => Promise.reject(error);
  failures.set(part, sync);
  return part;
}

/** Copies the bytes of a Blob to shared memory, and says so: 1, or 2 when they could not be read. */
const THREAD = `
require('node:worker_threads').parentPort.on('message', async ({ blob, bytes, done }) => {
  let state = 1;
  try { bytes.set(new Uint8Array(await blob.arrayBuffer())); } catch { state = 2; }
  Atomics.store(done, 0, state);
  Atomics.notify(done, 0);
});`;

let thread: Worker | undefined;

function start(): Worker {
  const worker = new Worker(THREAD, { eval: true });
  worker.unref();
  return worker;
}

export class BlobReaderSync {
  readAsArrayBuffer(blob: Blob): ArrayBuffer {
    if (failures.has(blob)) throw failures.get(blob);
    const bytes = new Uint8Array(new SharedArrayBuffer(blob.size));
    const done = new Int32Array(new SharedArrayBuffer(4));
    (thread ??= start()).postMessage({ blob, bytes, done });
    Atomics.wait(done, 0, 0, 30_000);
    if (Atomics.load(done, 0) !== 1) throw new Error('a Blob was not read within 30 s, or its read failed');
    return new Uint8Array(bytes).buffer;
  }
}
