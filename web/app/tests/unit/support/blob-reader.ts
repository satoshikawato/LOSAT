// The synchronous read of a Blob that a browser's dedicated workers have and Node lacks (`FileReaderSync`), for the unit tests
// (vite.config.ts, `setupFiles`): a thread reads the Blob while this one waits.
import { MessageChannel, receiveMessageOnPort, Worker, type MessagePort } from 'node:worker_threads';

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

const THREAD = `
const { parentPort, workerData: { port, done } } = require('node:worker_threads');
parentPort.on('message', async (blob) => {
  let answer;
  try { answer = { bytes: await blob.arrayBuffer() }; } catch (error) { answer = { error }; }
  port.postMessage(answer, answer.bytes ? [answer.bytes] : []);
  Atomics.store(done, 0, 1);
  Atomics.notify(done, 0);
});`;

let thread: { readonly worker: Worker; readonly port: MessagePort; readonly done: Int32Array<SharedArrayBuffer> } | undefined;

function start(): NonNullable<typeof thread> {
  const { port1, port2 } = new MessageChannel();
  const done = new Int32Array(new SharedArrayBuffer(4));
  const worker = new Worker(THREAD, { eval: true, workerData: { port: port2, done }, transferList: [port2] });
  worker.unref();
  port1.unref();
  return { worker, port: port1, done };
}

export class BlobReaderSync {
  readAsArrayBuffer(blob: Blob): ArrayBuffer {
    if (failures.has(blob)) throw failures.get(blob);
    const { worker, port, done } = (thread ??= start());
    Atomics.store(done, 0, 0);
    worker.postMessage(blob);
    if (Atomics.wait(done, 0, 0, 30_000) === 'timed-out') throw new Error('the read of a Blob took more than 30 s');
    const { bytes, error } = receiveMessageOnPort(port)!.message as { bytes?: ArrayBuffer; error?: unknown };
    if (bytes === undefined) throw error;
    return bytes;
  }
}
