// The unit tests' FileReaderSync (vite.config.ts `setupFiles`). The Data worker gives the engine the pieces of an input that
// it checks as FileReaderSync reads them from the input's file (data-service.ts checkInput, losat's `fileReaderSync`), and
// Node has none: this one reads the Blob on a thread of its own and waits for it (Atomics.wait), so that a test reads a
// source as the Data worker does, synchronously, and meets the read's error with its name and message. A test that needs a
// read to fail gives DataService a `readBlob` of its own: the thread reads a copy of the Blob, which keeps none of the test's
// changes to its methods. Installed only where there is none.
import { Worker } from 'node:worker_threads';

// The thread reads the Blob that it is sent into the shared memory sent with it, from byte 8 on, or there the read's error as
// JSON; then it says which (int32 0: 1 bytes, 2 error) and how many bytes (int32 1), and wakes the caller.
const READER = `
const { parentPort } = require('node:worker_threads');
parentPort.on('message', async ({ blob, shared }) => {
  const head = new Int32Array(shared, 0, 2);
  const room = new Uint8Array(shared, 8);
  try {
    const bytes = new Uint8Array(await blob.arrayBuffer());
    room.set(bytes);
    head[1] = bytes.length;
    Atomics.store(head, 0, 1);
  } catch (error) {
    const text = new TextEncoder().encode(JSON.stringify({ name: String(error?.name ?? 'Error'), message: String(error?.message ?? error) }));
    const kept = text.subarray(0, room.length);
    room.set(kept);
    head[1] = kept.length;
    Atomics.store(head, 0, 2);
  }
  Atomics.notify(head, 0);
});`;

/** The room for the text of a read's error. */
const ERROR_ROOM = 64 * 1024;

let reader: Worker | undefined;

function started(): Worker {
  if (reader === undefined) {
    reader = new Worker(READER, { eval: true });
    reader.unref();
  }
  return reader;
}

/** The error of a read, as the class that its name says where Node has it, else a DOMException of that name. */
function readError({ name, message }: { readonly name: string; readonly message: string }): Error {
  if (name === 'RangeError') return new RangeError(message);
  if (name === 'TypeError') return new TypeError(message);
  if (name === 'Error') return new Error(message);
  return new DOMException(message, name);
}

class NodeFileReaderSync {
  readAsArrayBuffer(blob: Blob): ArrayBuffer {
    const shared = new SharedArrayBuffer(8 + Math.max(blob.size, ERROR_ROOM));
    const head = new Int32Array(shared, 0, 2);
    started().postMessage({ blob, shared });
    Atomics.wait(head, 0, 0);
    const given = new Uint8Array(shared, 8, head[1]);
    if (Atomics.load(head, 0) === 2) throw readError(JSON.parse(new TextDecoder().decode(given)) as { name: string; message: string });
    return given.slice().buffer;
  }
}

const scope = globalThis as { FileReaderSync?: unknown };
scope.FileReaderSync ??= NodeFileReaderSync;
