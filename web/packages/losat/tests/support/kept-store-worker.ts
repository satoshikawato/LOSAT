// A worker thread for tests/kept-store.test.ts: a thread of a run that reads a file's bytes through the run's kept store
// (src/infra/reactor/kept-store.ts) on the buffer that the threads share, as a thread worker's directory does. Its read of
// the "Blob" makes the file's bytes from their position, and can hold until the test lets it go (`hold`: the thread then
// stays inside its read, on a piece being filled) and fail (`fail`); its first put of a read's bytes can hold too
// (`holdPut`: the thread then stays inside its copy, from the blocks of the pieces that it pinned for kept bytes). It
// reports each read's bytes, its own reads of the file, and the timeout of each wait of the store (`waits`: every wait
// waits in slices). Run by Node itself (type stripping), so it uses no syntax that needs a transform.
import { parentPort, workerData } from 'node:worker_threads';
import { KeptStore } from '../../src/infra/reactor/kept-store.ts';

interface Ask {
  readonly file: number;
  readonly size: number;
  readonly start: number;
  readonly end: number;
  readonly hold?: boolean;
  readonly fail?: boolean;
  readonly holdPut?: boolean;
}

const { buffer, gate } = workerData as { buffer: SharedArrayBuffer; gate: SharedArrayBuffer };
const store = new KeptStore(buffer);
// gate[0]: set to 1 once a held read or put has begun; gate[1]: set to 1 by the test to let it go.
const words = new Int32Array(gate);
const byteAt = (file: number, at: number) => (file * 31 + at * 7 + Math.floor(at / 251)) % 256;
// The waits of the store, by their timeout (undefined: none).
const wait = Atomics.wait.bind(Atomics);
let waits: Array<number | undefined> = [];
Atomics.wait = ((array: Int32Array, index: number, value: number, timeout?: number) => {
  waits.push(timeout);
  return wait(array, index, value, timeout);
}) as typeof Atomics.wait;
// Holds the thread until the test lets it go (a wait of its own, not the store's).
const holdHere = () => {
  Atomics.store(words, 0, 1);
  Atomics.notify(words, 0);
  wait(words, 1, 0);
};

parentPort!.on('message', (ask: Ask) => {
  const reads: Array<[number, number]> = [];
  waits = [];
  try {
    // The bytes as the store puts them, in the file's order (`next`: where the next part must begin).
    const bytes = new Uint8Array(ask.end - ask.start);
    let next = 0;
    store.read(ask.file, ask.size, ask.start, ask.end, (start, end) => {
      reads.push([start, end]);
      if (ask.hold === true) holdHere();
      if (ask.fail === true) throw new Error('the file changed');
      return Uint8Array.from({ length: end - start }, (_, k) => byteAt(ask.file, start + k));
    }, (part, at) => {
      if (at !== next) throw new Error(`a part at ${at}, not ${next}`);
      if (ask.holdPut === true && at === 0) holdHere();
      bytes.set(part, at);
      next = at + part.length;
    });
    const right = next === bytes.length && bytes.every((byte, k) => byte === byteAt(ask.file, ask.start + k));
    parentPort!.postMessage({ reads, right, waits });
  } catch (error) {
    parentPort!.postMessage({ reads, error: String(error), waits });
  }
});
