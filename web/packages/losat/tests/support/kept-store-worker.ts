// A worker thread for tests/kept-store.test.ts: a thread of a run that reads a file's bytes through the run's kept store
// (src/infra/reactor/kept-store.ts) on the buffer that the threads share, as a thread worker's directory does. Its read of
// the "Blob" makes the file's bytes from their position, and can hold until the test lets it go (`hold`: the thread then
// stays inside its read, on pages being filled) and fail (`fail`). It reports whether each read's bytes are right, its own
// reads of the file, the timeout of each wait of the store (`waits`: every wait waits in slices), how each ended (`ended`)
// and how many of its arrays it gave back (`given`), or, for a `race`, how many of its reads here and there gave a wrong
// byte. Run by Node itself (type stripping), so it uses no syntax that needs a transform.
import { parentPort, workerData } from 'node:worker_threads';
import { KeptStore } from '../../src/infra/reactor/kept-store.ts';

interface Ask {
  readonly file: number;
  readonly size: number;
  readonly start: number;
  readonly end: number;
  readonly hold?: boolean;
  readonly fail?: boolean;
}
/** `count` reads of files of these sizes: seven of ten the next block of the first file, in turn with the other threads, the others anywhere. */
interface Race {
  readonly race: { readonly sizes: readonly number[]; readonly count: number; readonly seed: number };
}

const { buffer, gate } = workerData as { buffer: SharedArrayBuffer; gate: SharedArrayBuffer };
let given = 0;
const store = new KeptStore(buffer, (data) => {
  // As input-source.ts `giveBack`, which Node cannot run by stripping types: an array used after this throws.
  given++;
  (data.buffer as ArrayBuffer).transfer(0);
  return undefined;
});
// gate[0]: set to 1 once a held read has begun; gate[1]: set to 1 by the test to let it go.
const words = new Int32Array(gate);
// The files' bytes repeat after 251, so that every page differs from its neighbours.
const PATTERN = Uint8Array.from({ length: 9 * 1024 * 1024 }, (_, k) => k % 251);
const bytesOf = (file: number, start: number, end: number) => PATTERN.subarray((start + 31 * file) % 251, ((start + 31 * file) % 251) + end - start);
// The waits of the store, by their timeout (undefined: none).
const wait = Atomics.wait.bind(Atomics);
let waits: Array<number | undefined> = [];
let ended: string[] = [];
Atomics.wait = ((array: Int32Array, index: number, value: number, timeout?: number) => {
  waits.push(timeout);
  const end = wait(array, index, value, timeout);
  ended.push(end);
  return end;
}) as typeof Atomics.wait;

function race({ sizes, count, seed }: Race['race']): number {
  const BLOCK = 100_000;
  let state = seed;
  const below = (n: number) => (state = (state * 48271) % 2147483647) % n;
  let wrong = 0;
  for (let k = 0; k < count; k++) {
    const inTurn = below(10) < 7;
    const file = inTurn ? 0 : below(sizes.length);
    const size = sizes[file]!;
    const start = inTurn ? (Atomics.add(words, 0, 1) * BLOCK) % size : below(size);
    const end = Math.min(size, start + (inTurn ? BLOCK : 1 + below(below(4) === 0 ? 300_000 : 3000)));
    let next = 0;
    store.read(file, size, start, end, (from, to) => bytesOf(file, from, to).slice(), (part, at) => {
      if (at !== next || Buffer.compare(part, bytesOf(file, start + at, start + at + part.length)) !== 0) wrong++;
      next = at + part.length;
    });
    if (next !== end - start) wrong++;
  }
  return wrong;
}

parentPort!.on('message', (ask: Ask | Race) => {
  if ('race' in ask) return parentPort!.postMessage({ wrong: race(ask.race) });
  const reads: Array<[number, number]> = [];
  waits = [];
  ended = [];
  given = 0;
  try {
    // The bytes as the store puts them, in the file's order (`next`: where the next part must begin).
    const bytes = new Uint8Array(ask.end - ask.start);
    let next = 0;
    store.read(ask.file, ask.size, ask.start, ask.end, (start, end) => {
      reads.push([start, end]);
      if (ask.hold === true) {
        Atomics.store(words, 0, 1);
        Atomics.notify(words, 0);
        wait(words, 1, 0);
      }
      if (ask.fail === true) throw new Error('the file changed');
      return bytesOf(ask.file, start, end).slice();
    }, (part, at) => {
      if (at !== next) throw new Error(`a part at ${at}, not ${next}`);
      bytes.set(part, at);
      next = at + part.length;
    });
    const right = next === bytes.length && Buffer.compare(bytes, bytesOf(ask.file, ask.start, ask.end)) === 0;
    parentPort!.postMessage({ reads, right, waits, ended, given });
  } catch (error) {
    parentPort!.postMessage({ reads, error: String(error), waits, ended, given });
  }
});
