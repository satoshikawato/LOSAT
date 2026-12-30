// A worker thread for tests/read-ahead.test.ts: the engine's side of a check, whose reads wait for the windows that the test's
// thread reads. It makes the reads it is told, compares each with the bytes of the input, and reports. Run by Node with
// transpile-ts.mjs.
import { parentPort, workerData } from 'node:worker_threads';
import { BlobRanges, type RangeColumns } from '../../src/infra/reactor/input-source.ts';
import { SharedSource } from '../../src/infra/reactor/read-ahead.ts';

export interface EngineReads {
  /** The ranges of the input, without their Blobs: this side reads none. */
  readonly ranges: RangeColumns;
  readonly windowBytes: number;
  readonly shared: SharedArrayBuffer;
  /** The bytes of the input. */
  readonly bytes: Uint8Array;
  /** Where each read begins and how long it is. */
  readonly reads: readonly (readonly [number, number])[];
}

export interface EngineReport {
  /** The reads that gave the input's bytes. */
  readonly right: number;
  /** The first read that gave others. */
  readonly wrong?: readonly [number, number];
  /** The error of the read that failed. */
  readonly error?: string;
  readonly unread: number;
  readonly failed: boolean;
}

const { ranges, windowBytes, shared, bytes, reads } = workerData as EngineReads;
const source = new SharedSource(new BlobRanges(ranges, windowBytes), shared, (slot, window) => parentPort!.postMessage({ slot, window }));
let right = 0;
let wrong: readonly [number, number] | undefined;
let error: string | undefined;
try {
  for (const [offset, length] of reads) {
    const into = new Uint8Array(length);
    source.read(offset, into);
    if (Buffer.compare(into, bytes.subarray(offset, offset + length)) !== 0) {
      wrong = [offset, length];
      break;
    }
    right++;
  }
} catch (thrown) {
  error = (thrown as Error).message;
}
const report: EngineReport = { right, unread: source.unread, failed: source.failed, ...(wrong && { wrong }), ...(error !== undefined && { error }) };
parentPort!.postMessage(report);
