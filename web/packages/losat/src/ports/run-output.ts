// Run output channel (plan §3.1): the engine sends the outputs of one run to the Data worker, in
// messages that the sink of `DataGateway.openRun` takes (RunOutputSink). The engine side writes with
// RunOutputWriter (src/infra/run-output/writer.ts), the Data worker reads with RunOutputReceiver;
// web/app/tests/contract/run-output.contract.ts is the contract. The messages pass through the main
// thread, which posts each one on to the Data worker with its bytes moved, not copied: the outputs
// went around it on a MessagePort that the Data worker made and the main thread moved on to the
// Engine worker, and WebKit could hang the page on a moved port (signals.ts in infra/engine-worker).
import { ARCHIVE_STREAM, type StoredOutput } from '../domain/output-format.js';
import type { OutputPlace } from '../domain/run-files.js';
import type { HspRecord, SubjectScores } from './engine.js';

export const HITS_STREAM = 1;
export const DIAGNOSTICS_STREAM = 3;
export const SUBJECT_SCORES_STREAM = 15;

/**
 * The ABI v2 `emit` streams of a run (docs/web/abi_v2.md §5): 0, 6 and 7 are the output
 * formats, 4 the output of the argv's -outfmt (another format, or 6 or 7 with fields; only such a
 * run writes it), 13 the run's archive (`ARCHIVE_STREAM`, of a run whose -outfmt is not 11),
 * 1 the HSP records (JSON Lines), 15 the values of NCBI's description table of each subject of
 * those records (JSON Lines, since version 21) and 3 the diagnostics (UTF-8).
 */
export type OutputStream = StoredOutput | typeof HITS_STREAM | typeof SUBJECT_SCORES_STREAM | typeof DIAGNOSTICS_STREAM;
export const OUTPUT_STREAMS: readonly OutputStream[] = Object.freeze([0, 6, 7, 4, ARCHIVE_STREAM, HITS_STREAM, SUBJECT_SCORES_STREAM, DIAGNOSTICS_STREAM]);

/**
 * The messages of one run, in order: any number of chunks and discards, then one `end` that
 * states how many chunks, bytes and discards were sent. A `discard` says that an output failed and where its
 * error is (the engine's signal of stream 9, docs/web/abi_v2.md §5: it failed alone, or its search
 * failed in a run of two searches) and drops what arrived of it, which then stays empty; the totals
 * of `end` count every chunk sent, discarded or not. A run can be committed only after its `end`
 * arrived and the totals agree; a run that fails or is cancelled sends no `end` and is discarded.
 *
 * A run that the engine failed after it began to write ends with `fail` in place of `end`, with the
 * same totals, before the engine rejects the run (`runOutputFailedOf`, ports/engine.ts): what it
 * wrote to stream 3 before its error (its warnings, which the host keeps with a failed run,
 * docs/web/abi_v2.md §5) is read from what arrived, once all of it arrived. The run keeps the
 * outputs that the engine did not discard, the bytes that the CLI leaves in the output of the argv
 * (line WQA's sweep, D15, 2026-11-20); before, it was discarded with them (D3 review, 2026-11-19).
 * A run that is cancelled or stopped sends neither.
 */
export type RunOutputMessage =
  | { readonly type: 'chunk'; readonly stream: OutputStream; readonly bytes: Uint8Array }
  | { readonly type: 'discard'; readonly stream: StoredOutput; readonly error: OutputPlace }
  | { readonly type: 'end'; readonly chunks: number; readonly bytes: number; readonly discards: number }
  | { readonly type: 'fail'; readonly chunks: number; readonly bytes: number; readonly discards: number };

/**
 * Whether `stream` is an output that the host stores as a file of the run (one of its outputs or its archive; not the
 * HSP records, the subjects' values or the diagnostics): what a `discard` may name.
 */
export function isStoredOutput(stream: unknown): stream is StoredOutput {
  return OUTPUT_STREAMS.includes(stream as OutputStream) && stream !== HITS_STREAM && stream !== SUBJECT_SCORES_STREAM && stream !== DIAGNOSTICS_STREAM;
}

/** Reads the HSP records of a run from the whole text of stream 1 (docs/web/abi_v2.md §8). */
export function parseHitLines(text: string): readonly HspRecord[] {
  return parseLines<HspRecord>(text);
}

/** Reads the values of NCBI's description table of a run's subjects from the whole text of stream 15 (docs/web/abi_v2.md §8). */
export function parseSubjectScores(text: string): readonly SubjectScores[] {
  return parseLines<SubjectScores>(text);
}

/** The objects of JSON Lines, in order; blank lines hold none. */
function parseLines<T>(text: string): readonly T[] {
  const objects: T[] = [];
  for (const line of text.split('\n')) {
    if (line.trim() !== '') objects.push(JSON.parse(line) as T);
  }
  return Object.freeze(objects);
}

/**
 * Where the messages of one run go, in order: `transfer` holds the buffers that move with a message (a chunk's bytes), which
 * the sender does not use again.
 */
export interface RunOutputSink {
  postMessage(message: RunOutputMessage, transfer: Transferable[]): void;
}
