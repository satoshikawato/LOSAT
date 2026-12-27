// The frames of stream 16 (ABI v2 §5, version 23) that an engine of a test sends for records: each is its field (input * 16
// + column, u32 LE), then the field's values. Only tests write these; the adapter is the engine's one writer.
import { recordColumns, recordKeyList, type IndexedRecord, type RecordKey } from '../../src/domain/dataset.ts';
import { RECORD_COLUMNS_STREAM, RESPONSE_STREAM } from '../../src/infra/reactor/abi.ts';

/** One frame of `field` with the bytes `values`. */
export function frame(field: number, values: Uint8Array): Uint8Array {
  const bytes = new Uint8Array(4 + values.length);
  new DataView(bytes.buffer).setUint32(0, field, true);
  bytes.set(values, 4);
  return bytes;
}

/** A frame of IDs, each followed by LF. */
export function idsFrame(field: number, ids: readonly string[]): Uint8Array {
  return frame(field, new TextEncoder().encode(ids.map((id) => `${id}\n`).join('')));
}

/** A frame of float64 LE values. */
export function numbersFrame(field: number, values: ArrayLike<number>): Uint8Array {
  const bytes = new Uint8Array(8 * values.length);
  const view = new DataView(bytes.buffer);
  for (let i = 0; i < values.length; i++) view.setFloat64(8 * i, values[i]!, true);
  return frame(field, bytes);
}

/**
 * The frames of the records of `register`, or of an input of `register_inputs` (`input` 1: its subject), with their shown IDs
 * where given. A column without values has no frame.
 */
export function keyFrames(records: readonly RecordKey[], input = 0, shown?: readonly string[]): Uint8Array[] {
  const frames: Uint8Array[] = [];
  if (records.length > 0) {
    frames.push(idsFrame(16 * input, records.map((record) => record.id)), numbersFrame(16 * input + 1, records.map((record) => record.length)));
  }
  if (shown !== undefined && shown.length > 0) frames.push(idsFrame(16 * input + 8, shown));
  return frames;
}

/** The frames of the records of a scan. A column without values has no frame. */
export function scanFrames(records: readonly IndexedRecord[]): Uint8Array[] {
  const columns = recordColumns(records);
  if (columns.count === 0) return [];
  const frames = [
    idsFrame(0, recordKeyList(columns).map((record) => record.id)),
    numbersFrame(1, columns.lengths),
    numbersFrame(2, columns.headerOffsets),
    numbersFrame(3, columns.sequenceOffsets),
    numbersFrame(4, columns.endOffsets),
    numbersFrame(5, columns.countEnds),
  ];
  if (columns.countLetters.length > 0) frames.push(frame(6, columns.countLetters), numbersFrame(7, columns.countValues));
  return frames;
}

/** What an engine sends: `[stream, bytes]` pairs, in order. */
export type Sent = ReadonlyArray<readonly [number, Uint8Array]>;

/** The answer of a call: its frames of records, then its JSON. */
export function answer(json: string, frames: readonly Uint8Array[] = []): Sent {
  return [...frames.map((bytes) => [RECORD_COLUMNS_STREAM, bytes] as const), [RESPONSE_STREAM, new TextEncoder().encode(json)] as const];
}

/** Sends each part through `emit`, from the memory at `at`. */
export function send(memory: WebAssembly.Memory, at: number, emit: (stream: number, ptr: number, len: number) => void, sent: Sent): void {
  for (const [stream, bytes] of sent) {
    new Uint8Array(memory.buffer, at, bytes.length).set(bytes);
    emit(stream, at, bytes.length);
  }
}
