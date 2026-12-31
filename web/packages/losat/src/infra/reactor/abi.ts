// The ABI v2 binding (docs/web/abi_v2.md) over one reactor instance: memory for the
// arguments (§6), the error text of a failed call (§4), the `losat_host.emit` stream receiver (§5)
// and `losat_host.input_read`, through which the engine reads an input (§3). The Engine worker (searches),
// the Data worker (describe, validate and the name rule of compressed files on a shared instance, and one instance for each
// index scan and each inflation) and the workers of the checks of inputs (each one instance for one check after another) use it.
//
// Pointers and lengths are unsigned 32-bit values (ABI v2 §6). JavaScript receives a Wasm
// i32 as a signed number, so a pointer of 2 GiB or more arrives negative: every pointer
// and length is converted with `>>> 0` before it is used as an offset into the memory.
import { recordIds, type FastaReader, type FoundSubject, type RecordColumns, type RecordIds, type RecordKeys, type ShownIds } from '../../domain/dataset.js';
import { failureText, isInstanceOf } from '../../domain/failure.js';
import { isPrintedKind } from '../../domain/run-files.js';
import type { ProgramId } from '../../domain/programs.js';
import { parseToolFrame, type ToolFrame } from '../../domain/tool-frames.js';
import { FileReadError, type StartResult, type StrategyInputsResult, type ToolValidation, type ValidationResult } from '../../ports/engine.js';
import type { Compression } from '../../ports/inflate.js';
import type { InputSource } from '../../ports/input-check.js';
import { DIAGNOSTICS_STREAM } from '../../ports/run-output.js';
import type { ReaderStop, ScanResponse } from '../../ports/scan.js';
import { PieceSource } from './input-source.js';

/** The version of ABI v2 that this host speaks (`losat_web2_abi_version`, ABI v2 §10). */
export const ABI_VERSION = 25;
/**
 * Stream 2: the JSON response of describe, validate, strategy, register, register_inputs, scan_end, inflate_begin, start and file_end; the
 * records of register, register_inputs and scan_end go on stream 16.
 */
export const RESPONSE_STREAM = 2;
/** Stream 5: the inflated bytes of inflate_chunk and inflate_end. */
export const INFLATED_STREAM = 5;
/**
 * Stream 8: the files of a run besides its outputs (the file of `-logfile`), a ZIP archive of stored
 * entries that the engine sends after the run, also when the run fails (ABI v2 §5; line RG E1w-3b).
 */
export const RUN_FILES_STREAM = 8;
/**
 * Stream 9: a run's signal that an output stream failed, whose received chunks the host discards,
 * and where its error is (ABI v2 §5, §7; line RG T7-W): every output stream that failed alone, or
 * whose search failed in a run of two searches, since ABI version 4 (line WQA's sweep, D7,
 * 2026-11-19 and 2026-11-20). Each `emit` is one signal; `discardSignal` reads it.
 */
export const DISCARD_STREAM = 9;
/**
 * Stream 10: a run's signal of where its messages go, the messages that the CLI writes to its standard error without
 * -logfile (ABI v2 §5, version 4; line WQA's sweep, D7, 2026-11-20): one signal per run that its start did not end,
 * before its outputs. `messagesSignal` reads it.
 */
export const MESSAGES_STREAM = 10;
/**
 * Stream 11: the text that the command line prints to its standard output in place of a run (its help, the XML of
 * `-xmlhelp`, or a version), for an argv whose start `prints` (ABI v2 §5, version 10; line WQA's D14, 2026-11-20).
 */
export const PRINTED_STREAM = 11;
/**
 * Stream 12: the files that a tool run writes (`losat_web2_tool`, ABI v2 §5, version 13; line NP WW3a, D-WW3-6, 2026-11-22),
 * each as it is written: every `emit` is one frame (domain/tool-frames.ts, `parseToolFrame`).
 */
export const TOOL_FILES_STREAM = 12;
/** Stream 14: the letters of letters_chunk and letters_end, each `emit` a record's number (u32 LE), then letters of it (ABI v2 §5, version 20). */
export const LETTERS_STREAM = 14;
/**
 * Stream 16: the records of scan_end, register and register_inputs as columns (ABI v2 §5, version 23). Each `emit` is one frame:
 * its field (input * 16 + column, u32 LE), then the next values of that field (`RecordFrames`).
 */
export const RECORD_COLUMNS_STREAM = 16;
/**
 * Stream 17: the FASTA of a search strategy file (`losat_web2_strategy`, ABI v2 §5, version 25), each `emit` the role
 * (u32 LE), then the next bytes of that input.
 */
export const STRATEGY_INPUTS_STREAM = 17;
/** The fields of an input's columns on stream 16: input 0 (the input of scan_end or register, the query of register_inputs) and input 1 (the subject of register_inputs). */
const FIELDS_OF_INPUT = 16;
const SUBJECT_FIELDS = FIELDS_OF_INPUT;
const IDS = 0;
const LENGTHS = 1;
const HEADER_OFFSETS = 2;
const SEQUENCE_OFFSETS = 3;
const END_OFFSETS = 4;
const COUNT_ENDS = 5;
const COUNT_LETTERS = 6;
const COUNT_VALUES = 7;
const SHOWN_IDS = 8;
/** The place "nowhere" in the signals of streams 9 and 10 (ABI v2 §5): TBLASTX's `-logfile ""` or `-logfile /dev/null`. */
export const PLACE_NOWHERE = 0xffff_ffff;
/**
 * The place "the error that ended the run" in the signals of stream 9 (ABI v2 §5, version 7; line WQA's sweep, D15,
 * 2026-11-20): an output that a run which failed does not keep, because the CLI's run of the argv does not write it.
 */
export const PLACE_RUN = 0xffff_fffe;

/**
 * A signal of stream 9 (ABI v2 §5): the output stream that failed, and the stream that holds its
 * error (3, the diagnostics; 8, the run's files: the file of -logfile), or `undefined` where the
 * run wrote it nowhere (`PLACE_NOWHERE`); `ended` where it is the error that ended the run (`PLACE_RUN`), which no stream
 * holds.
 */
export interface DiscardSignal {
  readonly stream: number;
  readonly errorStream: number | undefined;
  readonly ended: boolean;
}

/** Reads a signal of stream 9: its 8 bytes, the stream and the place of its error, each an unsigned 32-bit little-endian number. */
export function discardSignal(bytes: Uint8Array): DiscardSignal {
  if (bytes.length !== 8) throw new Error(`a signal of stream ${DISCARD_STREAM} has ${bytes.length} bytes, not 8`);
  const view = new DataView(bytes.buffer, bytes.byteOffset, 8);
  const place = view.getUint32(4, true);
  const ended = place === PLACE_RUN;
  return { stream: view.getUint32(0, true), errorStream: place === PLACE_NOWHERE || ended ? undefined : place, ended };
}

/** The output stream that a signal of stream 9 discards (`discardSignal`). */
export function discardedStream(bytes: Uint8Array): number {
  return discardSignal(bytes).stream;
}

/**
 * Reads the signal of stream 10: its 4 bytes, the place of the run's messages as an unsigned 32-bit little-endian
 * number: the stream that holds them (3, the diagnostics; 8, the run's files: the file of -logfile), or `undefined`
 * where the run writes them nowhere (`PLACE_NOWHERE`).
 */
export function messagesSignal(bytes: Uint8Array): number | undefined {
  if (bytes.length !== 4) throw new Error(`a signal of stream ${MESSAGES_STREAM} has ${bytes.length} bytes, not 4`);
  const place = new DataView(bytes.buffer, bytes.byteOffset, 4).getUint32(0, true);
  return place === PLACE_NOWHERE ? undefined : place;
}
export const ROLE_QUERY = 0;
export const ROLE_SUBJECT = 1;
/** The kind of a named input file (`file_begin`, ABI v2 §4): a WindowMasker unit counts file, BLASTN's `-window_masker_db`. */
export const FILE_WINDOW_MASKER_COUNTS = 1;
/** The kind of a named input file (`file_begin`, ABI v2 §4): a registry file of NCBI's application start, the file of `-conffile`. */
export const FILE_REGISTRY = 2;
/** The kind of a named input file (`file_begin`, ABI v2 §4): a search strategy file, the file of `-import_search_strategy` (line RG item F2-4). */
export const FILE_SEARCH_STRATEGY = 3;
/** Bytes of a named input file given to the engine at a time, through one buffer of engine memory (`loadFile`). */
export const FILE_CHUNK_BYTES = 8 * 1024 * 1024;

type Export = (...args: number[]) => number;

export interface AbiExports {
  readonly memory: WebAssembly.Memory;
  readonly losat_web2_abi_version: Export;
  readonly losat_web2_alloc: Export;
  readonly losat_web2_dealloc: Export;
  readonly losat_web2_last_error_ptr: Export;
  readonly losat_web2_last_error_len: Export;
  readonly losat_web2_describe: Export;
  readonly losat_web2_start: Export;
  readonly losat_web2_validate: Export;
  readonly losat_web2_strategy: Export;
  readonly losat_web2_register: Export;
  readonly losat_web2_register_inputs: Export;
  readonly losat_web2_release: Export;
  readonly losat_web2_scan_begin: Export;
  readonly losat_web2_scan_chunk: Export;
  readonly losat_web2_scan_end: Export;
  readonly losat_web2_letters_begin: Export;
  readonly losat_web2_letters_chunk: Export;
  readonly losat_web2_letters_end: Export;
  readonly losat_web2_inflate_begin: Export;
  readonly losat_web2_inflate_chunk: Export;
  readonly losat_web2_inflate_end: Export;
  readonly losat_web2_run: Export;
  readonly losat_web2_tool: Export;
  readonly losat_web2_file_begin: Export;
  readonly losat_web2_file_chunk: Export;
  readonly losat_web2_file_end: Export;
  readonly losat_web2_file_release: Export;
}

/** Receives the output streams of a run; `bytes` is valid only during the call. */
export type StreamSink = (stream: number, bytes: Uint8Array) => void;

/**
 * Receives the streams of a tool run as the engine writes them (ABI v2 §4 `losat_web2_tool`): the standard output
 * (stream 11), the standard error (stream 3) and the frames of the files (stream 12). `bytes` of a chunk or of a frame of
 * bytes is valid only during the call: the receiver copies it (`ownedFrame`) or posts it on.
 */
export interface ToolSink {
  stdout(bytes: Uint8Array): void;
  stderr(bytes: Uint8Array): void;
  file(frame: ToolFrame): void;
}

/** An export returned -1; the message is the engine's error text (ABI v2 §4). */
export class EngineCallError extends Error {
  constructor(message: string, options?: { cause?: unknown }) {
    super(message, options);
    this.name = 'EngineCallError';
  }
}

/**
 * The host could not place an argument in the instance's memory (`losat_web2_alloc` returned
 * 0), or could not hold the engine's answer about it (`response`). This is not the engine's verdict on the input.
 */
export class EngineAllocationError extends EngineCallError {
  constructor(message: string, options?: { cause?: unknown }) {
    super(message, options);
    this.name = 'EngineAllocationError';
  }
}

/**
 * The engine's answer does not fit ABI v2 (§5, §9): its columns do not match its JSON, or a frame is malformed. Only an engine and
 * a host that disagree make it (the version check pins them to each other), so it is LOSAT's failure, never the engine's verdict
 * on an input: unlike an EngineCallError, the input check does not read it as a refusal of the input (line WPUB-DB-READ, item
 * WPUB-DBREAD-COLS, 2026-12-22, review round 1 finding 4).
 */
export class EngineAnswerError extends Error {
  constructor(message: string, options?: { cause?: unknown }) {
    super(message, options);
    this.name = 'EngineAnswerError';
  }
}

/**
 * A call into the instance threw (a trap, such as a panic, which aborts, or an out of
 * memory condition). The engine's state may be inconsistent, so the instance is not used
 * again.
 */
export class EngineStoppedError extends Error {
  /** The instance stopped because it could not get the memory that it asked for (`stopMessage` says so too). */
  readonly outOfMemory: boolean;

  constructor(message: string, options?: { cause?: unknown; outOfMemory?: boolean }) {
    super(message, options);
    this.name = 'EngineStoppedError';
    this.outOfMemory = options?.outOfMemory === true;
  }
}

/**
 * Whether a call of an instance failed for want of memory: the engine's 32-bit memory was full (or the browser had no more to
 * give it), or the browser could not hold what the engine answered. On an instance of its own a call fails so for its own
 * input, not for another's.
 */
export function isOutOfMemory(error: unknown): boolean {
  return isInstanceOf(error, EngineAllocationError) || (isInstanceOf(error, EngineStoppedError) && error.outOfMemory);
}

export interface RegisteredInput {
  readonly handle: number;
  readonly records: RecordKeys;
  /**
   * The reader's error that ends a query's records (*register* `reader_error`, the CLI's text): a run
   * of the handle reads the records before it and ends with it in its query batch (line WQA's D10,
   * 2026-11-19).
   */
  readonly readerError?: string;
}

/**
 * The inputs of one run that `losat_web2_register_inputs` read together for its argv (a run with
 * `-parse_deflines`; ABI v2 §4, §9 *inputs*), and the IDs that its outputs show for their records.
 */
export interface RegisteredInputs {
  /** None for a run of `-in_pssm` or `-in_msa`, whose query is read from `/work` (*inputs* `query` null). */
  readonly query: RegisteredInput | undefined;
  /** None for a run of `-db`, whose subjects are the database's (*inputs* `subject` null). */
  readonly subject: RegisteredInput | undefined;
  readonly shownIds: ShownIds;
}

/** What the last response of a search says (ABI v2 §9 *found* and *database*; `ReactorAbi.run`). */
export interface RunResponse {
  /** The subject records that the run found as queries (*found*), none for a run of `-db`. */
  readonly found: readonly FoundSubject[];
  /** A run of `-db`: whether its list restricted the database (*database* `list_applied`); absent without that response. */
  readonly databaseListApplied?: boolean;
}

const NO_FOUND_SUBJECTS: readonly FoundSubject[] = Object.freeze([]);
const NO_RUN_RESPONSE: RunResponse = Object.freeze({ found: NO_FOUND_SUBJECTS });

/** An input of the *register* and *inputs* responses (ABI v2 §9, version 23): its records are on stream 16. */
type InputResponse = {
  handle: number;
  record_count: unknown;
  reader_error?: string;
};

const LF = 0x0a;
/** Whether this host keeps a Float64Array's values in little-endian bytes, as the engine writes them (every browser's does). */
const LITTLE_ENDIAN = new Uint8Array(new Uint16Array([1]).buffer)[0] === 1;

/**
 * The float64 values of little-endian bytes. A copy that starts at a multiple of 8 bytes (a new buffer) is viewed as it is; else,
 * or on a big-endian host, each value is read.
 */
export function float64Values(bytes: Uint8Array, littleEndian = LITTLE_ENDIAN): Float64Array {
  const count = bytes.length / 8;
  if (littleEndian && bytes.byteOffset % 8 === 0) return new Float64Array(bytes.buffer, bytes.byteOffset, count);
  const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.length);
  const values = new Float64Array(count);
  for (let i = 0; i < count; i++) values[i] = view.getFloat64(8 * i, true);
  return values;
}

/** The frames of a field as one run of bytes: the frame itself where there is one, else a new buffer. */
function joinFrames(frames: readonly Uint8Array[]): Uint8Array {
  if (frames.length === 1) return frames[0]!;
  const bytes = new Uint8Array(frames.reduce((sum, frame) => sum + frame.length, 0));
  let at = 0;
  for (const frame of frames) {
    bytes.set(frame, at);
    at += frame.length;
  }
  return bytes;
}

/**
 * The frames of stream 16 of one call (ABI v2 §5, version 23), copied as they come and kept by field. `keep` never throws, as it
 * runs within the engine's call; a copy that the browser could not make, or a frame without its field, fails the answer when a
 * field is taken. Taking a field checks its frames and forgets them; `checkTaken` refuses the fields that the answer has no use for.
 */
class RecordFrames {
  private readonly fields = new Map<number, Uint8Array[]>();
  /** Bytes of every frame, for the message of an answer that the browser could not hold. */
  bytes = 0;
  private unheld: { readonly cause: unknown } | undefined;
  private short: number | undefined;

  keep(frame: Uint8Array): void {
    this.bytes += frame.length;
    if (this.unheld !== undefined || this.short !== undefined) return;
    if (frame.length < 4) {
      this.short = frame.length;
      return;
    }
    try {
      const field = (frame[0]! | (frame[1]! << 8) | (frame[2]! << 16) | (frame[3]! << 24)) >>> 0;
      // A new buffer: the values of a numeric frame start aligned for a Float64Array.
      const values = frame.slice(4);
      const frames = this.fields.get(field);
      if (frames === undefined) this.fields.set(field, [values]);
      else frames.push(values);
    } catch (error) {
      this.fields.clear();
      this.unheld = { cause: error };
    }
  }

  /** Throws why the frames are not all here: a copy that the browser could not make, or a frame without its field. */
  private held(): void {
    if (this.unheld !== undefined) {
      throw new EngineAllocationError(`the browser could not hold the engine's answer of ${this.bytes} bytes of records`, { cause: this.unheld.cause });
    }
    if (this.short !== undefined) throw new EngineAnswerError(`the engine's answer has a frame of records of ${this.short} bytes, without its field`);
  }

  private take(field: number): Uint8Array[] {
    this.held();
    const frames = this.fields.get(field) ?? [];
    this.fields.delete(field);
    return frames;
  }

  /** The bytes of a field's values, its frames joined (a new buffer), and that each frame holds whole values of `size` bytes. */
  private joined(field: number, size: number): Uint8Array {
    const frames = this.take(field);
    for (const frame of frames) {
      if (frame.length % size !== 0) throw new EngineAnswerError(`the engine's answer has a frame of field ${field} of ${frame.length} bytes, not whole values of ${size}`);
    }
    return joinFrames(frames);
  }

  /** The float64 values of a field; there must be `count` of them. */
  numbers(field: number, count: number): Float64Array {
    const values = float64Values(this.joined(field, 8));
    if (values.length !== count) throw new EngineAnswerError(`the engine's answer has ${values.length} values of field ${field} for ${count} records`);
    return values;
  }

  /** The bytes of a field; there must be `count` of them. */
  letters(field: number, count: number): Uint8Array {
    const bytes = this.joined(field, 1);
    if (bytes.length !== count) throw new EngineAnswerError(`the engine's answer has ${bytes.length} values of field ${field}, not ${count}`);
    return bytes;
  }

  /**
   * The IDs of a field as `RecordKeys` holds them: their bytes as the frames give them, each ID followed by LF, and where each
   * LF is. There must be `count` IDs, or at most `count` where `upTo`.
   */
  ids(field: number, count: number, upTo = false): Pick<RecordKeys, 'idBytes' | 'idEnds'> {
    const frames = this.take(field);
    // A frame holds whole IDs, so it ends with LF.
    for (const frame of frames) {
      if (frame[frame.length - 1] !== LF) throw new EngineAnswerError(`the engine's answer has a frame of IDs of field ${field} that does not end with LF`);
    }
    const idBytes = joinFrames(frames);
    const idEnds = new Float64Array(count);
    let found = 0;
    for (let at = idBytes.indexOf(LF); at >= 0; at = idBytes.indexOf(LF, at + 1)) {
      if (found < count) idEnds[found] = at;
      found++;
    }
    if (upTo ? found > count : found !== count) {
      throw new EngineAnswerError(`the engine's answer has ${found} IDs of field ${field} for ${count} records`);
    }
    return { idBytes, idEnds: found < count ? idEnds.slice(0, found) : idEnds };
  }

  /** Refuses the fields that are left: the answer has no records for them. */
  checkTaken(): void {
    this.held();
    for (const field of this.fields.keys()) throw new EngineAnswerError(`the engine's answer has values of field ${field}, which has no records`);
  }
}

/** The number of records of an input of an answer (`record_count`). */
function recordCount(input: { readonly record_count?: unknown }): number {
  const count = input.record_count;
  if (!isCount(count)) throw new EngineAnswerError(`the engine's answer gives ${JSON.stringify(count)} as its number of records`);
  return count;
}

/** The *scan* response (ABI v2 §9, version 23): its small JSON and the columns of input 0. */
function scanResponse(json: { record_count?: unknown; reader_error?: ReaderStop }, frames: RecordFrames): ScanResponse {
  const count = recordCount(json);
  const { idBytes, idEnds } = frames.ids(IDS, count);
  const lengths = frames.numbers(LENGTHS, count);
  const headerOffsets = frames.numbers(HEADER_OFFSETS, count);
  const sequenceOffsets = frames.numbers(SEQUENCE_OFFSETS, count);
  const endOffsets = frames.numbers(END_OFFSETS, count);
  const countEnds = frames.numbers(COUNT_ENDS, count);
  let previous = 0;
  for (const end of countEnds) {
    if (!(Number.isSafeInteger(end) && end >= previous)) throw new EngineAnswerError(`the engine's answer has letter counts that end at ${end} after ${previous}`);
    previous = end;
  }
  const countLetters = frames.letters(COUNT_LETTERS, previous);
  const countValues = frames.numbers(COUNT_VALUES, previous);
  frames.checkTaken();
  const records: RecordColumns = { count, idBytes, idEnds, lengths, headerOffsets, sequenceOffsets, endOffsets, countEnds, countLetters, countValues };
  return json.reader_error === undefined ? { records } : { records, reader_error: json.reader_error };
}

/** The IDs of `ids`, which are those of the first records of `records`, then the IDs of the records after them. */
function withIdsAfter(ids: Pick<RecordIds, 'idBytes' | 'idEnds'>, records: RecordIds): RecordIds {
  const { count } = records;
  const first = ids.idEnds.length;
  if (first === count) return { count, idBytes: ids.idBytes, idEnds: ids.idEnds };
  const from = first === 0 ? 0 : records.idEnds[first - 1]! + 1;
  const shift = ids.idBytes.length - from;
  const idEnds = new Float64Array(count);
  idEnds.set(ids.idEnds);
  for (let i = first; i < count; i++) idEnds[i] = records.idEnds[i]! + shift;
  return { count, idBytes: joinFrames([ids.idBytes, records.idBytes.subarray(from)]), idEnds };
}

/** The records of an input of a *register* or *inputs* response (ABI v2 §9, version 23), from its IDs and its lengths. */
function recordKeys(input: InputResponse, frames: RecordFrames, fields: number): RecordKeys {
  const count = recordCount(input);
  const { idBytes, idEnds } = frames.ids(fields + IDS, count);
  const lengths = frames.numbers(fields + LENGTHS, count);
  return Object.freeze({ count, idBytes, idEnds, lengths });
}

/**
 * Decodes an answer's columns. A failure of the browser's memory (an array or a string it could not make) is EngineAllocationError,
 * as for the JSON (`response`); a refusal of the columns stays EngineAnswerError.
 */
function holding<T>(frames: RecordFrames, body: () => T): T {
  try {
    return body();
  } catch (error) {
    if (isInstanceOf(error, EngineCallError) || isInstanceOf(error, EngineAnswerError)) throw error;
    throw new EngineAllocationError(`the browser could not hold the engine's answer of ${frames.bytes} bytes of records`, { cause: error });
  }
}

/** The arguments of `scan_begin` and of `letters_begin` that name the reader of an input. */
function readerArguments(reader: FastaReader): [Uint8Array, number, number, number] {
  return [encoder.encode(reader.program), reader.role === 'query' ? ROLE_QUERY : ROLE_SUBJECT, reader.dataLoaders ? 1 : 0, reader.parseDeflines ? 1 : 0];
}

/** Whether a value of an engine's JSON is an index or a count: an integer of 0 or more. */
function isCount(value: unknown): value is number {
  return typeof value === 'number' && Number.isInteger(value) && value >= 0;
}

/** Refuses a size that the engine cannot be given: its sizes are 32-bit unsigned numbers, and a larger one would wrap. `what` has it. */
function checkSize(what: string, size: number): void {
  if (!Number.isSafeInteger(size) || size < 0 || size > 0xffff_ffff) {
    throw new EngineCallError(`${what} (${size} bytes) is larger than the engine can hold`);
  }
}

/** A registered input of a *register* or *inputs* response, with its records of `fields` on stream 16. */
function registeredInput(input: InputResponse, frames: RecordFrames, fields: number): RegisteredInput {
  return {
    handle: input.handle,
    records: recordKeys(input, frames, fields),
    ...(typeof input.reader_error === 'string' ? { readerError: input.reader_error } : {}),
  };
}

/**
 * The *file* JSON of `file_end` (ABI v2 §9). The contents of the file do not fail `file_end`: a
 * counts file that BLASTN cannot read has `stat_type` other than `obinary` and `binary`, or an
 * `error`, and the run that names it reports the CLI's own message; the start of `validate` and
 * `run` reads a registry file (kind 2) and reports it where the CLI does; the import of `validate`,
 * `register_inputs`, `strategy` and `run` reads a search strategy file (kind 3) as the CLI's import reads it.
 */
export type FileInfo = CountsFileInfo | RegistryFileInfo | StrategyFileInfo;

interface FileInfoOfAnyKind {
  readonly handle: number;
  readonly name: string;
  readonly size: number;
  /** Lower-case hex SHA-256 of the bytes that the engine received. */
  readonly sha256: string;
}

/** The *file* JSON of a WindowMasker unit counts file (kind 1). */
export interface CountsFileInfo extends FileInfoOfAnyKind {
  readonly kind: 'windowmasker_counts';
  readonly stat_type: 'obinary' | 'binary' | 'ascii' | 'oascii' | 'unknown' | null;
  readonly unit_size: number | null;
  readonly error: string | null;
}

/** The *file* JSON of a registry file (kind 2). */
export interface RegistryFileInfo extends FileInfoOfAnyKind {
  readonly kind: 'registry';
}

/** The *file* JSON of a search strategy file (kind 3). */
export interface StrategyFileInfo extends FileInfoOfAnyKind {
  readonly kind: 'search_strategy';
}

/** Memory of the instance for the chunks of a file, taken once and used for every chunk (`chunkBuffer`). */
export interface ChunkBuffer {
  readonly ptr: number;
  readonly capacity: number;
}

/** An inflation that `inflate_begin` started, with its *inflate* response (ABI v2 §9). */
export interface BegunInflation {
  readonly handle: number;
  readonly compression: Compression;
  readonly plainName: string;
}

const encoder = new TextEncoder();

/**
 * The argv of a `losat_web2_*` call (abi_v2.md §7): each word ends with NUL. The adapter drops the
 * empty word after the last NUL, so a last empty word (`blast_formatter -rid ''`) reaches the engine
 * as the CLI gets it. Every call that takes an argv encodes it here.
 */
function encodeArgv(argv: readonly string[]): Uint8Array {
  return encoder.encode(argv.map((word) => `${word}\0`).join(''));
}

/** Engine memory at `ptr` that the caller holds (a `ChunkBuffer`), into which `bytes` are copied. */
interface Placed {
  readonly ptr: number;
  readonly bytes: Uint8Array;
}

const sourceOf = (input: Uint8Array | InputSource): InputSource => (input instanceof Uint8Array ? new PieceSource([input]) : input);

export class ReactorAbi {
  private sink: StreamSink | undefined;
  /** The parts of the response of the last call, its size, and why a part could not be kept, if one could not. */
  private responses: Uint8Array[] = [];
  private responseBytes = 0;
  private unheld: { readonly cause: unknown } | undefined;
  /** The frames of records of the last call (stream 16). */
  private frames = new RecordFrames();
  private stopped: EngineStoppedError | undefined;
  /** The call that reads inputs (`readingInputs`): the inputs, by the numbers that the engine asks for them with, and the error of a read that failed. */
  private reading: { readonly inputs: readonly InputSource[]; failure?: { readonly error: unknown } } | undefined;

  /**
   * `exports.memory` is read again at every access: the buffer of a memory changes when
   * it grows (for the threaded module, in any thread). `output` returns what the engine
   * wrote to its standard error, for the message when the instance stops.
   */
  constructor(
    private readonly exports: AbiExports,
    private readonly output: () => string = () => '',
  ) {}

  /** The `losat_host.emit` import of the instance. */
  readonly emit = (stream: number, ptr: number, len: number): void => {
    const view = new Uint8Array(this.exports.memory.buffer, ptr >>> 0, len >>> 0);
    if (stream === RESPONSE_STREAM) this.keepResponse(view);
    else if (stream === RECORD_COLUMNS_STREAM) this.frames.keep(view);
    else this.sink?.(stream, view);
  };

  /**
   * The `losat_host.input_read` import of the instance: copies `len` bytes of input `input`, from `offset` on, to `ptr`; 0, or
   * 1 when they could not be read. It is called from within the engine's call, so it never throws (`readingInputs` throws the error).
   */
  readonly inputRead = (input: number, offset: number, ptr: number, len: number): number => {
    const { reading } = this;
    if (reading === undefined) return 1;
    try {
      const source = reading.inputs[input >>> 0];
      if (source === undefined) throw new Error(`the engine asked for input ${input >>> 0}, which its call does not have`);
      // The memory view is taken for each read: the buffer of a memory changes when it grows.
      source.read(offset >>> 0, new Uint8Array(this.exports.memory.buffer, ptr >>> 0, len >>> 0));
      return 0;
    } catch (error) {
      reading.failure ??= { error };
      return 1;
    }
  };

  /** Copies a part of a response. It is called from within the engine's call, so it never throws (that would stop the instance). */
  private keepResponse(part: Uint8Array): void {
    this.responseBytes += part.length;
    if (this.unheld !== undefined) return;
    try {
      this.responses.push(part.slice());
    } catch (error) {
      this.responses = [];
      this.unheld = { cause: error };
    }
  }

  /** Forgets the response of the last call and its frames of records. */
  private dropResponse(): void {
    this.responses = [];
    this.responseBytes = 0;
    this.unheld = undefined;
    this.frames = new RecordFrames();
  }

  /** The error that stopped the instance, if it stopped. */
  get stoppedBy(): EngineStoppedError | undefined {
    return this.stopped;
  }

  abiVersion(): number {
    return this.call(this.exports.losat_web2_abi_version, []);
  }

  /** Bytes of linear memory now. */
  memoryBytes(): number {
    return this.exports.memory.buffer.byteLength;
  }

  /** The *describe* JSON of a program (ABI v2 §9). */
  describe(program: string): unknown {
    this.check(this.call(this.exports.losat_web2_describe, [encoder.encode(program)]));
    return this.response();
  }

  /**
   * The *start* JSON of an argv (ABI v2 §4 `losat_web2_start`, §9): the registry file of its
   * `-conffile`, the file of its `-logfile`, the file of its `-export_search_strategy` (an engine
   * before line RG item F1w gives none), whether it is a dry run, whether its inputs are read
   * together (`registerInputs`), what it prints in place of a search (`prints`) and whether it searches the database of
   * `-db` (`database`); or the CLI's message for an argv that the engine cannot start (a program that ABI v2 does not run).
   */
  start(argv: readonly string[]): StartResult {
    const status = this.call(this.exports.losat_web2_start, [encodeArgv(argv)]);
    if (status < 0) return { ok: false, message: this.lastError() };
    const json = this.response() as {
      conffile: string | null;
      log_file: string | null;
      log_file_name?: string | null;
      strategy_file?: string | null;
      dry_run: boolean;
      register_inputs: boolean;
      prints: string | null;
      database: boolean;
      query_file?: string | null;
      out_pssm?: string | null;
      out_ascii_pssm?: string | null;
      save_each_pssm?: boolean;
    };
    if (json.prints !== null && !isPrintedKind(json.prints)) throw new EngineCallError(`the engine's start says that a run prints ${JSON.stringify(json.prints)}`);
    return {
      ok: true,
      start: {
        conffile: json.conffile,
        logFile: json.log_file,
        logFileName: json.log_file_name ?? null,
        strategyFile: json.strategy_file ?? null,
        dryRun: json.dry_run,
        registerInputs: json.register_inputs,
        prints: json.prints,
        database: json.database,
        queryFile: json.query_file ?? null,
        outPssm: json.out_pssm ?? null,
        outAsciiPssm: json.out_ascii_pssm ?? null,
        saveEachPssm: json.save_each_pssm === true,
      },
    };
  }

  /**
   * The verdict on an argv: the CLI's error text, or whether its run reads the inputs with NCBI's
   * data loaders on and, when the argv parses, with `-parse_deflines` on (the *validation* JSON,
   * ABI v2 §9, version 15), which `register` and `scanBegin` then take. When the argv does not
   * parse, `parse_deflines` is omitted so the host keeps its previous setting.
   */
  validate(argv: readonly string[]): ValidationResult {
    const status = this.call(this.exports.losat_web2_validate, [encodeArgv(argv)]);
    // The *validation* comes before the option checks, so a refused argv may have it too (line WQA's D13 round 3, L1):
    // it is read before the error, whose call drops the responses.
    const known =
      status < 0 && this.responseBytes === 0
        ? undefined
        : (this.response() as { data_loaders: boolean; parse_deflines?: boolean });
    if (status < 0) {
      return {
        ok: false,
        message: this.lastError(),
        ...(known === undefined
          ? {}
          : {
              dataLoaders: known.data_loaders,
              ...(known.parse_deflines === undefined ? {} : { parseDeflines: known.parse_deflines }),
            }),
      };
    }
    return { ok: true, dataLoaders: known!.data_loaders, parseDeflines: known!.parse_deflines ?? false };
  }

  /**
   * What the search strategy file of an argv supplies to its run (ABI v2 §4 `losat_web2_strategy`), or why it supplies nothing
   * (`StrategyInputsResult`). Each frame of the sequences becomes a Blob as it comes, so that JavaScript never holds them whole (the engine does, during the call).
   */
  strategyInputs(argv: readonly string[]): StrategyInputsResult {
    const parts: [Blob[], Blob[]] = [[], []];
    let unheld: { readonly cause: unknown } | undefined;
    // An error thrown inside the engine's call would stop the instance.
    const keep = (frame: Uint8Array) => {
      try {
        const role = new DataView(frame.buffer, frame.byteOffset, frame.length).getUint32(0, true);
        parts[role === ROLE_QUERY ? 0 : 1].push(new Blob([frame.slice(4)]));
      } catch (error) {
        unheld ??= { cause: error };
      }
    };
    const status = this.receiving(STRATEGY_INPUTS_STREAM, keep, () => this.call(this.exports.losat_web2_strategy, [encodeArgv(argv)]));
    if (status < 0) return { ok: false, message: this.lastError() };
    const json = this.response() as {
      program: ProgramId;
      query: boolean;
      query_range: readonly [from: number, to: number | null] | null;
      subject: 'sequences' | 'database' | null;
      database: string | null;
    };
    if (unheld !== undefined) throw new EngineAllocationError('the browser could not hold the sequences of the search strategy', { cause: unheld.cause });
    const [query, subject] = parts.map((blobs) => new Blob(blobs)) as [Blob, Blob];
    if (json.query !== query.size > 0 || (json.subject === 'sequences') !== subject.size > 0 || (json.subject === 'database') !== (json.database !== null)) {
      throw new EngineAnswerError("the engine's answer about the search strategy does not match its sequences");
    }
    return {
      ok: true,
      inputs: {
        program: json.program,
        ...(json.query ? { query } : {}),
        ...(json.query_range === null ? {} : { queryRange: { from: json.query_range[0], to: json.query_range[1] ?? undefined } }),
        ...(json.subject === 'sequences' ? { subject } : {}),
        ...(json.database === null ? {} : { database: json.database }),
      },
    };
  }

  /**
   * The verdict on the argv of a tool run (`losat_web2_validate` with a tool's name as `argv[0]`, ABI v2 §4, version 13): the
   * command line's error text, or valid. The call emits no response for it, and none is read.
   */
  validateTool(argv: readonly string[]): ToolValidation {
    const status = this.call(this.exports.losat_web2_validate, [encodeArgv(argv)]);
    return status < 0 ? { ok: false, message: this.lastError() } : { ok: true };
  }

  /**
   * Reads `input` with the engine's reader of `program`'s input of `role`, NCBI's data loaders and `-parse_deflines` on or off
   * (ABI v2 §4, version 24). The engine reads its bytes during the call; an error of the source ends it as it was thrown, and the
   * instance goes on.
   */
  register(program: string, role: number, dataLoaders: boolean, parseDeflines: boolean, input: Uint8Array | InputSource): RegisteredInput {
    const source = sourceOf(input);
    const handle = this.readingInputs([source], () =>
      this.call(this.exports.losat_web2_register, [encoder.encode(program), role, dataLoaders ? 1 : 0, parseDeflines ? 1 : 0, source.size]),
    );
    try {
      const { json, frames } = this.answer();
      const registered = holding(frames, () => {
        const read = registeredInput((json ?? {}) as InputResponse, frames, 0);
        frames.checkTaken();
        return read;
      });
      return { ...registered, handle };
    } catch (error) {
      // A handle whose response cannot be read is not used: give its copy of the input back.
      if (this.stopped === undefined) this.release(handle);
      throw error;
    }
  }

  /**
   * Reads the query and the subject of the run of `argv` together, as the CLI reads its `-query` and
   * `-subject` for that argv (ABI v2 §4 `losat_web2_register_inputs`): the inputs of a run whose
   * *start* JSON says `register_inputs` (`-parse_deflines`, line WQA's sweep, D7, 2026-11-19). Only
   * the run of `argv` takes the two handles; the error is the CLI's message for these inputs. A run of
   * `-db` takes no subject: its `subject` is empty, and the query is read alone (line WQA D12a). The engine reads the bytes
   * of both during the call, as `register` does.
   */
  registerInputs(argv: readonly string[], query: Uint8Array | InputSource, subject: Uint8Array | InputSource): RegisteredInputs {
    const sources = [sourceOf(query), sourceOf(subject)] as const;
    this.readingInputs(sources, () => this.call(this.exports.losat_web2_register_inputs, [encodeArgv(argv), sources[0].size, sources[1].size]));
    const { json, frames } = this.answer();
    const response = (json ?? {}) as { query?: InputResponse | null; subject?: InputResponse | null };
    const handles = [response.query?.handle, response.subject?.handle].filter((handle) => typeof handle === 'number');
    try {
      return holding(frames, () => {
        const read = (input: InputResponse | null | undefined, fields: number) => {
          if (input === undefined) throw new EngineAnswerError(`the engine's answer has no ${fields === 0 ? 'query' : 'subject'}`);
          if (input === null) return { registered: undefined, shown: Object.freeze(recordIds([])) };
          const registered = registeredInput(input, frames, fields);
          const { records } = registered;
          const shownIds = frames.ids(fields + SHOWN_IDS, records.count, true);
          // The shown IDs are those of the first records. A record past the reader's error that ends the query's records has
          // none: no run reads it, and its name is its ID (line WQA's D10, 2026-11-19).
          const count = shownIds.idEnds.length;
          if (count < records.count && input.reader_error === undefined) {
            throw new EngineAnswerError(`the engine's answer has no shown ID of record ${count + 1}`);
          }
          return { registered, shown: Object.freeze(withIdsAfter(shownIds, records)) };
        };
        const queries = read(response.query, 0);
        const subjects = read(response.subject, SUBJECT_FIELDS);
        frames.checkTaken();
        return {
          query: queries.registered,
          subject: subjects.registered,
          shownIds: Object.freeze({ query: queries.shown, subject: subjects.shown }),
        };
      });
    } catch (error) {
      // Handles whose response cannot be read are not used: give their copies of the inputs back.
      if (this.stopped === undefined) for (const handle of handles) this.release(handle);
      throw error;
    }
  }

  /**
   * The answer of `call`, one call of the engine that reads `inputs`: input 0 is the first (`inputRead`). The error of a read
   * that failed is thrown in place of the engine's.
   */
  private readingInputs(inputs: readonly InputSource[], call: () => number): number {
    for (const { size } of inputs) checkSize('the input', size);
    const reading: NonNullable<typeof this.reading> = { inputs };
    this.reading = reading;
    let status: number;
    try {
      status = call();
    } finally {
      this.reading = undefined;
    }
    if (reading.failure !== undefined) throw reading.failure.error;
    return this.check(status);
  }

  release(handle: number): void {
    this.check(this.call(this.exports.losat_web2_release, [handle]));
  }

  /** Starts an index scan with the engine's reader `reader` (ABI v2 §4, version 15). */
  scanBegin(reader: FastaReader): number {
    return this.check(this.call(this.exports.losat_web2_scan_begin, readerArguments(reader)));
  }

  scanChunk(scanner: number, bytes: Uint8Array): void {
    this.check(this.call(this.exports.losat_web2_scan_chunk, [scanner, bytes]));
  }

  /** Ends a scan and returns its *scan* response, its records from their columns; rejects with the parser's error. */
  scanEnd(scanner: number): ScanResponse {
    this.check(this.call(this.exports.losat_web2_scan_end, [scanner]));
    const { json, frames } = this.answer();
    return holding(frames, () => scanResponse((json ?? {}) as { record_count?: unknown; reader_error?: ReaderStop }, frames));
  }

  /**
   * Starts the reading of the letters of the records `records` (numbers from 0, rising) of the bytes given next, with the
   * engine's reader `reader` (ABI v2 §4, version 20).
   */
  lettersBegin(reader: FastaReader, records: readonly number[]): number {
    const numbers = new DataView(new ArrayBuffer(4 * records.length));
    for (const [at, record] of records.entries()) {
      // The engine's record number is a 32-bit unsigned number: another one would wrap.
      if (!isCount(record) || record > 0xffff_ffff) throw new EngineCallError(`there is no record ${record}`);
      numbers.setUint32(4 * at, record, true);
    }
    return this.check(this.call(this.exports.losat_web2_letters_begin, [...readerArguments(reader), new Uint8Array(numbers.buffer)]));
  }

  /** Reads the next bytes; the letters go to `sink` during the call. Returns whether the last record has ended: no more bytes are needed. */
  lettersChunk(reading: number, bytes: Uint8Array, sink: (record: number, letters: Uint8Array) => void): boolean {
    return this.receivingLetters(sink, this.exports.losat_web2_letters_chunk, [reading, bytes]) === 1;
  }

  /** Ends the bytes: the letters that are left go to `sink`; throws in the reader's words, or where the bytes lack a record. */
  lettersEnd(reading: number, sink: (record: number, letters: Uint8Array) => void): void {
    this.receivingLetters(sink, this.exports.losat_web2_letters_end, [reading]);
  }

  private receivingLetters(sink: (record: number, letters: Uint8Array) => void, letters: Export, args: readonly (number | Uint8Array)[]): number {
    const frame = (bytes: Uint8Array) => sink(new DataView(bytes.buffer, bytes.byteOffset).getUint32(0, true), bytes.subarray(4));
    return this.receiving(LETTERS_STREAM, frame, () => this.check(this.call(letters, args)));
  }

  /** Starts a named input file of `size` bytes; returns its handle. `name` is the value the argv gives its option. */
  fileBegin(kind: number, name: string, size: number): number {
    checkSize(`the file ${name}`, size);
    return this.check(this.call(this.exports.losat_web2_file_begin, [kind, encoder.encode(name), size]));
  }

  /**
   * Memory for the chunks of files, taken once: every chunk is copied into it and handed to
   * the engine, so a file of many chunks allocates once. Give it back with `freeChunkBuffer`.
   */
  chunkBuffer(capacity: number): ChunkBuffer {
    const ptr = this.trapped(() => this.exports.losat_web2_alloc(capacity)) >>> 0;
    if (ptr === 0) throw new EngineAllocationError(`the engine could not allocate ${capacity} bytes for the chunks of a file`);
    return { ptr, capacity };
  }

  freeChunkBuffer(buffer: ChunkBuffer): void {
    if (this.stopped === undefined) this.trapped(() => this.exports.losat_web2_dealloc(buffer.ptr, buffer.capacity));
  }

  /** Calls the engine outside `call`: a trap stops the instance, as one in `call` does. */
  private trapped<T>(body: () => T): T {
    this.ready();
    try {
      return body();
    } catch (error) {
      throw this.stop(error);
    }
  }

  /** Refuses a call to a stopped instance. */
  private ready(): void {
    if (this.stopped !== undefined) throw this.stopped;
  }

  /** Notes that `error` stopped the instance: nothing is called on it again. */
  private stop(error: unknown): EngineStoppedError {
    const output = this.output();
    this.stopped = new EngineStoppedError(stopMessage(error, output), { cause: error, outOfMemory: ranOutOfMemory(output) });
    return this.stopped;
  }

  /** The next bytes of a file, in order, at most `buffer.capacity` of them. */
  fileChunk(file: number, bytes: Uint8Array, buffer: ChunkBuffer): void {
    if (bytes.length > buffer.capacity) throw new Error(`a chunk of ${bytes.length} bytes does not fit the chunk buffer of ${buffer.capacity}`);
    this.check(this.call(this.exports.losat_web2_file_chunk, [file, { ptr: buffer.ptr, bytes }]));
  }

  /** Ends a file; returns its *file* JSON. A short file fails with the engine's message. */
  fileEnd(file: number): FileInfo {
    this.check(this.call(this.exports.losat_web2_file_end, [file]));
    return this.response() as FileInfo;
  }

  /** Forgets a file, registered or loading, and frees its memory. */
  fileRelease(file: number): void {
    this.check(this.call(this.exports.losat_web2_file_release, [file]));
  }

  /**
   * Starts the inflation of a file named `name` (ABI v2 §4): the engine's name rule gives the
   * compression and the plain name; undefined when the name is plain.
   */
  inflateBegin(name: string): BegunInflation | undefined {
    const handle = this.check(this.call(this.exports.losat_web2_inflate_begin, [encoder.encode(name)]));
    if (handle === 0) return undefined;
    try {
      const response = this.response() as { compression: Compression; plain_name: string };
      return { handle, compression: response.compression, plainName: response.plain_name };
    } catch (error) {
      // An inflation whose response cannot be read is not used: free it.
      if (this.stopped === undefined) {
        try {
          this.inflateEnd(handle, () => undefined);
        } catch {
          // The response's error is the one to report.
        }
      }
      throw error;
    }
  }

  /** Inflates the next bytes of a file; the inflated bytes go to `sink` during the call. */
  inflateChunk(inflation: number, bytes: Uint8Array, sink: (bytes: Uint8Array) => void): void {
    this.receiving(INFLATED_STREAM, sink, () => this.check(this.call(this.exports.losat_web2_inflate_chunk, [inflation, bytes])));
  }

  /** Ends a file: the rest of its inflated bytes go to `sink`; throws the engine's sentence for data cut short. */
  inflateEnd(inflation: number, sink: (bytes: Uint8Array) => void): void {
    this.receiving(INFLATED_STREAM, sink, () => this.check(this.call(this.exports.losat_web2_inflate_end, [inflation])));
  }

  /**
   * Runs one search (ABI v2 §4); the output streams go to `sink` during the call. A run whose start `prints` reads no
   * input: its handles are 0. Returns what the run's last response says (ABI v2 §9): the subject records that the run
   * found as queries, with the ID and the letters that its outputs show for each (*found*; decisions D-53-1 and D-53-2),
   * or, for a run of `-db`, whether its list (`-seqidlist`, `-taxids`, ...) restricted the database (*database*); no
   * found subject and no answer on the list where the engine sent no response.
   */
  run(argv: readonly string[], query: number, subject: number, sink: StreamSink): RunResponse {
    this.sink = sink;
    try {
      this.check(this.call(this.exports.losat_web2_run, [encodeArgv(argv), query, subject]));
    } finally {
      this.sink = undefined;
    }
    if (this.responseBytes === 0) return NO_RUN_RESPONSE;
    const response = (this.response() ?? {}) as { subjects?: unknown; list_applied?: unknown };
    if ('list_applied' in response) {
      if (typeof response.list_applied !== 'boolean') throw new EngineCallError('the engine sent a database response without list_applied');
      return Object.freeze({ found: NO_FOUND_SUBJECTS, databaseListApplied: response.list_applied });
    }
    const { subjects } = response;
    if (!Array.isArray(subjects)) throw new EngineCallError('the engine sent a found response without subjects');
    return Object.freeze({
      found: Object.freeze(
        subjects.map((found: unknown) => {
          const { index, shown_id, length } = (found ?? {}) as { index?: unknown; shown_id?: unknown; length?: unknown };
          if (!isCount(index) || typeof shown_id !== 'string' || !isCount(length)) {
            throw new EngineCallError('the engine sent a found subject without its index, ID or length');
          }
          return Object.freeze({ index, shownId: shown_id, length });
        }),
      ),
    });
  }

  /**
   * Runs a tool (ABI v2 §4 `losat_web2_tool`): its standard output, standard error and the frames of its files go to `sink`
   * during the call, as the tool writes them, and nothing of them is kept here; returns the exit status that the run's
   * *status* response gives (the command line's, for any status). A name that is not a tool that the engine runs throws
   * the engine's message.
   */
  tool(argv: readonly string[], sink: ToolSink): number {
    this.sink = (stream, bytes) => {
      if (stream === PRINTED_STREAM) sink.stdout(bytes);
      else if (stream === DIAGNOSTICS_STREAM) sink.stderr(bytes);
      else if (stream === TOOL_FILES_STREAM) sink.file(parseToolFrame(bytes));
    };
    try {
      this.check(this.call(this.exports.losat_web2_tool, [encodeArgv(argv)]));
    } finally {
      this.sink = undefined;
    }
    const { status } = this.response() as { status?: unknown };
    if (typeof status !== 'number' || !Number.isInteger(status)) throw new EngineCallError('the engine sent no exit status of the tool run');
    return status;
  }

  /** Runs `body`, one call of the engine, with `sink` taking what it sends on `stream`. */
  private receiving<T>(stream: number, sink: (bytes: Uint8Array) => void, body: () => T): T {
    this.sink = (from, bytes) => {
      if (from === stream) sink(bytes);
    };
    try {
      return body();
    } finally {
      this.sink = undefined;
    }
  }

  private check(status: number): number {
    if (status < 0) throw new EngineCallError(this.lastError());
    return status;
  }

  /**
   * The stream 2 response of the last call. The adapter sends every stream in chunks of
   * at most 1 MiB (ABI v2 §5), so a response longer than that arrives in several `emit` calls, joined here; the records of an
   * input come on stream 16, not here. A response that the browser cannot hold is an EngineAllocationError. So is one longer
   * than a string of the browser may be (Chromium: 536,870,888 characters; Firefox: about 2^30): Chromium's decoder gives an
   * empty text for it, Firefox's throws.
   */
  private response(): unknown {
    const { responses, responseBytes: size, unheld } = this;
    this.dropResponse();
    if (size === 0) throw new EngineCallError('the engine sent no response');
    try {
      if (unheld !== undefined) throw unheld.cause;
      const bytes = new Uint8Array(size);
      let offset = 0;
      for (const part of responses) {
        bytes.set(part, offset);
        offset += part.length;
      }
      const text = new TextDecoder().decode(bytes);
      if (text === '') throw new Error('the decoder gave an empty text');
      return JSON.parse(text) as unknown;
    } catch (error) {
      // An answer that is no JSON is a fault of the engine; anything else is the browser's memory.
      if (isInstanceOf(error, SyntaxError)) throw error;
      throw new EngineAllocationError(`the browser could not hold the engine's answer of ${size} bytes`, { cause: error });
    }
  }

  /** The stream 2 response of the last call (`response`) and its frames of records (stream 16). */
  private answer(): { readonly json: unknown; readonly frames: RecordFrames } {
    const frames = this.frames;
    return { json: this.response(), frames };
  }

  private lastError(): string {
    const ptr = this.call(this.exports.losat_web2_last_error_ptr, []) >>> 0;
    const len = this.call(this.exports.losat_web2_last_error_len, []) >>> 0;
    // A view of shared memory cannot be decoded directly; decode a copy.
    return new TextDecoder().decode(new Uint8Array(this.exports.memory.buffer, ptr, len).slice());
  }

  /**
   * Calls an export; each byte array becomes a (ptr, len) pair in engine memory, and a `Placed` argument (memory the caller
   * holds) a (ptr, len) pair as it is.
   */
  private call(fn: Export, args: ReadonlyArray<number | Uint8Array | Placed>): number {
    this.ready();
    // A response belongs to the call that sends it.
    this.dropResponse();
    const allocations: Array<readonly [number, number]> = [];
    try {
      const flat: number[] = [];
      for (const arg of args) {
        if (typeof arg === 'number') {
          flat.push(arg);
          continue;
        }
        let placed: { readonly ptr: number; readonly bytes: Uint8Array };
        if (arg instanceof Uint8Array) {
          const ptr = this.exports.losat_web2_alloc(arg.length) >>> 0;
          if (ptr === 0) throw new EngineAllocationError(`the engine could not allocate ${arg.length} bytes for an input`);
          allocations.push([ptr, arg.length]);
          placed = { ptr, bytes: arg };
        } else placed = arg;
        // The memory view is taken here: the buffer of a memory changes when it grows.
        new Uint8Array(this.exports.memory.buffer, placed.ptr, placed.bytes.length).set(placed.bytes);
        flat.push(placed.ptr, placed.bytes.length);
      }
      const result = fn(...flat);
      for (const [ptr, len] of allocations.splice(0)) this.exports.losat_web2_dealloc(ptr, len);
      return result;
    } catch (error) {
      if (isInstanceOf(error, EngineCallError)) {
        for (const [ptr, len] of allocations) this.exports.losat_web2_dealloc(ptr, len);
        throw error;
      }
      throw this.stop(error);
    }
  }
}

/** The calls of `loadFile` into an instance. */
export type FileLoader = Pick<ReactorAbi, 'stoppedBy' | 'fileBegin' | 'chunkBuffer' | 'fileChunk' | 'fileEnd' | 'fileRelease' | 'freeChunkBuffer'>;

/**
 * Gives the engine a named input file (ABI v2 §4: a WindowMasker counts file, kind 1, a registry
 * file, kind 2, or a search strategy file, kind 3) and returns its *file* JSON: `file_begin` with the file's size, its bytes in chunks of
 * at most `FILE_CHUNK_BYTES` read from the Blob one at a time and given through one buffer of engine
 * memory taken once, `file_end`. A file that the engine refuses (a chunk or its end), or that cannot
 * be read (`FileReadError`, with the browser's reason), is released, unless the instance stopped, so
 * that its name is free again; the buffer is given back in every case. `call` wraps each call into
 * the instance (the Engine worker counts them as uses of the threaded instance). The reads wait:
 * other calls of the instance may run between the chunks, so a file that must meet no other call
 * goes to an instance of its own.
 */
export async function loadFile(
  abi: FileLoader,
  kind: number,
  name: string,
  file: Blob,
  call: <T>(body: () => T) => T = (body) => body(),
): Promise<FileInfo> {
  const size = file.size;
  const handle = call(() => abi.fileBegin(kind, name, size));
  let buffer: ChunkBuffer | undefined;
  try {
    buffer = call(() => abi.chunkBuffer(Math.max(1, Math.min(FILE_CHUNK_BYTES, size))));
    for (let offset = 0; offset < size; offset += FILE_CHUNK_BYTES) {
      let bytes: Uint8Array;
      try {
        bytes = new Uint8Array(await file.slice(offset, Math.min(size, offset + FILE_CHUNK_BYTES)).arrayBuffer());
      } catch (error) {
        throw new FileReadError(failureText(error).message, { cause: error });
      }
      call(() => abi.fileChunk(handle, bytes, buffer!));
    }
    return call(() => abi.fileEnd(handle));
  } catch (error) {
    // The engine drops a file whose chunk or end it refused; one that it still holds (the file could
    // not be read) is released. Not after a stop, nor when the caller's instance is ending.
    if (abi.stoppedBy === undefined) {
      try {
        call(() => abi.fileRelease(handle));
      } catch {
        // Already dropped by the engine, or the instance is ending.
      }
    }
    throw error;
  } finally {
    if (buffer !== undefined) {
      const taken = buffer;
      try {
        call(() => abi.freeChunkBuffer(taken));
      } catch {
        // The instance is ending: its memory goes with it.
      }
    }
  }
}

/**
 * Whether the engine's standard error says that it could not get memory: Rust's words for an allocation that failed, and for
 * one that a 32-bit memory cannot hold at all.
 */
function ranOutOfMemory(output: string): boolean {
  return /memory allocation of \d+ bytes failed|\bcapacity overflow\b/.test(output);
}

/**
 * The message of an instance that stopped: the trap and the last line the engine wrote. Never throws: a trap whose
 * message cannot be read gives failureText's fixed words, so a thread's fault is always reported (thread-worker.ts).
 */
export function stopMessage(error: unknown, output: string): string {
  const trap = failureText(error).message;
  const lines = output.split('\n').map((line) => line.trim()).filter((line) => line !== '');
  const last = lines[lines.length - 1];
  const memory = ranOutOfMemory(output) ? ' (it ran out of memory)' : '';
  return `The engine stopped${memory}: ${last === undefined ? trap : `${last} (${trap})`}`;
}
