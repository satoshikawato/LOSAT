// A fake of the ABI v2 index scan (docs/web/abi_v2.md §9) for tests and for the
// development build. It is not the engine's FASTA reader and must not be used for anything
// else. It follows the rules of parser kinds 1 and 2 in the ABI document (NCBI BLAST+'s
// reader with the nucleotide or the protein flags) closely enough to pass
// tests/contract/record-scanner.contract.ts, with these simplifications: CR, LF and CR LF
// end a line, without the quirks of NCBI's line reader (which joins the rest of a line to the
// next after a CR in a file of LF line ends, or the reverse, and has buffer ends); it reads a
// `>?` gap line's size from its first digits (after `unk`), without NCBI's modifiers; and it
// never takes a first line for a Seq-id that NCBI's data loaders would fetch. It refuses a record
// over 2147483647 letters as the engine's reader does, in its words.
import {
  failureText,
  recordColumns,
  recordKeys,
  type FastaParserKind,
  type FastaReader,
  type IndexedRecord,
  type InputRole,
  type ProgramId,
  type RecordKey,
} from 'losat/domain';
import type { InputCheck, InputChecker, InputPieces, LettersRequest, ReaderStop, RecordLetterReader, RecordLetters, RecordScanner, ScanResponse } from 'losat/ports';
import { recordKey } from '../../domain/dataset';
import { fastaParser, programById } from '../../domain/programs';
import { concatBytes } from '../bytes';

const GT = 0x3e;
const LF = 0x0a;
const CR = 0x0d;
const QUESTION = 0x3f;
const UNDERSCORE = 0x5f;
const SEMICOLON = 0x3b;
/** `CheckDataLine`'s window. */
const CHECK_WINDOW = 70;
/** The longest record that LOSAT reads, gaps included (`MAX_RECORD_LETTERS` of the engine's reader). */
const MAX_RECORD_LETTERS = 2_147_483_647;
/** The letters that kind 1 stores, in either case. */
const NUCLEOTIDES = new Set([...'ABCDGHKMNRSTUVWY'].map((letter) => letter.charCodeAt(0)));

export class FakeScanner implements RecordScanner {
  async scan(reader: FastaReader, chunks: AsyncIterable<Uint8Array>): Promise<ScanResponse> {
    const parts: Uint8Array[] = [];
    for await (const chunk of chunks) parts.push(chunk.slice());
    return fakeScan(concatBytes(parts), reader.program, reader.role);
  }
}

/** The letters of records as the fake scan counts them, in chunks of `chunkLetters`. */
export class FakeLetterReader implements RecordLetterReader {
  constructor(private readonly chunkLetters = 1024 * 1024) {}

  async *letters({ reader, records }: LettersRequest, chunks: AsyncIterable<Uint8Array>): AsyncGenerator<RecordLetters, void, void> {
    const parts: Uint8Array[] = [];
    for await (const chunk of chunks) parts.push(chunk.slice());
    const wanted = new Map(records.map(({ record, length }) => [record, { letters: new Uint8Array(length), count: 0 }]));
    fakeRecords(concatBytes(parts), reader.program, reader.role, (index, letter, repeats) => {
      const of = wanted.get(index);
      of?.letters.fill(letter, of.count, (of.count += repeats));
    });
    for (const [record, { letters, count }] of wanted) {
      if (count !== letters.length) throw new Error(`the engine read ${count} letters in a record of ${letters.length}`);
      for (let at = 0; at < count; at += this.chunkLetters) yield { record, letters: letters.slice(at, at + this.chunkLetters) };
    }
  }
}

/** The records that the fake reads for a program's input, as the FakeEngine's `register` reports them. */
export function fakeRecordKeys(bytes: Uint8Array, program: ProgramId, role: InputRole): RecordKey[] {
  return fakeRecords(bytes, program, role).records.map(recordKey);
}

/** The reader's error that ends the records of an input, as the engine's message of a run says it, if one does. */
export function fakeReaderError(bytes: Uint8Array, program: ProgramId, role: InputRole): string | undefined {
  const stop = fakeRecords(bytes, program, role).reader_error;
  return stop === undefined ? undefined : `LOSAT query error: ${stop.message}`;
}

/** The reader's own error (`CheckDataLine`), which ends the records (`ScanResponse.reader_error`). */
class ReaderStopError extends Error {}

interface Builder {
  readonly id: string;
  readonly headerOffset: number;
  readonly sequenceOffset: number;
  /** The letters of the record, a gap's included. */
  length: number;
  /** The residues of its data lines (NCBI's `m_SeqData`), which a gap does not fill. */
  stored: number;
  readonly counts: number[];
  /** Told each letter of the record as it is read, with how many of it follow one another. */
  readonly onLetters: (letter: number, repeats: number) => void;
}

/** `isspace` of the C locale. */
function space(byte: number): boolean {
  return byte === 0x20 || (byte >= 0x09 && byte <= 0x0d);
}

/** The residue that the kind stores for a byte (upper case; `U` as `T` in kind 1), or undefined. */
function stored(byte: number, parser: FastaParserKind): number | undefined {
  const upper = byte >= 0x61 && byte <= 0x7a ? byte - 0x20 : byte;
  if (parser === 2) return (upper >= 0x41 && upper <= 0x5a) || upper === 0x2a ? upper : undefined;
  if (!NUCLEOTIDES.has(upper)) return undefined;
  return upper === 0x55 ? 0x54 : upper;
}

/**
 * How a line that starts with `>` at `at` begins: undefined for a gap line (`>?`), else
 * the number of bytes before its title (3 for `>?_`, which NCBI reads as `>`).
 */
function angle(bytes: Uint8Array, at: number, end: number): number | undefined {
  const byte = (i: number) => (at + i < end ? bytes[at + i] : undefined);
  if (byte(1) !== QUESTION) return 1;
  return byte(2) === UNDERSCORE && byte(3) !== QUESTION ? 3 : undefined;
}

/** The letters of a gap line (`>?` from `at`): its size, the first digits after white space and `unk`; 1 without them. */
function gapSize(bytes: Uint8Array, at: number, end: number): number {
  let i = at + 2;
  while (i < end && space(bytes[i]!)) i++;
  if (i + 3 <= end && bytes[i] === 0x75 && bytes[i + 1] === 0x6e && bytes[i + 2] === 0x6b) {
    i += 3;
    while (i < end && space(bytes[i]!)) i++;
  }
  let size = 0;
  while (i < end && bytes[i]! >= 0x30 && bytes[i]! <= 0x39) size = size * 10 + bytes[i++]! - 0x30;
  return size > 0 ? size : 1;
}

/** Adds a gap line's letters to a record: `N` for kind 1, `X` for kind 2. */
function gap(bytes: Uint8Array, at: number, end: number, builder: Builder, parser: FastaParserKind): void {
  const size = gapSize(bytes, at, end);
  const letter = parser === 1 ? 0x4e : 0x58;
  builder.onLetters(letter, size);
  builder.counts[letter]! += size;
  builder.length += size;
}

/** The ID of a defline: its title (NCBI's `ParseDefLine`) up to the first space. */
function titleId(bytes: Uint8Array, start: number, end: number): string {
  let at = start;
  while (at < end && space(bytes[at]!)) at++;
  if (at === end) return '';
  let stop = at + 1;
  while (stop < end && bytes[stop]! >= 0x20) stop++;
  while (stop > at && space(bytes[stop - 1]!)) stop--;
  const title = bytes.subarray(at, stop);
  const firstSpace = title.indexOf(0x20);
  return new TextDecoder('utf-8', { ignoreBOM: true }).decode(firstSpace < 0 ? title : title.subarray(0, firstSpace));
}

/** NCBI's `CheckDataLine` of the first bytes of a data line (from its first byte other than white space). */
function plausible(line: readonly number[]): boolean {
  let end = 0;
  line.forEach((byte, i) => {
    if (!space(byte)) end = i < CHECK_WINDOW ? i + 1 : CHECK_WINDOW + 1;
  });
  const length = Math.min(end, CHECK_WINDOW);
  let good = 0;
  let bad = 0;
  for (const c of line.slice(0, length)) {
    if ((c >= 0x41 && c <= 0x5a) || (c >= 0x61 && c <= 0x7a) || c === 0x2a) good++;
    else if (c === 0x2d || space(c) || (c >= 0x30 && c <= 0x39)) continue;
    else if (c === SEMICOLON) break;
    else bad++;
  }
  return !(bad >= Math.floor(good / 3) && (length > 3 || good === 0 || bad > good));
}

/**
 * The records of `bytes` as the engine's reader of `program`'s input of `role` reads them, as columns (the *scan* response),
 * and the reader's error that ends them; rejects with the reader's refusal of a record over 2147483647 letters, in its words
 * (line WQA's D13 (d)).
 */
export function fakeScan(bytes: Uint8Array, program: ProgramId, role: InputRole): ScanResponse {
  const { records, reader_error } = fakeRecords(bytes, program, role);
  return reader_error === undefined ? { records: recordColumns(records) } : { records: recordColumns(records), reader_error };
}

/** The records of a fake scan, one object each, and the reader's error that ends them. */
interface FakeRecords {
  readonly records: IndexedRecord[];
  readonly reader_error?: ReaderStop;
}

/** The records of `bytes` as `fakeScan` reads them, one object each. */
function fakeRecords(
  bytes: Uint8Array,
  program: ProgramId,
  role: InputRole,
  onLetters?: (record: number, letter: number, repeats: number) => void,
): FakeRecords {
  const parser = fastaParser(programById(program), role);
  const records: IndexedRecord[] = [];
  let current: Builder | undefined;
  let needDefline = true;
  let lineNumber = 0;
  const newBuilder = (id: string, headerOffset: number, sequenceOffset: number): Builder => {
    const record = records.length;
    return {
      ...{ id, headerOffset, sequenceOffset, length: 0, stored: 0, counts: new Array<number>(256).fill(0) },
      onLetters: (letter, repeats) => onLetters?.(record, letter, repeats),
    };
  };
  const close = (end: number) => {
    if (current !== undefined) records.push(finish(current, records.length, end));
  };
  for (let start = 0; start < bytes.length; ) {
    let end = start;
    while (end < bytes.length && bytes[end] !== LF && bytes[end] !== CR) end++;
    let next = end;
    if (next < bytes.length) next += bytes[next] === CR && bytes[next + 1] === LF ? 2 : 1;
    lineNumber++;
    if (bytes[start] === GT && angle(bytes, start, end) !== undefined) {
      close(start);
      needDefline = false;
      current = newBuilder(titleId(bytes, start + angle(bytes, start, end)!, end), start, next);
    } else if (bytes[start] === GT) {
      if (needDefline) {
        // A gap line starts the input's first record, without a defline.
        needDefline = false;
        current = newBuilder('', 0, 0);
      }
      gap(bytes, start, end, current!, parser);
    } else {
      let at = start;
      while (at < end && space(bytes[at]!)) at++;
      const first = at < end ? bytes[at]! : undefined;
      if (first !== undefined && first !== 0x21 && first !== 0x23 && first !== SEMICOLON) {
        if (needDefline) {
          // The input's first record, without a defline.
          needDefline = false;
          current = newBuilder('', 0, 0);
        }
        try {
          dataLine(bytes, at, end, lineNumber, current!, parser);
        } catch (error) {
          if (!(error instanceof ReaderStopError)) throw error;
          const offset = current!.headerOffset;
          return { records, reader_error: { offset, defline: bytes[offset] === GT, message: error.message } };
        }
      }
    }
    if (current !== undefined && current.length > MAX_RECORD_LETTERS) {
      throw new Error(`a ${role} record longer than ${MAX_RECORD_LETTERS} letters is not supported by LOSAT's ${program.toUpperCase()}`);
    }
    start = next;
  }
  close(bytes.length);
  return { records };
}

/** A data line from its first byte other than white space: its stored residues until a `;`. */
function dataLine(bytes: Uint8Array, at: number, end: number, line: number, builder: Builder, parser: FastaParserKind): void {
  let checked: number[] = [...bytes.subarray(at, end)];
  if (bytes[at] === GT) {
    const skip = angle(bytes, at, end);
    if (skip === undefined) {
      gap(bytes, at, end, builder, parser);
      return;
    }
    checked = [GT, ...checked.slice(skip)];
  }
  // NCBI checks the data lines of a record until it has a residue (a gap's letters are not its residues).
  if (builder.stored === 0 && !plausible(checked)) {
    throw new ReaderStopError(`FASTA input: Near line ${line}, there's a line that doesn't look like plausible data, but it's not marked as defline or comment.`);
  }
  for (let i = at; i < end && bytes[i] !== SEMICOLON; i++) {
    const residue = stored(bytes[i]!, parser);
    if (residue === undefined) continue;
    builder.onLetters(residue, 1);
    builder.counts[residue]!++;
    builder.length++;
    builder.stored++;
  }
}

function finish(builder: Builder, index: number, end: number): IndexedRecord {
  const residueCounts: Record<string, number> = {};
  builder.counts.forEach((count, byte) => {
    if (count > 0) residueCounts[String.fromCharCode(byte)] = count;
  });
  return {
    index,
    id: builder.id,
    header_offset: builder.headerOffset,
    sequence_offset: builder.sequenceOffset,
    end_offset: end,
    length: builder.length,
    residue_counts: residueCounts,
  };
}

/**
 * The input check of the development build (losat/ports: input-check.ts). It is not the engine's:
 * it accepts what the FakeScanner reads with the program's kind, except a record with `!`
 * in its sequence lines, which it refuses with a message shaped as the engine's (the
 * record's number and ID), so that the screen's handling of a refused record can be tried
 * without the engine.
 */
export class FakeInputChecker implements InputChecker {
  async check({ program, role }: FastaReader, input: Uint8Array | InputPieces<AsyncIterable<Uint8Array>>): Promise<InputCheck> {
    const pieces: Uint8Array[] = [];
    if (!(input instanceof Uint8Array)) for await (const piece of input.pieces) pieces.push(piece.slice());
    const bytes = input instanceof Uint8Array ? input : concatBytes(pieces);
    let scanned: FakeRecords;
    try {
      scanned = fakeRecords(bytes, program, role);
    } catch (error) {
      return { ok: false, message: `failed to read ${role} FASTA: ${failureText(error).message}` };
    }
    const { records } = scanned;
    // The engine's reader error ends a query's records, and a run ends with it (line WQA's D10,
    // 2026-11-19); a subject's fails the input, as the engine's `register` does.
    const stop = scanned.reader_error;
    if (stop !== undefined && role === 'subject') return { ok: false, message: `LOSAT query error: ${stop.message}` };
    const refused = records.find((record) => bytes.subarray(record.sequence_offset, record.end_offset).includes(0x21));
    if (refused !== undefined) {
      return {
        ok: false,
        message: `${role} record ${refused.index + 1} (${refused.id}) has '!' in its sequence (FAKE ENGINE check, not LOSAT's)`,
      };
    }
    const keys = recordKeys(records.map(recordKey));
    return stop === undefined ? { ok: true, records: keys } : { ok: true, records: keys, readerError: `LOSAT query error: ${stop.message}` };
  }
}
