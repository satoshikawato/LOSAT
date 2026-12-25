// The records of an engine input, as the engine's index scan and `register` report them
// (docs/web/abi_v2.md §5 stream 16, §9): the scan's as columns (`RecordColumns`), one record of them as `IndexedRecord`.
import type { InputRole, ProgramId } from './programs.js';

/**
 * The kind of FASTA reader of a program's input (plan TD-8): NCBI BLAST+'s reader with the
 * nucleotide flags (1) or the protein flags (2). Two readers of one kind read the same records
 * from the same bytes; only the words of their refusals differ (`FastaReader`).
 */
export type FastaParserKind = 1 | 2;

/**
 * The engine's reader of a program's input of a role (ABI v2 `scan_begin` and `register`, version 15):
 * the reader of the CLI for that input, with NCBI's data loaders on or off as the run's registry sets
 * them (`[BLAST] DATA_LOADERS` of `-conffile`; the *validation* response's `data_loaders`) and with
 * `-parse_deflines` on or off (`parse_deflines`). With the loaders on, the reader refuses a first line
 * that may be a Seq-id, in the CLI's words; with them off it reads that line as data (line WQA's D13
 * and D16, 2026-11-20). With `parseDeflines` on, the scan reads each record's Seq-id molecule and
 * letters as the engine's reader reads `-parse_deflines` (line RG-XT item X7-5, 2026-11-25).
 */
export interface FastaReader {
  readonly program: ProgramId;
  readonly role: InputRole;
  readonly dataLoaders: boolean;
  readonly parseDeflines: boolean;
}

/** One record of the index scan. Offsets are byte offsets in the source and stay below 2^53. */
export interface IndexedRecord {
  readonly index: number;
  /** The title up to its first space; empty for a record without a title. */
  readonly id: string;
  /** Offset of the defline's `>`; 0 for a first record without a defline. */
  readonly header_offset: number;
  /** Offset of the first byte after the defline; 0 for a first record without a defline. */
  readonly sequence_offset: number;
  /** Offset of the next defline, or the end of the input. */
  readonly end_offset: number;
  /** The number of residues that the reader stores, the letters of a `>?` gap line included. */
  readonly length: number;
  /** Count of each stored residue, upper case (kind 1: `U` as `T`): `A`-`Z` and `*`; a gap's letters are `N` (kind 1) or `X` (kind 2). */
  readonly residue_counts: Readonly<Record<string, number>>;
}

/** The IDs of records as the engine writes them (ABI v2 §5, stream 16): no string per record, an ID is decoded when read (`recordId`). */
export interface RecordIds {
  readonly count: number;
  /** Each record's ID in UTF-8, followed by LF (0x0a), one after another. */
  readonly idBytes: Uint8Array;
  /** The offset in `idBytes` of the LF after each record's ID: ID `i` starts one byte after `idEnds[i - 1]` (at 0 for the first). */
  readonly idEnds: Float64Array;
}

/** The IDs and lengths (letters) of records as columns: no string or object per record. */
export interface RecordKeys extends RecordIds {
  readonly lengths: Float64Array;
}

/**
 * The records of an index scan as columns (ABI v2 §5, stream 16, version 23): record `i` has the `i`-th value of each column,
 * and its letter counts are `countLetters` and `countValues` from `countEnds[i - 1]` (0 for the first record) to `countEnds[i]`,
 * in byte order. Every number is an integer below 2^53. `IndexedRecord` is one record of them (`recordAt`).
 */
export interface RecordColumns extends RecordKeys {
  readonly headerOffsets: Float64Array;
  readonly sequenceOffsets: Float64Array;
  readonly endOffsets: Float64Array;
  /** The number of letter counts of each record and of every record before it. */
  readonly countEnds: Float64Array;
  /** The letter of each count: the stored letter, upper case, as one byte. */
  readonly countLetters: Uint8Array;
  readonly countValues: Float64Array;
}

const LF = 0x0a;
/** Decodes IDs as the engine wrote them: an ID that starts with U+FEFF keeps it. */
const idDecoder = new TextDecoder('utf-8', { ignoreBOM: true });
const idEncoder = new TextEncoder();

/** Where record `i`'s ID starts in `idBytes`. */
function idStart(keys: Pick<RecordKeys, 'idEnds'>, i: number): number {
  return i === 0 ? 0 : keys.idEnds[i - 1]! + 1;
}

/** The UTF-8 bytes of record `i`'s ID (a view of `idBytes`). */
export function recordIdBytes(keys: Pick<RecordKeys, 'idBytes' | 'idEnds'>, i: number): Uint8Array {
  return keys.idBytes.subarray(idStart(keys, i), keys.idEnds[i]);
}

/** Record `i`'s ID, decoded as the IDs of the engine's answer always were (an ID never holds LF). */
export function recordId(keys: Pick<RecordKeys, 'idBytes' | 'idEnds'>, i: number): string {
  return idDecoder.decode(recordIdBytes(keys, i));
}

/**
 * The IDs of records `start` to `end` (not included), each followed by LF, decoded at once: the same text as their `recordId`s,
 * each followed by LF, as a broken UTF-8 sequence at an ID's end ends at its LF. For a pass over many IDs (a search by ID).
 */
export function recordIdsText(keys: Pick<RecordKeys, 'idBytes' | 'idEnds'>, start: number, end: number): string {
  if (start >= end) return '';
  return idDecoder.decode(keys.idBytes.subarray(idStart(keys, start), keys.idEnds[end - 1]! + 1));
}

/** Whether records `i` of `a` and `j` of `b` have the same ID: the same bytes, or bytes that decode to the same text. */
export function sameRecordId(a: Pick<RecordKeys, 'idBytes' | 'idEnds'>, i: number, b: Pick<RecordKeys, 'idBytes' | 'idEnds'>, j: number): boolean {
  const x = recordIdBytes(a, i);
  const y = recordIdBytes(b, j);
  let same = x.length === y.length;
  for (let at = 0; same && at < x.length; at++) same = x[at] === y[at];
  return same || recordId(a, i) === recordId(b, j);
}

/** Record `i` of the columns as an ID and a length (the one-record view of `RecordKeys`). */
export function recordKeyAt(keys: RecordKeys, i: number): RecordKey {
  if (!Number.isInteger(i) || i < 0 || i >= keys.count) throw new RangeError(`there is no record ${i}`);
  return { id: recordId(keys, i), length: keys.lengths[i]! };
}

/** The columns of IDs given as strings (`recordKeys`; tests). An ID must not hold LF. */
export function recordIds(ids: readonly string[]): RecordIds {
  const encoded = ids.map((id) => {
    if (id.includes('\n')) throw new Error(`the ID ${JSON.stringify(id)} holds LF`);
    return idEncoder.encode(id);
  });
  const idBytes = new Uint8Array(encoded.reduce((sum, id) => sum + id.length + 1, 0));
  const idEnds = new Float64Array(ids.length);
  let at = 0;
  encoded.forEach((id, i) => {
    idBytes.set(id, at);
    at += id.length;
    idBytes[at] = LF;
    idEnds[i] = at;
    at += 1;
  });
  return { count: ids.length, idBytes, idEnds };
}

/** The columns of records given as IDs and lengths (the FakeScanner and the fake engine; tests). An ID must not hold LF. */
export function recordKeys(records: readonly RecordKey[]): RecordKeys {
  return { ...recordIds(records.map((record) => record.id)), lengths: Float64Array.from(records, (record) => record.length) };
}

/** The records of the columns as IDs and lengths, one object each: for tests and short lists only. */
export function recordKeyList(keys: RecordKeys): RecordKey[] {
  return Array.from({ length: keys.count }, (_, i) => recordKeyAt(keys, i));
}

/** The key of a letter in `IndexedRecord.residue_counts`: the letter itself in 0x21-0x7E, else `0x` and its byte in two hex digits. */
function letterKey(byte: number): string {
  return byte >= 0x21 && byte <= 0x7e ? String.fromCharCode(byte) : `0x${byte.toString(16).padStart(2, '0')}`;
}

/** The byte of a key of `IndexedRecord.residue_counts` (`letterKey`), or undefined for a key of no byte. */
function letterByte(key: string): number | undefined {
  const byte = key.length === 1 ? key.charCodeAt(0) : /^0x[0-9a-f]{2}$/.test(key) ? parseInt(key.slice(2), 16) : undefined;
  return byte !== undefined && letterKey(byte) === key ? byte : undefined;
}

/** Record `i` of the columns as one object (tests and the FakeScanner; the record table reads the columns). */
export function recordAt(columns: RecordColumns, i: number): IndexedRecord {
  if (!Number.isInteger(i) || i < 0 || i >= columns.count) throw new RangeError(`there is no record ${i}`);
  const residueCounts: Record<string, number> = {};
  for (let at = i === 0 ? 0 : columns.countEnds[i - 1]!; at < columns.countEnds[i]!; at++) {
    residueCounts[letterKey(columns.countLetters[at]!)] = columns.countValues[at]!;
  }
  return {
    index: i,
    id: recordId(columns, i),
    header_offset: columns.headerOffsets[i]!,
    sequence_offset: columns.sequenceOffsets[i]!,
    end_offset: columns.endOffsets[i]!,
    length: columns.lengths[i]!,
    residue_counts: residueCounts,
  };
}

/**
 * The columns of records given as objects (the FakeScanner; tests). Record `i` must have the index `i`, and each key of its
 * counts must name one byte, as `recordAt` writes it; the counts go in byte order.
 */
export function recordColumns(records: readonly IndexedRecord[]): RecordColumns {
  const count = records.length;
  const column = () => new Float64Array(count);
  const columns = {
    ...recordKeys(records),
    headerOffsets: column(),
    sequenceOffsets: column(),
    endOffsets: column(),
    countEnds: column(),
  };
  const letters: number[] = [];
  const values: number[] = [];
  records.forEach((record, i) => {
    if (record.index !== i) throw new Error(`record ${i} has the index ${record.index}`);
    columns.headerOffsets[i] = record.header_offset;
    columns.sequenceOffsets[i] = record.sequence_offset;
    columns.endOffsets[i] = record.end_offset;
    const counts = Object.entries(record.residue_counts).map(([key, value]) => {
      const byte = letterByte(key);
      if (byte === undefined) throw new Error(`record ${i} counts ${JSON.stringify(key)}, which names no byte`);
      return [byte, value] as const;
    });
    for (const [byte, value] of counts.sort(([a], [b]) => a - b)) {
      letters.push(byte);
      values.push(value);
    }
    columns.countEnds[i] = letters.length;
  });
  return { ...columns, countLetters: Uint8Array.from(letters), countValues: Float64Array.from(values) };
}

/** What the engine's `register` reports for each record (ABI v2 §9 *register*). */
export interface RecordKey {
  readonly id: string;
  readonly length: number;
}

/**
 * The IDs that the outputs of a run show for the records of its query and its subject, in the
 * order of the records, where the engine read them from the deflines (`-parse_deflines`: ABI v2 §9
 * *inputs*, `shown_id`): `AB000001.1` of `>gb|AB000001.1| ...`, the first two columns of outfmt 6
 * and 7. A subject that the engine finds as a query is shown as that query in every output of the run, its ID and its
 * letters: the run reports it (ABI v2 §9 *found*; decisions D-53-1 and D-53-2), and `withFoundSubjects` puts its ID in
 * `foundIds` and its letters in `subjectLengths`. `shownId` reads the ID of a record. A run without them shows each record's
 * ID (`RecordKey.id`). A run of `-db` has no subject records: `subject` is empty, and a hit's `s_idx` is its subject's
 * OID in the database, whose IDs the outputs show (ABI v2 §8).
 */
export interface ShownIds {
  /** The IDs read before the search, as columns: a run may have millions of records. */
  readonly query: RecordIds;
  readonly subject: RecordIds;
  /** The ID of each subject record that the run found as a query, by the record's index, in place of its ID in `subject`. */
  readonly foundIds?: Readonly<Record<number, string>>;
  /**
   * The letters that every output of the run shows for a subject record that it found as a query, by the record's
   * index: the found query's (outfmt 6 `slen`, outfmt 0 `Length=`), in place of the record's own `RecordKey.length`.
   * Absent where the run found none, and in a run saved before decision D-53-2 (2026-12-17).
   */
  readonly subjectLengths?: Readonly<Record<number, number>>;
}

/** The ID that the outputs of a run show for record `index` of its query or subject; undefined where `shown` has no such record. */
export function shownId(shown: ShownIds, role: InputRole, index: number): string | undefined {
  const ids = shown[role];
  if (!Number.isInteger(index) || index < 0 || index >= ids.count) return undefined;
  return (role === 'subject' ? shown.foundIds?.[index] : undefined) ?? recordId(ids, index);
}

/** The IDs of `shownId` for every record of the query or the subject, in order: for tests and short lists only. */
export function shownIdList(shown: ShownIds, role: InputRole): string[] {
  return Array.from({ length: shown[role].count }, (_, i) => shownId(shown, role, i)!);
}

/**
 * A subject record that a run found as a query (ABI v2 §9 *found*; decisions D-53-1 and D-53-2): its index among the
 * subject's records, and the ID and the letters that every output of the run shows for it, the found query's.
 */
export interface FoundSubject {
  readonly index: number;
  readonly shownId: string;
  readonly length: number;
}

/**
 * What a run's outputs show for its records: the IDs read before the search (`shown`), each subject that the run found
 * as a query (`found`) with the ID and the letters that the run reported for it. A found subject that is no record of
 * the run's subject is the engine's error.
 */
export function withFoundSubjects(shown: ShownIds, found: readonly FoundSubject[]): ShownIds {
  if (found.length === 0) return shown;
  const foundIds: Record<number, string> = { ...shown.foundIds };
  const subjectLengths: Record<number, number> = { ...shown.subjectLengths };
  for (const { index, shownId, length } of found) {
    if (!Number.isInteger(index) || index < 0 || index >= shown.subject.count) {
      throw new Error(`the run reported the found subject ${index}, which is no record of its subject`);
    }
    foundIds[index] = shownId;
    subjectLengths[index] = length;
  }
  return Object.freeze({ ...shown, foundIds: Object.freeze(foundIds), subjectLengths: Object.freeze(subjectLengths) });
}

/**
 * Compares the record table of a run input with the records that the engine read from the
 * same bytes (plan §5.4). Returns a description of the first difference, or undefined if
 * they agree.
 */
export function recordMismatch(expected: RecordKeys, actual: RecordKeys): string | undefined {
  const count = Math.min(expected.count, actual.count);
  for (let i = 0; i < count; i++) {
    if (expected.lengths[i] !== actual.lengths[i] || !sameRecordId(expected, i, actual, i)) {
      const want = recordKeyAt(expected, i);
      const got = recordKeyAt(actual, i);
      return (
        `record ${i + 1} is "${want.id}" (length ${want.length}) in the record table, ` +
        `but the engine read "${got.id}" (length ${got.length})`
      );
    }
  }
  if (expected.count !== actual.count) {
    return `the record table has ${expected.count} records, but the engine read ${actual.count}`;
  }
  return undefined;
}
