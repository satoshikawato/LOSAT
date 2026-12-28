import {
  recordId,
  recordIdBytes,
  recordIdsText,
  recordKeys,
  sameRecordId,
  shownId,
  type FastaParserKind,
  type FastaReader,
  type IndexedRecord,
  type InputRole,
  type RecordKey,
  type RecordKeys,
  type SequenceKind,
  type ShownIds,
} from 'losat/domain';
import { withUnit } from './units';
// Datasets (plan §5.2, §5.4): the record table of one source FASTA, and immutable
// revisions of it that say which records a run uses. The record fields are those of the
// ABI v2 *scan* response (docs/web/abi_v2.md §9; its columns, §5 stream 16), except its letter
// counts: the data layer keeps of them only the kind that they suggest (DataService.indexSource).
// The table is columns, from the engine to the page: no object or string per record is made for a whole input, and a row
// (`DatasetRecord`) is made only for a record that is shown or acted on (`tableRecord`).

/** One record of a record table (`tableRecord`). */
export interface DatasetRecord extends Omit<IndexedRecord, 'residue_counts'> {
  /** The kind that the record's residues suggest (`estimateKind`); absent for a record without letters. */
  readonly kind?: SequenceKind;
}

/** The kinds of `RecordTable.kinds`, by their code: 0 for a record without letters. */
const KINDS: readonly (SequenceKind | undefined)[] = [undefined, 'nucleotide', 'protein'];

/** The code of a kind in `RecordTable.kinds`. */
export function kindCode(kind: SequenceKind | undefined): number {
  return kind === undefined ? 0 : KINDS.indexOf(kind);
}

/**
 * The record table of a source: record `i` has the `i`-th value of each column (`RecordKeys` gives its ID and length).
 * The Data worker makes it of the scan's columns (DataService.indexSource), and the page gets a copy of its buffers.
 */
export interface RecordTable extends RecordKeys {
  readonly headerOffsets: Float64Array;
  readonly sequenceOffsets: Float64Array;
  readonly endOffsets: Float64Array;
  /** The kind that each record's residues suggest (`estimateKind`), by its code (`kindCode`). */
  readonly kinds: Uint8Array;
}

/** Record `i` of the table as one object: for a record that is shown or acted on. */
export function tableRecord(table: RecordTable, i: number): DatasetRecord {
  if (!Number.isInteger(i) || i < 0 || i >= table.count) throw new RangeError(`there is no record ${i}`);
  const kind = KINDS[table.kinds[i]!];
  return Object.freeze({
    index: i,
    id: recordId(table, i),
    header_offset: table.headerOffsets[i]!,
    sequence_offset: table.sequenceOffsets[i]!,
    end_offset: table.endOffsets[i]!,
    length: table.lengths[i]!,
    ...(kind === undefined ? {} : { kind }),
  });
}

/** The table of records given as objects (fakes and tests). Record `i` must have the index `i`; an ID must not hold LF. */
export function recordTableOf(records: readonly DatasetRecord[]): RecordTable {
  records.forEach((record, i) => {
    if (record.index !== i) throw new Error(`record ${i} has the index ${record.index}`);
  });
  return Object.freeze({
    ...recordKeys(records),
    headerOffsets: Float64Array.from(records, (record) => record.header_offset),
    sequenceOffsets: Float64Array.from(records, (record) => record.sequence_offset),
    endOffsets: Float64Array.from(records, (record) => record.end_offset),
    kinds: Uint8Array.from(records, (record) => kindCode(record.kind)),
  });
}

/** A copy of the table in buffers of its own (each column owns its whole buffer), to be transferred to the page. */
export function copyRecordTable(table: RecordTable): RecordTable {
  return Object.freeze({
    count: table.count,
    idBytes: table.idBytes.slice(),
    idEnds: table.idEnds.slice(),
    lengths: table.lengths.slice(),
    headerOffsets: table.headerOffsets.slice(),
    sequenceOffsets: table.sequenceOffsets.slice(),
    endOffsets: table.endOffsets.slice(),
    kinds: table.kinds.slice(),
  });
}

/**
 * An immutable view of one source: its record table and the records that runs leave out.
 * Changing the selection creates a new revision (plan §5.2).
 */
export interface DatasetRevision {
  readonly revisionId: string;
  readonly sourceId: string;
  readonly parser: FastaParserKind;
  readonly records: RecordTable;
  /** Indices of the records that runs leave out, ascending and without duplicates. */
  readonly excluded: readonly number[];
  /**
   * The reader's error that ends the records (the *scan* response's `reader_error`): the bytes from
   * `offset` on, the record that the reader fails on and what follows it, belong to no record, and
   * a run of the source reads its records before them and ends with the error, as the command
   * line's query batches do (line WQA's D10, 2026-11-19). `defline`: whether that record starts
   * with a defline; one without cannot follow another input (review M2, 2026-11-20).
   */
  readonly readerError?: { readonly offset: number; readonly defline: boolean; readonly message: string };
}

/** A revision without its record table, which the page holds already (`DatasetStore.reviseDataset`). */
export type RevisionSelection = Omit<DatasetRevision, 'records'>;

/**
 * Whether the reading of the revision ends with the reader's error (`DatasetRevision.readerError`): a run reads no record after
 * it, and a Combined input reads no source after it (`DataService.assembleRunInput`, line WQA's D10, 2026-11-19). The one test of
 * that: the draft's `readSources`, `sourcesBefore` and `queryEndBefore` use it.
 */
export function endsInput(revision: DatasetRevision | undefined): boolean {
  return revision?.readerError !== undefined;
}

/**
 * Calls `each` with the index of each record of `table` that `excluded` (ascending, without duplicates) does not leave out, in
 * order.
 */
export function forEachIncluded(table: { readonly count: number }, excluded: readonly number[], each: (index: number) => void): void {
  let next = 0;
  for (let i = 0; i < table.count; i++) {
    if (excluded[next] === i) next++;
    else each(i);
  }
}

/** The number of records that `excluded` (ascending, without duplicates, in the table) does not leave out. */
export function includedCount(table: { readonly count: number }, excluded: readonly number[]): number {
  return table.count - excluded.length;
}

/** The index of the `n`-th (from 0) record that `excluded` (ascending, without duplicates) does not leave out, if there is one. */
export function includedIndex(table: { readonly count: number }, excluded: readonly number[], n: number): number | undefined {
  if (!Number.isInteger(n) || n < 0) return undefined;
  let index = n;
  for (const left of excluded) {
    if (left > index) break;
    index++;
  }
  return index < table.count ? index : undefined;
}

/** The letters of the records that `excluded` does not leave out, together. */
export function includedLetters(table: RecordTable, excluded: readonly number[]): number {
  let sum = 0;
  forEachIncluded(table, excluded, (i) => (sum += table.lengths[i]!));
  return sum;
}

/** The number of records that `excluded` does not leave out and whose kind (`kindCode`) is `kind`. */
export function includedOfKind(table: RecordTable, excluded: readonly number[], kind: SequenceKind): number {
  const code = kindCode(kind);
  let count = 0;
  forEachIncluded(table, excluded, (i) => {
    if (table.kinds[i] === code) count++;
  });
  return count;
}

/** Whether a record that `excluded` does not leave out has letters. */
export function includesLetters(table: RecordTable, excluded: readonly number[]): boolean {
  let next = 0;
  for (let i = 0; i < table.count; i++) {
    if (excluded[next] === i) next++;
    else if (table.lengths[i]! > 0) return true;
  }
  return false;
}

/** Whether a record of the table has letters. */
export function hasLetters(table: RecordTable): boolean {
  return table.lengths.some((length) => length > 0);
}

/**
 * The name of a run input's record in the results: the ID that the run's outputs show for it where
 * the engine read the IDs of the deflines (`shown`, -parse_deflines: `AB000001.1` of
 * `>gb|AB000001.1| ...`; line WQA's sweep, D7, 2026-11-19), else its ID, or for a record without a
 * title the name of NCBI's tabular outputs, `Query_N` or `Subject_N` (N its number in the run input).
 */
export function recordName(id: string, role: 'query' | 'subject', index: number, shown?: ShownIds): string {
  const parsed = shown === undefined ? undefined : shownId(shown, role, index);
  if (parsed !== undefined) return parsed;
  return id !== '' ? id : `${role === 'query' ? 'Query' : 'Subject'}_${index + 1}`;
}

/**
 * The length of a run's subject record in the results: the letters that the run's outputs show for it where the run
 * found it as a query (`shown.subjectLengths`, the found query's: outfmt 6 `slen`, outfmt 0 `Length=`; decision
 * D-53-2, 2026-12-17), else the record's own `length`.
 */
export function subjectLength(length: number, index: number, shown?: ShownIds): number {
  return shown?.subjectLengths?.[index] ?? length;
}

/** What `foundQueries` made for a run, kept for the run's shown IDs. */
const queryFinders = new WeakMap<ShownIds, (subject: number) => number | null | undefined>();

/**
 * Tells, of each subject record of a run, the query record whose letters the results show for it: undefined where the
 * run did not find the subject as a query, null where it did and its queries do not tell which one (none, or several,
 * of the shown ID and length), so that the subject's letters cannot be extracted. A run's queries are looked through once.
 */
export function foundQueries(queries: RecordKeys, shown: ShownIds | undefined): (subject: number) => number | null | undefined {
  const lengths = shown?.subjectLengths;
  if (shown === undefined || lengths === undefined) return () => undefined;
  const known = queryFinders.get(shown);
  if (known !== undefined) return known;
  const nameOf = (id: string | undefined, length: number | undefined): string => `${length} ${id}`;
  // The names of the found subjects alone, each with its query: undefined before one is met, null after a second.
  let found: Map<string, number | null | undefined> | undefined;
  const finder = (subject: number): number | null | undefined => {
    const length = lengths[subject];
    if (length === undefined) return undefined;
    if (found === undefined) {
      found = new Map(Object.entries(lengths).map(([s, l]) => [nameOf(shownId(shown, 'subject', Number(s)), l), undefined]));
      // The ID of a query of another length than the found subjects' is not decoded.
      const wanted = new Set(Object.values(lengths));
      for (let q = 0; q < shown.query.count; q++) {
        const length = queries.lengths[q];
        if (length === undefined || !wanted.has(length)) continue;
        const name = nameOf(recordId(shown.query, q), length);
        if (found.has(name)) found.set(name, found.get(name) === undefined ? q : null);
      }
    }
    return found.get(nameOf(shownId(shown, 'subject', subject), length)) ?? null;
  };
  queryFinders.set(shown, finder);
  return finder;
}

export function recordKey(record: RecordKey): RecordKey {
  return { id: record.id, length: record.length };
}

/**
 * The most bytes of text that one input of a run may hold: a round number below three limits, measured 2026-12-21.
 * - Chromium ends the tab when `crypto.subtle.digest` (a run input's SHA-256) is given more than 2,145,386,492 bytes: it
 *   copies them in one allocation, of at most 2^31 - 2 MiB with 4 bytes of its own. Firefox and WebKit take 2,145,386,496.
 * - Chromium reads no more than 2^31 - 2 MiB (2,145,386,496 bytes) of a file or a Blob at once ("The requested file could not
 *   be read ..." for one byte more); Firefox and WebKit read 2^31 bytes.
 * - The engine takes an input as one allocation (`losat_web2_alloc`, web/adapter/src/lib.rs), which in 32-bit WebAssembly stays
 *   under 2^31 bytes with the 64 KiB pages that the allocator adds for it: 2^31 - 65,604 bytes fit whatever the instance holds.
 * It counts the text itself: a compressed file's inflated bytes, and the inputs that a run joins together.
 */
export const MAX_FASTA_BYTES = 2_145_000_000;

/** What an input over MAX_FASTA_BYTES holds, in the page's words: "This input holds " + this. */
export const OVER_MAX_FASTA = `more than ${withUnit(Math.floor(MAX_FASTA_BYTES / 1e8) / 10, 'GB')} of text, the most that the browser can search as FASTA.`;

/** Where a BLAST database of a subject over MAX_FASTA_BYTES is made when `Make database` cannot make it of the form's inputs. */
export const MAKE_IN_TOOLS = 'Make it in Tools > makeblastdb, then choose Use as Database (-db).';

/** Whether two readers read an input in the same way: the same program, role, data loaders and `-parse_deflines`. */
export function sameReader(a: FastaReader, b: FastaReader): boolean {
  return a.program === b.program && a.role === b.role && a.dataLoaders === b.dataLoaders && a.parseDeflines === b.parseDeflines;
}

/**
 * Identifies one record of a source across FASTA reader kinds (nucleotide vs protein): its byte
 * offset in the file and its ID (line WQA's D16, Owner Q2=B, 2026-11-20). The offset distinguishes
 * duplicate IDs and untitled records within the same source while staying stable between readers.
 */
export function recordExclusionKey(record: Pick<DatasetRecord, 'header_offset' | 'id'>): string {
  return `${record.header_offset}\0${record.id}`;
}

/**
 * Ascending indices of the records of `table` whose exclusion key is in `excludedKeys`.
 * Records not in `excludedKeys` (including records newly parsed by another reader) enter as
 * included (line WQA's D16, Owner Q2=B). Header offsets rise from record to record, so each key's offset is looked up in the
 * table, and only a record at that offset is read.
 */
export function excludedIndicesFor(table: RecordTable, excludedKeys: ReadonlySet<string>): readonly number[] {
  if (excludedKeys.size === 0) return [];
  const found: number[] = [];
  for (const key of excludedKeys) {
    const cut = key.indexOf('\0');
    const offset = Number(key.slice(0, cut));
    const id = key.slice(cut + 1);
    // The first record at or after the offset.
    let low = 0;
    let high = table.count;
    while (low < high) {
      const middle = (low + high) >>> 1;
      if (table.headerOffsets[middle]! < offset) low = middle + 1;
      else high = middle;
    }
    for (let i = low; i < table.count && table.headerOffsets[i] === offset; i++) {
      if (recordId(table, i) === id) found.push(i);
    }
  }
  return [...new Set(found)].sort((a, b) => a - b);
}

/** Rejects an index that is not in a table of `recordCount` records. */
export function checkRecordIndices(indices: readonly number[], recordCount: number): void {
  for (const index of indices) {
    if (!Number.isInteger(index) || index < 0 || index >= recordCount) {
      throw new RangeError(`record index ${index} is not in the record table (${recordCount} records)`);
    }
  }
}

/** Sorts and deduplicates record indices; rejects an index that is not in the table. */
export function normalizeExclusion(indices: readonly number[], recordCount: number): readonly number[] {
  checkRecordIndices(indices, recordCount);
  return Object.freeze([...new Set(indices)].sort((a, b) => a - b));
}

/** About how many bytes of IDs `recordsWithText` decodes at a time. */
const SEARCH_BLOCK_BYTES = 1 << 20;

/**
 * The indices of the records whose ID, in lower case, holds `text` (given in lower case), ascending: those of
 * `recordId(keys, i).toLowerCase().includes(text)`. The IDs are decoded and put in lower case a block at a time
 * (`recordIdsText`): lower case makes no LF and keeps each, and an LF ends a word as the end of a text does (the one rule of
 * lower case that looks at a letter's neighbours, final sigma), so each line of the block is its ID in lower case.
 */
export function recordsWithText(keys: Pick<RecordKeys, 'count' | 'idBytes' | 'idEnds'>, text: string): Uint32Array {
  if (text === '') return Uint32Array.from({ length: keys.count }, (_, i) => i);
  // No ID holds LF.
  if (text.includes('\n')) return new Uint32Array(0);
  let found = new Uint32Array(Math.min(keys.count, 1024));
  let foundCount = 0;
  for (let start = 0; start < keys.count; ) {
    const base = start === 0 ? 0 : keys.idEnds[start - 1]! + 1;
    let end = start + 1;
    while (end < keys.count && keys.idEnds[end]! - base < SEARCH_BLOCK_BYTES) end++;
    const block = recordIdsText(keys, start, end).toLowerCase();
    // Each match lies inside one line (`text` holds no LF): the record of that line is found, and the search goes on after it.
    let record = start;
    let lineStart = 0;
    for (let at = block.indexOf(text); at >= 0; at = block.indexOf(text, lineStart)) {
      let lineEnd = block.indexOf('\n', lineStart);
      while (lineEnd < at) {
        lineStart = lineEnd + 1;
        record++;
        lineEnd = block.indexOf('\n', lineStart);
      }
      if (foundCount === found.length) {
        const grown = new Uint32Array(Math.min(keys.count, 2 * found.length));
        grown.set(found);
        found = grown;
      }
      found[foundCount++] = record;
      lineStart = lineEnd + 1;
      record++;
    }
    start = end;
  }
  return found.slice(0, foundCount);
}

/**
 * For each query of a run, 1 where its name in the results (`recordName` as a query, with the IDs `shown` where the run has
 * them), in lower case, holds `text` (given in lower case), else 0.
 */
export function queriesWithText(keys: Pick<RecordKeys, 'count' | 'idBytes' | 'idEnds'>, text: string, shown?: ShownIds): Uint8Array {
  const marks = new Uint8Array(keys.count);
  const shownCount = Math.min(shown?.query.count ?? 0, keys.count);
  if (shown !== undefined) for (const i of recordsWithText(shown.query, text)) if (i < shownCount) marks[i] = 1;
  if (shownCount === keys.count) return marks;
  for (const i of recordsWithText(keys, text)) if (i >= shownCount) marks[i] = 1;
  // A record without a title is named by its number.
  for (let i = shownCount; i < keys.count; i++) {
    if (recordIdBytes(keys, i).length === 0) marks[i] = recordName('', 'query', i).toLowerCase().includes(text) ? 1 : 0;
  }
  return marks;
}

/** Marks of the records whose ID another record of the table has (`duplicateMarks`), kept for each table. */
const duplicates = new WeakMap<RecordTable, Uint8Array>();

/**
 * For each record of the table, 1 where another record has its ID, else 0. Records are told apart by their index in the record
 * table, never by ID (design §2.1: duplicate IDs keep an internal ID). One pass over the IDs: a slot of each ID's hash leads to
 * the records before it, and the IDs of those of the same hash are compared (`sameRecordId`), so two IDs are one where their
 * strings are. IDs of the same string have the same hash (below), so the kept hashes tell most others apart without reading
 * an ID again.
 */
export function duplicateMarks(table: RecordTable): Uint8Array {
  const known = duplicates.get(table);
  if (known !== undefined) return known;
  const marks = new Uint8Array(table.count);
  // Open addressing: slots of record index + 1 (0 is a free slot), half as many again as the records.
  const size = Math.ceil(1.5 * table.count) + 1;
  const slots = new Uint32Array(size);
  const hashes = new Uint32Array(table.count);
  for (let i = 0; i < table.count; i++) {
    const bytes = recordIdBytes(table, i);
    // FNV-1a over an ASCII ID's bytes, else over its text's UTF-16 units: IDs of the same text get the same hash, also where
    // their bytes are not UTF-8 (which the engine does not write) and differ. An ASCII ID's bytes are its text's units.
    let hash = 0x811c9dc5;
    let ascii = true;
    for (let at = 0; at < bytes.length; at++) {
      if (bytes[at]! >= 0x80) ascii = false;
      hash = Math.imul(hash ^ bytes[at]!, 0x01000193);
    }
    if (!ascii) {
      hash = 0x811c9dc5;
      const text = recordId(table, i);
      for (let at = 0; at < text.length; at++) hash = Math.imul(hash ^ text.charCodeAt(at), 0x01000193);
    }
    hash >>>= 0;
    hashes[i] = hash;
    let slot = hash % size;
    for (;;) {
      const held = slots[slot]!;
      if (held === 0) {
        slots[slot] = i + 1;
        break;
      }
      if (hashes[held - 1] === hash && sameRecordId(table, held - 1, table, i)) {
        marks[held - 1] = 1;
        marks[i] = 1;
        break;
      }
      slot = slot + 1 === size ? 0 : slot + 1;
    }
  }
  duplicates.set(table, marks);
  return marks;
}

/** The number of records whose ID another record of the table has. */
export function duplicateCount(table: RecordTable): number {
  let count = 0;
  for (const mark of duplicateMarks(table)) count += mark;
  return count;
}

/**
 * The name of a record in extraction headers, on one line: its ID, or for a record without one the name of its place:
 * `Query_K` or `Subject_K`, the local IDs that BLAST gives them (outfmt 6 has `unnamed` for such a subject), `gnl|BL_ORD_ID|OID` in a database.
 * Here and not in extraction.ts, which loads with the first file only: the Candidates tab shows it.
 */
export function recordLabel(id: string, place: { readonly role: InputRole; readonly position: number; readonly source: InputRole | 'database' }): string {
  if (id !== '') return id.replace(/\p{Cc}/gu, ' ');
  if (place.source === 'database') return `gnl|BL_ORD_ID|${place.position}`;
  return `${place.role === 'query' ? 'Query' : 'Subject'}_${place.position + 1}`;
}
