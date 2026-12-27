import type { FastaParserKind, FastaReader, IndexedRecord, InputRole, RecordKey, SequenceKind, ShownIds } from 'losat/domain';
import { withUnit } from './units';
// Datasets (plan §5.2, §5.4): the record table of one source FASTA, and immutable
// revisions of it that say which records a run uses. The record fields are those of the
// ABI v2 *scan* response (docs/web/abi_v2.md §9), except its residue counts: the data layer
// keeps of them only the kind that they suggest (DataService.indexSource).

export interface DatasetRecord extends Omit<IndexedRecord, 'residue_counts'> {
  /** The kind that the record's residues suggest (`estimateKind`); absent for a record without letters. */
  readonly kind?: SequenceKind;
}

/**
 * An immutable view of one source: its record table and the records that runs leave out.
 * Changing the selection creates a new revision (plan §5.2).
 */
export interface DatasetRevision {
  readonly revisionId: string;
  readonly sourceId: string;
  readonly parser: FastaParserKind;
  readonly records: readonly DatasetRecord[];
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

/**
 * Whether the reading of the revision ends with the reader's error (`DatasetRevision.readerError`): a run reads no record after
 * it, and a Combined input reads no source after it (`DataService.assembleRunInput`, line WQA's D10, 2026-11-19). The one test of
 * that: the draft's `readSources`, `sourcesBefore` and `queryEndBefore` use it.
 */
export function endsInput(revision: DatasetRevision | undefined): boolean {
  return revision?.readerError !== undefined;
}

export function includedRecords(revision: DatasetRevision): readonly DatasetRecord[] {
  const excluded = new Set(revision.excluded);
  return revision.records.filter((record) => !excluded.has(record.index));
}

/**
 * The name of a run input's record in the results: the ID that the run's outputs show for it where
 * the engine read the IDs of the deflines (`shown`, -parse_deflines: `AB000001.1` of
 * `>gb|AB000001.1| ...`; line WQA's sweep, D7, 2026-11-19), else its ID, or for a record without a
 * title the name of NCBI's tabular outputs, `Query_N` or `Subject_N` (N its number in the run input).
 */
export function recordName(id: string, role: 'query' | 'subject', index: number, shown?: ShownIds): string {
  const parsed = shown?.[role][index];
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

/**
 * Tells, of each subject record of a run, the query record whose letters the results show for it: undefined where the
 * run did not find the subject as a query, null where it did and its queries do not tell which one (none, or several,
 * of the shown ID and length), so that the subject's letters cannot be extracted. The queries are looked through once.
 */
export function foundQueries(queries: readonly RecordKey[], shown: ShownIds | undefined): (subject: number) => number | null | undefined {
  const lengths = shown?.subjectLengths;
  if (shown === undefined || lengths === undefined) return () => undefined;
  const nameOf = (id: string | undefined, length: number | undefined): string => `${length} ${id}`;
  let found: Map<string, number | null> | undefined;
  return (subject) => {
    const length = lengths[subject];
    if (length === undefined) return undefined;
    if (found === undefined) {
      found = new Map();
      for (const [q, id] of shown.query.entries()) {
        const name = nameOf(id, queries[q]?.length);
        found.set(name, found.has(name) ? null : q);
      }
    }
    return found.get(nameOf(shown.subject[subject], length)) ?? null;
  };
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
 * Ascending indices of the records in `records` whose exclusion key is in `excludedKeys`.
 * Records not in `excludedKeys` (including records newly parsed by another reader) enter as
 * included (line WQA's D16, Owner Q2=B).
 */
export function excludedIndicesFor(
  records: ReadonlyArray<Pick<DatasetRecord, 'index' | 'header_offset' | 'id'>>,
  excludedKeys: ReadonlySet<string>,
): readonly number[] {
  if (excludedKeys.size === 0) return [];
  return records.filter((record) => excludedKeys.has(recordExclusionKey(record))).map((record) => record.index);
}

/** Sorts and deduplicates record indices; rejects an index that is not in the table. */
export function normalizeExclusion(indices: readonly number[], recordCount: number): readonly number[] {
  for (const index of indices) {
    if (!Number.isInteger(index) || index < 0 || index >= recordCount) {
      throw new RangeError(`record index ${index} is not in the record table (${recordCount} records)`);
    }
  }
  return Object.freeze([...new Set(indices)].sort((a, b) => a - b));
}

/**
 * The IDs that more than one record of the list has. Records are told apart by their
 * index in the record table, never by ID (design §2.1: duplicate IDs keep an internal ID).
 */
export function duplicateIds(records: ReadonlyArray<{ readonly id: string }>): ReadonlySet<string> {
  const seen = new Set<string>();
  const duplicates = new Set<string>();
  for (const { id } of records) {
    if (seen.has(id)) duplicates.add(id);
    else seen.add(id);
  }
  return duplicates;
}

/**
 * The name of a record in extraction headers, on one line: its ID, or for a record without one the name of its place:
 * `Query_K` or `Subject_K`, the local IDs that BLAST gives them (outfmt 6 has `unnamed` for such a subject), `gnl|BL_ORD_ID|OID` in a database.
 * Here and not in extraction.ts, which loads on the first Download only: the Candidates tab shows it.
 */
export function recordLabel(id: string, place: { readonly role: InputRole; readonly position: number; readonly source: InputRole | 'database' }): string {
  if (id !== '') return id.replace(/\p{Cc}/gu, ' ');
  if (place.source === 'database') return `gnl|BL_ORD_ID|${place.position}`;
  return `${place.role === 'query' ? 'Query' : 'Subject'}_${place.position + 1}`;
}
