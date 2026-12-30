// The HSP records of a run loaded from a session file: they are checked as the JSON values that the file holds, before
// domain/hsp-table.ts makes typed arrays of them, which would wrap a number that is too large.
import { MOST_HSP_RECORDS, quoted, searchedRecords, type SessionManifest, type SessionRun } from './saved-session';

/** What the HSP records of a loaded run may name: its records and outputs, as the manifest gives them. */
export interface HspRecordBounds {
  /** HSP records of the run (`result.hitCount`). */
  readonly count: number;
  /** Query records that the run searched; absent where a search strategy file gave them. */
  readonly queries?: number;
  /** Subject records that the run searched; absent for a database, whose OIDs the records name, and where a search strategy file gave them. */
  readonly subjects?: number;
  /** Bytes of the run's outfmt 0 and outfmt 6. */
  readonly out0: number;
  readonly out6: number;
}

export function hspRecordBounds(manifest: SessionManifest, run: SessionRun): HspRecordBounds {
  const queries = searchedRecords(manifest, run, 'query');
  const subjects = searchedRecords(manifest, run, 'subject');
  return {
    count: run.result.hitCount,
    ...(queries === undefined ? {} : { queries }),
    ...(subjects === undefined ? {} : { subjects }),
    out0: run.blocks.out0,
    out6: run.blocks.out6,
  };
}

const isCount = (value: unknown): value is number => typeof value === 'number' && Number.isSafeInteger(value) && value >= 0;
const isFrame = (value: unknown) => value === null || (typeof value === 'number' && Number.isInteger(value) && value !== 0 && Math.abs(value) <= 3);
const isRange = (value: unknown, length: number) =>
  value === null || (Array.isArray(value) && value.length === 2 && isCount(value[0]) && isCount(value[1]) && value[0] <= value[1] && value[1] <= length);

/**
 * Checks the HSP records of a loaded run one by one, in the order of their lines (docs/web/abi_v2.md §8). `next` and
 * `finish` say why a record is not one that the run can have: a field that is missing or of the wrong type, an index
 * outside 0 to count - 1 or repeated, a query or subject record that the run does not have, a byte range outside its
 * output, or ranks of a query and round that are not exactly 0 to n - 1, as the engine writes them (the identity of an
 * HSP is its run, query, round and rank). Fields that the ABI may add later are left alone.
 */
export class HspRecordCheck {
  private records = 0;
  private readonly seen: Uint8Array;
  /** The ranks of each query record and round seen so far. */
  private readonly ranks = new Map<string, Set<number>>();

  constructor(private readonly bounds: HspRecordBounds) {
    this.seen = new Uint8Array(bounds.count);
  }

  /** Why the next record (the parsed JSON of its line) is not one that the run can have, or undefined. */
  next(value: unknown): string | undefined {
    const { count, out0, out6 } = this.bounds;
    const where = `HSP record ${++this.records}`;
    if (this.records > count) return `there are more HSP records than the ${count} that the manifest gives`;
    if (typeof value !== 'object' || value === null || Array.isArray(value)) return `${where} is not a JSON object`;
    const record = value as Record<string, unknown>;
    const wrong = (field: string, expected: string) =>
      record[field] === undefined ? `${where} has no ${field}` : `${where} has ${field} ${shown(record[field])}, not ${expected}`;
    for (const field of ['index', 'q_idx', 's_idx', 'rank']) if (!isCount(record[field])) return wrong(field, 'a whole number of 0 or more');
    const [index, q, s, rank] = [record.index, record.q_idx, record.s_idx, record.rank] as number[];
    if (index! >= count || this.seen[index!] === 1) return `${where} has an index that is outside 0 to ${count - 1} or repeated`;
    this.seen[index!] = 1;
    const outside = beyond(this.bounds, q!, s!);
    if (outside !== undefined) return `${where} ${outside}`;
    const round = record.round ?? 0;
    if (record.round !== undefined && record.round !== null && (!isCount(round) || round === 0 || round > MOST_HSP_RECORDS)) {
      return wrong('round', 'a round (a whole number of 1 or more)');
    }
    const list = round === 0 ? `query record ${q}` : `query record ${q} in round ${round as number}`;
    let ranks = this.ranks.get(list);
    if (ranks === undefined) this.ranks.set(list, (ranks = new Set()));
    if (rank! >= count) return `${where} has rank ${rank}, but the run has ${count} HSP records`;
    if (ranks.has(rank!)) return `${where} has a rank that another HSP of ${list} has`;
    ranks.add(rank!);
    for (const field of ['q_start', 'q_end', 's_start', 's_end']) {
      if (!isCount(record[field]) || record[field] === 0) return wrong(field, 'a coordinate (a whole number of 1 or more)');
    }
    for (const field of ['query_frame', 'subject_frame']) if (!isFrame(record[field])) return wrong(field, 'null or a frame of -3 to 3 other than 0');
    // The adapter writes null for a value that is not finite (web/adapter/src/json.rs `number`), so
    // a run that the engine wrote can hold it; refusing it would make a saved session unopenable.
    for (const field of ['raw_score', 'bit_score', 'e_value']) {
      if (record[field] !== null && (typeof record[field] !== 'number' || !Number.isFinite(record[field]))) return wrong(field, 'null or a number');
    }
    if (record.subject_length !== null && !isCount(record.subject_length)) return wrong('subject_length', 'null or a whole number of 0 or more');
    if (record.query_length !== undefined && record.query_length !== null && !isCount(record.query_length)) {
      return wrong('query_length', 'null or a whole number of 0 or more');
    }
    for (const field of ['query_aligned', 'subject_aligned']) {
      if (record[field] !== null && typeof record[field] !== 'string') return wrong(field, 'null or text');
    }
    if (!isRange(record.out6, out6)) return wrong('out6', `null or a byte range within the run's ${out6} bytes of outfmt 6`);
    for (const field of ['out0', 'out0_subject']) {
      if (!isRange(record[field], out0)) return wrong(field, `null or a byte range within the run's ${out0} bytes of outfmt 0`);
    }
    return undefined;
  }

  /** After the last record: why their count is not the manifest's, or undefined. */
  finish(): string | undefined {
    const { count } = this.bounds;
    if (this.records !== count) return `there are ${this.records} HSP records, but the manifest gives ${count}`;
    // Ranks are distinct, so they are 0 to n - 1 exactly when none is n or more.
    for (const [list, ranks] of this.ranks) {
      for (const rank of ranks) {
        if (rank >= ranks.size) return `the ranks of the HSP records of ${list} are not 0 to ${ranks.size - 1} (there is a rank ${rank})`;
      }
    }
    return undefined;
  }
}

/** Why no record of the run is of query `q` and subject `s`, or undefined. */
function beyond({ queries, subjects }: HspRecordBounds, q: number, s: number): string | undefined {
  if (q >= (queries ?? MOST_HSP_RECORDS)) return `names query record ${q}, but the run has ${queries ?? 'no such'} query records`;
  if (subjects === undefined) return s > MOST_HSP_RECORDS ? `names subject ${s} of the database, which no database has` : undefined;
  return s >= subjects ? `names subject record ${s}, but the run has ${subjects} subject records` : undefined;
}

const VALUES = ['max_score', 'total_score', 'query_cover', 'e_value', 'percent_identity'];

/** Why the parsed JSON of line `line` of stream 15 is not the values of a subject of the run (docs/web/abi_v2.md §8), or undefined. */
export function subjectScoresProblem(value: unknown, line: number, bounds: HspRecordBounds): string | undefined {
  const where = `subject line ${line}`;
  if (typeof value !== 'object' || value === null || Array.isArray(value)) return `${where} is not a JSON object`;
  const row = value as Record<string, unknown>;
  const wrong = (field: string, of: unknown, expected: string) => (of === undefined ? `${where} has no ${field}` : `${where} has ${field} ${shown(of)}, not ${expected}`);
  for (const field of ['q_idx', 's_idx']) if (!isCount(row[field])) return wrong(field, row[field], 'a whole number of 0 or more');
  const outside = beyond(bounds, row.q_idx as number, row.s_idx as number);
  if (outside !== undefined) return `${where} ${outside}`;
  for (const field of ['round', 'occurrence']) if (row[field] !== undefined && (!isCount(row[field]) || row[field] === 0)) return wrong(field, row[field], 'a whole number of 1 or more');
  for (const field of VALUES) if (row[field] !== null && (typeof row[field] !== 'number' || !Number.isFinite(row[field]))) return wrong(field, row[field], 'null or a number');
  if (row.text === null) return undefined;
  if (typeof row.text !== 'object' || Array.isArray(row.text)) return wrong('text', row.text, 'null or a JSON object');
  const text = row.text as Record<string, unknown>;
  for (const field of VALUES) if (typeof text[field] !== 'string') return wrong(`text.${field}`, text[field], 'text');
  return undefined;
}

/** A JSON value in a message: its first 40 characters. */
function shown(value: unknown): string {
  if (typeof value === 'string') return quoted(value);
  // JSON.parse makes a number too large for a double Infinity, which JSON.stringify would write as null.
  const text = typeof value === 'number' && !Number.isFinite(value) ? String(value) : (JSON.stringify(value) ?? String(value));
  return text.length > 40 ? `${text.slice(0, 40)}…` : text;
}
