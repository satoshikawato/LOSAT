// The results screen's view of a run (plan §5.7, docs/web/results_columns.md): the HSPs of
// each query grouped by subject in the engine's order, sorting and filtering with the
// engine's values, the limits that a query may have reached, and the orientation of an
// HSP. Nothing here computes or formats a BLAST value.
import type { ResolvedDefault, SequenceKind } from 'losat/domain';
import { optionValue } from './argv';
import { strandOf, type HspTable } from './hsp-table';
import { taskDefault } from './parameters';
import type { SubjectValues } from './subject-values';

export interface SubjectGroup {
  /** 0-based record index of the subject in the run's subject input. */
  readonly sIdx: number;
  /** Table rows of the subject's HSPs in this query, in the engine's order (rank). */
  readonly rows: readonly number[];
}

export interface OccurrenceGroup {
  /** 1-based pattern occurrence in the query (NCBI's `Significant alignments for pattern occurrence N`). */
  readonly occurrence: number;
  /** 1-based position of the occurrence in the query, as outfmt 0 writes it (`at position P`). */
  readonly position?: number;
  /** Subjects in the engine's order: the order of their first HSPs in this occurrence's result, its description table's (none for an occurrence without HSPs). */
  readonly subjects: readonly SubjectGroup[];
  readonly hspCount: number;
}

export interface RoundGroup {
  /** 1-based PSI-BLAST iteration round, or 0 for searches without rounds. */
  readonly round: number;
  /** Subjects in the engine's order: the order of their first HSPs in this round. */
  readonly subjects: readonly SubjectGroup[];
  readonly hspCount: number;
  /**
   * psiblast's PHI-BLAST round: the result of each occurrence of the pattern in the query, in the query's order, each
   * with a description table of its own as in NCBI's outfmt 0 (a subject can be in more than one; an occurrence without
   * HSPs has an empty one); empty in other rounds.
   */
  readonly occurrences: readonly OccurrenceGroup[];
}

export interface QueryGroup {
  /** 0-based record index of the query in the run's query input. */
  readonly qIdx: number;
  /** Rounds of this query in ascending round order (one entry with round 0 for searches without rounds). */
  readonly rounds: readonly RoundGroup[];
  /** Subjects of the default (last) round, in the engine's order: the order of their first HSPs. */
  readonly subjects: readonly SubjectGroup[];
  /** HSP count of the default (last) round. */
  readonly hspCount: number;
}

export interface ResultIndex {
  readonly table: HspTable;
  /** The queries that have HSPs; a query without HSPs has no group. */
  readonly queries: ReadonlyMap<number, QueryGroup>;
}

/** Returns the requested round of `query`, or its default (last) round when `round` is omitted. */
export function queryRound(query: QueryGroup | undefined, round?: number): RoundGroup | undefined {
  if (query === undefined || query.rounds.length === 0) return undefined;
  if (round === undefined) return query.rounds[query.rounds.length - 1];
  return query.rounds.find((entry) => entry.round === round) ?? query.rounds[query.rounds.length - 1];
}

/**
 * The query positions that the pictures (the Graphic Summary's bar, the Dot Plot's query axis) of the query `qIdx` in its
 * round `round` (`queryRound`) span: `length`, the query's; for a query without letters (psiblast's PHI-BLAST results under
 * a record of length 0, whose HSPs lie on the query searched with it), up to the last position of the round's HSPs, so that
 * they are drawn inside the picture. At least 1.
 */
export function querySpan(index: ResultIndex | undefined, qIdx: number | undefined, round: number | undefined, length: number): number {
  if (length > 0) return length;
  if (index === undefined || qIdx === undefined) return 1;
  const { table } = index;
  let last = 1;
  for (const subject of queryRound(index.queries.get(qIdx), round)?.subjects ?? []) for (const row of subject.rows) last = Math.max(last, table.qStart[row]!, table.qEnd[row]!);
  return last;
}

/** Groups the rows of the table by query, then by round, then by subject, in the order of the HSP index. */
export function buildResultIndex(table: HspTable): ResultIndex {
  const order = Array.from({ length: table.count }, (_, row) => row).sort((a, b) => table.index[a]! - table.index[b]!);
  const queries = new Map<
    number,
    Map<
      number,
      {
        round: number;
        subjects: Map<number, { sIdx: number; rows: number[] }>;
        hspCount: number;
        occurrences: Map<number, { subjects: Map<number, { sIdx: number; rows: number[] }>; hspCount: number }>;
        positions: readonly number[] | undefined;
      }
    >
  >();
  for (const row of order) {
    const qIdx = table.qIdx[row]!;
    let byRound = queries.get(qIdx);
    if (byRound === undefined) {
      byRound = new Map();
      queries.set(qIdx, byRound);
    }
    const round = table.round[row]!;
    let roundGroup = byRound.get(round);
    if (roundGroup === undefined) {
      roundGroup = { round, subjects: new Map(), hspCount: 0, occurrences: new Map(), positions: undefined };
      byRound.set(round, roundGroup);
    }
    const sIdx = table.sIdx[row]!;
    let subject = roundGroup.subjects.get(sIdx);
    if (subject === undefined) {
      subject = { sIdx, rows: [] };
      roundGroup.subjects.set(sIdx, subject);
    }
    subject.rows.push(row);
    roundGroup.hspCount++;
    const number = table.occurrence[row]!;
    if (number > 0) {
      roundGroup.positions ??= table.patternPositions.get(row);
      let occurrence = roundGroup.occurrences.get(number);
      if (occurrence === undefined) {
        occurrence = { subjects: new Map(), hspCount: 0 };
        roundGroup.occurrences.set(number, occurrence);
      }
      let inOccurrence = occurrence.subjects.get(sIdx);
      if (inOccurrence === undefined) {
        inOccurrence = { sIdx, rows: [] };
        occurrence.subjects.set(sIdx, inOccurrence);
      }
      inOccurrence.rows.push(row);
      occurrence.hspCount++;
    }
  }
  const frozen = new Map<number, QueryGroup>();
  for (const [qIdx, byRound] of queries) {
    const rounds = [...byRound.values()]
      .sort((a, b) => a.round - b.round)
      .map((entry) =>
        Object.freeze({
          round: entry.round,
          subjects: frozenSubjects(entry.subjects),
          hspCount: entry.hspCount,
          occurrences: frozenOccurrences(entry.occurrences, entry.positions),
        }),
      );
    const last = rounds[rounds.length - 1]!;
    frozen.set(
      qIdx,
      Object.freeze({
        qIdx,
        rounds: Object.freeze(rounds),
        subjects: last.subjects,
        hspCount: last.hspCount,
      }),
    );
  }
  return Object.freeze({ table, queries: frozen });
}

/**
 * The occurrences of a PHI-BLAST round: every occurrence of the pattern that the records give the positions of (those
 * without HSPs included, as outfmt 0 writes an empty table for them), else those with HSPs, by their number.
 */
function frozenOccurrences(
  occurrences: Map<number, { subjects: Map<number, { sIdx: number; rows: number[] }>; hspCount: number }>,
  positions: readonly number[] | undefined,
): readonly OccurrenceGroup[] {
  const numbers =
    positions === undefined ? [...occurrences.keys()].sort((a, b) => a - b) : positions.map((_, at) => at + 1);
  return Object.freeze(
    numbers.map((occurrence) => {
      const group = occurrences.get(occurrence);
      return Object.freeze({
        occurrence,
        ...(positions?.[occurrence - 1] === undefined ? {} : { position: positions[occurrence - 1] }),
        subjects: group === undefined ? Object.freeze([]) : frozenSubjects(group.subjects),
        hspCount: group?.hspCount ?? 0,
      });
    }),
  );
}

function frozenSubjects(subjects: Map<number, { sIdx: number; rows: number[] }>): readonly SubjectGroup[] {
  return Object.freeze([...subjects.values()].map((s) => Object.freeze({ sIdx: s.sIdx, rows: Object.freeze(s.rows) })));
}

// --- sorting with engine values ---------------------------------------------------------------

export type SubjectSortKey = 'order' | 'max_score' | 'total_score' | 'query_cover' | 'e_value' | 'percent_identity' | 'length';
export type HspSortKey = 'rank' | 'bitScore' | 'eValue' | 'qStart' | 'sStart';

export interface SortSpec<K extends string> {
  readonly key: K;
  readonly descending: boolean;
}

/**
 * Sorts subjects by a value of NCBI's description table (`values`, the numbers of stream 15) or
 * their record length. Subjects without the value come last in both directions; ties keep the
 * engine's order.
 */
export function sortSubjects(
  subjects: readonly SubjectGroup[],
  sort: SortSpec<SubjectSortKey>,
  table: HspTable,
  subjectLength: (sIdx: number) => number,
  values: ReadonlyMap<number, SubjectValues>,
): readonly SubjectGroup[] {
  const { key } = sort;
  if (key === 'order' && !sort.descending) return subjects;
  const value = (subject: SubjectGroup): number | null => {
    if (key === 'order') return table.index[subject.rows[0]!]!;
    if (key === 'length') return subjectLength(subject.sIdx);
    return values.get(subject.sIdx)?.[key] ?? null;
  };
  return stableSort(subjects, value, sort.descending, (s) => table.index[s.rows[0]!]!);
}

/** Sorts the rows of HSPs by an engine value. Ties keep the engine's order. */
export function sortHsps(rows: readonly number[], sort: SortSpec<HspSortKey>, table: HspTable): readonly number[] {
  if (sort.key === 'rank' && !sort.descending) return rows;
  const column = {
    rank: table.rank,
    bitScore: table.bitScore,
    eValue: table.eValue,
    qStart: table.qStart,
    sStart: table.sStart,
  }[sort.key];
  return stableSort(rows, (row) => column[row]!, sort.descending, (row) => table.index[row]!);
}

function stableSort<T>(items: readonly T[], value: (item: T) => number | null, descending: boolean, order: (item: T) => number): T[] {
  const sign = descending ? -1 : 1;
  return [...items].sort((a, b) => {
    const va = value(a);
    const vb = value(b);
    if (va !== vb) {
      if (va === null) return 1;
      if (vb === null) return -1;
      return va < vb ? -sign : sign;
    }
    return order(a) - order(b);
  });
}

// --- view filters (ViewState) -------------------------------------------------------------------

/** Filters of the view (design §11.2). They change what is shown, never the search. */
export interface ViewFilters {
  /** Shows HSPs whose E value is at most this. */
  readonly maxEValue?: number;
  /** Shows HSPs whose bit score is at least this. */
  readonly minBitScore?: number;
  /** Shows subjects whose ID contains this text (case-insensitive). */
  readonly subjectText?: string;
  /** Lists only the queries that have HSPs. */
  readonly queriesWithHitsOnly?: boolean;
  /** Lists only the queries whose ID contains this text (case-insensitive). */
  readonly queryText?: string;
}

export const NO_FILTERS: ViewFilters = Object.freeze({});

export function hasHspFilters(filters: ViewFilters): boolean {
  return filters.maxEValue !== undefined || filters.minBitScore !== undefined || (filters.subjectText ?? '') !== '';
}

export interface FilteredQuery {
  /** Subjects with at least one HSP that passes, with only the HSPs that pass. */
  readonly subjects: readonly SubjectGroup[];
  readonly hiddenSubjects: number;
  readonly hiddenHsps: number;
}

/**
 * Applies the HSP filters to one query. `scores` are the E values and bit scores that the
 * filters compare: the ones that the rows show (shownScores). `subjectIds(subject)` gives the
 * texts that the text filter searches, only names that the results show for the subject: its
 * outfmt 6 `sseqid` and, for a record of the run's subject input, the record's name (`recordName`:
 * `Subject_N` for a record without an ID). A database's subject has its `sseqid` alone.
 */
export function filterQuery(
  query: Pick<RoundGroup, 'subjects'>,
  filters: ViewFilters,
  scores: Pick<HspTable, 'eValue' | 'bitScore'>,
  subjectIds: (subject: SubjectGroup) => readonly string[],
): FilteredQuery {
  if (!hasHspFilters(filters)) return { subjects: query.subjects, hiddenSubjects: 0, hiddenHsps: 0 };
  const text = (filters.subjectText ?? '').toLowerCase();
  const subjects: SubjectGroup[] = [];
  let hiddenHsps = 0;
  for (const subject of query.subjects) {
    if (text !== '' && !subjectIds(subject).some((id) => id.toLowerCase().includes(text))) {
      hiddenHsps += subject.rows.length;
      continue;
    }
    const rows = subject.rows.filter(
      (row) =>
        (filters.maxEValue === undefined || scores.eValue[row]! <= filters.maxEValue) &&
        (filters.minBitScore === undefined || scores.bitScore[row]! >= filters.minBitScore),
    );
    hiddenHsps += subject.rows.length - rows.length;
    if (rows.length > 0) subjects.push(rows.length === subject.rows.length ? subject : { sIdx: subject.sIdx, rows });
  }
  return { subjects, hiddenSubjects: query.subjects.length - subjects.length, hiddenHsps };
}

// --- limits that a query may have reached -----------------------------------------------------------

export interface HitLimits {
  /** Subjects kept per query (-max_target_seqs, -num_alignments or the engine's described default). */
  readonly maxTargetSeqs?: number;
  /** The option that sets `maxTargetSeqs` where it is not -max_target_seqs (the tabular formats' -num_alignments). */
  readonly subjectFlag?: '-num_alignments';
  /** HSPs kept per subject (-max_hsps), if set. */
  readonly maxHsps?: number;
  /**
   * What outfmt 0 does with the run's -num_descriptions / -num_alignments; only where one of them is
   * given. `alignments` is the number of subjects per query whose alignments outfmt 0 shows, `hitList`
   * the size of its hit list (the larger of the two numbers), and `separate` whether that is not the
   * tabular formats' size, so that the run searched twice and outfmt 0 has a hit list of its own.
   */
  readonly outfmt0?: {
    readonly alignments?: number;
    readonly hitList?: number;
    readonly separate: boolean;
  };
  /**
   * -sorthits is given: outfmt 0 orders its hit list by that key (BLAST+'s description table and
   * alignments), so the subjects whose alignments it shows are the first ones in that order, not
   * the first ones in the engine's order ("#").
   */
  readonly sorted?: true;
}

/** The parts of the engine's description of an option that the limits read. */
export interface DescribedOption {
  readonly flag: string;
  readonly defaultValue?: string;
  /** The values that the engine resolves for the option by task (`describe`'s `defaults`). */
  readonly resolvedDefault?: Pick<ResolvedDefault, 'byTask'>;
}

const countOf = (text: string | undefined): number | undefined =>
  text !== undefined && /^\s*\+?\d+\s*$/.test(text) ? Number.parseInt(text, 10) : undefined;

/**
 * The default of an option for the run's task from its description (`taskDefault`, the search
 * form's): the value that the engine resolves for the task, else NCBI's default. The hit list
 * options have no default in NCBI's table (BLAST+ tells them given from not given), so the
 * engine's resolution gives theirs (500, 250).
 */
const describedDefaultOf = (described: readonly DescribedOption[], flag: string, task: string): number | undefined => {
  const option = described.find((o) => o.flag === flag);
  return countOf(option === undefined ? undefined : taskDefault(option, task));
};

/** Whether the argv gives `flag`, as `-flag value` or `-flag=value`. */
export const flagGiven = (argv: readonly string[], flag: string): boolean =>
  argv.some((word) => word === flag || word.startsWith(`${flag}=`));

/**
 * The hit limits of a run from its argv (read as the engine reads it, `optionValue`); where the argv
 * does not set -max_target_seqs, from the default that the engine describes for the run's task
 * (`RunSnapshot.task`, resolved once when the run was queued, the one task of the run's names and
 * label; `taskDefault`). A limit that cannot be read is left out, so nothing is claimed about it:
 * also a default by task of a run whose task is not known (the engine could not describe the
 * program when the run was queued).
 *
 * The sizes follow BLAST+ (`blast_args.cpp:2894-2973`; the adapter searches once for each
 * distinct hit list size, abi_v2.md §7): the tabular formats keep -max_target_seqs, else
 * -num_alignments, else the default of -max_target_seqs, subjects per query, and those are
 * the HSP records and the results screen. Outfmt 0 keeps -max_target_seqs, or the larger of
 * -num_descriptions (500) and -num_alignments (250) where either is given, and shows the
 * alignments of the first -num_alignments subjects.
 */
export function hitLimits(argv: readonly string[], described: readonly DescribedOption[], task: string | undefined): HitLimits {
  // The run's task as `defaults` keys it ('' for a program without -task).
  const taskKey = task ?? '';
  const alignmentsGiven = flagGiven(argv, '-num_alignments') || flagGiven(argv, '-num_descriptions');
  const maxTargetSeqs = countOf(optionValue(argv, '-max_target_seqs'));
  const numAlignments = countOf(optionValue(argv, '-num_alignments'));
  const numDescriptions = countOf(optionValue(argv, '-num_descriptions'));
  const byAlignments = maxTargetSeqs === undefined && numAlignments !== undefined;
  const tabular = maxTargetSeqs ?? numAlignments ?? describedDefaultOf(described, '-max_target_seqs', taskKey);
  const maxHsps = countOf(optionValue(argv, '-max_hsps'));
  let outfmt0: HitLimits['outfmt0'];
  if (alignmentsGiven && maxTargetSeqs === undefined) {
    const descriptions = numDescriptions ?? describedDefaultOf(described, '-num_descriptions', taskKey);
    const alignments = numAlignments ?? describedDefaultOf(described, '-num_alignments', taskKey);
    const hitList = descriptions === undefined || alignments === undefined ? undefined : Math.max(descriptions, alignments);
    outfmt0 = {
      ...(alignments === undefined ? {} : { alignments }),
      ...(hitList === undefined ? {} : { hitList }),
      separate: hitList === undefined || tabular === undefined || hitList !== tabular,
    };
  }
  return {
    ...(tabular === undefined ? {} : { maxTargetSeqs: tabular }),
    ...(byAlignments ? { subjectFlag: '-num_alignments' as const } : {}),
    ...(maxHsps === undefined ? {} : { maxHsps }),
    ...(outfmt0 === undefined ? {} : { outfmt0 }),
    ...(flagGiven(argv, '-sorthits') ? { sorted: true as const } : {}),
  };
}

/**
 * The limits that the argv of a run with a search strategy file gives: those of its -max_target_seqs, -num_alignments and
 * -num_descriptions, which BLAST+ takes in place of the file's (`can_override`, blast_args.cpp:3698-3726), and the order of its
 * -sorthits, which BLAST+ takes too, with a warning that it does not (blast_args.cpp:3818, 2942-2944). Nothing is claimed where
 * the argv has none of them (the file's limits are not known here), nor of -max_hsps, which it does not take.
 */
export function hitLimitsOverStrategy(argv: readonly string[]): HitLimits {
  const { maxTargetSeqs, subjectFlag, outfmt0, sorted } = hitLimits(argv, [], undefined);
  return {
    ...(maxTargetSeqs === undefined ? {} : { maxTargetSeqs }),
    ...(subjectFlag === undefined ? {} : { subjectFlag }),
    ...(outfmt0 === undefined ? {} : { outfmt0 }),
    ...(sorted === undefined ? {} : { sorted }),
  };
}

// --- orientation ----------------------------------------------------------------------------------

export type Orientation = 'forward' | 'reverse' | 'unknown';

/**
 * Whether the HSP runs along both sequences in the same direction, from its strand on each
 * (`strandOf`). A BLASTN HSP of one letter has none, so its orientation is unknown from the
 * record (only the outfmt 0 section's Strand= line shows it).
 */
export function orientation(table: HspTable, row: number, kinds: { readonly query: SequenceKind; readonly subject: SequenceKind }): Orientation {
  const query = strandOf(table.qStart[row]!, table.qEnd[row]!, table.queryFrame[row]!, kinds.query);
  const subject = strandOf(table.sStart[row]!, table.sEnd[row]!, table.subjectFrame[row]!, kinds.subject);
  if (query === 'unknown' || subject === 'unknown') return 'unknown';
  return query === subject ? 'forward' : 'reverse';
}

// --- the window of the Alignments ------------------------------------------------------------------

/**
 * The positions [start, end) of a list of `count` items that a window shows around `position`: the
 * item and up to `reach` items on each side. The Alignments show the selected Range and 25 Ranges
 * before and after it, so that a pair of thousands of HSPs is not drawn at once
 * (docs/web/ncbi_ui_mapping.md "Alignments").
 */
export function windowAround(position: number, count: number, reach: number): { readonly start: number; readonly end: number } {
  if (count <= 0) return { start: 0, end: 0 };
  const at = Math.max(0, Math.min(count - 1, position));
  return { start: Math.max(0, at - reach), end: Math.min(count, at + reach + 1) };
}
