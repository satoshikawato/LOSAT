// Coordinates of records and HSPs (design §11.3, plan §5.7): the one place that turns the
// coordinates of an HSP record into intervals of the original record, and that applies flanks and
// the record's ends. The HSP record's coordinates are those that outfmt 6 writes (docs/web/abi_v2.md §8):
// 1-based, both ends included, start > end on the minus strand, in the letters of the record: the
// nucleotides of a translated sequence (the BLASTX query, the TBLASTN subject, both of TBLASTX;
// docs/web/results_columns.md), so a frame changes no coordinate here. Nothing here computes a
// BLAST value. Drawing transforms (the dot plot's view, plot-geometry.ts) stay with the drawing.
// Only the FASTA files of hits use these intervals, so this module loads with their writing, on
// the first Download (application/sequence-writing.ts).

/** An interval of a record: 1-based positions, both ends included, `from` <= `to`, on the record's forward strand. */
export interface Interval {
  readonly from: number;
  readonly to: number;
}

/** The coordinates of an HSP record on its subject (docs/web/abi_v2.md §8; `HspRecord` and `HspSummary` have them). */
export interface SubjectCoordinates {
  readonly s_start: number;
  readonly s_end: number;
}

export const intervalLength = (interval: Interval): number => interval.to - interval.from + 1;

/** "101-250": the record's positions, the smaller first. */
export const intervalText = (interval: Interval): string => `${interval.from}-${interval.to}`;

/** The positions of an HSP record on one sequence, the smaller first; the strand is dropped. */
export function interval(start: number, end: number): Interval {
  return start <= end ? { from: start, to: end } : { from: end, to: start };
}

/**
 * Letters added on each side of an interval, on the record's axis whatever the strand: `left`
 * toward position 1, `right` toward the record's end (design §11.4).
 */
export interface Flanks {
  readonly left: number;
  readonly right: number;
}

export const NO_FLANKS: Flanks = Object.freeze({ left: 0, right: 0 });

/** An interval cut to its record: what was asked for, and what the record has (design §11.4). */
export interface ClippedInterval {
  readonly requested: Interval;
  /** `requested` within 1 and the record's length. */
  readonly actual: Interval;
  readonly clippedLeft: boolean;
  readonly clippedRight: boolean;
}

export const isClipped = (clipped: ClippedInterval): boolean => clipped.clippedLeft || clipped.clippedRight;

/** Whether an interval is whole positions within a record of `length` letters. */
export function withinRecord(interval: Interval, length: number): boolean {
  const { from, to } = interval;
  return Number.isSafeInteger(from) && Number.isSafeInteger(to) && from >= 1 && from <= to && to <= length;
}

/**
 * Cuts an interval to a record of `length` letters. The interval must reach into the record
 * (an HSP's interval always does); an interval outside it is an error of the caller's data.
 */
export function clipToRecord(requested: Interval, length: number): ClippedInterval {
  if (!Number.isSafeInteger(length) || length < 1) throw new RangeError(`a record of ${length} letters has no interval`);
  if (!Number.isSafeInteger(requested.from) || !Number.isSafeInteger(requested.to) || requested.from > requested.to) {
    throw new RangeError(`${requested.from}-${requested.to} is not an interval`);
  }
  if (requested.to < 1 || requested.from > length) {
    throw new RangeError(`the interval ${intervalText(requested)} is outside the record of ${length} letters`);
  }
  return {
    requested: { from: requested.from, to: requested.to },
    actual: { from: Math.max(1, requested.from), to: Math.min(length, requested.to) },
    clippedLeft: requested.from < 1,
    clippedRight: requested.to > length,
  };
}

/** The interval with its flanks, cut to the record; `requested` keeps the flanks that the record does not have. */
export function flanked(interval: Interval, flanks: Flanks, length: number): ClippedInterval {
  for (const side of ['left', 'right'] as const) {
    const value = flanks[side];
    if (!Number.isSafeInteger(value) || value < 0) throw new RangeError(`the ${side} flank must be a whole number of letters, not ${value}`);
  }
  return clipToRecord({ from: interval.from - flanks.left, to: interval.to + flanks.right }, length);
}

/**
 * The positions that at least one of the intervals has, in ascending order: overlapping and touching intervals are one.
 * It says what to read of a record once for all its intervals, not what to write.
 */
export function covered(intervals: readonly Interval[]): readonly Interval[] {
  const out: { from: number; to: number }[] = [];
  for (const { from, to } of [...intervals].sort((a, b) => a.from - b.from)) {
    const last = out[out.length - 1];
    if (last !== undefined && from <= last.to + 1) last.to = Math.max(last.to, to);
    else out.push({ from, to });
  }
  return out;
}
