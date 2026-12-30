// The HSP records of a run as columns (plan §5.7, design §10.2): the small fields of every
// HSP record (docs/web/abi_v2.md §8) in typed arrays, without the aligned sequences. The
// results screen sorts with these engine values (its E value and bit score filters read the
// values that the outfmt 6 rows show, outfmt6.ts) and reads the text it shows
// from the byte ranges (`out6`, `out0`, `out0_subject`) of the stored outputs. The Data
// worker builds the table and transfers its buffers, so a run with many HSPs never becomes
// an array of objects on the UI thread. How an HSP's coordinates and frames read (`strandOf`,
// `translates`) is told here once, for the results' views and the intervals of coordinates.ts.
import type { ProgramId, SequenceKind } from 'losat/domain';

/** The fields of an HSP record that the table keeps (the names of `HspRecord`). */
export interface HspSummary {
  readonly index: number;
  readonly q_idx: number;
  readonly s_idx: number;
  readonly rank: number;
  readonly raw_score: number;
  readonly bit_score: number;
  readonly e_value: number;
  readonly q_start: number;
  readonly q_end: number;
  readonly s_start: number;
  readonly s_end: number;
  readonly query_frame: number | null;
  readonly subject_frame: number | null;
  readonly query_length?: number | null;
  readonly subject_length?: number | null;
  readonly out6: readonly [number, number] | null;
  readonly out0: readonly [number, number] | null;
  readonly out0_subject: readonly [number, number] | null;
  readonly round?: number | null;
  /** psiblast's PHI-BLAST round: the pattern occurrence (1-based) whose result holds the HSP (abi_v2.md §8). */
  readonly occurrence?: number | null;
  /** With `occurrence`: the 1-based query positions of every occurrence of the pattern, as outfmt 0 writes them (abi_v2.md §8). */
  readonly occurrences?: readonly number[] | null;
}

/**
 * Row `i` of every column is the HSP with `index[i]`, in the order of the records (the
 * final hit list of the run). Frames are 0 where the record has none; ranges are -1 where
 * the record has none. Byte offsets may exceed 2^32 and stay below 2^53 (Float64Array).
 */
export interface HspTable {
  readonly count: number;
  readonly index: Int32Array;
  readonly qIdx: Int32Array;
  readonly sIdx: Int32Array;
  readonly rank: Int32Array;
  readonly rawScore: Float64Array;
  readonly bitScore: Float64Array;
  readonly eValue: Float64Array;
  readonly qStart: Float64Array;
  readonly qEnd: Float64Array;
  readonly sStart: Float64Array;
  readonly sEnd: Float64Array;
  readonly queryFrame: Int8Array;
  readonly subjectFrame: Int8Array;
  /** Query sequence length reported by the engine (used for `-in_pssm`/`-in_msa` runs that have no FASTA query records). */
  readonly queryLength: Float64Array;
  /** Subject sequence length reported by the engine (used for `-db` runs that have no FASTA subject records). */
  readonly subjectLength: Float64Array;
  readonly out6Start: Float64Array;
  readonly out6End: Float64Array;
  readonly out0Start: Float64Array;
  readonly out0End: Float64Array;
  readonly out0SubjectStart: Float64Array;
  readonly out0SubjectEnd: Float64Array;
  /** 1-based PSI-BLAST iteration round, or 0 for single-round searches. */
  readonly round: Int32Array;
  /** 1-based pattern occurrence of a PHI-BLAST round's HSP (NCBI's table per occurrence), 0 for the others. */
  readonly occurrence: Int32Array;
  /** The query positions of every pattern occurrence (`occurrences`), by the row of each PHI-BLAST HSP that gives them. */
  readonly patternPositions: ReadonlyMap<number, readonly number[]>;
}

export function hspTable(records: readonly HspSummary[]): HspTable {
  const count = records.length;
  const patternPositions = new Map<number, readonly number[]>();
  const table = {
    count,
    index: new Int32Array(count),
    qIdx: new Int32Array(count),
    sIdx: new Int32Array(count),
    rank: new Int32Array(count),
    rawScore: new Float64Array(count),
    bitScore: new Float64Array(count),
    eValue: new Float64Array(count),
    qStart: new Float64Array(count),
    qEnd: new Float64Array(count),
    sStart: new Float64Array(count),
    sEnd: new Float64Array(count),
    queryFrame: new Int8Array(count),
    subjectFrame: new Int8Array(count),
    queryLength: new Float64Array(count),
    subjectLength: new Float64Array(count),
    out6Start: new Float64Array(count),
    out6End: new Float64Array(count),
    out0Start: new Float64Array(count),
    out0End: new Float64Array(count),
    out0SubjectStart: new Float64Array(count),
    out0SubjectEnd: new Float64Array(count),
    round: new Int32Array(count),
    occurrence: new Int32Array(count),
    patternPositions,
  };
  records.forEach((record, i) => {
    table.index[i] = record.index;
    table.qIdx[i] = record.q_idx;
    table.sIdx[i] = record.s_idx;
    table.rank[i] = record.rank;
    table.rawScore[i] = record.raw_score;
    table.bitScore[i] = record.bit_score;
    table.eValue[i] = record.e_value;
    table.qStart[i] = record.q_start;
    table.qEnd[i] = record.q_end;
    table.sStart[i] = record.s_start;
    table.sEnd[i] = record.s_end;
    table.queryFrame[i] = record.query_frame ?? 0;
    table.subjectFrame[i] = record.subject_frame ?? 0;
    table.queryLength[i] = record.query_length ?? 0;
    table.subjectLength[i] = record.subject_length ?? 0;
    table.out6Start[i] = record.out6?.[0] ?? -1;
    table.out6End[i] = record.out6?.[1] ?? -1;
    table.out0Start[i] = record.out0?.[0] ?? -1;
    table.out0End[i] = record.out0?.[1] ?? -1;
    table.out0SubjectStart[i] = record.out0_subject?.[0] ?? -1;
    table.out0SubjectEnd[i] = record.out0_subject?.[1] ?? -1;
    table.round[i] = record.round ?? 0;
    table.occurrence[i] = record.occurrence ?? 0;
    if (record.occurrences != null) patternPositions.set(i, record.occurrences);
  });
  return table;
}

/** A byte range [start, end) of a stored output, or undefined where the record has none. */
export type ByteRange = readonly [number, number];

const range = (start: Float64Array, end: Float64Array, row: number): ByteRange | undefined =>
  start[row]! < 0 ? undefined : [start[row]!, end[row]!];

export const out6Range = (table: HspTable, row: number) => range(table.out6Start, table.out6End, row);
export const out0Range = (table: HspTable, row: number) => range(table.out0Start, table.out0End, row);
export const out0SubjectRange = (table: HspTable, row: number) =>
  range(table.out0SubjectStart, table.out0SubjectEnd, row);

/** "3.2": the query record + 1 and the HSP rank + 1 (the HSP's place in the results). */
export const hspLabel = (qIdx: number, rank: number): string => `${qIdx + 1}.${rank + 1}`;

/** A frame of the record, or undefined where it has none. */
export const frame = (column: Int8Array, row: number): number | undefined => (column[row] === 0 ? undefined : column[row]);

/** How an HSP runs along a sequence; unknown where the record does not say (a BLASTN HSP of one letter). */
export type Strand = 'plus' | 'minus' | 'unknown';

/**
 * Whether the program translates the sequences of this kind, so that its HSP records' frames
 * mean something: the nucleotide sequences of every program but BLASTN (docs/web/results_columns.md
 * "Frames"). The engine's BLASTP records carry frame 1 for both sequences, which is not a frame.
 */
export const translates = (program: ProgramId | undefined, kind: SequenceKind): boolean => kind === 'nucleotide' && program !== 'blastn';

/**
 * The strand of an HSP on a sequence: the coordinates tell it (start > end is the minus strand);
 * for one letter (start = end) the frame's sign tells it, and a protein runs forward. A BLASTN
 * HSP of one letter has neither, so its strand is unknown from the record (only the `Strand=`
 * line of its outfmt 0 section shows it). A frame of 0, null or undefined is no frame.
 */
export function strandOf(start: number, end: number, frame: number | null | undefined, kind: SequenceKind): Strand {
  if (start !== end) return start < end ? 'plus' : 'minus';
  if (frame !== undefined && frame !== null && frame !== 0) return frame > 0 ? 'plus' : 'minus';
  return kind === 'protein' ? 'plus' : 'unknown';
}

/**
 * The smaller and the larger subject coordinate of an HSP record: NCBI's "Range n: a to b" of an
 * alignment names the subject's positions in ascending order (docs/web/ncbi_ui_mapping.md
 * "Alignments"). The coordinates are the record's; nothing is computed from them.
 */
export function subjectSpan(table: HspTable, row: number): readonly [number, number] {
  const [start, end] = [table.sStart[row]!, table.sEnd[row]!];
  return start <= end ? [start, end] : [end, start];
}
