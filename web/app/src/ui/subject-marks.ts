// The subjects marked in the Descriptions (NCBI's "select all" and its rows' check boxes), for "Download" and
// "Add to candidates". They belong to one list of subjects: a run's query (and PSI-BLAST round), whose tables (one per
// pattern occurrence in a PHI-BLAST round) have marks of their own. The main view keeps them while another tab is shown;
// another list starts with none.
import type { ResultsState } from '../application/results';

export interface SubjectMarks {
  /** The list that they are of (`subjectList`). */
  readonly list: string;
  /** The marked subjects of each table: by pattern occurrence (1-based) in a PHI-BLAST round, else of the one table, 0. */
  readonly sIdxs: ReadonlyMap<number, ReadonlySet<number>>;
}

export const NO_MARKS: SubjectMarks = { list: '', sIdxs: new Map() };
const NONE: ReadonlySet<number> = new Set();

/** The list of subjects that the Descriptions show. */
export const subjectList = (state: ResultsState): string => `${state.runId ?? ''}/${state.qIdx ?? ''}/${state.round ?? 0}`;

/** The subjects marked in a table (`occurrence`, 0 for a list's one table) of the list `list`. */
export const marksOf = (marks: SubjectMarks, list: string, occurrence: number): ReadonlySet<number> =>
  (marks.list === list ? marks.sIdxs.get(occurrence) : undefined) ?? NONE;

/** `marks` with the subjects `sIdxs` marked in that table, and those of the list's other tables as they are. */
export const withMarks = (marks: SubjectMarks, list: string, occurrence: number, sIdxs: ReadonlySet<number>): SubjectMarks => ({
  list,
  sIdxs: new Map([...(marks.list === list ? marks.sIdxs : []), [occurrence, sIdxs]]),
});

/** Where a table's "Download" is asked (fasta-files.ts `AskedFile.place`). */
export const tablePlace = (state: ResultsState, occurrence: number): string =>
  occurrence === 0 ? subjectList(state) : `${subjectList(state)}/occurrence ${occurrence}`;

/** Where the Alignments' "Download" of one subject of that list is asked (fasta-files.ts `AskedFile.place`). */
export const subjectPlace = (state: ResultsState, sIdx: number): string => `${subjectList(state)}/subject ${sIdx}`;
