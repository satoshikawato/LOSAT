// The subjects marked in the Descriptions (NCBI's "select all" and its rows' check boxes), for "Download" and "Add to
// candidates". They belong to one list of subjects: a run's query (and PSI-BLAST round). The main view keeps them while
// another tab is shown; another list starts with none.
import type { ResultsState } from '../application/results';

export interface SubjectMarks {
  /** The list that they are of (`subjectList`). */
  readonly list: string;
  readonly sIdxs: ReadonlySet<number>;
}

export const NO_MARKS: SubjectMarks = { list: '', sIdxs: new Set() };

/** The list of subjects that the Descriptions show. */
export const subjectList = (state: ResultsState): string => `${state.runId ?? ''}/${state.qIdx ?? ''}/${state.round ?? 0}`;

/** Where the Alignments' "Download" of one subject of that list is asked (fasta-files.ts `AskedFile.place`). */
export const subjectPlace = (state: ResultsState, sIdx: number): string => `${subjectList(state)}/subject ${sIdx}`;
