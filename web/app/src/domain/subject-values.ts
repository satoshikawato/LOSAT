// The values of the subjects in NCBI's description table (stream 15, docs/web/abi_v2.md §8), as the engine's JSON Lines and where the lines of each query are. The
// Data worker finds the queries' lines and transfers the bytes; the results screen reads the lines
// of the query that it shows, so that a run with many subjects never becomes an array of objects
// on the UI thread (as its HSP records, hsp-table.ts).

/** The fields of a line that the screen shows and sorts by (the names of `SubjectScores`, losat/ports). */
export interface SubjectValues {
  readonly q_idx: number;
  readonly s_idx: number;
  readonly round?: number;
  /** psiblast's PHI-BLAST round: the pattern occurrence (1-based) whose table the row is in (NCBI's outfmt 0 has one each). */
  readonly occurrence?: number;
  readonly max_score: number | null;
  readonly total_score: number | null;
  /** Also null, alone, for a query without letters (psiblast's PHI-BLAST results under a record of length 0); its text is `N/A`. */
  readonly query_cover: number | null;
  readonly e_value: number | null;
  readonly percent_identity: number | null;
  /** The values as NCBI writes them; null for a subject for which NCBI's table has no row. */
  readonly text: {
    readonly max_score: string;
    readonly total_score: string;
    readonly query_cover: string;
    readonly e_value: string;
    readonly percent_identity: string;
  } | null;
}

export interface SubjectTable {
  /** The whole of stream 15. */
  readonly bytes: Uint8Array;
  /** The lines that stand together for one query, round (0 without rounds) and pattern occurrence (0 outside PHI-BLAST's round): bytes [start, end). */
  readonly blocks: readonly { readonly qIdx: number; readonly round: number; readonly occurrence: number; readonly start: number; readonly end: number }[];
}

const NEWLINE = 10;
const decoder = new TextDecoder();
const parse = (line: string) => JSON.parse(line) as SubjectValues;

export function subjectTable(bytes: Uint8Array): SubjectTable {
  const blocks: { qIdx: number; round: number; occurrence: number; start: number; end: number }[] = [];
  for (let start = 0; start < bytes.length; ) {
    const newline = bytes.indexOf(NEWLINE, start);
    const end = newline < 0 ? bytes.length : newline + 1;
    const line = decoder.decode(bytes.subarray(start, end));
    if (line.trim() !== '') {
      const { q_idx: qIdx, round = 0, occurrence = 0 } = parse(line);
      const last = blocks[blocks.length - 1];
      if (last !== undefined && last.qIdx === qIdx && last.round === round && last.occurrence === occurrence) last.end = end;
      else blocks.push({ qIdx, round, occurrence, start, end });
    }
    start = end;
  }
  return { bytes, blocks };
}

/** The values of the subjects of a query (and round, and PHI-BLAST pattern occurrence), by subject record index. */
export function subjectValues(table: SubjectTable, qIdx: number, round: number, occurrence = 0): ReadonlyMap<number, SubjectValues> {
  const values = new Map<number, SubjectValues>();
  for (const block of table.blocks) {
    if (block.qIdx !== qIdx || block.round !== round || block.occurrence !== occurrence) continue;
    for (const line of decoder.decode(table.bytes.subarray(block.start, block.end)).split('\n')) {
      if (line.trim() === '') continue;
      const subject = parse(line);
      values.set(subject.s_idx, subject);
    }
  }
  return values;
}
