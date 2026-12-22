// The values of the subjects in NCBI's description table and their titles (stream 15, docs/web/abi_v2.md §8), as the engine's JSON Lines and where the lines of each query are. The
// Data worker finds the queries' lines and transfers the bytes; the results screen reads the lines
// of the query that it shows, so that a run with many subjects never becomes an array of objects
// on the UI thread (as its HSP records, hsp-table.ts).

/** The fields of a line that the screen shows and sorts by (the names of `SubjectScores`, losat/ports). */
export interface SubjectValues {
  readonly q_idx: number;
  readonly s_idx: number;
  readonly round?: number;
  /** The ID and the definition line as outfmt 0 writes them; several definition lines are joined by a line break. */
  readonly title: string;
  readonly max_score: number | null;
  readonly total_score: number | null;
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
  /** The lines that stand together for one query and round (0 without rounds): bytes [start, end). */
  readonly blocks: readonly { readonly qIdx: number; readonly round: number; readonly start: number; readonly end: number }[];
}

const NEWLINE = 10;
const decoder = new TextDecoder();
const parse = (line: string) => JSON.parse(line) as SubjectValues;

export function subjectTable(bytes: Uint8Array): SubjectTable {
  const blocks: { qIdx: number; round: number; start: number; end: number }[] = [];
  for (let start = 0; start < bytes.length; ) {
    const newline = bytes.indexOf(NEWLINE, start);
    const end = newline < 0 ? bytes.length : newline + 1;
    const line = decoder.decode(bytes.subarray(start, end));
    if (line.trim() !== '') {
      const { q_idx: qIdx, round = 0 } = parse(line);
      const last = blocks[blocks.length - 1];
      if (last !== undefined && last.qIdx === qIdx && last.round === round) last.end = end;
      else blocks.push({ qIdx, round, start, end });
    }
    start = end;
  }
  return { bytes, blocks };
}

/** The values of the subjects of a query (and round), by subject record index. */
export function subjectValues(table: SubjectTable, qIdx: number, round: number): ReadonlyMap<number, SubjectValues> {
  const values = new Map<number, SubjectValues>();
  for (const block of table.blocks) {
    if (block.qIdx !== qIdx || block.round !== round) continue;
    for (const line of decoder.decode(table.bytes.subarray(block.start, block.end)).split('\n')) {
      if (line.trim() === '') continue;
      const subject = parse(line);
      values.set(subject.s_idx, subject);
    }
  }
  return values;
}
