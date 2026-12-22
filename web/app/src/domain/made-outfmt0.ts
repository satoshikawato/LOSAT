// The outfmt 0 text that blast_formatter makes from a run's archive for the results screen (DECISIONS 66, line
// WPUB-COLTITLE): with -num_descriptions 0 and -num_alignments at the run's largest hit list, it holds the heading and
// the alignments of every subject, also those past the stored outfmt 0's -num_alignments. Its index finds them by
// byte offsets, with the boundaries of the engine's `out0_subject` and `out0` ranges (web/adapter/src/run.rs
// `RangeRecorder`; LOSAT/src/report/pairwise.rs `write_subject_header`, `write_hsps_or_skips`): a heading runs from
// its first `>` line to its first section; a section from its ` Score =` line to the next heading or section, or,
// last in its query or round, to its last alignment line and the two blank lines after it. The text is read as
// latin-1 (a byte is a character), so that its offsets are bytes; a text made with -html is indexed on its HTML
// bytes (its tags left out of the lines that the index reads). A subject is mapped to the run's records by order
// (blast_formatter lists queries, rounds, subjects and HSPs in the order of the records; FINDINGS (b), (e)), and only
// where each of its sections shows its record's coordinates: nothing is attached by guess.
import type { HspTable } from './hsp-table';
import type { ResultIndex } from './result-index';

/** The first and last coordinates of the Query or Sbjct lines of a section; the first is undefined where the line does not write it (-line_length 1). */
export type LineEnds = readonly [number | undefined, number];

export interface MadeSection {
  readonly start: number;
  readonly end: number;
  readonly query: LineEnds | undefined;
  readonly subject: LineEnds | undefined;
}

export interface MadeSubject {
  readonly start: number;
  readonly end: number;
  /** The lines of the heading that start with `>`: one per definition line of the subject. */
  readonly definitionLines: number;
  readonly sections: readonly MadeSection[];
}

/** A query's subjects, or one PSI-BLAST round's (`Results from round N`). */
export interface MadeBlock {
  readonly round: number | undefined;
  readonly subjects: readonly MadeSubject[];
}

/** A query of the text that has a subject heading (a query of "No hits found" has none and is left out). */
export interface MadeQuery {
  readonly blocks: readonly MadeBlock[];
}

interface OpenSection {
  start: number;
  query: [number | undefined, number] | undefined;
  subject: [number | undefined, number] | undefined;
  /** Whether a Query line has been seen (the score lines are behind). */
  aligned: boolean;
  /** The line before was a Query line: this one is the match line. */
  afterQuery: boolean;
  /** The end of the last line of the section that is not blank, and the blank lines after it. */
  contentEnd: number;
  blanks: number;
}

interface OpenSubject {
  start: number;
  end: number | undefined;
  definitionLines: number;
  sections: MadeSection[];
}

const tags = /<[^>]*>/g;
/** WHATWG's latin1 (windows-1252) decodes each byte to one UTF-16 unit: string offsets are byte offsets. */
const bytesAsText = new TextDecoder('latin1');

interface OpenBlock {
  readonly round: number | undefined;
  readonly subjects: MadeSubject[];
}

interface OpenQuery {
  readonly blocks: OpenBlock[];
  listed: boolean;
}

/**
 * Indexes the made text from its bytes, given in order in any number of pieces (`push`), without keeping them: only
 * a line cut by the end of a piece is held until the next one.
 */
export class MadeOutfmt0Indexer {
  private readonly queries: OpenQuery[] = [];
  private query: OpenQuery | undefined;
  private block: OpenBlock | undefined;
  private subject: OpenSubject | undefined;
  private section: OpenSection | undefined;
  private offset = 0;
  private carry = '';
  /** A `Results from round` line came after the last `Query=` line. */
  private roundLine = false;

  constructor(private readonly html: boolean) {}

  push(bytes: Uint8Array): void {
    const text = this.carry + bytesAsText.decode(bytes);
    const base = this.offset - this.carry.length;
    let lineStart = 0;
    for (let i = text.indexOf('\n'); i >= 0; i = text.indexOf('\n', lineStart)) {
      this.line(text.slice(lineStart, i), base + lineStart, base + i + 1);
      lineStart = i + 1;
    }
    this.carry = text.slice(lineStart);
    this.offset += bytes.length;
  }

  /** The queries of the text, once every piece is pushed. */
  end(): readonly MadeQuery[] {
    if (this.carry !== '') this.line(this.carry, this.offset - this.carry.length, this.offset);
    this.carry = '';
    this.closeSubject(this.offset, false);
    return this.queries;
  }

  /** One line without its end of line (`raw`), from byte `start` to `end` (after its end of line). */
  private line(raw: string, start: number, end: number): void {
    if (raw.startsWith('>')) {
      if (this.subject !== undefined && this.subject.end === undefined) {
        this.subject.definitionLines++;
        return;
      }
      this.closeSubject(start, true);
      if (this.block === undefined) this.openBlock(undefined);
      this.subject = { start, end: undefined, definitionLines: 1, sections: [] };
      return;
    }
    const shown = this.html && raw.includes('<') ? raw.replace(tags, '') : raw;
    if (shown.startsWith(' Score =') || SKIPPED.test(shown)) {
      if (this.subject === undefined) return;
      this.closeSection(start, true);
      if (this.subject.end === undefined) this.subject.end = start;
      this.section = { start, query: undefined, subject: undefined, aligned: false, afterQuery: false, contentEnd: end, blanks: 0 };
      return;
    }
    if (shown.startsWith('Query=')) {
      this.closeSubject(start, false);
      // PSI-BLAST writes `Results from round N` before the query's `Query=` line of each round.
      if (this.roundLine) this.roundLine = false;
      else {
        this.query = undefined;
        this.block = undefined;
      }
      return;
    }
    const round = /^Results from round\s+(\d+)/.exec(shown);
    if (round !== null) {
      this.closeSubject(start, false);
      const number = Number(round[1]);
      // Round 1 starts a query; a later round is the same query's.
      if (number <= 1) this.query = undefined;
      this.openBlock(number);
      this.roundLine = true;
      return;
    }
    const section = this.section;
    if (section === undefined) return;
    if (shown.trim() === '') {
      section.blanks++;
      return;
    }
    const label = shown.startsWith('Query ') ? 'query' : shown.startsWith('Sbjct ') ? 'subject' : undefined;
    // The score lines (and features) before the alignment start with a space; in the alignment, a Query line, its
    // match line and a Sbjct line. Any other line (the report's footer) ends the section.
    const inSection = label !== undefined || (section.aligned ? section.afterQuery : shown.startsWith(' ') && section.blanks <= 1);
    if (!inSection) {
      this.closeSection(start, false);
      return;
    }
    section.afterQuery = label === 'query';
    if (label !== undefined) {
      section.aligned = true;
      const words = shown.trim().split(/\s+/);
      const first = words.length > 3 && /^\d+$/.test(words[1]!) ? Number(words[1]) : undefined;
      const last = Number(words[words.length - 1]);
      const known = section[label];
      section[label] = known === undefined ? [first, last] : [known[0], last];
    }
    section.contentEnd = end;
    section.blanks = 0;
  }

  private openBlock(round: number | undefined): void {
    this.query ??= { blocks: [], listed: false };
    this.block = { round, subjects: [] };
    this.query.blocks.push(this.block);
  }

  /**
   * Closes the open section before the line at `at`: at it where it is a heading or a section (`boundary`), else after
   * the section's last line and the two blank lines that follow it.
   */
  private closeSection(at: number, boundary: boolean): void {
    const section = this.section;
    if (section === undefined || this.subject === undefined) return;
    this.section = undefined;
    const end = boundary ? at : Math.min(at, section.contentEnd + Math.min(section.blanks, 2));
    this.subject.sections.push({ start: section.start, end, query: section.query, subject: section.subject });
  }

  private closeSubject(at: number, boundary: boolean): void {
    this.closeSection(at, boundary);
    const subject = this.subject;
    this.subject = undefined;
    if (subject === undefined || subject.end === undefined || this.query === undefined || this.block === undefined) return;
    if (!this.query.listed) {
      this.query.listed = true;
      this.queries.push(this.query);
    }
    this.block.subjects.push({ start: subject.start, end: subject.end, definitionLines: subject.definitionLines, sections: subject.sections });
  }
}

/** NCBI's line in place of the alignment of a subject that the database no longer has (showalign.cpp:1976-1981). */
const SKIPPED = /^Sequence with id \S+ no longer exists in database\.\.\.alignment skipped$/;

/** Indexes a whole made text (tests, and a text already in memory). */
export function indexMadeOutfmt0(bytes: Uint8Array, html: boolean): readonly MadeQuery[] {
  const indexer = new MadeOutfmt0Indexer(html);
  indexer.push(bytes);
  return indexer.end();
}

/**
 * Where the made text holds each HSP's section and its subject's heading, by table row (-1 where it holds none), and
 * the subjects that it could not be matched to (`unmatched`, by `${qIdx}:${round}`).
 */
export interface MadeMap {
  readonly sectionStart: Float64Array;
  readonly sectionEnd: Float64Array;
  readonly headingStart: Float64Array;
  readonly headingEnd: Float64Array;
  /** The definition lines of the row's subject heading (0 where there is none). */
  readonly definitionLines: Int32Array;
  readonly unmatched: ReadonlyMap<string, number>;
}

/** The records' coordinates as a section's lines show them (the first only where the lines write it). */
function shows(ends: LineEnds | undefined, start: number, end: number): boolean {
  return ends !== undefined && ends[1] === end && (ends[0] === undefined || ends[0] === start);
}

/** Whether a made section shows the HSP of `row`: its Query and Sbjct lines start and end at the record's coordinates. */
function matches(section: MadeSection, table: HspTable, row: number): boolean {
  const [qs, qe, ss, se] = [table.qStart[row]!, table.qEnd[row]!, table.sStart[row]!, table.sEnd[row]!];
  // An HSP of length 0 has no alignment lines; its record's ranges end one before they start.
  if (section.query === undefined && section.subject === undefined) return qe - qs === -1 && se - ss === -1;
  return shows(section.query, qs, qe) && shows(section.subject, ss, se);
}

/**
 * Maps the made text's subjects to the run's records: the i-th query of the text to the i-th query with records (by
 * record index), its rounds by their numbers (a text without rounds to a query of one), its subjects and their
 * sections in the records' order. A subject is mapped only where it has as many sections as records and each shows
 * its record (`matches`); the others are counted in `unmatched`.
 */
export function mapMadeOutfmt0(queries: readonly MadeQuery[], index: ResultIndex): MadeMap {
  const { table } = index;
  const map = {
    sectionStart: new Float64Array(table.count).fill(-1),
    sectionEnd: new Float64Array(table.count).fill(-1),
    headingStart: new Float64Array(table.count).fill(-1),
    headingEnd: new Float64Array(table.count).fill(-1),
    definitionLines: new Int32Array(table.count),
    unmatched: new Map<string, number>(),
  };
  const recorded = [...index.queries.values()].sort((a, b) => a.qIdx - b.qIdx);
  recorded.forEach((group, i) => {
    const made = queries[i];
    for (const roundGroup of group.rounds) {
      const key = `${group.qIdx}:${roundGroup.round}`;
      const block =
        made === undefined
          ? undefined
          : made.blocks.every((b) => b.round !== undefined)
            ? made.blocks.find((b) => b.round === roundGroup.round)
            : made.blocks.length === 1 && group.rounds.length === 1
              ? made.blocks[0]
              : undefined;
      let unmatched = 0;
      roundGroup.subjects.forEach((subject, j) => {
        const madeSubject = block?.subjects[j];
        const ok =
          madeSubject !== undefined &&
          madeSubject.sections.length === subject.rows.length &&
          subject.rows.every((row, k) => matches(madeSubject.sections[k]!, table, row));
        if (!ok) {
          unmatched++;
          return;
        }
        subject.rows.forEach((row, k) => {
          const section = madeSubject.sections[k]!;
          map.sectionStart[row] = section.start;
          map.sectionEnd[row] = section.end;
          map.headingStart[row] = madeSubject.start;
          map.headingEnd[row] = madeSubject.end;
          map.definitionLines[row] = madeSubject.definitionLines;
        });
      });
      if (unmatched > 0) map.unmatched.set(key, unmatched);
    }
  });
  return map;
}

/** The largest number of subjects of one query (one round) of the records: the made text's -num_alignments. */
export function largestHitList(index: ResultIndex): number {
  let largest = 0;
  for (const group of index.queries.values()) for (const round of group.rounds) largest = Math.max(largest, round.subjects.length);
  return largest;
}
