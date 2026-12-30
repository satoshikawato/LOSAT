// The outfmt 0 text that blast_formatter makes from a run's archive for the results screen (line WPUB's DECISIONS 66,
// Owner 2026-12-22; line WPUB-COLTITLE): with -num_descriptions 0 and -num_alignments at the run's largest hit list, it
// holds the heading and the alignments of every subject, also those past the stored outfmt 0's -num_alignments. Its
// index finds them by byte offsets, with the boundaries of the engine's `out0_subject` and `out0` ranges
// (web/adapter/src/run.rs `RangeRecorder`; LOSAT/src/report/pairwise.rs `write_subject_header`, `write_hsps_or_skips`):
// a heading runs from its first `>` line to its first section; a section from its ` Score =` line to the next heading
// or section, or, last in its query or round, to its last alignment line and the two blank lines after it. A `>` line
// opens a heading only among the subjects: not in a query's title, which NCBI wraps into lines that may start with `>`,
// up to the query's `Length=` line, nor in a heading's own definition lines, whose titles wrap into lines that may
// start with anything (`DefinitionLines`). The text is read as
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
  /** The definition lines of the heading, as NCBI writes them (`DefinitionLines`). */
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
  /** The readings of its definition lines: the first line's id given, or none (`DefinitionLines`). */
  readonly readings: readonly [DefinitionLines, DefinitionLines];
  sections: MadeSection[];
}

/** NCBI's `s_WrapOutputLine` (showalign.cpp:336-359) ends a title's line after the first white space at or after each 60th byte. */
const WRAP = 60;
/** C's `isspace` of a byte. */
const isSpace = (code: number) => code === 32 || (code >= 9 && code <= 13);

/**
 * The definition lines of a subject's heading, read as NCBI writes them (`x_PrintDefLine`; LOSAT's
 * `DbSubject::heading`, `write_subject_header`): the first line after `>`, each other after a space, each its id,
 * a space and its title, the title wrapped by `s_WrapOutputLine` (counted from the title's first byte), so that a
 * line of a title may start with a space or anything else; then the `Length=` line and blank lines. In -html the
 * lines are read without their tags, and a heading of more than 8 lines has a "more sequence titles" line, which is
 * not one of them. A database without IDs writes the first line's title right after `>` (`idFirst` false), and only
 * one line per entry: the heading is read both ways, and the reading that fits its lines is taken
 * (`MadeOutfmt0Indexer.definitionLines`).
 */
class DefinitionLines {
  count = 0;
  /** Whether the lines so far are as NCBI writes them in this reading. */
  fits = true;
  /** The last line ended where the title wraps: the next line goes on with it. */
  wrapped = false;
  /** Past the `Length=` line. */
  private done = false;
  /** The index in the title of the next byte, and whether a white space ends the line (`s_WrapOutputLine`'s `do_wrap`). */
  private index = 0;
  private doWrap = false;

  constructor(private readonly idFirst: boolean) {}

  /** One line of the heading as shown (without tags); `titles`: the -html line of "more sequence titles". */
  line(shown: string, titles: boolean): void {
    if (!this.fits) return;
    if (this.done) {
      if (shown.trim() !== '') this.fits = false;
      return;
    }
    let from = 0;
    if (!this.wrapped) {
      if (this.count === 0 || shown.startsWith(' ')) {
        if (titles) return;
        // The first line's `>` or another's space, then its id and a space, unless the first line has no id.
        from = 1;
        if (this.count > 0 || this.idFirst) {
          while (from < shown.length && !isSpace(shown.charCodeAt(from))) from++;
          from = Math.min(from + 1, shown.length);
        }
        this.count++;
        this.index = 0;
        this.doWrap = false;
      } else if (shown.startsWith('Length=')) {
        this.done = true;
        return;
      } else {
        this.fits = false;
        return;
      }
    }
    this.wrapped = false;
    for (let i = from; i < shown.length; i++) {
      if (this.index > 0 && this.index % WRAP === 0) this.doWrap = true;
      this.index++;
      if (this.doWrap && isSpace(shown.charCodeAt(i))) {
        this.doWrap = false;
        // NCBI ends the line there.
        if (i !== shown.length - 1) {
          this.fits = false;
          return;
        }
        this.wrapped = true;
      }
    }
  }
}

/** The -html line of "more sequence titles" that a heading of more than 8 definition lines has (LOSAT `html_ids::more_titles`). */
const MORE_TITLES = 'title="Other sequence titles"';

/**
 * `html` without its tags (each `<` to the next `>`; a `<` without one stays), only to compare text with; not for
 * text that goes into a page as HTML. A scan and not `replace(/<[^>]*>/g, '')`, which gives the same text but which
 * CodeQL reports (js/incomplete-multi-character-sanitization), and an open alert fails the nightly run.
 */
export function withoutTags(html: string): string {
  let text = '';
  let from = 0;
  for (let at = html.indexOf('<'); at >= 0; at = html.indexOf('<', from)) {
    const end = html.indexOf('>', at);
    if (end < 0) break;
    text += html.slice(from, at);
    from = end + 1;
  }
  return text + html.slice(from);
}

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
  /** In a query's `Query=` lines, up to its `Length=` line after a blank line (`title`: no blank line yet). */
  private queryHead: 'title' | 'blank' | undefined;
  /** Past the first query's `Length=` line: the report's own lines before it hold no heading. */
  private queried = false;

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
    const shown = this.html ? withoutTags(raw) : raw;
    if (this.queryHead !== undefined) {
      // The query's title may wrap into lines that start with `>`; NCBI writes no blank line in it.
      if (shown.trim() === '') this.queryHead = 'blank';
      else if (this.queryHead === 'blank' && shown.startsWith('Length=')) {
        this.queryHead = undefined;
        this.queried = true;
      } else this.queryHead = 'title';
      return;
    }
    const heading = this.subject !== undefined && this.subject.end === undefined ? this.subject : undefined;
    if (heading !== undefined) {
      const reading = this.reading(heading);
      // A line of a title belongs to its heading, whatever it starts with; so does every line that NCBI writes before
      // the first section. Text that no reading fits is read as before a heading.
      if (reading?.wrapped === true || (reading !== undefined && !shown.startsWith(' Score =') && !SKIPPED.test(shown))) {
        const titles = this.html && raw.includes(MORE_TITLES);
        for (const each of heading.readings) each.line(shown, titles);
        return;
      }
    }
    if (raw.startsWith('>') && heading === undefined && this.queried) {
      this.closeSubject(start, true);
      if (this.block === undefined) this.openBlock(undefined);
      const readings = [new DefinitionLines(true), new DefinitionLines(false)] as const;
      for (const each of readings) each.line(shown, false);
      this.subject = { start, end: undefined, readings, sections: [] };
      return;
    }
    if (shown.startsWith(' Score =') || SKIPPED.test(shown)) {
      if (this.subject === undefined) return;
      this.closeSection(start, true);
      if (this.subject.end === undefined) this.subject.end = start;
      this.section = { start, query: undefined, subject: undefined, aligned: false, afterQuery: false, contentEnd: end, blanks: 0 };
      return;
    }
    if (shown.startsWith('Query=')) {
      this.closeSubject(start, false);
      this.queryHead = 'title';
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
    this.block.subjects.push({ start: subject.start, end: subject.end, definitionLines: this.definitionLines(subject), sections: subject.sections });
  }

  /** The reading of a heading's lines that fits them so far: the first line's id given, else none (`DefinitionLines`). */
  private reading(subject: OpenSubject): DefinitionLines | undefined {
    return subject.readings.find((reading) => reading.fits);
  }

  /**
   * The definition lines of a heading: of the reading that fits its lines; where neither does (NCBI writes no such
   * text), 2, so that a run with a negative list does not show it (results.ts `withheld`).
   */
  private definitionLines(subject: OpenSubject): number {
    return this.reading(subject)?.count ?? 2;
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
