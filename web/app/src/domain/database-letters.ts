// The letters and titles of a database's sequences as blastdbcmd gives them (WPUB-S14): the subjects of a `-db` run are not
// in the run's input, so an extraction (domain/extraction.ts) reads them by OID from the run's database, with the command
// line's own tool. No entry names a sequence by its OID in every database (`gnl|BL_ORD_ID|n` finds nothing in a version 5
// one, NCBI BLAST+ 2.17.0), so each sequence gets a small alias file that has it alone (`databaseAliases`), and one -db names
// several of them. Here are the runs of blastdbcmd that some intervals need, its words, and the reading of its standard
// output (application/database-reading.ts asks for it). Each sequence must have the letters that were asked for.
import { intervalLength, intervalText, type Interval } from './coordinates';
import { seqdbNameList } from './list-flags';
import type { DatabaseSnapshot } from './run';

/** Intervals of one sequence of a database. */
export interface DatabaseRead {
  readonly oid: number;
  /** The sequence's length, which the database must say too. */
  readonly length: number;
  /** The ID that the results show for it, which tells the title to take where the sequence has several. */
  readonly id: string;
  readonly intervals: readonly Interval[];
}

/** One run of blastdbcmd. */
export interface DatabaseRun {
  /** By ascending OID, each once, as blastdbcmd gives them whatever the order of the names in its -db. */
  readonly sequences: ReadonlyArray<Pick<DatabaseRead, 'oid' | 'length' | 'id'>>;
  /**
   * The -range of the run's only sequence; without it the sequences are given whole. No range serves several sequences:
   * one that starts after the end of a sequence gives the whole of it, without an error.
   */
  readonly range?: Interval;
  /** A range of its sequence after the first (`ranges`): the run of the first gives the sequence's titles, so this one has none. */
  readonly laterRange?: true;
  /** What is wanted of the letters, in the order in which it was asked for. */
  readonly wanted: ReadonlyArray<{ readonly oid: number; readonly interval: Interval }>;
}

/**
 * The letters that one run gives at most: blastdbcmd holds a line whole, and the memory that the engine takes for it stays
 * taken, so a chromosome is read in parts.
 */
export const DATABASE_RUN_LETTERS = 8 << 20;
/** The sequences of one run at most: each has its alias file, and the time to open them grows faster than their number. */
export const DATABASE_RUN_SEQUENCES = 200;

/**
 * The runs of blastdbcmd that give the letters of `reads`, in the order of the reads and of their intervals. Sequences
 * that fit are read whole, one after another together; a longer one is read alone, in ranges that hold its intervals.
 */
export function databaseRuns(reads: readonly DatabaseRead[], maxLetters = DATABASE_RUN_LETTERS, maxSequences = DATABASE_RUN_SEQUENCES): readonly DatabaseRun[] {
  const runs: DatabaseRun[] = [];
  let together: DatabaseRead[] = [];
  let letters = 0;
  const endTogether = (): void => {
    if (together.length > 0) {
      runs.push({
        sequences: together.map(({ oid, length, id }) => ({ oid, length, id })).sort((a, b) => a.oid - b.oid),
        wanted: together.flatMap(({ oid, intervals }) => intervals.map((interval) => ({ oid, interval }))),
      });
    }
    together = [];
    letters = 0;
  };
  for (const read of reads) {
    const { oid, length, intervals } = read;
    for (const each of intervals) {
      if (each.from < 1 || each.to < each.from || each.to > length) throw new RangeError(`${intervalText(each)} is not within the sequence of OID ${oid} (${length} letters)`);
    }
    if (length > maxLetters) {
      endTogether();
      runs.push(...ranges(read, maxLetters));
      continue;
    }
    if (letters + length > maxLetters || together.length === maxSequences || together.some((other) => other.oid === oid)) endTogether();
    together.push(read);
    letters += length;
  }
  endTogether();
  return runs;
}

/** The runs that read a sequence by ranges of at most `maxLetters`: an interval that fits in the range before it goes there. */
function ranges({ oid, length, id, intervals }: DatabaseRead, maxLetters: number): readonly DatabaseRun[] {
  const parts: Array<{ range: Interval; readonly wanted: Interval[] }> = [];
  for (const { from, to } of intervals) {
    for (let at = from; at <= to; at += maxLetters) {
      const interval = { from: at, to: Math.min(to, at + maxLetters - 1) };
      const last = parts.at(-1);
      const both = last === undefined ? interval : { from: Math.min(last.range.from, interval.from), to: Math.max(last.range.to, interval.to) };
      if (last !== undefined && intervalLength(both) <= maxLetters) {
        last.range = both;
        last.wanted.push(interval);
      } else parts.push({ range: interval, wanted: [interval] });
    }
  }
  return parts.map(({ range, wanted }, k) => ({
    sequences: [{ oid, length, id }],
    range,
    wanted: wanted.map((interval) => ({ oid, interval })),
    ...(k > 0 && { laterRange: true as const }),
  }));
}

/** The start of the alias files' names, which no file of the run's directory has: an alias's name is this and its OID. */
export function databaseAliasPrefix(files: ReadonlyArray<{ readonly name: string }>): string {
  let prefix = 'sequence_';
  for (let n = 2; files.some((file) => file.name.startsWith(prefix)); n++) prefix = `sequence${n}_`;
  return prefix;
}

/** The alias files of a run's sequences, for the directory of the run's database: each has one sequence of the database. */
function databaseAliases(database: Pick<DatabaseSnapshot, 'name' | 'kind'>, run: DatabaseRun, prefix: string): ReadonlyArray<{ readonly name: string; readonly text: string }> {
  const extension = database.kind === 'protein' ? 'pal' : 'nal';
  const list = seqdbNameList('-db', [database.name]);
  // FIRST_OID and LAST_OID count from 1.
  return run.sequences.map(({ oid }) => ({
    name: `${prefix}${oid}.${extension}`,
    text: `TITLE ${prefix}${oid}\nDBLIST ${list}\nFIRST_OID ${oid + 1}\nLAST_OID ${oid + 1}\n`,
  }));
}

/** The name of the file of the IDs that the results show for a run's sequences (`shownTitle`), one a line, in the run's order. */
const shownIdsFile = (prefix: string): string => `${prefix}shown.txt`;

/**
 * The files that the blastdbcmd of `form` on a run's sequences reads besides the run's directory: the alias files of the
 * sequences, and for `shownTitle` the file of their IDs (-entry_batch, which takes an ID with a comma whole, where -entry
 * would split it).
 */
export function databaseFiles(
  database: Pick<DatabaseSnapshot, 'name' | 'kind'>,
  run: DatabaseRun,
  prefix: string,
  form: DatabaseForm,
): ReadonlyArray<{ readonly name: string; readonly text: string }> {
  const aliases = databaseAliases(database, run, prefix);
  if (form !== 'shownTitle') return aliases;
  return [...aliases, { name: shownIdsFile(prefix), text: run.sequences.map(({ id }) => `${id}\n`).join('') }];
}

/** The letters that a run gives of its sequence of `length` letters. */
const givenLetters = (run: DatabaseRun, length: number): number => (run.range === undefined ? length : intervalLength(run.range));

/**
 * What blastdbcmd is asked for: a line for each sequence with its OID and its whole length (`length`), and with its letters
 * too (`lines`), where a stop and a gap of a protein are one byte; its FASTA, the letters on one line, under its definition
 * lines on one line, `^A` between them (`fasta`), or under a line with whole IDs, whose title NCBI rewrites (`longIds`); or a
 * line for each of its definition lines, with its OID, accession and title (`titles`), or without the accession (`bareTitles`);
 * or a line with the title of the definition line that has the ID that the results show (`shownTitle`, -target_only), which
 * blastdbcmd gives where it refuses the accessions of a sequence with a line without an ID.
 */
export type DatabaseForm = 'length' | 'lines' | 'fasta' | 'longIds' | 'titles' | 'bareTitles' | 'shownTitle';

/** The forms that give titles (`databaseTitles`). */
export type TitleForm = 'titles' | 'bareTitles' | 'shownTitle';

const FIELDS = { length: '%o %l', lines: '%o %l %s', titles: '%o %a %t', bareTitles: '%o %t', shownTitle: '%o %t' } as const;

/** blastdbcmd's argv for a run on its alias files. -dbtype is said, since a folder can hold a protein and a nucleotide database of one name. */
export function databaseArgv(database: Pick<DatabaseSnapshot, 'kind'>, run: DatabaseRun, prefix: string, form: DatabaseForm): readonly string[] {
  const fasta = form === 'fasta' || form === 'longIds';
  const longest = Math.max(...run.sequences.map(({ length }) => givenLetters(run, length)));
  return [
    ...['blastdbcmd', '-db', seqdbNameList('-db', run.sequences.map(({ oid }) => `${prefix}${oid}`))],
    ...['-dbtype', database.kind === 'protein' ? 'prot' : 'nucl'],
    ...(form === 'shownTitle' ? ['-entry_batch', shownIdsFile(prefix), '-target_only'] : ['-entry', 'all']),
    ...(run.range !== undefined && (fasta || form === 'lines') ? ['-range', intervalText(run.range)] : []),
    ...(fasta ? ['-outfmt', '%f', form === 'fasta' ? '-ctrl_a' : '-long_seqids', '-line_length', String(longest)] : ['-outfmt', FIELDS[form]]),
  ];
}

const LF = 0x0a;
const SPACE = 0x20;
/** `>`, which begins a sequence. */
const DEFLINE = 0x3e;
/** `^A`, between the definition lines of one sequence (-ctrl_a). */
const NEXT_DEFINITION = 0x01;
/** What `lines` have for a stop and for a gap of a protein. */
const STOP_OR_GAP = 0xff;
/** The accession (`titles`) of a sequence of a database without IDs of its own (made without -parse_seqids), whose IDs are the first words of its titles. */
const NO_ID = 'BL_ORD_ID:';
/** What blastdbcmd writes for a title that a definition line does not have. */
const NO_TITLE = 'N/A';
const encoder = new TextEncoder();
const decoder = new TextDecoder();
export const NOT_THE_DATABASE = 'the database is not the one that was searched';

/** The bytes of the definition lines of one run's sequences that are read at most: one of a non-redundant database can have hundreds of thousands of lines. */
const DATABASE_RUN_DEFINITIONS = 256 << 20;

/** The most bytes of the standard output of a run's blastdbcmd that are read into memory: the letters asked for, and `DATABASE_RUN_DEFINITIONS`. */
export const databaseOutputLimit = (run: DatabaseRun): number =>
  run.sequences.reduce((sum, { length }) => sum + givenLetters(run, length) + 1, DATABASE_RUN_DEFINITIONS);

/** What blastdbcmd writes for the lengths of a run's sequences (`length`), which the FASTA of a range does not tell. */
export const databaseLengths = (run: DatabaseRun): string => run.sequences.map(({ oid, length }) => `${oid} ${length}\n`).join('');

/** What a run gives. */
export interface DatabaseSequences {
  /** The letters that the run was made for, those of each of its `wanted` one after another. */
  readonly letters: Uint8Array;
  /** The title of each of its sequences, by OID; none (no bytes) where the definition line has only an ID. Empty for a `laterRange`. */
  readonly titles: ReadonlyMap<number, Uint8Array>;
}

/** Something of each sequence of a run, by OID. */
export type ByOid = ReadonlyMap<number, Uint8Array>;

/** The letters of each of a run's `wanted`, one after another, from those that its sequences have in the run's range. */
export function wantedLetters(run: DatabaseRun, given: ByOid): Uint8Array {
  const first = run.range?.from ?? 1;
  const letters = new Uint8Array(run.wanted.reduce((sum, { interval }) => sum + intervalLength(interval), 0));
  let at = 0;
  for (const { oid, interval } of run.wanted) {
    letters.set(given.get(oid)!.subarray(interval.from - first, interval.to - first + 1), at);
    at += intervalLength(interval);
  }
  return letters;
}

/** The letters of a run's sequence that begin at `start` of an output, on one line. Throws where they are not as many as were asked for. */
function lineOfLetters(run: DatabaseRun, { oid, length }: DatabaseRun['sequences'][number], output: Uint8Array, start: number): Uint8Array {
  const expected = givenLetters(run, length);
  const end = output.indexOf(LF, start);
  if (end - start !== expected) {
    throw new Error(`blastdbcmd gave ${end < 0 ? 'no whole line' : `${end - start} letters`}, not the ${expected} asked for, of the sequence of OID ${oid}: ${NOT_THE_DATABASE}`);
  }
  return output.subarray(start, end);
}

function checkEnd(output: Uint8Array, at: number): void {
  if (at !== output.length) throw new Error(`blastdbcmd gave more than the sequences asked for: ${NOT_THE_DATABASE}`);
}

/** The FASTA of a run's sequences: the letters of each (views of the output), and its line before them, without `>`. */
export interface DatabaseFasta {
  readonly letters: ByOid;
  readonly definitions: ByOid;
}

/**
 * A run's `fasta` or `longIds` from the whole standard output of its blastdbcmd; undefined where a sequence has no line before
 * its letters (`fasta`, of a sequence whose first definition line has no ID). Throws where it does not have the number of
 * letters asked for of each sequence.
 */
export function databaseFasta(run: DatabaseRun, output: Uint8Array): DatabaseFasta | undefined {
  const [letters, definitions] = [new Map<number, Uint8Array>(), new Map<number, Uint8Array>()];
  let at = 0;
  for (const sequence of run.sequences) {
    const start = output[at] === DEFLINE ? output.indexOf(LF, at) + 1 : 0;
    if (start === 0) return undefined;
    const line = lineOfLetters(run, sequence, output, start);
    definitions.set(sequence.oid, output.subarray(at + 1, start - 1));
    letters.set(sequence.oid, line);
    at = start + line.length + 1;
  }
  checkEnd(output, at);
  return { letters, definitions };
}

/**
 * The letters of a run's sequences (views of the output) from the whole standard output of its blastdbcmd (`lines`). Throws
 * where a line is not of the OID, the length and the number of letters that were asked for.
 */
export function databaseLines(run: DatabaseRun, output: Uint8Array): ByOid {
  const letters = new Map<number, Uint8Array>();
  let at = 0;
  for (const sequence of run.sequences) {
    const { oid, length } = sequence;
    const head = encoder.encode(`${oid} ${length} `);
    if (!head.every((byte, i) => output[at + i] === byte)) throw new Error(`blastdbcmd did not give the sequence of OID ${oid} with its ${length} letters: ${NOT_THE_DATABASE}`);
    const line = lineOfLetters(run, sequence, output, at + head.length);
    letters.set(oid, line);
    at += head.length + line.length + 1;
  }
  checkEnd(output, at);
  return letters;
}

/** Whether letters of `lines` have a stop or a gap, which these do not tell apart. */
export const hasStopOrGap = (letters: Uint8Array): boolean => letters.includes(STOP_OR_GAP);

/** Whether results that show `shown` (saccver) have it from the definition line that blastdbcmd gives as `own`: only a PIR one differs, `pir||A12345` for `A12345`. */
const isShownAs = (own: string, shown: string): boolean => own === shown || own.endsWith(`|${shown}`);

/**
 * The titles of `sequences` from the whole standard output of the blastdbcmd of their `titles`: of the definition line with the
 * ID that the results show, or of the first; of their `bareTitles`, which have no IDs, of the first; of their `shownTitle`, the
 * one line of the ID that the results show. blastdbcmd gives "N/A" for a line without a title too; such a line has none unless
 * its FASTA (`definitions`, by OID) has that title (`hasTitleNa`). The FASTA does not tell which line a `shownTitle` is, so
 * there "N/A" is none.
 */
export function databaseTitles(sequences: DatabaseRun['sequences'], output: Uint8Array, form: TitleForm, definitions?: ByOid): ByOid {
  const titles = new Map<number, Uint8Array>();
  let at = 0;
  for (const { oid, id } of sequences) {
    const head = encoder.encode(`${oid} `);
    const lines: Uint8Array[] = [];
    let title: Uint8Array | undefined;
    let [shown, line, ownId] = [false, 0, true];
    while (at < output.length && head.every((byte, i) => output[at + i] === byte)) {
      const end = output.indexOf(LF, at);
      const from = form === 'titles' ? output.indexOf(SPACE, at + head.length) + 1 : at + head.length;
      if (end < from || from === 0) break;
      const own = form === 'titles' ? decoder.decode(output.subarray(at + head.length, from - 1)) : '';
      at = end + 1;
      const text = output.subarray(from, end);
      lines.push(text);
      if (title !== undefined && (shown || !isShownAs(own, id))) continue;
      shown = isShownAs(own, id);
      [line, ownId] = [lines.length - 1, !own.startsWith(NO_ID)];
      title = ownId || shown ? withoutSpaces(text) : firstWord(text).rest;
    }
    if (title === undefined) throw new Error(`blastdbcmd did not give the title of the sequence of OID ${oid}: ${NOT_THE_DATABASE}`);
    const none = decoder.decode(title) === NO_TITLE && !(form !== 'shownTitle' && ownId && hasTitleNa(definitions?.get(oid), lines, line) === true);
    titles.set(oid, none ? new Uint8Array() : title.slice());
  }
  checkEnd(output, at);
  return titles;
}

/**
 * Whether definition line `line` of a sequence, whose title blastdbcmd's `%t` gives as "N/A", has that title, as its FASTA tells:
 * `definition`, what -ctrl_a writes after `>`. There each line's part ends at a `^A` or a ` >`, as does each ` >` within a title
 * (in the sequence's `lines`, the titles of all its lines in order), and the second line begins at a `>` where the first has
 * no title; a later line's part begins with its ID. NCBI's FASTA writes " N/A" there only for that title. Undefined where the
 * FASTA is not there, or has another number of parts.
 */
export function hasTitleNa(definition: Uint8Array | undefined, lines: readonly Uint8Array[], line: number): boolean | undefined {
  if (definition === undefined) return undefined;
  const parts = definitionParts(firstWord(definition).rest);
  const within = lines.map((title) => separators(title, 0).length);
  if (line > 0 && parts.length !== within.reduce((sum, count) => sum + count + 1, 0)) return undefined;
  const part = parts[within.slice(0, line).reduce((sum, count) => sum + count + 1, 0)]!;
  const title = decoder.decode(line === 0 ? part : firstWord(part).rest);
  return title === NO_TITLE ? true : title === '' ? false : undefined;
}

/** Where `text` has a `^A` or a ` >` (from `from`), and its width. */
function separators(text: Uint8Array, from: number): { readonly at: number; readonly width: number }[] {
  const found: { readonly at: number; readonly width: number }[] = [];
  for (let at = from; at < text.length; at++) {
    if (text[at] === NEXT_DEFINITION) found.push({ at, width: 1 });
    else if (text[at] === SPACE && text[at + 1] === DEFLINE) found.push({ at: at++, width: 2 });
  }
  return found;
}

/** The parts of what follows the first ID of a FASTA's definition line (-ctrl_a), between its `^A` and ` >`, and a `>` at its start. */
function definitionParts(rest: Uint8Array): Uint8Array[] {
  const start = rest[0] === DEFLINE ? 1 : 0;
  const parts = start === 1 ? [rest.subarray(0, 0)] : [];
  let from = start;
  for (const { at, width } of separators(rest, start)) {
    parts.push(rest.subarray(from, at));
    from = at + width;
  }
  parts.push(rest.subarray(from));
  return parts;
}

/** `text` (a view) without the spaces around it. */
function withoutSpaces(text: Uint8Array): Uint8Array {
  let [from, to] = [0, text.length];
  while (to > 0 && text[to - 1] === SPACE) to--;
  while (from < to && text[from] === SPACE) from++;
  return text.subarray(from, to);
}

/** The first word of a definition line, its ID, and what follows it, its title (a view), without the spaces around either. */
export function firstWord(definition: Uint8Array): { readonly word: string; readonly rest: Uint8Array } {
  const text = withoutSpaces(definition);
  let end = 0;
  while (end < text.length && text[end]! > SPACE) end++;
  return { word: decoder.decode(text.subarray(0, end)), rest: withoutSpaces(text.subarray(end)) };
}
