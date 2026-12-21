// The letters and titles of a database's sequences as blastdbcmd gives them (WPUB-S14): the subjects of a `-db` run are not
// in the run's input, so an extraction (domain/extraction.ts) reads them by OID from the run's database, with the command
// line's own tool. No entry names a sequence by its OID in every database (`gnl|BL_ORD_ID|n` finds nothing in a version 5
// one, NCBI BLAST+ 2.17.0), so each sequence gets a small alias file that has it alone (`databaseAliases`), and one -db names
// several of them. Here are the runs of blastdbcmd that some intervals need, its words, and the reading of its standard
// output: FASTA, which has the title and the letters of a sequence once, however many definition lines it has, and tells a
// protein's stops from its gaps, as -outfmt %s does not. Each sequence must have the letters that were asked for.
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
  return parts.map(({ range, wanted }) => ({ sequences: [{ oid, length, id }], range, wanted: wanted.map((interval) => ({ oid, interval })) }));
}

/** The start of the alias files' names, which no file of the run's directory has: an alias's name is this and its OID. */
export function databaseAliasPrefix(files: ReadonlyArray<{ readonly name: string }>): string {
  let prefix = 'sequence_';
  for (let n = 2; files.some((file) => file.name.startsWith(prefix)); n++) prefix = `sequence${n}_`;
  return prefix;
}

/** The alias files of a run's sequences, for the directory of the run's database: each has one sequence of the database. */
export function databaseAliases(database: Pick<DatabaseSnapshot, 'name' | 'kind'>, run: DatabaseRun, prefix: string): ReadonlyArray<{ readonly name: string; readonly text: string }> {
  const extension = database.kind === 'protein' ? 'pal' : 'nal';
  const list = seqdbNameList('-db', [database.name]);
  // FIRST_OID and LAST_OID count from 1.
  return run.sequences.map(({ oid }) => ({
    name: `${prefix}${oid}.${extension}`,
    text: `TITLE ${prefix}${oid}\nDBLIST ${list}\nFIRST_OID ${oid + 1}\nLAST_OID ${oid + 1}\n`,
  }));
}

/** The letters that a run gives of its sequence of `length` letters. */
const givenLetters = (run: DatabaseRun, length: number): number => (run.range === undefined ? length : intervalLength(run.range));

/**
 * blastdbcmd's argv for a run on its alias files: the FASTA of its sequences, each with its definition lines on one line, `^A`
 * between them, and its letters on the next (`fasta`); or a line with the OID and the whole length of each (`length`). -dbtype is
 * said, since a folder can hold a protein and a nucleotide database of one name.
 */
export function databaseArgv(database: Pick<DatabaseSnapshot, 'kind'>, run: DatabaseRun, prefix: string, form: 'fasta' | 'length'): readonly string[] {
  const longest = Math.max(...run.sequences.map(({ length }) => givenLetters(run, length)));
  return [
    ...['blastdbcmd', '-db', seqdbNameList('-db', run.sequences.map(({ oid }) => `${prefix}${oid}`))],
    ...['-dbtype', database.kind === 'protein' ? 'prot' : 'nucl', '-entry', 'all'],
    ...(form === 'length' ? ['-outfmt', '%o %l'] : [...(run.range === undefined ? [] : ['-range', intervalText(run.range)]), '-outfmt', '%f', '-ctrl_a', '-line_length', String(longest)]),
  ];
}

const LF = 0x0a;
const SPACE = 0x20;
/** `>`, which begins a sequence. */
const DEFLINE = 0x3e;
/** `^A`, between the definition lines of one sequence (-ctrl_a). */
const NEXT_DEFINITION = 0x01;
const decoder = new TextDecoder();
export const NOT_THE_DATABASE = 'the database is not the one that was searched';

/** The bytes of the definition lines of one run's sequences that are read at most: a sequence of a non-redundant database can have hundreds of thousands of them. */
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
  /** The title of each of its sequences, by OID; none (no bytes) where the definition line has only an ID. */
  readonly titles: ReadonlyMap<number, Uint8Array>;
}

/**
 * The letters and titles of a run from the whole standard output of its blastdbcmd (`fasta`). Throws, and gives nothing, where
 * it does not have the number of letters asked for of each sequence.
 */
export function databaseSequences(run: DatabaseRun, output: Uint8Array): DatabaseSequences {
  /** Where the first letter of each sequence is, by OID. */
  const starts = new Map<number, number>();
  const titles = new Map<number, Uint8Array>();
  let at = 0;
  for (const { oid, length, id } of run.sequences) {
    const start = output[at] === DEFLINE ? output.indexOf(LF, at) + 1 : 0;
    if (start === 0) throw new Error(`blastdbcmd did not give the sequence of OID ${oid}: ${NOT_THE_DATABASE}`);
    const expected = givenLetters(run, length);
    const end = output.indexOf(LF, start);
    if (end - start !== expected) {
      throw new Error(`blastdbcmd gave ${end < 0 ? 'no whole line' : `${end - start} letters`}, not the ${expected} asked for, of the sequence of OID ${oid}: ${NOT_THE_DATABASE}`);
    }
    titles.set(oid, titleShownWith(id, output.subarray(at + 1, start - 1), run.range));
    starts.set(oid, start);
    at = end + 1;
  }
  if (at !== output.length) throw new Error(`blastdbcmd gave more than the sequences asked for: ${NOT_THE_DATABASE}`);
  const first = run.range?.from ?? 1;
  const letters = new Uint8Array(run.wanted.reduce((sum, { interval }) => sum + intervalLength(interval), 0));
  let given = 0;
  for (const { oid, interval } of run.wanted) {
    const start = starts.get(oid)! - first;
    letters.set(output.subarray(start + interval.from, start + interval.to + 1), given);
    given += intervalLength(interval);
  }
  return { letters, titles };
}

/** Whether results that show `shown` (saccver) have it from the definition line that blastdbcmd begins with `own`: only a PIR one differs, `pir||A12345` for `A12345`. */
const isShownAs = (own: string, shown: string): boolean => own === shown || own.endsWith(`|${shown}`);

/**
 * The title that a sequence shown as `id` has: that of its definition line with this ID, or of the first. A range stands after
 * the ID of the first line (`AAB1.1:11-20 title`), and before the whole definition line in a database without IDs of its own (made
 * without -parse_seqids), whose IDs are the first words of its definition lines.
 */
function titleShownWith(id: string, definitions: Uint8Array, range: Interval | undefined): Uint8Array {
  const rangeWord = range === undefined ? '' : `:${intervalText(range)}`;
  let first: Uint8Array | undefined;
  for (let at = 0; at <= definitions.length; ) {
    const next = definitions.indexOf(NEXT_DEFINITION, at);
    const end = next < 0 ? definitions.length : next;
    let { word, rest } = firstWord(definitions.subarray(at, end));
    if (at === 0 && rangeWord !== '' && word.endsWith(rangeWord)) {
      if (word === rangeWord) ({ word, rest } = firstWord(rest));
      else word = word.slice(0, -rangeWord.length);
    }
    if (isShownAs(word, id)) return rest.slice();
    first ??= rest;
    at = end + 1;
  }
  return first!.slice();
}

/** The first word of a definition line, its ID, and what follows it, its title (a view), without the spaces around either. */
export function firstWord(definition: Uint8Array): { readonly word: string; readonly rest: Uint8Array } {
  const skip = (at: number, space: boolean): number => {
    while (at < definition.length && (space ? definition[at]! === SPACE : definition[at]! > SPACE)) at++;
    return at;
  };
  let end = definition.length;
  while (end > 0 && definition[end - 1] === SPACE) end--;
  const start = skip(0, true);
  const wordEnd = skip(start, false);
  const from = skip(wordEnd, true);
  return { word: decoder.decode(definition.subarray(start, wordEnd)), rest: definition.subarray(from, Math.max(from, end)) };
}
