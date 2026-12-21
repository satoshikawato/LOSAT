// The letters of a database's sequences as blastdbcmd gives them (WPUB-S14): the subjects of a `-db` run are not in the
// run's input, so an extraction (domain/extraction.ts) reads them by OID from the run's database, with the command line's
// own tool. No entry names a sequence by its OID in every database (`gnl|BL_ORD_ID|n` finds nothing in a version 5 one,
// NCBI BLAST+ 2.17.0), so each sequence gets a small alias file that has it alone (`databaseAliases`), and one -db names
// several of them. Here are the runs of blastdbcmd that some intervals need, its words, and the reading of its standard
// output, of which every line must say the OID and the length that were asked for. A line does not tell a protein's stops from
// its gaps, which its FASTA does (`withStopsAndGaps`).
import { intervalLength, intervalText, type Interval } from './coordinates';
import { seqdbNameList } from './list-flags';
import type { DatabaseSnapshot } from './run';

/** Intervals of one sequence of a database. */
export interface DatabaseRead {
  readonly oid: number;
  /** The sequence's length, which the database must say too. */
  readonly length: number;
  readonly intervals: readonly Interval[];
}

/** One run of blastdbcmd: a line for each sequence. */
export interface DatabaseRun {
  /** By ascending OID, each once, as blastdbcmd gives them whatever the order of the names in its -db. */
  readonly sequences: ReadonlyArray<{ readonly oid: number; readonly length: number }>;
  /**
   * The -range of the run's only sequence; without it the sequences are given whole. No range serves several sequences:
   * one that starts after the end of a sequence gives the whole of it, without an error.
   */
  readonly range?: Interval;
  /** What is wanted of the lines, in the order in which it was asked for. */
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
        sequences: together.map(({ oid, length }) => ({ oid, length })).sort((a, b) => a.oid - b.oid),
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
function ranges({ oid, length, intervals }: DatabaseRead, maxLetters: number): readonly DatabaseRun[] {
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
  return parts.map(({ range, wanted }) => ({ sequences: [{ oid, length }], range, wanted: wanted.map((interval) => ({ oid, interval })) }));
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

/**
 * blastdbcmd's argv for a run on its alias files: a line for each sequence with its OID in the database, its whole length
 * and its letters (`lines`), or its FASTA, whose letters are on one line (`fasta`), or a line for each of its definition
 * lines with its OID, accession and title (`titles`). -dbtype is said, since a folder can hold a protein and a nucleotide database
 * of one name.
 */
export function databaseLettersArgv(database: Pick<DatabaseSnapshot, 'kind'>, run: DatabaseRun, prefix: string, form: 'lines' | 'fasta' | 'titles' = 'lines'): readonly string[] {
  const longest = (): number => Math.max(...run.sequences.map(({ length }) => givenLetters(run, length)));
  return [
    ...['blastdbcmd', '-db', seqdbNameList('-db', run.sequences.map(({ oid }) => `${prefix}${oid}`))],
    ...['-dbtype', database.kind === 'protein' ? 'prot' : 'nucl', '-entry', 'all'],
    ...(run.range === undefined ? [] : ['-range', intervalText(run.range)]),
    ...(form === 'fasta' ? ['-outfmt', '%f', '-line_length', String(longest())] : ['-outfmt', form === 'lines' ? '%o %l %s' : '%o %a %t']),
  ];
}

const encoder = new TextEncoder();
const LF = 0x0a;
const SPACE = 0x20;
/** What a line has for a stop and for a gap of a protein: `%s` writes IUPACaa, which has no letter for either; FASTA has `*` and `-`. */
const NO_LETTER = 0xff;
const [STOP, GAP, DEFLINE] = encoder.encode('*->');
export const NOT_THE_DATABASE = 'the database is not the one that was searched';

const lineHead = ({ oid, length }: { readonly oid: number; readonly length: number }): string => `${oid} ${length} `;
/** The letters that a run gives of its sequence of `length` letters. */
const givenLetters = (run: DatabaseRun, length: number): number => (run.range === undefined ? length : intervalLength(run.range));

/** The bytes of the standard output of a run's blastdbcmd. */
export const databaseOutputSize = (run: DatabaseRun): number =>
  run.sequences.reduce((sum, sequence) => sum + lineHead(sequence).length + givenLetters(run, sequence.length) + 1, 0);

/**
 * The letters that a run was made for, those of each of `wanted` one after another, from the whole standard output of its
 * blastdbcmd. Throws, and gives no letters, where a line is not of the OID, the length and the number of letters that were
 * asked for.
 */
export function databaseLetters(run: DatabaseRun, output: Uint8Array): Uint8Array {
  /** Where the first letter of each sequence's line is, by OID. */
  const starts = new Map<number, number>();
  let at = 0;
  for (const sequence of run.sequences) {
    const { oid, length } = sequence;
    const head = encoder.encode(lineHead(sequence));
    if (!head.every((byte, i) => output[at + i] === byte)) {
      throw new Error(`blastdbcmd did not give the sequence of OID ${oid} with its ${length} letters: ${NOT_THE_DATABASE}`);
    }
    const start = at + head.length;
    const expected = givenLetters(run, length);
    const end = output.indexOf(LF, start);
    if (end - start !== expected) {
      throw new Error(`blastdbcmd gave ${end < 0 ? 'no whole line' : `${end - start} letters`}, not the ${expected} asked for, of the sequence of OID ${oid}: ${NOT_THE_DATABASE}`);
    }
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
  return letters;
}

/** Whether letters of a run have a stop or a gap that its lines do not tell (`withStopsAndGaps`). */
export const hasStopOrGap = (letters: Uint8Array): boolean => letters.includes(NO_LETTER);

/**
 * The standard output of a run's blastdbcmd (`lines`, which `databaseLetters` has read) with the stops and the gaps that the
 * `fasta` of the same run gives. Throws where the two are not the same letters otherwise.
 */
export function withStopsAndGaps(run: DatabaseRun, lines: Uint8Array, fasta: Uint8Array): Uint8Array {
  const whole = lines.slice();
  let line = 0;
  let at = 0;
  for (const sequence of run.sequences) {
    const first = line + lineHead(sequence).length;
    const count = givenLetters(run, sequence.length);
    const start = fasta.indexOf(LF, at) + 1;
    let same = fasta[at] === DEFLINE && start > 0 && fasta[start + count] === LF;
    for (let i = 0; same && i < count; i++) {
      const letter = fasta[start + i]!;
      if (lines[first + i] === NO_LETTER) {
        same = letter === STOP || letter === GAP;
        whole[first + i] = letter;
      } else same = letter === lines[first + i];
    }
    if (!same) throw new Error(`blastdbcmd gave other letters in the FASTA of the sequence of OID ${sequence.oid}: ${NOT_THE_DATABASE}`);
    line = first + count + 1;
    at = start + count + 1;
  }
  if (at !== fasta.length) throw new Error(`blastdbcmd gave more than the sequences asked for: ${NOT_THE_DATABASE}`);
  return whole;
}

/** A sequence of a database whose title is wanted, and the ID that the results of the run show for it. */
export interface TitledSequence {
  readonly oid: number;
  readonly length: number;
  readonly id: string;
}

/**
 * The runs of blastdbcmd that give the titles of `sequences`, which come by ascending OID: they give no letters, so only the
 * number of the alias files bounds a run.
 */
export function titleRuns(sequences: readonly TitledSequence[], maxSequences = DATABASE_RUN_SEQUENCES): ReadonlyArray<{ readonly run: DatabaseRun; readonly sequences: readonly TitledSequence[] }> {
  const runs: Array<{ readonly run: DatabaseRun; readonly sequences: readonly TitledSequence[] }> = [];
  for (let at = 0; at < sequences.length; at += maxSequences) {
    const part = sequences.slice(at, at + maxSequences);
    runs.push({ run: { sequences: part.map(({ oid, length }) => ({ oid, length })), wanted: [] }, sequences: part });
  }
  return runs;
}

/** What blastdbcmd writes for a title that a definition line does not have. */
const NO_TITLE = 'N/A';
/** The accession that blastdbcmd gives a sequence of a database without IDs of its own (made without -parse_seqids). */
const NO_ID = 'BL_ORD_ID:';

/**
 * The title of each of `sequences`, from the standard output of the blastdbcmd of their `titles`: a sequence has a line for
 * each of its definition lines, and the title is that of the line with the accession that the results show, or of the first. In a
 * database without IDs a title begins with that ID, which is taken off.
 */
export function databaseTitles(sequences: readonly TitledSequence[], output: Uint8Array): readonly Uint8Array[] {
  const text = (from: number, to: number): string => new TextDecoder().decode(output.subarray(from, to));
  let at = 0;
  const titles = sequences.map(({ oid, id }) => {
    const head = encoder.encode(`${oid} `);
    let title: Uint8Array | undefined;
    let found = false;
    while (at < output.length && head.every((byte, i) => output[at + i] === byte)) {
      const end = output.indexOf(LF, at);
      const idEnd = output.indexOf(SPACE, at + head.length);
      if (end < 0 || idEnd < 0 || idEnd > end) break;
      const own = text(at + head.length, idEnd);
      if (title === undefined || (!found && isShownAs(own, id))) {
        found = isShownAs(own, id);
        title = titleWithoutId(output.subarray(idEnd + 1, end), own.startsWith(NO_ID) ? encoder.encode(id) : undefined);
      }
      at = end + 1;
    }
    if (title === undefined) throw new Error(`blastdbcmd did not give the title of the sequence of OID ${oid}: ${NOT_THE_DATABASE}`);
    return title;
  });
  if (at !== output.length) throw new Error(`blastdbcmd gave more than the sequences asked for: ${NOT_THE_DATABASE}`);
  return titles;
}

/** Whether results that show `shown` (saccver) have it from the definition line whose accession blastdbcmd writes as `own` (`%a`): only a PIR one differs, `pir||A12345` for `A12345`. */
const isShownAs = (own: string, shown: string): boolean => own === shown || own.endsWith(`|${shown}`);

function titleWithoutId(title: Uint8Array, id: Uint8Array | undefined): Uint8Array {
  const from = id !== undefined && id.every((byte, i) => title[i] === byte) && (title.length === id.length || title[id.length] === SPACE) ? id.length + 1 : 0;
  const rest = title.slice(from);
  return new TextDecoder().decode(rest) === NO_TITLE ? new Uint8Array() : rest;
}
