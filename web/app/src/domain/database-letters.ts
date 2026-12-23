// The letters and titles of a database's sequences as blastdbcmd gives them (WPUB-S14): the subjects of a `-db` run are not
// in the run's input, so an extraction (domain/extraction.ts) reads them by OID from the run's database, with the command
// line's own tool. No entry names a sequence by its OID in every database (`gnl|BL_ORD_ID|n` finds nothing in a version 5
// one, NCBI BLAST+ 2.17.0), so a run's sequences are kept by small alias files over the database (`databaseAliases`): one for
// each volume that holds some of them, with an OID list (`OIDLIST`) of them, whose bits NCBI counts from the first OID of
// each volume that it is applied to, and the range of their OIDs, which leaves the other volumes out. The first OID of each
// volume is asked for first (`infoArgv`, `volumeStartFiles`). A run of any number of sequences has a few files, and
// blastdbcmd reads each volume once, by ascending OID. Here are the runs of blastdbcmd that some intervals need, its words, and the reading of its standard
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
/**
 * The runs of blastdbcmd that give the letters of `reads`, in the order of the reads and of their intervals. Sequences
 * that fit are read whole, one after another together, at most `maxSequences` a run (no number by default: the files of
 * a run do not grow with its sequences); a longer one is read alone, in ranges that hold its intervals.
 */
export function databaseRuns(reads: readonly DatabaseRead[], maxLetters = DATABASE_RUN_LETTERS, maxSequences = Infinity): readonly DatabaseRun[] {
  const runs: DatabaseRun[] = [];
  let together: DatabaseRead[] = [];
  /** The OIDs of `together`: a run reads a sequence once, and a run has no number of sequences. */
  const oids = new Set<number>();
  let letters = 0;
  const endTogether = (): void => {
    if (together.length > 0) {
      runs.push({
        sequences: together.map(({ oid, length, id }) => ({ oid, length, id })).sort((a, b) => a.oid - b.oid),
        wanted: together.flatMap(({ oid, intervals }) => intervals.map((interval) => ({ oid, interval }))),
      });
    }
    together = [];
    oids.clear();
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
    if (letters + length > maxLetters || together.length === maxSequences || oids.has(oid)) endTogether();
    together.push(read);
    oids.add(oid);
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

/** A file that a blastdbcmd of the letters reads besides the run's directory, made for it. */
export interface MadeFile {
  readonly name: string;
  readonly bytes: Uint8Array<ArrayBuffer>;
}

/** The most bytes of what -info writes that are read (`infoArgv`): a few lines, and a line with the path of each volume. */
export const DATABASE_INFO_BYTES = 16 << 20;

/** The start of the made files' names, which no file of the run's directory has: an alias file's name is this and the place of its volume. */
export function databaseAliasPrefix(files: ReadonlyArray<{ readonly name: string }>): string {
  let prefix = 'sequence_';
  for (let n = 2; files.some((file) => file.name.startsWith(prefix)); n++) prefix = `sequence${n}_`;
  return prefix;
}

const aliasExtension = (database: Pick<DatabaseSnapshot, 'kind'>): string => (database.kind === 'protein' ? 'pal' : 'nal');
const dbtype = (database: Pick<DatabaseSnapshot, 'kind'>): string => (database.kind === 'protein' ? 'prot' : 'nucl');

/**
 * The OID list file (`OIDLIST`) that keeps `oids` of a volume, counted from its first OID, as makeblastdb writes one: the
 * big-endian index of the last OID, then a bit for each OID, the first of a byte in its most significant bit, in whole 32-bit
 * words.
 */
export function oidList(oids: readonly number[]): Uint8Array<ArrayBuffer> {
  const last = oids.reduce((most, oid) => Math.max(most, oid), 0);
  const bytes = new Uint8Array(4 + Math.ceil((last + 1) / 32) * 4);
  new DataView(bytes.buffer).setUint32(0, last);
  for (const oid of oids) bytes[4 + (oid >> 3)]! |= 0x80 >> (oid & 7);
  return bytes;
}

/**
 * blastdbcmd's argv for what it says of the databases of `names` (-info), which ends with the whole paths of their volumes, and
 * of the alias files that their alias files name, whose volumes it does not name (NCBI BLAST+ 2.17.0; `-metadata` names the files
 * without their folders).
 */
export const infoArgv = (database: Pick<DatabaseSnapshot, 'kind'>, names: readonly string[]): readonly string[] => [
  ...['blastdbcmd', '-db', seqdbNameList('-db', names)],
  ...['-dbtype', dbtype(database), '-info'],
];

/** The line of -info before its volumes, after the lines of the database's title, numbers, date and version. */
const VOLUMES = '\nVolumes:\n';

/**
 * What -info names at its end, under `Volumes:`, a whole path a line after a tab: the volumes, and the alias files of a level
 * below (`.nal`, `.pal`), given without their extension, whose volumes another -info names. A volume may be named again on
 * another path of alias files; blastdbcmd numbers the volumes of a database by their names, not by the order of the files.
 */
export function infoVolumes(output: Uint8Array, database: Pick<DatabaseSnapshot, 'kind'>): { readonly volumes: readonly string[]; readonly aliases: readonly string[] } {
  const text = decoder.decode(output);
  const at = text.indexOf(VOLUMES);
  const lines = at < 0 ? [] : text.slice(at + VOLUMES.length).split('\n').filter((line) => line !== '');
  if (lines.length === 0 || lines.some((line) => !line.startsWith('\t') || line.length === 1)) {
    throw new Error(`blastdbcmd did not name the volumes of the database: ${NOT_THE_DATABASE}`);
  }
  const alias = `.${aliasExtension(database)}`;
  const paths = lines.map((line) => line.slice(1));
  return {
    volumes: paths.filter((path) => !path.endsWith(alias)),
    aliases: paths.filter((path) => path.endsWith(alias)).map((path) => path.slice(0, -alias.length)),
  };
}

const volumesName = (prefix: string): string => `${prefix}volumes`;

/**
 * The files that give the first OID of each volume of a database of several (`volumeStartArgv`): an alias file whose DBLIST
 * names the database, whose OIDs it keeps, and then each of its volumes (`infoVolumes`), which no list of the database's alias
 * files restricts, with the OID list of the first OID, which NCBI applies to each volume. It names no other volume: one would
 * be numbered among the database's by its name.
 */
export function volumeStartFiles(database: Pick<DatabaseSnapshot, 'name' | 'kind'>, volumes: readonly string[], prefix: string): readonly MadeFile[] {
  const name = volumesName(prefix);
  return [
    { name: `${name}.${aliasExtension(database)}`, bytes: encoder.encode(`TITLE ${name}\nDBLIST ${seqdbNameList('-db', [database.name, ...volumes])}\nOIDLIST ${name}.msk\n`) },
    { name: `${name}.msk`, bytes: oidList([0]) },
  ];
}

/** blastdbcmd's argv for the first OID of each volume, on the files of `volumeStartFiles`: one line each, by ascending OID. */
export const volumeStartArgv = (database: Pick<DatabaseSnapshot, 'kind'>, prefix: string): readonly string[] => [
  ...['blastdbcmd', '-db', volumesName(prefix), '-dbtype', dbtype(database)],
  ...['-entry', 'all', '-outfmt', '%o'],
];

/** The first OID of each of the `volumes` volumes, from the output of `volumeStartArgv`: 0, then ascending, one for each. */
export function volumeStarts(output: Uint8Array, volumes: number): readonly number[] {
  const starts = decoder.decode(output).split('\n').filter((line) => line !== '').map((line) => (/^\d+$/.test(line) ? Number(line) : NaN));
  if (starts.length !== volumes || starts[0] !== 0 || starts.some((start, k) => !Number.isSafeInteger(start) || (k > 0 && start <= starts[k - 1]!))) {
    throw new Error(`blastdbcmd did not give the first OIDs of the volumes of the database: ${NOT_THE_DATABASE}`);
  }
  return starts;
}

/** The OIDs of a run's sequences by the volume that holds them: its place among `starts`, the first OID of each volume, ascending. */
function volumeGroups(run: DatabaseRun, starts: readonly number[]): ReadonlyArray<{ readonly volume: number; readonly oids: number[] }> {
  const groups: Array<{ readonly volume: number; readonly oids: number[] }> = [];
  for (const { oid } of run.sequences) {
    let volume = starts.length - 1;
    while (volume > 0 && starts[volume]! > oid) volume--;
    const last = groups.at(-1);
    if (last?.volume === volume) last.oids.push(oid);
    else groups.push({ volume, oids: [oid] });
  }
  return groups;
}

/**
 * The alias files of a run's sequences, for the directory of the run's database, with their OID lists: one for each volume
 * that holds some of them, whose OID list keeps them, counted from the volume's first OID, and whose FIRST_OID and LAST_OID,
 * counted from 1, keep the same OIDs out of the other volumes.
 */
function databaseAliases(database: Pick<DatabaseSnapshot, 'name' | 'kind'>, run: DatabaseRun, prefix: string, starts: readonly number[]): readonly MadeFile[] {
  const list = seqdbNameList('-db', [database.name]);
  return volumeGroups(run, starts).flatMap(({ volume, oids }) => {
    const name = `${prefix}${volume}`;
    const text = `TITLE ${name}\nDBLIST ${list}\nOIDLIST ${name}.msk\nFIRST_OID ${oids[0]! + 1}\nLAST_OID ${oids.at(-1)! + 1}\n`;
    return [
      { name: `${name}.${aliasExtension(database)}`, bytes: encoder.encode(text) },
      { name: `${name}.msk`, bytes: oidList(oids.map((oid) => oid - starts[volume]!)) },
    ];
  });
}

/** The name of the file of the IDs that the results show for a run's sequences (`shownTitle`), one a line, in the run's order. */
const shownIdsFile = (prefix: string): string => `${prefix}shown.txt`;

/**
 * The files that the blastdbcmd of `form` on a run's sequences reads besides the run's directory, where `starts` are the
 * first OIDs of the database's volumes: the alias files and OID lists of the sequences, and for `shownTitle` the file of their
 * IDs (-entry_batch, which takes an ID with a comma whole, where -entry would split it); for `titlesByIds`, which names the
 * database itself, that file alone.
 */
export function databaseFiles(
  database: Pick<DatabaseSnapshot, 'name' | 'kind'>,
  run: DatabaseRun,
  prefix: string,
  form: DatabaseForm,
  starts: readonly number[],
): readonly MadeFile[] {
  const ids = { name: shownIdsFile(prefix), bytes: encoder.encode(run.sequences.map(({ id }) => `${id}\n`).join('')) };
  if (form === 'titlesByIds') return [ids];
  const aliases = databaseAliases(database, run, prefix, starts);
  return form === 'shownTitle' ? [...aliases, ids] : aliases;
}

/** The letters that a run gives of its sequence of `length` letters. */
const givenLetters = (run: DatabaseRun, length: number): number => (run.range === undefined ? length : intervalLength(run.range));

/**
 * What blastdbcmd is asked for: a line for each sequence with its OID and its whole length (`length`), and with its letters
 * too (`lines`), where a stop and a gap of a protein are one byte; its FASTA, the letters on one line, under its definition
 * lines on one line, `^A` between them (`fasta`), or under a line with whole IDs, whose title NCBI rewrites (`longIds`); or a
 * line for each of its definition lines, with its OID, accession and title (`titles`), or without the accession (`bareTitles`);
 * or a line with the title of the definition line that has the ID that the results show (`shownTitle`, -target_only), which
 * blastdbcmd gives where it refuses the accessions of a sequence with a line without an ID. `titlesByIds` are the `titles`
 * of sequences found in the database itself by the IDs that the results show (-entry_batch without -target_only gives every
 * definition line of each, in the order of the IDs), which opens no alias file: a database without IDs of its own refuses
 * them, and an ID of several sequences gives each. `linesTitles` has a line for each definition line of each sequence, with
 * its OID, whole length, accession, title and letters (a protein's stops and gaps as in `lines`): one run for both.
 */
export type DatabaseForm = 'length' | 'lines' | 'fasta' | 'longIds' | 'titles' | 'bareTitles' | 'shownTitle' | 'titlesByIds' | 'linesTitles';

/** The forms that give titles alone (`databaseTitles`). */
export type TitleForm = 'titles' | 'bareTitles' | 'shownTitle' | 'titlesByIds';

const FIELDS = {
  length: '%o %l',
  lines: '%o %l %s',
  titles: '%o %a %t',
  titlesByIds: '%o %a %t',
  bareTitles: '%o %t',
  shownTitle: '%o %t',
  linesTitles: '%o %l %a %t %s',
} as const;

/**
 * blastdbcmd's argv for a run on its alias files (`databaseFiles`), or on the database (`titlesByIds`). -dbtype is said, since a folder can
 * hold a protein and a nucleotide database of one name.
 */
export function databaseArgv(database: Pick<DatabaseSnapshot, 'name' | 'kind'>, run: DatabaseRun, prefix: string, form: DatabaseForm, starts: readonly number[]): readonly string[] {
  const fasta = form === 'fasta' || form === 'longIds';
  const longest = run.sequences.reduce((most, { length }) => Math.max(most, givenLetters(run, length)), 0);
  const entry = { shownTitle: ['-entry_batch', shownIdsFile(prefix), '-target_only'], titlesByIds: ['-entry_batch', shownIdsFile(prefix)] } as const;
  const names = form === 'titlesByIds' ? [database.name] : volumeGroups(run, starts).map(({ volume }) => `${prefix}${volume}`);
  return [
    ...['blastdbcmd', '-db', seqdbNameList('-db', names)],
    ...['-dbtype', dbtype(database)],
    ...(form === 'shownTitle' || form === 'titlesByIds' ? entry[form] : ['-entry', 'all']),
    ...(run.range !== undefined && (fasta || form === 'lines' || form === 'linesTitles') ? ['-range', intervalText(run.range)] : []),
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

/**
 * The most bytes of the standard output of a run's blastdbcmd that are read into memory: the letters asked for, and
 * `DATABASE_RUN_DEFINITIONS`; the latter alone for `titlesByIds`, which has no letters.
 */
export const databaseOutputLimit = (run: DatabaseRun, form?: DatabaseForm): number =>
  form === 'titlesByIds' ? DATABASE_RUN_DEFINITIONS : run.sequences.reduce((sum, { length }) => sum + givenLetters(run, length) + 1, DATABASE_RUN_DEFINITIONS);

/** What blastdbcmd writes for the lengths of a run's sequences (`length`), which the FASTA of a range does not tell. */
export const databaseLengths = (run: DatabaseRun): string => run.sequences.map(({ oid, length }) => `${oid} ${length}\n`).join('');

/** What a run gives. */
export interface DatabaseSequences {
  /** The letters that the run was made for, those of each of its `wanted` one after another. */
  readonly letters: Uint8Array;
  /** What follows the ID of each of its sequences on the line of blastdbcmd's FASTA, by OID (`databaseTitle`). Empty for a `laterRange`. */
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

/** A definition line of a sequence as blastdbcmd gives it: its accession (none in `bareTitles` and `shownTitle`) and its title (a view). */
export interface TitleLine {
  readonly own: string;
  readonly text: Uint8Array;
}

/**
 * The definition lines of each of `sequences`, by OID, from the whole standard output of the blastdbcmd of their `titles` or
 * `titlesByIds` (all of them), of their `bareTitles` (all, without accessions) or of their `shownTitle` (the one of the ID
 * that the results show). Throws where a sequence has none, or the output has more.
 */
export function databaseTitleLines(sequences: DatabaseRun['sequences'], output: Uint8Array, form: TitleForm): ReadonlyMap<number, readonly TitleLine[]> {
  const byOid = new Map<number, readonly TitleLine[]>();
  const accessions = form === 'titles' || form === 'titlesByIds';
  let at = 0;
  for (const { oid } of sequences) {
    const head = encoder.encode(`${oid} `);
    const lines: TitleLine[] = [];
    while (at < output.length && head.every((byte, i) => output[at + i] === byte)) {
      const end = output.indexOf(LF, at);
      const from = accessions ? output.indexOf(SPACE, at + head.length) + 1 : at + head.length;
      if (end < from || from === 0) break;
      lines.push({ own: accessions ? decoder.decode(output.subarray(at + head.length, from - 1)) : '', text: output.subarray(from, end) });
      at = end + 1;
    }
    if (lines.length === 0) throw new Error(`blastdbcmd did not give the title of the sequence of OID ${oid}: ${NOT_THE_DATABASE}`);
    byOid.set(oid, lines);
  }
  checkEnd(output, at);
  return byOid;
}

/** The line of `lines` whose title is shown for a sequence that the results show as `id`: that of the ID, else the first. */
function shownLine(lines: readonly TitleLine[], id: string): number {
  return Math.max(0, lines.findIndex(({ own }) => isShownAs(own, id)));
}

/**
 * The shown line (`shownLine`), and whether it has an ID of its own. blastdbcmd 2.17.0's FASTA writes such a line as its
 * ID, a space and its title, as the database keeps it, spaces and all (`>s4  two spaces` where makeblastdb -parse_seqids
 * read `>s4  two spaces`; `>s3 ` without a title). A line of a database without IDs of its own (made without
 * -parse_seqids) it writes as its title alone, whose first word is the ID that the results show (`>s3`).
 */
function lineTitle(lines: readonly TitleLine[], id: string): { readonly line: number; readonly text: Uint8Array; readonly ownId: boolean; readonly titleAlone: boolean } {
  const line = shownLine(lines, id);
  const { own, text } = lines[line]!;
  const ownId = !own.startsWith(NO_ID);
  return { line, text, ownId, titleAlone: !ownId && !isShownAs(own, id) };
}

/** What follows the first word of a title (a view): the spaces after it and the rest, as they are; nothing after a title of one word. */
function afterFirstWord(text: Uint8Array): Uint8Array {
  let end = 0;
  while (end < text.length && text[end]! > SPACE) end++;
  return text.subarray(end);
}

/** Whether the title of a sequence with `lines` that the results show as `id` is "N/A" by blastdbcmd and its FASTA tells whether it is that title or none (`databaseTitle`). */
export function titleNeedsDefinition(lines: readonly TitleLine[], id: string): boolean {
  const { text, ownId } = lineTitle(lines, id);
  return ownId && decoder.decode(text) === NO_TITLE;
}

/**
 * What follows the ID on the line of blastdbcmd's FASTA of a sequence with definition `lines` (`databaseTitleLines` of `form`;
 * `linesTitles`) that the results show as `id` (`lineTitle`): a space and the title of the line with that ID, or of the first;
 * of `bareTitles`, which have no IDs, of the first; of `shownTitle`, the one line. blastdbcmd gives "N/A" for a line without a
 * title too; such a line has none (a space alone) unless the sequence's FASTA (`definition`) has that title (`hasTitleNa`). The
 * FASTA does not tell which line a `shownTitle` is, so there "N/A" is none. In a database without IDs of its own it is what
 * follows the title's first word, "N/A" too.
 */
export function databaseTitle(lines: readonly TitleLine[], id: string, form: TitleForm | 'linesTitles', definition?: Uint8Array): Uint8Array {
  const { line, text, ownId, titleAlone } = lineTitle(lines, id);
  if (titleAlone) return afterFirstWord(text).slice();
  const texts = lines.map((each) => each.text);
  const none = decoder.decode(text) === NO_TITLE && !(form !== 'shownTitle' && ownId && hasTitleNa(definition, texts, line) === true);
  const after = new Uint8Array(none ? 1 : 1 + text.length);
  after[0] = SPACE;
  if (!none) after.set(text, 1);
  return after;
}

/**
 * What follows the ID of each of `sequences` on the line of blastdbcmd's FASTA (`databaseTitle`, with its FASTA's line:
 * `definitions`, by OID), from the whole standard output of the blastdbcmd of their `form` (`databaseTitleLines`).
 */
export function databaseTitles(sequences: DatabaseRun['sequences'], output: Uint8Array, form: TitleForm, definitions?: ByOid): ByOid {
  const lines = databaseTitleLines(sequences, output, form);
  return new Map(sequences.map(({ oid, id }) => [oid, databaseTitle(lines.get(oid)!, id, form, definitions?.get(oid))]));
}

/**
 * The letters (views of the output) and the definition lines of a run's sequences from the whole standard output of the
 * blastdbcmd of their `linesTitles`. Throws where a line is not of the OID, the length and the number of letters that were
 * asked for, or a sequence has none.
 */
export function databaseLinesTitles(run: DatabaseRun, output: Uint8Array): { readonly letters: ByOid; readonly lines: ReadonlyMap<number, readonly TitleLine[]> } {
  const [letters, byOid] = [new Map<number, Uint8Array>(), new Map<number, readonly TitleLine[]>()];
  let at = 0;
  for (const { oid, length } of run.sequences) {
    const head = encoder.encode(`${oid} ${length} `);
    const given = givenLetters(run, length);
    const lines: TitleLine[] = [];
    while (at < output.length && head.every((byte, i) => output[at + i] === byte)) {
      const end = output.indexOf(LF, at);
      const from = at + head.length;
      // The accession, a space, the title, a space and the letters, which have no space.
      const [space, textEnd] = [output.indexOf(SPACE, from), end - given - 1];
      const line = output.subarray(textEnd + 1, end);
      if (end < 0 || space < 0 || space >= textEnd || output[textEnd] !== SPACE || line.includes(SPACE)) {
        throw new Error(`blastdbcmd did not give ${given} letters of the sequence of OID ${oid}: ${NOT_THE_DATABASE}`);
      }
      if (lines.length === 0) letters.set(oid, line);
      lines.push({ own: decoder.decode(output.subarray(from, space)), text: output.subarray(space + 1, textEnd) });
      at = end + 1;
    }
    if (lines.length === 0) throw new Error(`blastdbcmd did not give the sequence of OID ${oid} with its ${length} letters: ${NOT_THE_DATABASE}`);
    byOid.set(oid, lines);
  }
  checkEnd(output, at);
  return { letters, lines: byOid };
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
  const parts = definitionParts(wordAndText(definition).rest);
  const within = lines.map((title) => separators(title, 0).length);
  if (line > 0 && parts.length !== within.reduce((sum, count) => sum + count + 1, 0)) return undefined;
  const part = parts[within.slice(0, line).reduce((sum, count) => sum + count + 1, 0)]!;
  const title = decoder.decode(line === 0 ? part : wordAndText(part).rest);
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

/**
 * The first word of a line of blastdbcmd's output, an ID, and what follows it (a view), without the spaces around either
 * (the titles that a sequence's FASTA line is compared with; extraction.ts `firstWord` splits a record's definition line as
 * NCBI's FASTA reader keeps it).
 */
function wordAndText(definition: Uint8Array): { readonly word: string; readonly rest: Uint8Array } {
  const text = withoutSpaces(definition);
  let end = 0;
  while (end < text.length && text[end]! > SPACE) end++;
  return { word: decoder.decode(text.subarray(0, end)), rest: withoutSpaces(text.subarray(end)) };
}
