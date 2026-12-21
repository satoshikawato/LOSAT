// The letters of a database's sequences as blastdbcmd gives them (WPUB-S14): the subjects of a `-db` run are not in the
// run's input, so an extraction (domain/extraction.ts) reads them by OID from the run's database, with the command line's
// own tool. Here are its words, its -entry_batch file, and the reading of its standard output.
import { intervalLength, type Interval } from './coordinates';
import { seqdbNameList } from './list-flags';
import type { DatabaseSnapshot } from './run';

/** Intervals of one sequence of a database. */
export interface DatabaseRead {
  readonly oid: number;
  /** The sequence's length, which the database must say too. */
  readonly length: number;
  readonly intervals: readonly Interval[];
}

const encoder = new TextEncoder();
const LF = 0x0a;

/** A name for the -entry_batch file that none of the run's files has. */
export function entryBatchName(files: ReadonlyArray<{ readonly name: string }>): string {
  const taken = new Set(files.map((file) => file.name));
  let name = 'entries.txt';
  for (let n = 2; taken.has(name); n++) name = `entries${n}.txt`;
  return name;
}

/**
 * blastdbcmd's argv: a line for each entry of `batch`, the length of the whole sequence and the letters of the entry's
 * range. -dbtype is said, since a folder can hold a protein and a nucleotide database of one name.
 */
export function databaseLettersArgv(database: Pick<DatabaseSnapshot, 'name' | 'kind'>, batch: string): readonly string[] {
  const type = database.kind === 'protein' ? 'prot' : 'nucl';
  return ['blastdbcmd', '-db', seqdbNameList('-db', [database.name]), '-dbtype', type, '-entry_batch', batch, '-outfmt', '%l %s'];
}

/** The -entry_batch file: a line for each interval, in order. A line without a strand reads the plus one. */
export function entryBatch(reads: readonly DatabaseRead[]): string {
  return reads.flatMap(({ oid, intervals }) => intervals.map(({ from, to }) => `gnl|BL_ORD_ID|${oid} ${from}-${to}\n`)).join('');
}

/** The bytes of blastdbcmd's standard output for `reads`. */
export function databaseLettersSize(reads: readonly DatabaseRead[]): number {
  let size = 0;
  for (const { length, intervals } of reads) for (const each of intervals) size += String(length).length + 2 + intervalLength(each);
  return size;
}

/** The lines of blastdbcmd's standard output for `reads`, cut to their letters as the output's bytes are given. */
export class DatabaseLetters {
  private readonly lines: Iterator<{ readonly head: Uint8Array; readonly letters: number }>;
  private line: { readonly head: Uint8Array; readonly letters: number } | undefined;
  /** The next byte of `line`. */
  private at = 0;

  constructor(reads: readonly DatabaseRead[]) {
    this.lines = lines(reads);
    this.line = this.lines.next().value;
  }

  /** The letters of the next bytes, as parts of `bytes`. Throws where they are not the lines that were asked for. */
  *cut(bytes: Uint8Array): Generator<Uint8Array, void, void> {
    for (let from = 0; from < bytes.length; ) {
      const { line } = this;
      if (line === undefined) throw new Error('blastdbcmd gave more than the letters asked for');
      const { head, letters } = line;
      const within = this.at - head.length;
      if (within >= 0 && within < letters) {
        const part = bytes.subarray(from, from + letters - within);
        yield part;
        this.at += part.length;
        from += part.length;
        continue;
      }
      if (bytes[from] !== (within < 0 ? head[this.at] : LF)) {
        throw new Error('blastdbcmd gave a sequence of another length than the results have: the database is not the one that was searched');
      }
      this.at++;
      from++;
      if (within === letters) {
        this.line = this.lines.next().value;
        this.at = 0;
      }
    }
  }
}

function* lines(reads: readonly DatabaseRead[]): Generator<{ readonly head: Uint8Array; readonly letters: number }, undefined, void> {
  for (const { length, intervals } of reads) {
    const head = encoder.encode(`${length} `);
    for (const each of intervals) yield { head, letters: intervalLength(each) };
  }
  return undefined;
}
