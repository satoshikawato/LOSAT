// The letters and titles that the runs of a database's sequences are read for (domain/database-letters.ts), asked of
// blastdbcmd one form after another. The titles are blastdbcmd's `%t` of the definition line whose ID the results show: the
// FASTA does not tell them for certain, since it joins a later line without an ID to the title before it (`>AAA00007.1 t0 t1`,
// where NCBI shows `t0`). They are asked once for all the runs, by the IDs that the results show (`titlesByIds`), which opens
// no alias file; each run then asks for its FASTA. A database without a file of IDs is not asked for them; there, and where
// they are refused, each run asks for its letters and titles in one form (`linesTitles`). Where that is refused too (a
// sequence with a definition line without an ID), each run asks for its FASTA and its titles apart (`readDatabaseRun`).
// Where blastdbcmd refuses the FASTA of a run, as LOSAT's does for a title in which NCBI reads an ID with a warning
// (` >gb|A|B|C|D`), or writes it without the definition line of a sequence (whose first one has no ID), the letters are
// asked for apart: one such title does not stop a file.
import {
  databaseFasta,
  databaseLengths,
  databaseLines,
  databaseLinesTitles,
  databaseTitle,
  databaseTitleLines,
  databaseTitles,
  hasStopOrGap,
  NOT_THE_DATABASE,
  titleNeedsDefinition,
  wantedLetters,
  type ByOid,
  type DatabaseFasta,
  type DatabaseForm,
  type DatabaseRun,
  type DatabaseSequences,
  type TitleForm,
  type TitleLine,
  type Titles,
} from '../domain/database-letters';

/** The standard output of the blastdbcmd of `form` on the sequences of a run. */
export type DatabaseOutput = (run: DatabaseRun, form: DatabaseForm) => Promise<Uint8Array>;

/** A blastdbcmd that ended with another exit status than 0, with its words. */
export class BlastdbcmdRefusal extends Error {}

/** A blastdbcmd whose standard output is more than is read at once (`databaseOutputLimit`). */
export class BlastdbcmdTooLarge extends Error {}

/** Nothing for a blastdbcmd that refused; another error is thrown again. */
function noneWhereRefused(error: unknown): undefined {
  if (!(error instanceof BlastdbcmdRefusal)) throw error;
}

/** Nothing for a blastdbcmd that refused, or whose output is more than is read at once; another error is thrown again. */
function noneWhereRefusedOrTooLarge(error: unknown): undefined {
  if (!(error instanceof BlastdbcmdTooLarge)) return noneWhereRefused(error);
}

/** `output`, which begins no blastdbcmd once `checkOpen` throws. */
const askedWhileOpen =
  (output: DatabaseOutput, checkOpen: () => void): DatabaseOutput =>
  (run, form) => {
    checkOpen();
    return output(run, form);
  };

/**
 * What each of `runs` (of one database, `databaseRuns`) is made for, in their order: its letters, and the titles of its
 * sequences but for a `laterRange`, whose sequence's titles the run of its first range gives. Where the database may have
 * IDs of its own (`ownIds`, domain/blast-db.ts `databaseFilesHaveIds`), the titles of all of them are asked first, once
 * (`titlesByIds`); where it has none, or that is refused, or gives other sequences than those asked for (an ID of several
 * of them), each run reads its letters and titles together (`linesTitles`), until one is refused, and then apart
 * (`readDatabaseRun`), as each run does where they are more than is read at once. `checkOpen` lets no other blastdbcmd begin
 * in a turn of the engine that has ended. `listed`: the list of the search restricted the database (`readDatabaseRun`).
 */
export async function* readDatabaseRuns(
  runs: readonly DatabaseRun[],
  output: DatabaseOutput,
  checkOpen: () => void,
  listed: boolean,
  ownIds: boolean,
): AsyncGenerator<DatabaseSequences, void, void> {
  if (runs.length === 0) return;
  const ask = askedWhileOpen(output, checkOpen);
  // Without a file of IDs, blastdbcmd would refuse them, with a line for each (5,000 lines for as many sequences).
  const byIds = ownIds ? await titlesByIds(runs, ask) : undefined;
  let oneForm = byIds === undefined;
  for (const run of runs) {
    if (byIds !== undefined && byIds !== 'apart') {
      const { letters, definitions } = await lettersOf(run, ask);
      const titles = new Map(run.laterRange ? [] : run.sequences.map(({ oid, id }) => [oid, databaseTitle(byIds.get(oid)!, id, 'titlesByIds', definitions?.get(oid))]));
      yield { letters: wantedLetters(run, letters), titles };
      continue;
    }
    const read = oneForm ? await linesTitles(run, ask).catch(noneWhereRefusedOrTooLarge) : undefined;
    oneForm &&= read !== undefined;
    yield read ?? (await readDatabaseRun(run, output, checkOpen, listed));
  }
}

/**
 * The definition lines of the sequences of `runs` (their first ranges) by OID, by the IDs that the results show; undefined
 * where blastdbcmd refuses them or gives other sequences, and `apart` where they are more than is read at once.
 */
async function titlesByIds(runs: readonly DatabaseRun[], ask: DatabaseOutput): Promise<ReadonlyMap<number, readonly TitleLine[]> | 'apart' | undefined> {
  const byOid = new Map(runs.flatMap(({ sequences, laterRange }) => (laterRange ? [] : sequences.map((sequence) => [sequence.oid, sequence] as const))));
  const sequences = [...byOid.values()].sort((a, b) => a.oid - b.oid);
  let output: Uint8Array;
  try {
    output = await ask({ sequences, wanted: [] }, 'titlesByIds');
  } catch (error) {
    if (error instanceof BlastdbcmdTooLarge) return 'apart';
    return noneWhereRefused(error);
  }
  try {
    return databaseTitleLines(sequences, output, 'titlesByIds');
  } catch {
    return undefined;
  }
}

/** A run's letters and titles from one blastdbcmd (`linesTitles`); one more for a protein's stops and gaps, and for the FASTA where a title is "N/A". */
async function linesTitles(run: DatabaseRun, ask: DatabaseOutput): Promise<DatabaseSequences> {
  const given = databaseLinesTitles(run, await ask(run, 'linesTitles'));
  const [letters, lines] = [new Map(given.letters), given.lines];
  await clearStopsAndGaps(run, letters, ask);
  if (run.laterRange) return { letters: wantedLetters(run, letters), titles: new Map() };
  const unsure = run.sequences.filter(({ oid, id }) => titleNeedsDefinition(lines.get(oid)!, id));
  const definitions = unsure.length === 0 ? undefined : (await fastaOf({ ...run, sequences: unsure }, ask))?.definitions;
  const titles = new Map(run.sequences.map(({ oid, id }) => [oid, databaseTitle(lines.get(oid)!, id, 'linesTitles', definitions?.get(oid))]));
  return { letters: wantedLetters(run, letters), titles };
}

/** The FASTA of a run's sequences; undefined where blastdbcmd refuses it, or writes a sequence without its definition line. */
async function fastaOf(run: DatabaseRun, ask: DatabaseOutput): Promise<DatabaseFasta | undefined> {
  const written = await ask(run, 'fasta').catch(noneWhereRefused);
  return written === undefined ? undefined : databaseFasta(run, written);
}

/** The letters of a run's sequences, from its FASTA, with their definition lines, or without them where the FASTA is refused. */
async function lettersOf(run: DatabaseRun, ask: DatabaseOutput): Promise<{ readonly letters: ByOid; readonly definitions?: ByOid }> {
  // The FASTA of a range does not tell the length of its sequence.
  if (run.range !== undefined && new TextDecoder().decode(await ask(run, 'length')) !== databaseLengths(run)) {
    throw new Error(`blastdbcmd gave another length of the sequence: ${NOT_THE_DATABASE}`);
  }
  const fasta = await fastaOf(run, ask);
  return fasta ?? { letters: await lettersAlone(run, ask) };
}

/**
 * What `run` is made for, asked apart: its letters, and the titles of its sequences but for a `laterRange`. `listed`: the list
 * of the search (`-seqidlist`, `-taxids`, ...) restricted the database, as the engine said (`RunRecord.databaseListApplied`),
 * which decides the title of a sequence with a definition line without an ID (`titlesAlone`).
 */
export async function readDatabaseRun(run: DatabaseRun, output: DatabaseOutput, checkOpen: () => void, listed: boolean): Promise<DatabaseSequences> {
  const ask = askedWhileOpen(output, checkOpen);
  const { letters, definitions } = await lettersOf(run, ask);
  const titles: Titles = run.laterRange ? new Map() : await titlesAlone(run.sequences, ask, definitions, listed);
  return { letters: wantedLetters(run, letters), titles };
}

/** The letters of a run without its FASTA (`lines`). */
async function lettersAlone(run: DatabaseRun, ask: DatabaseOutput): Promise<ByOid> {
  const letters = new Map(databaseLines(run, await ask(run, 'lines')));
  await clearStopsAndGaps(run, letters, ask);
  return letters;
}

/** Puts in `letters` (of `lines` or `linesTitles`) a protein's with a stop or a gap, which they do not tell apart, from its FASTA with whole IDs. */
async function clearStopsAndGaps(run: DatabaseRun, letters: Map<number, Uint8Array>, ask: DatabaseOutput): Promise<void> {
  const unclear = run.sequences.filter(({ oid }) => hasStopOrGap(letters.get(oid)!));
  const read = async (sequences: DatabaseRun['sequences']): Promise<ByOid> => {
    const some = { ...run, sequences };
    const fasta = databaseFasta(some, await ask(some, 'longIds'));
    if (fasta === undefined) throw new Error('blastdbcmd gave a sequence without a definition line');
    return fasta.letters;
  };
  // blastdbcmd refuses two sequences with one whole ID together.
  if (unclear.length > 0) for (const [oid, given] of await together(unclear, read)) letters.set(oid, given);
}

// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbvol.hpp:943-962
/**
 * The titles of the sequences by their accessions. blastdbcmd refuses those of a sequence with a definition line without an ID;
 * its title is then that of the line with the ID that the results show where the search's list restricted the database
 * (`listed`), which keeps only lines with IDs, and that of its first line where none did, as NCBI's search shows them. The
 * `definitions` of their FASTA tell a title "N/A" from none.
 */
function titlesAlone(sequences: DatabaseRun['sequences'], ask: DatabaseOutput, definitions: ByOid | undefined, listed: boolean): Promise<Titles> {
  const read = async (some: DatabaseRun['sequences'], form: TitleForm): Promise<Titles> =>
    databaseTitles(some, await ask({ sequences: some, wanted: [] }, form), form, definitions);
  return together(sequences, (some) => read(some, 'titles'), (some) => read(some, listed ? 'shownTitle' : 'bareTitles'));
}

/** What `read` gives of the sequences together, or of each half of them where blastdbcmd refuses them; `last` reads a sequence that it refuses alone. */
async function together<T>(
  sequences: DatabaseRun['sequences'],
  read: (sequences: DatabaseRun['sequences']) => Promise<ReadonlyMap<number, T>>,
  last?: (sequences: DatabaseRun['sequences']) => Promise<ReadonlyMap<number, T>>,
): Promise<ReadonlyMap<number, T>> {
  try {
    return await read(sequences);
  } catch (error) {
    if (!(error instanceof BlastdbcmdRefusal)) throw error;
    if (sequences.length === 1) {
      if (last === undefined) throw error;
      return last(sequences);
    }
    const half = sequences.length >> 1;
    return new Map([...(await together(sequences.slice(0, half), read, last)), ...(await together(sequences.slice(half), read, last))]);
  }
}
