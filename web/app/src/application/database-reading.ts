// The letters and titles that one run of a database's sequences is read for (domain/database-letters.ts), asked of blastdbcmd
// one form after another. Its FASTA gives the letters. The titles are blastdbcmd's `%t` (`titles`), of the definition line
// whose ID the results show: the FASTA does not tell them for certain, since it joins a later line without an ID to the title
// before it (`>AAA00007.1 t0 t1`, where NCBI shows `t0`). Where blastdbcmd refuses the FASTA of a run, as LOSAT's does for a
// title in which NCBI reads an ID with a warning (` >gb|A|B|C|D`), or writes it without the definition line of a sequence
// (whose first one has no ID), the letters are asked for apart: one such title does not stop a file.
import {
  databaseFasta,
  databaseLengths,
  databaseLines,
  databaseTitles,
  hasStopOrGap,
  NOT_THE_DATABASE,
  wantedLetters,
  type ByOid,
  type DatabaseForm,
  type DatabaseRun,
  type DatabaseSequences,
  type TitleForm,
} from '../domain/database-letters';

/** The standard output of the blastdbcmd of `form` on the sequences of a run. */
export type DatabaseOutput = (run: DatabaseRun, form: DatabaseForm) => Promise<Uint8Array>;

/** A blastdbcmd that ended with another exit status than 0, with its words. */
export class BlastdbcmdRefusal extends Error {}

/** Nothing for a blastdbcmd that refused; another error is thrown again. */
function noneWhereRefused(error: unknown): undefined {
  if (!(error instanceof BlastdbcmdRefusal)) throw error;
}

/**
 * What `run` is made for: its letters, and the titles of its sequences but for a `laterRange`, whose sequence's titles the run
 * of its first range gave (blastdbcmd is not asked for them once per range). `checkOpen` lets no other blastdbcmd begin in a turn of the engine that has ended. `listed`: the list of
 * the search (`-seqidlist`, `-taxids`, ...) restricted the database, as the engine said (`RunRecord.databaseListApplied`), which
 * decides the title of a sequence with a definition line without an ID (`titlesAlone`).
 */
export async function readDatabaseRun(run: DatabaseRun, output: DatabaseOutput, checkOpen: () => void, listed: boolean): Promise<DatabaseSequences> {
  const ask: DatabaseOutput = (some, form) => {
    checkOpen();
    return output(some, form);
  };
  // The FASTA of a range does not tell the length of its sequence.
  if (run.range !== undefined && new TextDecoder().decode(await ask(run, 'length')) !== databaseLengths(run)) {
    throw new Error(`blastdbcmd gave another length of the sequence: ${NOT_THE_DATABASE}`);
  }
  const written = await ask(run, 'fasta').catch(noneWhereRefused);
  const fasta = written === undefined ? undefined : databaseFasta(run, written);
  const letters = fasta?.letters ?? (await lettersAlone(run, ask));
  const titles = run.laterRange ? new Map<number, Uint8Array>() : await titlesAlone(run.sequences, ask, fasta?.definitions, listed);
  return { letters: wantedLetters(run, letters), titles };
}

/** The letters of a run without its FASTA; that of a protein with a stop or a gap, which the lines do not tell apart, has whole IDs. */
async function lettersAlone(run: DatabaseRun, ask: DatabaseOutput): Promise<ByOid> {
  const letters = new Map(databaseLines(run, await ask(run, 'lines')));
  const unclear = run.sequences.filter(({ oid }) => hasStopOrGap(letters.get(oid)!));
  const read = async (sequences: DatabaseRun['sequences']): Promise<ByOid> => {
    const some = { ...run, sequences };
    const fasta = databaseFasta(some, await ask(some, 'longIds'));
    if (fasta === undefined) throw new Error('blastdbcmd gave a sequence without a definition line');
    return fasta.letters;
  };
  // blastdbcmd refuses two sequences with one whole ID together.
  if (unclear.length > 0) for (const [oid, given] of await together(unclear, read)) letters.set(oid, given);
  return letters;
}

// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbvol.hpp:943-962
/**
 * The titles of the sequences by their accessions. blastdbcmd refuses those of a sequence with a definition line without an ID;
 * its title is then that of the line with the ID that the results show where the search's list restricted the database
 * (`listed`), which keeps only lines with IDs, and that of its first line where none did, as NCBI's search shows them. The
 * `definitions` of their FASTA tell a title "N/A" from none.
 */
function titlesAlone(sequences: DatabaseRun['sequences'], ask: DatabaseOutput, definitions: ByOid | undefined, listed: boolean): Promise<ByOid> {
  const read = async (some: DatabaseRun['sequences'], form: TitleForm): Promise<ByOid> =>
    databaseTitles(some, await ask({ sequences: some, wanted: [] }, form), form, definitions);
  return together(sequences, (some) => read(some, 'titles'), (some) => read(some, listed ? 'shownTitle' : 'bareTitles'));
}

/** What `read` gives of the sequences together, or of each half of them where blastdbcmd refuses them; `last` reads a sequence that it refuses alone. */
async function together(
  sequences: DatabaseRun['sequences'],
  read: (sequences: DatabaseRun['sequences']) => Promise<ByOid>,
  last?: (sequences: DatabaseRun['sequences']) => Promise<ByOid>,
): Promise<ByOid> {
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
