// The letters and titles that one run of a database's sequences is read for (domain/database-letters.ts), asked of blastdbcmd
// one form after another. Its FASTA gives both, so most runs ask once. The titles that the FASTA does not tell for certain
// (`onlyTitle`) are asked for by accession. Where blastdbcmd refuses the FASTA of a run, as LOSAT's does for a title in which
// NCBI reads an ID with a warning (` >gb|A|B|C|D`), or writes it without the definition line of a sequence (whose first one has
// no ID), the letters and the titles are asked for apart: one such title does not stop a file.
import {
  databaseFasta,
  databaseLengths,
  databaseLines,
  databaseTitles,
  hasStopOrGap,
  NOT_THE_DATABASE,
  onlyTitle,
  wantedLetters,
  type ByOid,
  type DatabaseForm,
  type DatabaseRun,
  type DatabaseSequences,
} from '../domain/database-letters';

/** The standard output of the blastdbcmd of `form` on the sequences of a run. */
export type DatabaseOutput = (run: DatabaseRun, form: DatabaseForm) => Promise<Uint8Array>;

/** A blastdbcmd that ended with another exit status than 0, with its words. */
export class BlastdbcmdRefusal extends Error {}

/** Nothing for a blastdbcmd that refused; another error is thrown again. */
function noneWhereRefused(error: unknown): undefined {
  if (!(error instanceof BlastdbcmdRefusal)) throw error;
}

/** What `run` is made for. `checkOpen` lets no other blastdbcmd begin in a turn of the engine that has ended. */
export async function readDatabaseRun(run: DatabaseRun, output: DatabaseOutput, checkOpen: () => void): Promise<DatabaseSequences> {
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
  const titles = new Map<number, Uint8Array>();
  for (const [oid, definition] of fasta?.definitions ?? []) {
    const title = onlyTitle(definition, run.range);
    if (title !== undefined) titles.set(oid, title);
  }
  const others = run.sequences.filter(({ oid }) => !titles.has(oid));
  if (others.length > 0) for (const [oid, title] of await titlesAlone(others, ask, fasta?.definitions)) titles.set(oid, title);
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

/**
 * The titles of the sequences by their accessions; that of a sequence with a definition line without an ID, for which blastdbcmd
 * refuses that, is its first. The `definitions` of their FASTA tell a title "N/A" from none.
 */
function titlesAlone(sequences: DatabaseRun['sequences'], ask: DatabaseOutput, definitions: ByOid | undefined): Promise<ByOid> {
  const read = async (some: DatabaseRun['sequences'], form: 'titles' | 'bareTitles'): Promise<ByOid> =>
    databaseTitles(some, await ask({ sequences: some, wanted: [] }, form), form, definitions);
  return together(sequences, (some) => read(some, 'titles'), (some) => read(some, 'bareTitles'));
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
