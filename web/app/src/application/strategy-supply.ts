// What the file of `-import_search_strategy` supplies to the form's search, as the engine reads it (`EngineGateway.strategyInputs`).
import type { InputRole, ProgramId, SequenceKind } from 'losat/domain';
import type { StrategyInputs, StrategyInputsResult } from 'losat/ports';
import { normalizeRunPath } from '../domain/blast-db';
import { seqdbNames } from '../domain/list-flags';
import type { DraftSource } from './draft';

/** An input of the file: its FASTA as a source, which a run takes as it takes a file that the user opened. */
export interface SuppliedInput {
  readonly source: DraftSource;
  /** The definition lines of its first records (`MOST_TITLES`). */
  readonly titles: readonly string[];
}

/**
 * What a search strategy file supplies in the form of a program, whatever else the form holds. Which of it the next search takes
 * is `SearchDraft.giver`.
 */
export interface StrategySupply extends Pick<StrategyInputs, 'queryRange'> {
  /** The program that searches, whatever the form's; undefined where the engine does not import the file. */
  readonly program?: ProgramId;
  /** The page's copy of the file (`SearchDraft.setStrategy`), and the reader settings that the answer is for. */
  readonly file: File;
  readonly key: string;
  readonly query?: SuppliedInput;
  readonly subject?: SuppliedInput;
  /** The databases that the file names in place of a subject: a list, as `-db` takes one (`seqdbNames`). */
  readonly databases: readonly string[];
  /** Why the engine takes no input of the role from the file. */
  readonly refused: Readonly<Partial<Record<InputRole, string>>>;
  /** Why the file, which the page has no copy of, could not be read when it was chosen: no search starts with it. */
  readonly unread?: string;
}

/** The answer of the engine for a file, for each role alone. */
export interface StrategyAnswer extends Omit<StrategyInputs, 'program' | 'database'>, Pick<StrategySupply, 'databases' | 'refused'> {
  /** Undefined where the engine does not import the file. */
  readonly program?: ProgramId;
}

/**
 * Asks what the file supplies; `ask` gives the engine an argv that names the inputs of `named`. The engine refuses a whole file
 * for one input that it cannot read, but takes the other of it where the argv names that one: then each is asked for alone. Of a
 * file with two such inputs it still gives the program, which reads the form's own.
 */
export async function strategyAnswer(ask: (named: readonly InputRole[]) => Promise<StrategyInputsResult>): Promise<StrategyAnswer> {
  const both = await ask([]);
  if (both.ok) return answerOf(both.inputs, {});
  const query = await ask(['subject']);
  const subject = await ask(['query']);
  // The message of the first answer: the others warn of an input that `ask` named, not the user.
  const refused = { ...(query.ok ? {} : { query: both.message }), ...(subject.ok ? {} : { subject: both.message }) };
  const neither = query.ok || subject.ok ? undefined : await ask(['query', 'subject']);
  return answerOf({ ...(query.ok ? query.inputs : {}), ...(subject.ok ? subject.inputs : {}), ...(neither?.ok === true ? neither.inputs : {}) }, refused);
}

function answerOf({ database, ...inputs }: Partial<StrategyInputs>, refused: StrategyAnswer['refused']): StrategyAnswer {
  return { ...inputs, databases: database === undefined ? [] : seqdbNames(database), refused };
}

/** The one database that the file names; undefined for none, and for a list of several, as a search here takes one database. */
export function databaseOf(supply: StrategySupply | undefined): string | undefined {
  return supply?.databases.length === 1 ? supply.databases[0] : undefined;
}

/** "the database a" or "the databases a and b", for a file that names one; `kind` before the word. */
export function databasesText({ databases }: StrategySupply, kind?: SequenceKind): string {
  const of = kind === undefined ? 'the' : `the ${kind}`;
  if (databases.length === 1) return `${of} database ${databases[0]!}`;
  return `${of} databases ${databases.slice(0, -1).join(', ')} and ${databases.at(-1)!}`;
}

/** What a search of another database than the file's does not take of the file. */
export const LISTS_NOT_USED = 'Any lists and masks that the file sets are not used.';

/**
 * How to give the search the databases that the file names. The page names a database by the files chosen: `a/b/db` where the
 * folder `a` was chosen, `db` where its files were, so a path of the disk (`/data/db`, `../db`) is the name of none.
 */
export function chooseDatabaseText(supply: StrategySupply): string {
  const { databases } = supply;
  const names = `The search strategy file names ${databasesText(supply)}`;
  if (databases.length !== 1) return `${names}, but a search here takes one. Choose the folder or files of one. ${LISTS_NOT_USED}`;
  const [name] = databases as readonly [string];
  if (normalizeRunPath(name) !== name) return `${names}, a path that a web page cannot open. Choose the folder or files of the database. ${LISTS_NOT_USED}`;
  const [folder, ...rest] = name.split('/');
  return `${names}. ${rest.length === 0 ? 'Choose its files.' : `Choose the folder ${folder!}, which holds it.`}`;
}

/** The same while the Subject is not on Database, where the folder and the files are chosen. */
export function turnToDatabaseText(supply: StrategySupply): string {
  return `The search strategy file names ${databasesText(supply)}. To search ${supply.databases.length === 1 ? 'it' : 'one of them'}, choose Database, or add the subject sequences.`;
}

const MOST_TITLES = 3;
const TITLES_BYTES = 65_536;

/** The titles of the first records of a FASTA text, of those that start in its first 64 KiB. */
export async function firstTitles(fasta: Blob): Promise<readonly string[]> {
  const lines = (await fasta.slice(0, TITLES_BYTES).text()).split('\n');
  return lines.filter((line) => line.startsWith('>')).slice(0, MOST_TITLES).map((line) => line.slice(1).trim());
}
