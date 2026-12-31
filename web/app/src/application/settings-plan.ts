// What a settings file's options, or those of a run ("Edit Search"), do to the search form (line WPUB, S15B): each option goes
// to the form's field, to the database's filters, to a role's subrange or to "Additional options", or is left out, with the
// reason ("Not applied"). The words of a run came from this form, so the ones that it does not know stay as they are; those of
// a file are not trusted: only options of the program are taken, and a file or a database that an option names is one that the
// form (or the run) already holds.
import { REGION_FLAG, WINDOW_MASKER_FLAG, WINDOW_MASKER_TAXID_FLAG, type InputRole } from 'losat/domain';
import type { ProgramDescription } from 'losat/ports';
import { optionValue, refusedWord, shellWords, splitOptions } from '../domain/argv';
import {
  ALL_DB_FILTER_FIELDS,
  DB_FLAG,
  matchingDatabases,
  normalizeRunPath,
} from '../domain/blast-db';
import { seqdbNames } from '../domain/list-flags';
import { describedSections, normalizeBooleanDefault, type FieldValue, type FormValues } from '../domain/parameters';
import { programById, querySourcesOf, sequenceKind } from '../domain/programs';
import type { RegionText } from '../domain/region';
import type { DatabaseSnapshot, NamedFileSnapshot, RunSnapshot } from '../domain/run';
import { isRunDatabase, isRunOrigin } from '../domain/run-file';
import type { CountsOrigin } from '../domain/counts';
import { cutText, readOptions, type ArgvOption, type SearchSettings } from '../domain/settings-file';
import { CONFFILE_FLAG, STRATEGY_FLAG } from './conffile';
import type { ApplyOptions, DatabasePickDraft, DraftState, QuerySource, RunInputs, SavedCountsFile, SubjectSource } from './draft';

const FILE_QUERY: Readonly<Record<string, Exclude<QuerySource, 'fasta'>>> = { '-in_pssm': 'pssm', '-in_msa': 'msa' };
const CHOOSE_FILE = 'choose the file';
/** The same of a file whose name is another than the one that the option gives (`NamedFileSnapshot`). */
const chooseFileOf = (of: NamedFileSnapshot | undefined): string => (of === undefined || of.fileName === of.name ? CHOOSE_FILE : `${CHOOSE_FILE} ${cutText(of.fileName)}`);
const CHOOSE_DATABASE = 'choose the database';
/** Of a taxonomy ID: the browser keeps no counts for it any more, or others than those that the run read. */
const countsGone = ({ number }: RunSnapshot): string => `this browser does not have the counts of Run ${number}`;
const MSA_MASTER = '-msa_master_idx';
const MSA_IGNORE = '-ignore_msa_master';
/** The options that every program reads and the engine's `describe` does not list, and whether they take a value. */
const UNDESCRIBED: Readonly<Record<string, boolean>> = { '-outfmt': true, '-logfile': true, [CONFFILE_FLAG]: true, '-dryrun': false };

export interface SettingsPlan {
  /** The form's values of the program; an option that is not among them has its default. */
  readonly values: FormValues;
  readonly files: Readonly<Record<string, File>>;
  readonly extra: string;
  /** `extra` has a `-conffile` whose registry file the form does not hold: one chosen for another goes. */
  readonly asksConffile: boolean;
  /** The same of `-import_search_strategy` and its search strategy file. */
  readonly asksStrategy: boolean;
  readonly threads: number | 'auto';
  /** The Query's and the Subject's source that the options need; undefined: any that the form has. */
  readonly querySource?: QuerySource;
  readonly msaMasterIdx: string;
  readonly ignoreMsaMaster: boolean;
  readonly subjectSource?: SubjectSource;
  /** The databases to select among those that the form holds. */
  readonly database?: string;
  readonly filteringDb?: string;
  /** The repeats database of the run that the form does not hold: the option is on, and the form asks for the database. */
  readonly asksFilteringDb?: DatabaseSnapshot;
  readonly filterValues: Readonly<Record<string, string | boolean>>;
  readonly filterFiles: Readonly<Record<string, File>>;
  /** The filter list files of the run that the form does not hold, by option: the form asks for each. */
  readonly filterFilesAsked: Readonly<Record<string, string>>;
  readonly regions: Readonly<Partial<Record<InputRole, RegionText>>>;
  readonly notApplied: readonly LeftOut[];
  /** The roles of the run whose PSSM, alignment or database (or FASTA, where a session file only names it) the form does not hold. */
  readonly missing: readonly InputRole[];
}

/** An option that the form did not take. */
export interface LeftOut {
  /** The option as it is written (a long one cut), with the reason. */
  readonly text: string;
  /** Its flag, where only its file, its database or its taxonomy ID has to be given again. */
  readonly toChoose?: string;
  /** Of the run's taxonomy ID whose counts are no longer kept: where they came from (`stillLeftOut`). */
  readonly countsOf?: CountsOrigin;
}

/**
 * Whether an item of "Not applied" still holds while the form keeps `counts`, after it got a file, a database or a taxonomy ID
 * for the options `given` (`givenOptions`). The counts of a run are kept again once a download of its ID ends with the same
 * file of the site or the same bytes (`isRunOrigin`, as Edit Search's).
 */
export function stillLeftOut({ toChoose, countsOf }: LeftOut, given: readonly string[], counts: DraftState['counts']): boolean {
  if (toChoose !== undefined && given.includes(toChoose)) return false;
  if (countsOf === undefined) return true;
  const kept = counts[countsOf.taxid];
  return kept === undefined || !isRunOrigin(kept.origin, countsOf);
}

/** `state` is the draft with the settings' program chosen, and `run` the run whose settings they are. */
export function planSettings(
  settings: SearchSettings,
  description: ProgramDescription,
  state: DraftState,
  options: ApplyOptions,
): SettingsPlan {
  const { run, inputs, maxThreads, downloading } = options;
  /** The reasons that end once the form has a file, a database or an ID for the option (`LeftOut.toChoose`). */
  const toChoose = [CHOOSE_FILE, chooseFileOf(run?.conffile), chooseFileOf(run?.strategy), CHOOSE_DATABASE, ...(run === undefined ? [] : [countsGone(run)])];
  const program = programById(settings.program);
  const grammar = new Map(description.parameters.map((parameter) => [parameter.flag, parameter.takesValue]));
  const takesValue = (flag: string) => grammar.get(flag) ?? UNDESCRIBED[flag];
  const fields = new Map(
    describedSections(program, description.parameters).flatMap((section) => section.fields.map((field) => [field.flag, field] as const)),
  );
  const given = readOptions(settings.options, takesValue);

  const values: Record<string, FieldValue> = {};
  const files: Record<string, File> = {};
  const extra: string[] = [];
  const filterValues: Record<string, string | boolean> = {};
  const filterFiles: Record<string, File> = {};
  const filterFilesAsked: Record<string, string> = {};
  const regions: Partial<Record<InputRole, RegionText>> = {};
  const notApplied: LeftOut[] = [];
  const missing: InputRole[] = [];
  let querySource: QuerySource | undefined = run !== undefined && run.prints === undefined ? 'fasta' : undefined;
  let subjectSource: SubjectSource | undefined = run !== undefined && run.prints === undefined ? 'fasta' : undefined;
  let database: string | undefined;
  let filteringDb: string | undefined;
  let asksFilteringDb: DatabaseSnapshot | undefined;
  let msaMasterIdx = '';
  let ignoreMsaMaster = false;
  let asksConffile = false;
  let asksStrategy = false;

  /**
   * Whether `file` of the form is the one of an option: where the run `read` a file for it, that very file, else the one that
   * the form has under the name (`named`).
   */
  const holds = (file: File | undefined, read: unknown, named: boolean): file is File =>
    file !== undefined && (read === undefined ? named : inputs !== undefined && inputs.files.has(file));

  /** Puts one option into the form; the reason why it was not applied, or undefined. */
  const apply = ({ flag, value, words }: ArgvOption): string | undefined => {
    const text = typeof value === 'string' ? value : '';
    if (run === undefined) {
      if (takesValue(flag) === false && value !== true) return 'it takes no value';
      if (takesValue(flag) === true && text.trim() === '') return 'it has no value';
    }
    const fileQuery = Object.hasOwn(FILE_QUERY, flag) ? FILE_QUERY[flag] : undefined;
    if (flag === DB_FLAG) {
      subjectSource = 'database';
      const [name, ...more] = seqdbNames(text);
      if (name !== undefined && more.length === 0 && holdsDatabase(state.database, name, sequenceKind(program, 'subject'), run?.database)) {
        database = name;
        return undefined;
      }
      if (run === undefined) return CHOOSE_DATABASE;
      missing.push('subject');
      return undefined;
    }
    if (fileQuery !== undefined && querySourcesOf(settings.program).includes(fileQuery)) {
      querySource = fileQuery;
      const { file } = state.queryFile;
      if (holds(file, run?.queryFile, isNamed(file, text))) return undefined;
      if (run === undefined) return CHOOSE_FILE;
      missing.push('query');
      return undefined;
    }
    if (flag === MSA_MASTER || flag === MSA_IGNORE) {
      if (!grammar.has(flag)) return notAnOption;
      querySource = 'msa';
      if (flag === MSA_MASTER) msaMasterIdx = text;
      else ignoreMsaMaster = true;
      return undefined;
    }
    const filter = ALL_DB_FILTER_FIELDS.find((field) => field.flag === flag);
    if (filter !== undefined && grammar.has(flag)) {
      subjectSource = 'database';
      if (filter.kind === 'flag') filterValues[flag] = true;
      else if (filter.kind !== 'file') filterValues[flag] = text;
      else {
        const file = state.database.filterFiles[flag];
        if (!holds(file, run?.database?.filterFiles?.find((of) => of.flag === flag), isNamed(file, text))) {
          // The run's search is not one without the list: "Run LOSAT" waits for the file.
          if (run !== undefined) filterFilesAsked[flag] = text;
          return CHOOSE_FILE;
        }
        filterFiles[flag] = file;
      }
      return undefined;
    }
    const role = (Object.keys(REGION_FLAG) as InputRole[]).find((r) => REGION_FLAG[r] === flag);
    if (role !== undefined) {
      const range = /^\s*(\d+)-(\d+)\s*$/.exec(text);
      if (range === null) return 'not a start and a stop';
      regions[role] = { start: range[1]!, stop: range[2]! };
      return undefined;
    }
    const field = fields.get(flag);
    if (field !== undefined) {
      if (field.kind === 'flag') values[flag] = true;
      else if (field.kind === 'file') {
        const file = state.files[settings.program][flag];
        const read = run?.optionFiles?.find((of) => of.flag === flag);
        const own = holds(file, read, isNamed(file, text)) ? file : undefined;
        const held = flag === WINDOW_MASKER_FLAG && run?.windowMasker !== undefined ? inputs?.counts?.file : own;
        if (held === undefined) {
          // As with a list: "Run LOSAT" of a run's search waits for the file.
          if (run !== undefined) values[flag] = true;
          return CHOOSE_FILE;
        }
        files[flag] = held;
        values[flag] = held.name;
      } else if (flag === WINDOW_MASKER_TAXID_FLAG && run?.windowMasker?.origin !== undefined) {
        const { taxid } = run.windowMasker.origin;
        if (!isSameCopy(state.counts[taxid], inputs?.counts)) {
          // The box waits for an ID: the counts that it has then are the user's choice. So is a download of the run's ID that
          // runs: it stops when the box has another ID or none (CountsLine), and "Run LOSAT" waits for it.
          values[flag] = downloading() === taxid ? text : true;
          return countsGone(run);
        }
        values[flag] = text;
      } else if (field.kind === 'database') {
        const [name, ...more] = seqdbNames(text);
        if (name === undefined || more.length > 0 || !holdsDatabase(state.filteringDb, name, field.database!.kind, run?.filteringDb)) {
          if (run?.filteringDb !== undefined) {
            values[flag] = true;
            asksFilteringDb = run.filteringDb;
          }
          return CHOOSE_DATABASE;
        }
        filteringDb = name;
        values[flag] = name;
      } else if (field.kind === 'boolean') {
        // BLAST+ reads T, yes and 1 as true too, and the form shows "true" and "false".
        values[flag] = normalizeBooleanDefault(text) ?? text;
      } else values[flag] = text;
      return undefined;
    }
    // The option stays: the form asks for the file that its words name.
    if (flag === CONFFILE_FLAG && !holds(state.conffiles[state.program], run?.conffile, namesInExtra(state, flag, text))) {
      extra.push(...words);
      asksConffile = true;
      return chooseFileOf(run?.conffile);
    }
    if (flag === STRATEGY_FLAG && grammar.has(flag) && !holds(state.strategies[state.program], run?.strategy, namesInExtra(state, flag, text))) {
      extra.push(...words);
      asksStrategy = true;
      return chooseFileOf(run?.strategy);
    }
    if (run === undefined) {
      if (refusedWord(settings.program, flag) !== undefined) return 'managed by LOSAT';
      if (takesValue(flag) === undefined) return notAnOption;
    }
    extra.push(...words);
    return undefined;
  };
  const notAnOption = `not an option of ${program.label}`;

  const seen = new Set<string>();
  for (const option of given) {
    // A word without an option of its own: a run's was typed in "Additional options" and stays there.
    if (option.flag === '' && run !== undefined) {
      extra.push(...option.words);
      continue;
    }
    const alone = takesValue(option.words[0]!) === true ? 'it has no value' : 'not an option';
    const why = option.flag === '' ? alone : seen.has(option.flag) && run === undefined ? 'given more than once' : apply(option);
    seen.add(option.flag);
    if (why === undefined) continue;
    const text = `${cutText(shellWords(option.words))} (${why})`;
    const countsOf = run !== undefined && why === countsGone(run) ? inputs?.countsOf : undefined;
    notApplied.push({ text, ...(toChoose.includes(why) ? { toChoose: option.flag } : {}), ...(countsOf === undefined ? {} : { countsOf }) });
  }
  const threads = settings.threads === 'auto' || settings.threads <= maxThreads ? settings.threads : 'auto';
  if (threads !== settings.threads) notApplied.push({ text: `${settings.threads} threads (this browser has ${maxThreads})` });

  return {
    values: Object.freeze(values),
    files: Object.freeze(files),
    extra: shellWords(extra),
    asksConffile,
    asksStrategy,
    threads,
    ...(querySource === undefined ? {} : { querySource }),
    msaMasterIdx,
    ignoreMsaMaster,
    ...(subjectSource === undefined ? {} : { subjectSource }),
    ...(database === undefined ? {} : { database }),
    ...(filteringDb === undefined ? {} : { filteringDb }),
    ...(asksFilteringDb === undefined ? {} : { asksFilteringDb }),
    filterValues: Object.freeze(filterValues),
    filterFiles: Object.freeze(filterFiles),
    filterFilesAsked: Object.freeze(filterFilesAsked),
    regions,
    notApplied,
    missing,
  };
}

/** Whether the file has the name that an option gives, as the run's argv does (`normalizeRunPath`). */
function isNamed(file: File | undefined, name: string): boolean {
  return file !== undefined && (file.name === name || normalizeRunPath(file.name) === name);
}

/**
 * Whether the browser still keeps, for a taxonomy ID, the copy that `inputsFor` took for the run's. While the question is open
 * the page can open the same copy anew, as another File.
 */
function isSameCopy(kept: SavedCountsFile | undefined, of: RunInputs['counts']): boolean {
  return kept !== undefined && of !== undefined && (kept.file === of.file || (of.origin !== undefined && isRunOrigin(kept.origin, of.origin)));
}

/** Whether the files chosen have the database; for a run, whether they are the files that it searched. */
function holdsDatabase(pick: DatabasePickDraft, name: string, kind: DatabaseSnapshot['kind'], of: DatabaseSnapshot | undefined): boolean {
  if (pick.discovery === undefined || !matchingDatabases(pick.discovery, kind).some((db) => db.name === name)) return false;
  return of === undefined || isRunDatabase(pick, of);
}

/** Whether "Additional options" of the form give the option the same name: the file chosen for it is the one of that name. */
function namesInExtra(state: DraftState, flag: string, name: string): boolean {
  try {
    return optionValue(splitOptions(state.extra[state.program]), flag) === name;
  } catch {
    return false;
  }
}
