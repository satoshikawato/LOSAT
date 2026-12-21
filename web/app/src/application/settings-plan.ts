// What a settings file's options, or those of a run ("Edit Search"), do to the search form (line WPUB, S15B): each option goes
// to the form's field, to the database's filters, to a role's subrange or to "Additional options", or is left out, with the
// reason ("Not applied"). The words of a run came from this form, so the ones that it does not know stay as they are; those of
// a file are not trusted: only options of the program are taken, and a file or a database that an option names is one that the
// form (or the run) already holds.
import { REGION_FLAG, WINDOW_MASKER_FLAG, type InputRole } from 'losat/domain';
import type { ProgramDescription } from 'losat/ports';
import { optionValue, refusedWord, shellWords, splitOptions } from '../domain/argv';
import {
  ALL_DB_FILTER_FIELDS,
  DB_FLAG,
  matchingDatabases,
  normalizeRunPath,
  type BlastDbDiscovery,
} from '../domain/blast-db';
import { seqdbNames } from '../domain/list-flags';
import { describedSections, normalizeBooleanDefault, type FieldValue, type FormValues } from '../domain/parameters';
import { programById, querySourcesOf, sequenceKind } from '../domain/programs';
import type { RegionText } from '../domain/region';
import type { DatabaseSnapshot, NamedFileSnapshot, RunSnapshot } from '../domain/run';
import { cutText, readOptions, type ArgvOption, type SearchSettings } from '../domain/settings-file';
import { CONFFILE_FLAG, STRATEGY_FLAG } from './conffile';
import type { DraftState, QuerySource, SubjectSource } from './draft';

const FILE_QUERY: Readonly<Record<string, Exclude<QuerySource, 'fasta'>>> = { '-in_pssm': 'pssm', '-in_msa': 'msa' };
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
  /** Each option left out, as it is written (a long one cut), with the reason. */
  readonly notApplied: readonly string[];
  /** The roles of the run whose PSSM, alignment or database the form does not hold. */
  readonly missing: readonly InputRole[];
}

/** `state` is the draft with the settings' program chosen, and `run` the run whose settings they are. */
export function planSettings(
  settings: SearchSettings,
  description: ProgramDescription,
  state: DraftState,
  options: { readonly maxThreads: number; readonly run?: RunSnapshot },
): SettingsPlan {
  const { run, maxThreads } = options;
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
  const notApplied: string[] = [];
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
      if (name !== undefined && more.length === 0 && holdsDatabase(state.database.discovery, name, sequenceKind(program, 'subject'), run?.database)) {
        database = name;
        return undefined;
      }
      if (run === undefined) return 'choose the database';
      missing.push('subject');
      return undefined;
    }
    if (fileQuery !== undefined && querySourcesOf(settings.program).includes(fileQuery)) {
      querySource = fileQuery;
      if (holdsFile(state.queryFile.file, text, run?.queryFile?.size)) return undefined;
      if (run === undefined) return 'choose the file';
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
        const size = run?.database?.filterFiles?.find((f) => f.flag === flag)?.size;
        if (file === undefined || !holdsFile(file, text, size)) {
          // The run's search is not one without the list: "Run LOSAT" waits for the file.
          if (run !== undefined) filterFilesAsked[flag] = text;
          return 'choose the file';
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
        const file = flag === WINDOW_MASKER_FLAG ? countsFile(run) : undefined;
        const held = file ?? state.files[settings.program][flag];
        if (held === undefined || !holdsFile(held, text)) return 'choose the file';
        files[flag] = held;
        values[flag] = held.name;
      } else if (field.kind === 'database') {
        const [name, ...more] = seqdbNames(text);
        if (name === undefined || more.length > 0 || !holdsDatabase(state.filteringDb.discovery, name, field.database!.kind, run?.filteringDb)) {
          if (run?.filteringDb !== undefined) {
            values[flag] = true;
            asksFilteringDb = run.filteringDb;
          }
          return 'choose the database';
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
    if (flag === CONFFILE_FLAG && !holdsNamedFile(state, flag, state.conffiles[state.program], text, run, run?.conffile)) {
      extra.push(...words);
      asksConffile = true;
      return 'choose the file';
    }
    if (flag === STRATEGY_FLAG && grammar.has(flag) && !holdsNamedFile(state, flag, state.strategies[state.program], text, run, run?.strategy)) {
      extra.push(...words);
      asksStrategy = true;
      return 'choose the file';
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
    if (why !== undefined) notApplied.push(`${cutText(shellWords(option.words))} (${why})`);
  }
  const threads = settings.threads === 'auto' || settings.threads <= maxThreads ? settings.threads : 'auto';
  if (threads !== settings.threads) notApplied.push(`${settings.threads} threads (this browser has ${maxThreads})`);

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

/** Whether the file is the one that an option names as the run's argv does (`normalizeRunPath`), and has the run's size where a run says it. */
export function holdsFile(file: File | undefined, name: string, size?: number): boolean {
  return file !== undefined && (file.name === name || normalizeRunPath(file.name) === name) && (size === undefined || file.size === size);
}

/** Whether the files chosen have the database; for a run, whether they are the files that it searched. */
function holdsDatabase(discovery: BlastDbDiscovery | undefined, name: string, kind: DatabaseSnapshot['kind'], of: DatabaseSnapshot | undefined): boolean {
  if (discovery === undefined || !matchingDatabases(discovery, kind).some((db) => db.name === name)) return false;
  return of === undefined || areFilesOf(discovery, of);
}

/** Whether the files chosen are those that a run's database was in. */
export function areFilesOf(discovery: BlastDbDiscovery, { folder, fileCount, totalBytes }: DatabaseSnapshot): boolean {
  return discovery.folder === folder && discovery.files.length === fileCount && discovery.totalBytes === totalBytes;
}

/** Whether `file` of the form is the one of `flag name`: the run's own (`of`), or the one chosen for the same name. */
function holdsNamedFile(
  state: DraftState,
  flag: string,
  file: File | undefined,
  name: string,
  run: RunSnapshot | undefined,
  of: NamedFileSnapshot | undefined,
): boolean {
  if (file === undefined) return false;
  if (run !== undefined) return of !== undefined && file.name === of.fileName && file.size === of.size;
  try {
    return optionValue(splitOptions(state.extra[state.program]), flag) === name;
  } catch {
    return false;
  }
}

/** The counts file that a run with `-window_masker_db` keeps, as the form's file. */
function countsFile(run: RunSnapshot | undefined): File | undefined {
  const counts = run?.windowMasker;
  if (counts === undefined || counts.origin !== undefined) return undefined;
  return counts.file instanceof File ? counts.file : new File([counts.file], counts.name, { lastModified: counts.lastModified });
}
