// Single command-line builders for the tools (windowmasker: WW3b DESIGN §2.5, brief §4.4;
// blast_formatter: RG-F3p7; makeblastdb: line WW WW4b2; dustmasker, segmasker, convert2blastmask: WW4c): the same
// argv array is validated by `validateTool`, run by `runTool`,
// displayed beside "Run LOSAT" as `losat windowmasker ...` and shown in Run details. Defaults are
// omitted; Make counts and Convert counts write `-out wmasker.<sformat>` until the user edits it.
import type { ToolDescription, ToolParameterDescription } from 'losat/domain';
import { envWords, optionValue, splitOptions, type CommandEnv } from './argv';
import { primaryBlastDb } from './blast-db';
import { FILES_OUT, formatNumber } from './output-format';
import { isSeqdbList, seqdbNames } from './list-flags';
import { SEQIDS_OUTFMT } from './made-seqids';
import { writtenValue, type FieldValue, type FormValues } from './parameters';
import {
  allMaskingParameters,
  allStageParameters,
  BLAST_FORMATTER_BLOCK_FLAGS,
  blastFormatterOptionParameters,
  defaultCountsOutName,
  isMaskingTool,
  maskingOptionParameters,
  makeblastdbOptionParameters,
  makeblastdbParameters,
  stageOptionParameters,
  toToolParameterField,
  TOOL_FILE_LIST_FLAGS,
  TOOL_WRITTEN_TEXT_FLAGS,
  WINDOWMASKER_BLOCK_FLAGS,
  type MaskingTool,
  type ToolId,
  type ToolStage,
  type WindowMaskerStage,
} from './tools';

export interface WindowMaskerArgvInput {
  readonly stage: WindowMaskerStage;
  /**
   * Value for `-in` (FASTA file name, combined_input.fa, counts file for Convert, or blastdb name), written as it is: a
   * file's name as the run directory holds it (the draft trims a name that the user types); omitted when undefined, and
   * for Mask when `-` (the default). The empty name is written (`-in ''`): the check's name of counts not chosen yet.
   */
  readonly inputName?: string;
  /**
   * Value for `-ustat` (Mask stage only): the counts file's name as the run directory holds it, written as it is; omitted
   * when undefined. The empty name is written (`-ustat ''`): the check's name of counts not chosen yet.
   */
  readonly ustatName?: string;
  /**
   * Value for `-out`: undefined uses the stage default (`wmasker.<sformat>` for `mk_counts`/`convert`,
   * `-` for `mask`). Typing `'-'` sends output to standard output (the CLI default, omitted).
   */
  readonly outName?: string;
  /** Option values keyed by `-flag` (block selects `-infmt`, `-sformat`, `-outfmt`, plus WindowMasker options). */
  readonly values: FormValues;
  /** Parsed `-xmlhelp` description (provides defaults and usage order). */
  readonly description?: ToolDescription;
  /** Extra words parsed from "Additional options" (`splitOptions`). */
  readonly extra?: readonly string[];
  /** The names of the files of the run (`runFileNames`): an option's value that names them is written as it is. */
  readonly fileNames?: ReadonlySet<string>;
}

const NO_FILES: ReadonlySet<string> = new Set();

/**
 * Whether an option's value names files of the run as they are (`fileNames`: the files chosen for an option or added to
 * the run directory, under the names that the run directory holds): the value is one of those names, or for an option
 * that lists files (`TOOL_FILE_LIST_FLAGS`) each of its entries between commas is. Such a value comes from the files, not
 * from typing (line WQA's D33, R2 H2).
 */
function namesRunFiles(flag: string, value: string, fileNames: ReadonlySet<string>): boolean {
  if (fileNames.size === 0) return false;
  return (TOOL_FILE_LIST_FLAGS.has(flag) ? value.split(',') : [value]).every((name) => fileNames.has(name));
}

/**
 * What a tool form writes for an option: a text that the tool writes or stores as given (`TOOL_WRITTEN_TEXT_FLAGS`)
 * as typed, white space and all, as the command line passes it; a value that names files of the run (`namesRunFiles`)
 * as it is, so that the argv names a file as the run directory holds it, a space at its start or end included (the one
 * rule for the names of every tool tab: a name that comes from a file is written unchanged; line WQA's D33, R2 H2);
 * any other field as the search forms write it (`writtenValue`: names, numbers and keywords that the user types
 * without the white space around them). An empty box writes nothing; an empty value is given in Additional options
 * (`-title ''`; review of WW4c, F3).
 */
function toolWrittenValue(
  param: ToolParameterDescription,
  value: FieldValue | undefined,
  fileNames: ReadonlySet<string> = NO_FILES,
): string | boolean | undefined {
  const field = toToolParameterField(param);
  if (
    (field.kind === 'text' && TOOL_WRITTEN_TEXT_FLAGS.has(param.flag)) ||
    (typeof value === 'string' && namesRunFiles(param.flag, value, fileNames))
  ) {
    return typeof value === 'string' && value !== '' && value !== param.defaultValue ? value : undefined;
  }
  const known = param.defaultValue === undefined ? undefined : { defaultValue: param.defaultValue };
  return writtenValue(field, value, known);
}

/**
 * Appends the words of the options set in the form: in `ordered`'s order with the defaults left out, or,
 * before `-xmlhelp` arrives (`ordered` empty), every value set except those of `skip`, so the argv stays faithful.
 */
function pushOptionWords(
  argv: string[],
  ordered: readonly ToolParameterDescription[],
  values: FormValues,
  skip: ReadonlySet<string>,
  fileNames: ReadonlySet<string> = NO_FILES,
): void {
  if (ordered.length > 0) {
    for (const param of ordered) {
      const written = toolWrittenValue(param, values[param.flag], fileNames);
      if (written === true) argv.push(param.flag);
      else if (typeof written === 'string') argv.push(param.flag, written);
    }
    return;
  }
  for (const [flag, val] of Object.entries(values)) {
    if (skip.has(flag)) continue;
    if (val === true) argv.push(flag);
    else if (typeof val === 'string') {
      const text = TOOL_WRITTEN_TEXT_FLAGS.has(flag) || namesRunFiles(flag, val, fileNames) ? val : val.trim();
      if (text !== '') argv.push(flag, text);
    }
  }
}

/**
 * Appends the words of Additional options; throws for a word with NUL, which the engine cannot read (DW-42,
 * `domain/argv.ts`). An empty word is an empty value, as on the command line (`-masking_options ''`): the engine
 * reads every word of a tool's argv as given (each ends with NUL, `encodeArgv`), where the search form refuses it
 * because a search's run adds words after the argv's (review of WW4c, F3).
 */
function pushExtraWords(argv: string[], extra: readonly string[] | undefined): void {
  for (const word of extra ?? []) {
    if (word.includes('\0')) throw new Error('Additional options: a NUL character is not accepted');
    argv.push(word);
  }
}

/** The count of the options in `params` that differ from their defaults, plus one for Additional options. */
function changedOptionsCount(params: readonly ToolParameterDescription[], values: FormValues, extra: string): number {
  let count = 0;
  for (const param of params) {
    if (toolWrittenValue(param, values[param.flag]) !== undefined) count++;
  }
  if (extra.trim() !== '') count++;
  return count;
}

/**
 * Whether a tool's form has an option that differs from its default, or words in Additional options. Without the
 * `description` of the tool, any value set counts.
 */
export function toolOptionsSet(values: FormValues, extra: string, description: ToolDescription | undefined): boolean {
  if (extra.trim() !== '') return true;
  return Object.entries(values).some(([flag, value]) => {
    const param = description?.parameters.find((each) => each.flag === flag);
    if (param !== undefined) return toolWrittenValue(param, value) !== undefined;
    return value === true || (typeof value === 'string' && value.trim() !== '');
  });
}

/**
 * Builds `['windowmasker', stageFlag, ...]` for validation, execution and display.
 * Throws for a word of `extra` that Additional options refuse (`pushExtraWords`).
 */
export function buildWindowMaskerArgv(input: WindowMaskerArgvInput): readonly string[] {
  const argv: string[] = ['windowmasker'];
  const { stage, values, description } = input;

  if (stage === 'mk_counts') {
    argv.push('-mk_counts');
  } else if (stage === 'convert') {
    argv.push('-convert');
  } else {
    if (input.ustatName !== undefined) argv.push('-ustat', input.ustatName);
  }

  const inputName = input.inputName;
  if (inputName !== undefined && (stage !== 'mask' || inputName !== '-')) {
    argv.push('-in', inputName);
  }

  const sformat = typeof values['-sformat'] === 'string' ? values['-sformat'].trim() : '';
  const effectiveOut =
    input.outName !== undefined
      ? input.outName.trim()
      : stage === 'mk_counts' || stage === 'convert'
        ? defaultCountsOutName(sformat)
        : '';
  if (effectiveOut !== '' && effectiveOut !== '-') {
    argv.push('-out', effectiveOut);
  }

  // Remaining block selects (-infmt, -sformat, -outfmt) and WindowMasker options in usage order.
  const ordered = allStageParameters(description, stage).filter((param) => !WINDOWMASKER_NAMED_FLAGS.has(param.flag));
  pushOptionWords(argv, ordered, values, WINDOWMASKER_NAMED_FLAGS, input.fileNames);
  pushExtraWords(argv, input.extra);
  return Object.freeze(argv);
}

/** windowmasker's options whose words the builder writes from the blocks (the file names). */
const WINDOWMASKER_NAMED_FLAGS: ReadonlySet<string> = new Set(['-in', '-out', '-ustat']);

export interface BlastFormatterArgvInput {
  /** Archive file name in the run directory (`-archive`), written as it is, omitted when empty. */
  readonly archiveName?: string;
  /** Output format string (`-outfmt`), omitted when empty or NCBI's default `'0'`. */
  readonly outfmt?: string;
  /** Output file name (`-out`), omitted when empty or `'-'` (standard output). */
  readonly outName?: string;
  /** Formatting option values keyed by `-flag` (`-max_target_seqs`, `-parse_deflines`, etc.). */
  readonly values: FormValues;
  /** Parsed `-xmlhelp` description (provides defaults and usage order). */
  readonly description?: ToolDescription;
  /** Extra words parsed from "Additional options" (`splitOptions`). */
  readonly extra?: readonly string[];
  /** The names of the files of the run (`runFileNames`): an option's value that names them is written as it is. */
  readonly fileNames?: ReadonlySet<string>;
}

/**
 * Builds `['blast_formatter', ...]` for validation, execution and display.
 * Throws for a word of `extra` that Additional options refuse (`pushExtraWords`).
 */
export function buildBlastFormatterArgv(input: BlastFormatterArgvInput): readonly string[] {
  const argv: string[] = ['blast_formatter'];
  const archiveName = input.archiveName ?? '';
  if (archiveName !== '') argv.push('-archive', archiveName);

  const outfmt = input.outfmt?.trim() ?? '';
  if (outfmt !== '' && outfmt !== '0') argv.push('-outfmt', outfmt);

  const outName = input.outName?.trim() ?? '';
  if (outName !== '' && outName !== '-') argv.push('-out', outName);

  pushOptionWords(argv, blastFormatterOptionParameters(input.description), input.values, BLAST_FORMATTER_BLOCK_FLAGS, input.fileNames);
  pushExtraWords(argv, input.extra);
  return Object.freeze(argv);
}

/**
 * The values of blast_formatter's formatting options (`blastFormatterOptionParameters`) that a search's argv gives, for an
 * output made from the search's archive (DESIGN §5.3): the options that blast_formatter takes; the search's other options
 * are in the archive. A flag is set where the argv names it, an option with a value takes the argv's (`optionValue`).
 */
export function formatterValues(argv: readonly string[], description: ToolDescription | undefined): FormValues {
  const values: Record<string, FieldValue> = {};
  for (const param of blastFormatterOptionParameters(description)) {
    if (param.kind === 'Flag') {
      if (argv.includes(param.flag)) values[param.flag] = true;
    } else {
      const value = optionValue(argv, param.flag);
      if (value !== undefined) values[param.flag] = value;
    }
  }
  return values;
}

/**
 * The blast_formatter argv that makes -outfmt `value` from the archive of a search of `argv`, kept under `archiveName`
 * (`archiveFileName`): the form's builder (`buildBlastFormatterArgv`) with the search's formatting options
 * (`formatterValues`), `-out results` for 13 and 14, whose files the CLI writes under that base (FILES_OUT), and the
 * search's `-conffile` name where it read a registry file (`conffile`), which the made output reads too (WUX-3 design §5.2).
 */
export function madeFormatterArgv(
  argv: readonly string[],
  archiveName: string,
  value: string,
  description: ToolDescription | undefined,
  conffile?: string,
): readonly string[] {
  const number = formatNumber(value);
  return buildBlastFormatterArgv({
    archiveName,
    outfmt: value,
    ...(number === 13 || number === 14 ? { outName: FILES_OUT } : {}),
    values: formatterValues(argv, description),
    ...(description === undefined ? {} : { description }),
    ...(conffile === undefined ? {} : { extra: ['-conffile', conffile] }),
  });
}

/**
 * The hit-list options of blast_formatter that the made alignments set themselves (`alignmentsFormatterArgv`): the text
 * lists every subject of the records in their order, so a search's own -max_target_seqs, -num_descriptions,
 * -num_alignments, -sorthits and -sorthsps are not passed on.
 */
const ALIGNMENTS_OWN_FLAGS: readonly string[] = ['-max_target_seqs', '-num_descriptions', '-num_alignments', '-sorthits', '-sorthsps'];
/**
 * The smallest hit list of the made text: below 5, blast_formatter (as BLAST+'s blast_args.cpp) warns "Examining 5 or
 * more matches is recommended" of the size that the app chose, and a refusal's words (its standard error) would show it.
 * A larger -num_alignments than a query's subjects lists them all, as the size itself would.
 */
const FEWEST_MATCHES = 5;

/**
 * blast_formatter's argv that makes the outfmt 0 text from which the results screen reads the descriptions and the
 * alignments of the subjects that the run's stored outfmt 0 does not show (line WPUB's DECISIONS 66, Owner 2026-12-22):
 * the run's formatting options (`formatterValues`: -line_length, -html, -show_gis, -parse_deflines, ...) without its
 * hit-list options (`ALIGNMENTS_OWN_FLAGS`), and `-num_descriptions 0 -num_alignments <alignments>`, the largest hit
 * list of one query (one round) of its records, or 5 where that is fewer (`FEWEST_MATCHES`); the search's `-conffile`
 * name where it read a registry file, as `madeFormatterArgv`.
 */
export function alignmentsFormatterArgv(
  argv: readonly string[],
  archiveName: string,
  alignments: number,
  description: ToolDescription | undefined,
  conffile?: string,
): readonly string[] {
  const values: Record<string, FieldValue> = { ...formatterValues(argv, description) };
  for (const flag of ALIGNMENTS_OWN_FLAGS) delete values[flag];
  values['-num_descriptions'] = '0';
  values['-num_alignments'] = String(Math.max(alignments, FEWEST_MATCHES));
  return buildBlastFormatterArgv({
    archiveName,
    outfmt: '0',
    values,
    ...(description === undefined ? {} : { description }),
    ...(conffile === undefined ? {} : { extra: ['-conffile', conffile] }),
  });
}

/**
 * blast_formatter's argv that writes each HSP's subject Seq-ids from a run's archive (`SEQIDS_OUTFMT`, made-seqids.ts),
 * which the alignments job of a run with a negative list runs after the outfmt 0 text (`alignmentsFormatterArgv`): the
 * archive, and the search's `-conffile` name where it read a registry file. None of the run's formatting options: its
 * hit-list options would leave rows out or reorder them, and the others change both columns alike.
 */
export function seqIdsFormatterArgv(archiveName: string, description: ToolDescription | undefined, conffile?: string): readonly string[] {
  return buildBlastFormatterArgv({
    archiveName,
    outfmt: SEQIDS_OUTFMT,
    values: {},
    ...(description === undefined ? {} : { description }),
    ...(conffile === undefined ? {} : { extra: ['-conffile', conffile] }),
  });
}

/** Count of changed options inside the collapsible "Formatting options" section (plus Additional options). */
export function changedBlastFormatterOptionsCount(
  values: FormValues,
  extra: string,
  description: ToolDescription | undefined,
): number {
  return changedOptionsCount(blastFormatterOptionParameters(description), values, extra);
}

export interface MaskingArgvInput {
  readonly tool: MaskingTool;
  /**
   * Value for `-in` (a FASTA file name, `combined_input.fa`, or a BLAST database name), written as it is (the draft
   * trims a name that the user types), omitted when empty.
   */
  readonly inputName?: string;
  /** Value for `-out`, omitted when empty or `'-'` (standard output, the command line's default). */
  readonly outName?: string;
  /** Option values keyed by `-flag` (`-infmt`, `-outfmt`, the required options and the tool's options). */
  readonly values: FormValues;
  /** Parsed `-xmlhelp` description (provides defaults and usage order). */
  readonly description?: ToolDescription;
  /** Extra words parsed from "Additional options" (`splitOptions`). */
  readonly extra?: readonly string[];
  /** The names of the files of the run (`runFileNames`): an option's value that names them is written as it is. */
  readonly fileNames?: ReadonlySet<string>;
}

export interface MakeblastdbArgvInput {
  /**
   * `-in`'s value as the command line takes it, omitted when empty: the files of the run as one list
   * (`seqdbNameList`), or a database's name or list as the user typed it.
   */
  readonly input: string;
  /** Option values keyed by `-flag` (`-input_type`, `-dbtype`, `-out`, and the options of the groups). */
  readonly values: FormValues;
  /** Parsed `-xmlhelp` description (provides defaults and usage order). */
  readonly description?: ToolDescription;
  /** Extra words parsed from "Additional options" (`splitOptions`). */
  readonly extra?: readonly string[];
  /** The names of the files of the run (`runFileNames`): an option's value that names them is written as it is. */
  readonly fileNames?: ReadonlySet<string>;
}

/** The words that the Masking builder writes from the blocks (the file names). */
const MASKING_NAMED_FLAGS: ReadonlySet<string> = new Set(['-in', '-out']);

/**
 * Builds `['dustmasker' | 'segmasker' | 'convert2blastmask', '-in', …, '-out', …, options…]` for
 * validation, execution and display: the options in NCBI `-help` usage order with their defaults
 * left out. Throws for a word of `extra` that Additional options refuse (`pushExtraWords`).
 */
export function buildMaskingArgv(input: MaskingArgvInput): readonly string[] {
  const argv: string[] = [input.tool];
  const inputName = input.inputName ?? '';
  if (inputName !== '') argv.push('-in', inputName);
  const outName = input.outName?.trim() ?? '';
  if (outName !== '' && outName !== '-') argv.push('-out', outName);
  const ordered = allMaskingParameters(input.description, input.tool).filter((param) => !MASKING_NAMED_FLAGS.has(param.flag));
  pushOptionWords(argv, ordered, input.values, MASKING_NAMED_FLAGS, input.fileNames);
  pushExtraWords(argv, input.extra);
  return Object.freeze(argv);
}

/**
 * Builds `['makeblastdb', '-in', ..., ...]` for validation, execution and display: `-in` first, then the
 * options set in the form in NCBI's `-help` usage order, then Additional options.
 * Throws for a word of `extra` that Additional options refuse (`pushExtraWords`).
 */
export function buildMakeblastdbArgv(input: MakeblastdbArgvInput): readonly string[] {
  const argv: string[] = ['makeblastdb'];
  if (input.input.trim() !== '') argv.push('-in', input.input);
  const ordered = makeblastdbParameters(input.description).filter((param) => param.flag !== '-in');
  pushOptionWords(argv, ordered, input.values, MAKEBLASTDB_NAMED_FLAGS, input.fileNames);
  pushExtraWords(argv, input.extra);
  return Object.freeze(argv);
}

/** Count of changed options inside the collapsible "<Tool> options" section of the Masking tab (plus Additional options). */
export function changedMaskingOptionsCount(
  tool: MaskingTool,
  values: FormValues,
  extra: string,
  description: ToolDescription | undefined,
): number {
  return changedOptionsCount(maskingOptionParameters(description, tool), values, extra);
}

/** makeblastdb's option whose words the builder writes from the Input block (the input's names). */
const MAKEBLASTDB_NAMED_FLAGS: ReadonlySet<string> = new Set(['-in']);

/** Count of changed options inside the collapsible "makeblastdb options" section (plus Additional options). */
export function changedMakeblastdbOptionsCount(values: FormValues, extra: string, description: ToolDescription | undefined): number {
  return changedOptionsCount(makeblastdbOptionParameters(description), values, extra);
}

/**
 * The names of a comma-separated list of files (`-mask_data a.asnb,b.asnb`), without empty entries: an entry that names a
 * file of the run (`fileNames`) as it is, a space at its start or end included, any other (typed) entry without the white
 * space around it (`namesRunFiles`; line WQA's D33, R2 H2).
 */
export function fileListNames(value: unknown, fileNames: ReadonlySet<string> = NO_FILES): readonly string[] {
  if (typeof value !== 'string') return [];
  return value
    .split(',')
    .map((name) => (fileNames.has(name) ? name : name.trim()))
    .filter((name) => name !== '');
}

/** The names of the files of the run (`ToolExtraFile`s), which an option's value names as they are (`namesRunFiles`). */
export function runFileNames(files: readonly { readonly name: string }[]): ReadonlySet<string> {
  return new Set(files.map((file) => file.name));
}

/**
 * The command words as shown beside Run LOSAT and in Run details (`losat windowmasker ...`), with the `BLASTDB=<folders>`
 * before `losat` of a run that has one (`env`: Format Archive's archive of a search of this session, `ToolRunSnapshot.blastdb`).
 */
export function toolCommandWords(argv: readonly string[], env?: CommandEnv): readonly string[] {
  return [...envWords(env), 'losat', ...argv];
}

/** Count of changed options inside the collapsible "WindowMasker options" section (plus Additional options). */
export function changedToolOptionsCount(
  stage: WindowMaskerStage,
  values: FormValues,
  extra: string,
  description: ToolDescription | undefined,
): number {
  const params = stageOptionParameters(description, stage).filter((param) => !WINDOWMASKER_BLOCK_FLAGS.has(param.flag));
  return changedOptionsCount(params, values, extra);
}

/**
 * Whether words of Additional options name the option `flag` themselves (`-in`, `-in=…`): the one rule of the tool tabs
 * for an option that their form writes too (makeblastdb's, WindowMasker's and the Masking tools' `-in`): the words give
 * it, so the form writes no value that it found itself (the database of the run's files), refuses none, and asks for none.
 */
export function namesOption(words: readonly string[], flag: string): boolean {
  return words.some((word) => word === flag || word.startsWith(`${flag}=`));
}

/**
 * The argv of the check of a tool tab whose form gives no `-in` yet (line NP WW4f R2, D-WW4f-R2-1): `argv` itself where
 * it names `-in` (the form's input or words of Additional options: `namesOption`), else `argv` without the `-infmt` that
 * would make the tool's default `-in` (`-`, its standard input, which is empty in the check) a SeqDB name list
 * (`isSeqdbList`: `-infmt blastdb`, from the form or typed in Additional options, as `-infmt blastdb` or
 * `-infmt=blastdb`; the value exactly, as the engine compares it: ` blastdb` is its error, which the check shows as the
 * run's). Such a form starts no run (Run LOSAT asks for the input), so the check reads its empty standard
 * input as FASTA, `-infmt`'s default, and reports the form's other errors, not a database `-` that the user never named.
 * An `-infmt` given twice stays: the argument reader refuses it first, as it refuses the run's.
 */
export function checkArgvWithoutInput(argv: readonly string[]): readonly string[] {
  if (namesOption(argv.slice(1), '-in')) return argv;
  const found: Array<{ readonly at: number; readonly words: number; readonly value: string | undefined }> = [];
  for (let i = 1; i < argv.length; i++) {
    const word = argv[i]!;
    if (word === '-infmt') {
      found.push({ at: i, words: 2, value: argv[i + 1] });
      i++;
    } else if (word.startsWith('-infmt=')) {
      found.push({ at: i, words: 1, value: word.slice('-infmt='.length) });
    }
  }
  const infmt = found.length === 1 ? found[0]! : undefined;
  if (infmt?.value !== 'blastdb' || !isSeqdbList({ command: argv[0]!, flag: '-in', inputFormat: infmt.value })) return argv;
  return Object.freeze([...argv.slice(0, infmt.at), ...argv.slice(infmt.at + infmt.words)]);
}

/** Reads the last value of `flag` in `argv` (supporting both `-flag val` and `-flag=val`). */
export function toolOptionValue(argv: readonly string[], flag: string): string | undefined {
  let found: string | undefined;
  for (let i = 1; i < argv.length; i++) {
    const word = argv[i]!;
    if (word === flag && i + 1 < argv.length) {
      found = argv[++i];
    } else if (word.startsWith(`${flag}=`)) {
      found = word.slice(flag.length + 1);
    }
  }
  return found;
}

/**
 * The files of the run's directory (`fileNames`) that are a tool run's `-in`, when the share of their bytes that the run
 * has read says how far it is (`ToolRunOptions.input`): files that the tool works through once, from the start to the end
 * (a look at a file's start before that counts once). None otherwise: `windowmasker -mk_counts` works through its input
 * several times, a BLAST database is read in parts, a file named twice is worked through twice, and a name that is no file
 * of the directory (`-`, `./a.fa`) is not looked up.
 */
export function toolInputNames(argv: readonly string[], fileNames: ReadonlySet<string>): readonly string[] {
  const value = toolOptionValue(argv, '-in');
  if (value === undefined || argv.includes('-mk_counts')) return [];
  if (toolOptionValue(argv, '-input_type') === 'blastdb' || (toolOptionValue(argv, '-infmt') ?? 'fasta') !== 'fasta') return [];
  const names = isSeqdbList({ command: argv[0]!, flag: '-in' }) ? seqdbNames(value) : [value];
  return new Set(names).size === names.length && names.every((name) => fileNames.has(name)) ? names : [];
}

// The engine's model of a Linux path walk (`LOSAT/src/report/run_files.rs`: `Walk`, `LINKS`, `procfs_link`, `SELF`,
// `THREAD`, `INIT`, `MAX_LINKS`, `searchable`, `takes_any_length`, `procfs_folder_failure`, `folder_failure`,
// `directory_at`, `WORKING_TREE`, `working_directory`, `in_working_tree`, `file_key`, `host_file_name`), for the names
// that it opens as the run's standard output (`OutputName::Stdout`), for the run's files that an option names
// (`runFileNamed`) and for the names that the engine gives them (`runFileName`).
/**
 * The working directory's tree on LOSAT Web's Linux (`WORKING_TREE`): the run's working directory is a chain of these
 * components, deeper than a name's `..` reach (`workingDirectory`), as a user's command line runs in a directory of the
 * user's own.
 */
const WORKING_TREE = '/\0';
/** LOSAT Web's process in procfs: `/proc/self` links to it; its id is a NUL byte, which no typed name holds. */
const PROC_SELF = '/proc/\0';
/** LOSAT Web's thread in procfs (`/proc/thread-self`). */
const PROC_THREAD = '/proc/\0/task/\0';
/**
 * Procfs's links to its own entries (the engine's `procfs_link`): the `l` rows of `LOSAT/src/report/procfs_fixed.txt`,
 * which scripts/procfs_fixed_table.py makes from the measured kernels, each target read from the link's folder. This is
 * a mirror of those rows; tests/unit/masking-tool.test.ts checks it against the file.
 */
export const PROCFS_LINKS: ReadonlyMap<string, string> = new Map([
  ['/proc/mounts', '/proc/self/mounts'],
  ['/proc/net', '/proc/self/net'],
]);
/** The entries of `rows`, words in pairs of a class and a path (`PROCFS_ENTRIES`). */
function procfsRows(rows: string): ReadonlyMap<string, string> {
  const words = rows.trim().split(/\s+/);
  const entries = new Map<string, string>();
  for (let at = 0; at + 1 < words.length; at += 2) entries.set(words[at + 1]!, words[at]!);
  return entries;
}
/**
 * The entries of procfs other than its plain files and links (the engine's `procfs_entry`), by the rows of
 * `LOSAT/src/report/procfs_fixed.txt` (a process's entries below `[pid]`, a thread's below `[pid]/task/[tid]`, those of a
 * process's network namespace below `net`) and their classes: `d` a directory, `m` a directory where another file
 * system is mounted, `n` a link to a namespace, `w` a file that a user opens for writing, `o` one that the process's
 * own user opens for writing. This is a mirror of those rows; tests/unit/masking-tool.test.ts checks it against the file.
 */
export const PROCFS_ENTRIES: ReadonlyMap<string, string> = procfsRows(
  `d acpi d bus d bus/input d bus/pci d driver d fs d fs/ext4 d fs/jbd2 d fs/nfsd d irq d net d sys d sys/abi
  d sys/debug d sys/dev d sys/dev/raid d sys/dev/scsi d sys/dev/tty d sys/fs m sys/fs/binfmt_misc d sys/fs/epoll
  d sys/fs/fanotify d sys/fs/inotify d sys/fs/mqueue d sys/fs/quota d sys/kernel d sys/kernel/keys
  w sys/kernel/ns_last_pid d sys/kernel/pty d sys/kernel/random d sys/kernel/seccomp d sys/kernel/usermodehelper
  d sys/net d sys/net/core d sys/net/ipv4 d sys/net/ipv4/conf d sys/net/ipv4/conf/all d sys/net/ipv4/conf/default
  d sys/net/ipv4/conf/lo d sys/net/ipv4/neigh d sys/net/ipv4/neigh/default d sys/net/ipv4/neigh/lo
  d sys/net/ipv4/route d sys/net/ipv6 d sys/net/ipv6/conf d sys/net/ipv6/conf/all d sys/net/ipv6/conf/default
  d sys/net/ipv6/conf/lo d sys/net/ipv6/icmp d sys/net/ipv6/neigh d sys/net/ipv6/neigh/default d sys/net/ipv6/neigh/lo
  d sys/net/ipv6/route d sys/net/netfilter d sys/net/netfilter/nf_log d sys/net/unix d sys/user d sys/vm d sysvipc
  d tty d tty/driver d tty/ldisc d net/dev_snmp6 d net/netfilter d net/stat d [pid] d [pid]/attr w [pid]/attr/current
  w [pid]/attr/exec w [pid]/attr/fscreate w [pid]/attr/keycreate w [pid]/attr/sockcreate o [pid]/clear_refs
  o [pid]/comm o [pid]/coredump_filter d [pid]/fd d [pid]/fdinfo o [pid]/gid_map o [pid]/loginuid d [pid]/map_files
  o [pid]/mem d [pid]/net d [pid]/ns n [pid]/ns/cgroup n [pid]/ns/ipc n [pid]/ns/mnt n [pid]/ns/net n [pid]/ns/pid
  n [pid]/ns/pid_for_children n [pid]/ns/time n [pid]/ns/time_for_children n [pid]/ns/user n [pid]/ns/uts
  o [pid]/oom_adj o [pid]/oom_score_adj o [pid]/projid_map o [pid]/sched d [pid]/task d [pid]/task/[tid]
  d [pid]/task/[tid]/attr w [pid]/task/[tid]/attr/current w [pid]/task/[tid]/attr/exec
  w [pid]/task/[tid]/attr/fscreate w [pid]/task/[tid]/attr/keycreate w [pid]/task/[tid]/attr/sockcreate
  o [pid]/task/[tid]/clear_refs o [pid]/task/[tid]/comm d [pid]/task/[tid]/fd d [pid]/task/[tid]/fdinfo
  o [pid]/task/[tid]/gid_map o [pid]/task/[tid]/loginuid o [pid]/task/[tid]/mem d [pid]/task/[tid]/net
  d [pid]/task/[tid]/ns n [pid]/task/[tid]/ns/cgroup n [pid]/task/[tid]/ns/ipc n [pid]/task/[tid]/ns/mnt
  n [pid]/task/[tid]/ns/net n [pid]/task/[tid]/ns/pid n [pid]/task/[tid]/ns/pid_for_children
  n [pid]/task/[tid]/ns/time n [pid]/task/[tid]/ns/time_for_children n [pid]/task/[tid]/ns/user
  n [pid]/task/[tid]/ns/uts o [pid]/task/[tid]/oom_adj o [pid]/task/[tid]/oom_score_adj o [pid]/task/[tid]/projid_map
  o [pid]/task/[tid]/sched o [pid]/task/[tid]/uid_map o [pid]/timens_offsets w [pid]/timerslack_ns o [pid]/uid_map`,
);
/** The process of LOSAT Web's Linux besides the run's own (the engine's `INIT`): root's init, whose thread is `/proc/1/task/1`. */
const PROC_INIT = '1';
/** Another process's entries in which a user looks up no name (the engine's `CLOSED_PROCESS_ENTRIES`). */
const CLOSED_PROCESS_ENTRIES: ReadonlySet<string> = new Set(['cwd', 'exe', 'fd', 'fdinfo', 'map_files', 'root']);
/**
 * The directories at the root of LOSAT Web's Linux (the engine's `ROOT_DIRECTORIES`; `/bin` and the other links are
 * `PATH_LINKS`): another name at the root is not there (`/x`).
 */
export const ROOT_DIRECTORIES: readonly string[] = [
  '/bin.usr-is-merged', '/boot', '/dev', '/etc', '/home', '/lib.usr-is-merged', '/lost+found', '/media', '/mnt', '/opt',
  '/proc', '/root', '/run', '/sbin.usr-is-merged', '/snap', '/srv', '/sys', '/tmp', '/usr', '/var',
];
/** The devices of LOSAT Web's Linux that a user opens for writing (the engine's `LOST_DEVICES`): files, no folders. */
export const LOST_DEVICES: readonly string[] = [
  '/dev/null', '/dev/full', '/dev/zero', '/dev/random', '/dev/urandom', '/dev/ptmx', '/dev/fuse', '/dev/net/tun',
];
/** The directories of LOSAT Web's Linux in which a user looks up no name (the engine's `CLOSED_DIRECTORIES`). */
export const CLOSED_DIRECTORIES: readonly string[] = [
  '/etc/credstore', '/etc/credstore.encrypted', '/etc/polkit-1/rules.d', '/etc/ssl/private', '/lost+found',
  '/proc/tty/driver', '/root', '/run/docker', '/run/systemd/inaccessible/dir',
  '/run/systemd/propagate/systemd-logind.service', '/run/systemd/propagate/systemd-resolved.service',
  '/run/systemd/propagate/systemd-timesyncd.service', '/run/systemd/propagate/systemd-udevd.service',
  ...Array.from({ length: 10 }, (_, at) => `/sys/fs/fuse/connections/${86 + at}`),
  '/sys/kernel/debug', '/sys/kernel/tracing', '/var/cache/apt/archives/partial', '/var/cache/ldconfig',
  '/var/cache/private', '/var/lib/apt/lists/partial', '/var/lib/docker', '/var/lib/polkit-1', '/var/lib/private',
  '/var/lib/snapd/cache', '/var/lib/snapd/cookie', '/var/lib/ubuntu-advantage/apt-esm/var/lib/apt/lists/partial',
  '/var/lib/update-notifier/package-data-downloads/partial', '/var/log/private', '/var/spool/cron/crontabs',
  '/var/spool/rsyslog',
];
/**
 * The file systems in procfs and sysfs whose lookups refuse a name longer than `NAME_MAX` (the engine's `in_procfs` and
 * `takes_any_length`: the `m` and `s` rows of `LOSAT/src/report/procfs_fixed.txt`); procfs and sysfs take any length.
 */
export const LENGTH_LIMITED_MOUNTS: readonly string[] = ['/proc/sys/fs/binfmt_misc', '/sys/fs/fuse/connections'];
/** The longest component that a file system other than procfs and sysfs looks up (Linux's `NAME_MAX`, in bytes). */
const NAME_MAX = 255;
/** The length of a path that the system refuses (Linux's `PATH_MAX`, in bytes with the closing NUL). */
const PATH_MAX = 4096;

/** The length of `text` in bytes of UTF-8, as the engine reads a name. */
function byteLength(text: string): number {
  return new TextEncoder().encode(text).length;
}

/** Whether `path` is `directory` or in it, component by component (the engine's `within`). */
function within(path: string, directory: string): boolean {
  return directory === '/' || path === directory || path.startsWith(`${directory}/`);
}

/**
 * Whether a user looks up names in `directory`, a path without links (the engine's `searchable`): not in
 * `CLOSED_DIRECTORIES`, nor in init's entries of `CLOSED_PROCESS_ENTRIES` (also of its thread) or its links to its
 * namespaces (`PROCFS_ENTRIES`'s `n`), whatever the name (`.` and `..` too).
 */
function searchable(directory: string): boolean {
  if (CLOSED_DIRECTORIES.includes(directory)) return false;
  if (!directory.startsWith(`/proc/${PROC_INIT}/`)) return true;
  const parts = directory.slice('/proc/'.length).split('/');
  const [, entry, tid, closed, link] = parts;
  const thread = entry === 'task' && tid === PROC_INIT;
  if (parts.length === 2) return !CLOSED_PROCESS_ENTRIES.has(entry!);
  if (parts.length === 3 && entry === 'ns') return PROCFS_ENTRIES.get(`[pid]/ns/${tid!}`) !== 'n';
  if (parts.length === 4 && thread) return !CLOSED_PROCESS_ENTRIES.has(closed!);
  if (parts.length === 5 && thread && closed === 'ns') return PROCFS_ENTRIES.get(`[pid]/task/[tid]/ns/${link!}`) !== 'n';
  return true;
}

/** Whether the file system that looks names up in `folder`, a path without links, takes a name of any length (`Walk::step`). */
function takesAnyLength(folder: string): boolean {
  return (within(folder, '/proc') || within(folder, '/sys')) && !LENGTH_LIMITED_MOUNTS.some((mount) => within(folder, mount));
}

/**
 * The row of `PROCFS_ENTRIES` that names `path`, a path in procfs without links (the engine's `procfs_key`): its parts
 * below `/proc`, the run's process and init as `[pid]` and a process's own thread as `[tid]`, a process's network
 * namespace as `net`; `other` for init's. Undefined for a process or a thread that LOSAT Web's Linux does not have
 * (`/proc/2`, `/proc/self/task/1`).
 */
function procfsKey(path: string): { readonly key: string; readonly other: boolean } | undefined {
  const parts = path.slice('/proc/'.length).split('/');
  const [pid, task, tid] = parts;
  const process = pid === '\0' || pid === PROC_INIT;
  let key: string[] = [];
  let rest = parts;
  if (process && task === 'task' && tid !== undefined) {
    if (tid !== pid) return undefined;
    key = ['[pid]', 'task', '[tid]'];
    rest = parts.slice(3);
  } else if (process) {
    key = ['[pid]'];
    rest = parts.slice(1);
  } else if (/^[0-9]+$/.test(pid!)) {
    return undefined;
  }
  key = key.length > 0 && rest[0] === 'net' && rest.length > 1 ? ['net', ...rest.slice(1)] : [...key, ...rest];
  return { key: key.join('/'), other: pid === PROC_INIT };
}

/**
 * Whether a folder that a name walks through, `path` (a path without links, as `walkedPath` gives it), is one there, as
 * the engine looks it up after the step that reaches it. For an output file name (`rule` `output`, the engine's
 * `output_name`), a path in procfs is `/proc` or one of the directories of `PROCFS_ENTRIES` (`procfs_folder_failure`: a
 * file of procfs, `/proc/mounts` after its link, `/proc/self/status`, `/proc/self/fd/1`, and a name that procfs does
 * not have, `/proc/2`, are no folder, also before a `..`; line WQA D34 review r4, L1). Any other path, and for a
 * `-logfile` name (`log`, the engine's `log_name`, `folder_present`) every path, is no folder where the model of LOSAT
 * Web's Linux has no directory there (`directory_at`'s `Directory::None`): a file that the model knows (the devices of
 * `LOST_DEVICES`, `/dev/null`, a file of procfs that a user writes, `/proc/self/comm`, and the run's standard streams)
 * and a path outside the directories at the root and the working directory's tree (`/x`; line WQA DECISIONS 81). A
 * folder whose name is longer than `NAME_MAX` is none on any file system (`directory_at`: procfs and sysfs find no such
 * name, `/sys/<256 bytes>/..`; line WQA DECISIONS 87, D34 review r5, M1).
 */
function walkFolder(path: string, rule: WalkRule): boolean {
  if (byteLength(path.slice(path.lastIndexOf('/') + 1)) > NAME_MAX) return false;
  if (rule === 'output' && within(path, '/proc')) {
    if (path === '/proc') return true;
    const entry = procfsKey(path);
    const kind = entry === undefined ? undefined : PROCFS_ENTRIES.get(entry.key);
    return kind === 'd' || kind === 'm';
  }
  if (path === '/' || within(path, WORKING_TREE)) return true;
  if (LOST_DEVICES.includes(path) || procfsFile(path)) return false;
  return ROOT_DIRECTORIES.some((root) => within(path, root));
}

/**
 * Whether `path`, a path without links, is a file of procfs that a user opens for writing (the engine's
 * `is_procfs_file`): a standard stream of the run's process or thread (`fd/0` to `fd/2`), or a `w` row of
 * `PROCFS_ENTRIES`, or an `o` row in the run's own process.
 */
function procfsFile(path: string): boolean {
  if (!within(path, '/proc')) return false;
  if ([PROC_SELF, PROC_THREAD].some((of) => ['/fd/0', '/fd/1', '/fd/2'].some((fd) => path === `${of}${fd}`))) return true;
  const entry = path === '/proc' ? undefined : procfsKey(path);
  const kind = entry === undefined ? undefined : PROCFS_ENTRIES.get(entry.key);
  return kind === 'w' || (kind === 'o' && !entry!.other);
}

/** Which of the engine's readings of a name `walkedPath` follows (`walkFolder`): an output file name's or `-logfile`'s. */
type WalkRule = 'output' | 'log';

/** The links of LOSAT Web's Linux and their targets, besides `cwd` of `PROC_SELF` and `PROC_THREAD`. */
const PATH_LINKS: ReadonlyMap<string, string> = new Map<string, string>([
  ['/bin', '/usr/bin'],
  ['/lib', '/usr/lib'],
  ['/lib32', '/usr/lib32'],
  ['/lib64', '/usr/lib64'],
  ['/sbin', '/usr/sbin'],
  ['/var/lock', '/run/lock'],
  ['/var/run', '/run'],
  ['/dev/fd', '/proc/self/fd'],
  ['/dev/stdin', '/proc/self/fd/0'],
  ['/dev/stdout', '/proc/self/fd/1'],
  ['/dev/stderr', '/proc/self/fd/2'],
  ['/proc/self', PROC_SELF],
  ['/proc/thread-self', PROC_THREAD],
  [`${PROC_SELF}/root`, '/'],
  [`${PROC_THREAD}/root`, '/'],
  ...PROCFS_LINKS,
]);
/** The links that one lookup follows; one more is `ELOOP`. */
const MAX_PATH_LINKS = 40;

/**
 * The path that the system opens for `name` in the working directory `cwd`, its links followed and its `.` and `..`
 * taken (the engine's `Walk::resolve`), as the engine's reading of the name (`rule`) walks it, or undefined where that
 * walk refuses it: at a step in a directory that the user cannot search (`searchable`: `/root/..`,
 * `/etc/ssl/private/..`), at a component longer than `NAME_MAX` where a file system other than procfs and sysfs looks
 * it up (`takesAnyLength`), past `MAX_PATH_LINKS` links, and where a folder of the name (every part but the last) is no
 * folder there (`walkFolder`, after the step that reaches it: `/x/..`, `/dev/null/..`, `/proc/self/status/..`). The
 * last folder is looked up as the others: a folder of root's that the model does not list stays one (`/etc/x/m.asnb`,
 * which the engine refuses as the system's open there would). With `folder`, each folder of the name is also looked
 * up in the run's directory (`folderLookup`, the engine's `run_entry` in `folder_present`): undefined where `folder`
 * says that the path walked so far is no folder.
 */
function walkedPath(name: string, cwd: string, rule: WalkRule, folder?: (path: string) => boolean): string | undefined {
  let resolved = '';
  let links = 0;
  let refused = false;
  const walk = (path: string): void => {
    for (const part of path.split('/')) step(part);
  };
  const step = (part: string): void => {
    if (part === '' || refused) return;
    const at = resolved === '' ? '/' : resolved;
    if (!searchable(at) || (byteLength(part) > NAME_MAX && !takesAnyLength(at))) {
      refused = true;
      return;
    }
    if (part === '.') return;
    if (part === '..') {
      resolved = resolved.slice(0, Math.max(resolved.lastIndexOf('/'), 0));
      return;
    }
    resolved += `/${part}`;
    const target = resolved === `${PROC_SELF}/cwd` || resolved === `${PROC_THREAD}/cwd` ? cwd : PATH_LINKS.get(resolved);
    const stream = [PROC_SELF, PROC_THREAD].some((of) => ['/fd/0', '/fd/1', '/fd/2'].some((fd) => resolved === `${of}${fd}`));
    if ((target !== undefined || stream) && ++links > MAX_PATH_LINKS) {
      refused = true;
      return;
    }
    if (target !== undefined) {
      resolved = '';
      walk(target);
    }
  };
  if (!name.startsWith('/')) walk(cwd);
  const parts = name.split('/');
  for (const [index, part] of parts.entries()) {
    step(part);
    if (refused) return undefined;
    if (index === parts.length - 1) continue;
    const walked = resolved === '' ? '/' : resolved;
    if (!walkFolder(walked, rule) || (folder !== undefined && !folder(walked))) return undefined;
  }
  return resolved === '' ? '/' : resolved;
}

/**
 * The working directory in which the engine reads the name `name` (`working_directory`): the working directory's tree
 * one level deeper than the name's `..` parts reach, so that no name climbs out of it.
 */
function workingDirectory(name: string): string {
  return WORKING_TREE.repeat(name.split('/').filter((part) => part === '..').length + 1);
}

/**
 * Where the path `path` (as `walkedPath` gives it) sits from the working directory `cwd` (`in_working_tree`): in the
 * working directory's tree, `up` directories above `cwd`, then `rest` (without a leading `/`; empty for `cwd` and the
 * directories above it); undefined for a path outside the tree (`/tmp/m.asnb`).
 */
function inWorkingTree(path: string, cwd: string): { readonly up: number; readonly rest: string } | undefined {
  const depth = cwd.length / WORKING_TREE.length;
  let rest = path;
  let inside = 0;
  while (inside < depth && rest.startsWith(WORKING_TREE) && (rest.length === WORKING_TREE.length || rest[WORKING_TREE.length] === '/')) {
    rest = rest.slice(WORKING_TREE.length);
    inside += 1;
  }
  return inside > 0 ? { up: depth - inside, rest: rest.startsWith('/') ? rest.slice(1) : rest } : undefined;
}

/**
 * A file that a name opens: the file itself (`key`, the engine's `file_key`: a path in the working directory's tree by
 * its place from the working directory, `\0` and how many directories above it, then the rest: `\0` + `0/m.asnb` for
 * `m.asnb`, `sub/../m.asnb` and `/proc/self/cwd/m.asnb`; `\0` + `1/m.asnb` for `../m.asnb`, as each name has a working
 * directory of its own depth; any other path itself, `/tmp/m.asnb`), and the name that the engine gives the run's file
 * (`name`, `host_file_name`: in the working directory's tree its path from the run's directory, `m.asnb`, `sub/m.asnb`,
 * `../m.asnb`; outside it the path that the option's reading opens, `opened`).
 */
interface OpenedFile {
  readonly key: string;
  readonly name: string;
}

/**
 * The run's directory as the engine has it (docs/web/abi_v2.md §3): the folders that the paths of its files give (`sub`
 * of `sub/x.txt`, `a` and `a/b` of `a/b/c.fa`), its files being no folders. A name is then read as the engine reads it
 * in that directory (`folder_present`, `run_entry`): every folder that the name looks up inside the run's directory must
 * be one of these (`nosub/../m.asnb`, `input.fa/../m.asnb` open no file), and a name that is one of them is a folder,
 * which opens no file (`-out sub`). Undefined where the run's directory is not known: no folder is looked up.
 */
type RunFolders = ReadonlySet<string> | undefined;

/** The folders of a run's directory whose files have the paths `names` (`DirectoryFile.name`; `RunFolders`). */
function runFolders(names: readonly string[]): ReadonlySet<string> {
  const folders = new Set<string>();
  for (const name of names) {
    const parts = name.split('/');
    for (let end = 1; end < parts.length; end++) folders.add(parts.slice(0, end).join('/'));
  }
  return folders;
}

/**
 * The lookup of the folders of a name read in the working directory `cwd` (`walkedPath`'s `folder`): inside the run's
 * directory a folder of `folders`; any other path a folder (the model's, which the engine knows better: above the run's
 * directory a home's folders, `../nosub/../m.asnb` opening `../m.asnb`, and outside the working directory's tree "the
 * directories that the name gives" where a user makes files, docs/web/abi_v2.md §4, which `walkFolder` looks up in the
 * engine's model of LOSAT Web's Linux). Undefined without `folders`.
 */
function folderLookup(folders: RunFolders, cwd: string): ((path: string) => boolean) | undefined {
  if (folders === undefined) return undefined;
  return (path) => !path.startsWith(`${cwd}/`) || folders.has(path.slice(cwd.length + 1));
}

/**
 * The file that the walked path `path` is, opened by a name read in `cwd` (`OpenedFile`; `opened`: the name that the
 * engine gives a file outside the working directory's tree), or undefined where it is no file: the working directory or
 * a directory above it (`/proc/self/cwd`), and a folder of the run's directory (`folders`).
 */
function openedFile(path: string, opened: string, cwd: string, folders: RunFolders): OpenedFile | undefined {
  const place = inWorkingTree(path, cwd);
  if (place === undefined) return { key: path, name: opened };
  if (place.rest === '' || (place.up === 0 && folders?.has(place.rest) === true)) return undefined;
  return { key: `\0${place.up}/${place.rest}`, name: `${'../'.repeat(place.up)}${place.rest}` };
}

/**
 * The file that the system opens for the output name `name` as typed (`-out`; a name that the engine gives a run's
 * file, `host_file_name`), walked in its working directory (`walkedPath`, `workingDirectory`), its folders looked up in
 * the run's directory (`folders`), as the engine's `output_name` opens it. A name whose last part is empty, `.` or `..`
 * is a directory and opens no file, and `-` and a name that the engine opens as the run's standard output
 * (`isStandardOutputName`) open none of the run's files; undefined then, for a name through a folder that the run's
 * directory does not have, and past `MAX_PATH_LINKS` links. Outside the working directory's tree the engine names the
 * file by the name read by its words where that walks to the file, else by its path (`/var/run/../tmp/m.asnb` makes
 * `/tmp/m.asnb`, as the system steps back from the link's target).
 */
function outputFile(name: string, folders?: RunFolders): OpenedFile | undefined {
  const parts = name.split('/');
  if (name === '-' || ['', '.', '..'].includes(parts[parts.length - 1]!)) return undefined;
  const cwd = workingDirectory(name);
  if (byteLength(name) >= PATH_MAX) return undefined;
  const path = walkedPath(name, cwd, 'output', folderLookup(folders, cwd));
  if (path === undefined || path === `${PROC_SELF}/fd/1` || path === `${PROC_THREAD}/fd/1`) return undefined;
  // A relative name stays in the working directory's tree, whose files the engine names by their place.
  const typed = lexicalPath(name);
  return openedFile(path, name.startsWith('/') && walkedPath(typed, cwd, 'output') === path ? typed : path, cwd, folders);
}

/** The bytes that NCBI's `NStr::TruncateSpaces` takes off both ends of a string (C `isspace`). */
const NCBI_SPACES: ReadonlySet<string> = new Set([' ', '\t', '\n', '\v', '\f', '\r']);
/** The bytes of the name of its log file that NCBI keeps (`log_file_name`). */
const NCBI_LOG_NAME_BYTES = 2047;

/** `NStr::TruncateSpaces` of `text`. */
function truncateSpaces(text: string): string {
  let start = 0;
  let end = text.length;
  while (start < end && NCBI_SPACES.has(text[start]!)) start += 1;
  while (end > start && NCBI_SPACES.has(text[end - 1]!)) end -= 1;
  return text.slice(start, end);
}

/**
 * NCBI's `NormalizePath` of an absolute path without links (`PathRules::normalize`, Unix): without its `.` and empty
 * parts, each `..` taking off the part before it (none at the root). It reads the path's words only: `a/..` is gone
 * where `a` is a link or no folder at all.
 */
function lexicalPath(path: string): string {
  const parts: string[] = [];
  for (const part of path.split('/')) {
    if (part === '..') parts.pop();
    else if (part !== '' && part !== '.') parts.push(part);
  }
  return `/${parts.join('/')}`;
}

/**
 * NCBI's `CDirEntry::Reset` of a path (`PathRules::reset`, Unix): without the `/`s at its end, a lone `/` kept.
 */
function resetPath(path: string): string {
  return path === '/' ? path : path.replace(/\/+$/, '');
}

/**
 * The directory that NCBI checks for the `-logfile` name `name` before it opens its log (`LogFileName::directory` of
 * `log_file_name`: `GetDir` of the name as written, `Reset`): its part before the last `/` (`sub/..` of
 * `sub/../run.log`, `.` for `run.log`), or undefined where NCBI checks none (a name of `/`s only). An empty directory
 * (`//run.log`) is none, which no log opens in.
 */
function logDirectory(name: string): string | undefined {
  const reset = resetPath(name);
  if (reset === '') return undefined;
  const at = reset.lastIndexOf('/');
  return resetPath(at < 0 ? './' : reset.slice(0, at + 1));
}

/**
 * The file that the `-logfile` value `name` opens (`log_file_name` of `LOSAT/src/blastinput/ncbi_environment.rs` on
 * Unix, then the system's walk, `log_name` and `log_key` of `run_files.rs`): NCBI checks that the directory of the name
 * as written is one (`logDirectory`, walked as the system walks it: `nosub/../run.log` without a folder `nosub` opens no
 * log), makes a relative name absolute in the working directory, its spaces at both ends cut (`absolute_path`), and
 * reads it by its words (`lexicalPath`: `sub/../run.log` is `run.log`, `/var/run/../tmp/run.log` is `/var/tmp/run.log`,
 * where the system's walk of `-out` reaches `/tmp`), keeps its first 2047 bytes, and the system opens what is left, the
 * name that the engine gives a file outside the working directory's tree. The folders are looked up in the run's
 * directory (`folders`). Undefined for NCBI's special names (`-` is the standard error; the empty name and `/dev/null`
 * keep no messages), for a name that opens no file (the messages then stay on the standard error) and past
 * `MAX_PATH_LINKS` links.
 */
function logFile(name: string, folders?: RunFolders): OpenedFile | undefined {
  if (name === '-' || name === '' || name === '/dev/null') return undefined;
  const typed = truncateSpaces(name);
  const cwd = workingDirectory(typed);
  const folder = folderLookup(folders, cwd);
  const directory = logDirectory(name);
  if (directory === '') return undefined;
  if (directory !== undefined) {
    const walked = walkedPath(directory, cwd, 'log', folder);
    if (walked === undefined || (folder !== undefined && !folder(walked))) return undefined;
  }
  const absolute = name.startsWith('/') ? name : lexicalPath(`${cwd}/${typed.startsWith('/') ? typed.slice(1) : typed}`);
  const bytes = new TextEncoder().encode(absolute);
  const kept = bytes.length > NCBI_LOG_NAME_BYTES ? new TextDecoder().decode(bytes.subarray(0, NCBI_LOG_NAME_BYTES)) : absolute;
  const opened = lexicalPath(kept);
  const path = walkedPath(opened, cwd, 'log', folder);
  return path === undefined ? undefined : openedFile(path, opened, cwd, folders);
}

/**
 * Whether the run's file `fileName` (the name that the engine gives it: its path from the run's directory, `m.asnb`,
 * `sub/m.asnb`, `../m.asnb`, or outside the working directory's tree its path, `/tmp/m.asnb`; `host_file_name`) is
 * the file that the value `value` of `option` opens: `-out` as the system opens the name typed (`outputFile`), `-logfile`
 * as NCBI reads it (`logFile`). Each name is read in the run's working directory by the engine's model (`file_key`), so
 * every spelling of one file is that file: `sub/../m.asnb` (with a folder `sub`), `.//m.asnb`, `sub//m.asnb` and
 * `/proc/self/cwd/m.asnb` are `m.asnb` and `sub/m.asnb` (WW4e, 2026-11-28; before, only `./` was cut). The run made the
 * file, so its folders are not looked up: a name through a folder that the run's directory does not have
 * (`nosub/../m.asnb`) opens no file (`runFileName`), and its run fails with NCBI's "File is not accessible" (exit
 * status 1) or, for `-logfile`, keeps its messages on the standard error.
 */
function runFileNamed(option: '-out' | '-logfile', value: string, fileName: string): boolean {
  const opened = option === '-out' ? outputFile(value) : logFile(value);
  return opened !== undefined && opened.key === outputFile(fileName)?.key;
}

/**
 * The name that the engine gives the run's file that the value `value` of `option` opens (`host_file_name` of
 * `LOSAT/src/report/run_files.rs`, the name of the file of a tool's run, `ToolFile.name`): `-out` as the system opens
 * the name typed (`output_name`), `-logfile` as NCBI reads it (`log_name`). In the working directory's tree, the file's
 * path from the run's directory (`m.asnb` for `m.asnb`, `./m.asnb`, `sub/../m.asnb` and `/proc/self/cwd/m.asnb`;
 * `sub/m.asnb` for `sub//m.asnb`; `../m.asnb` for `sub/../../m.asnb`; `run.log` for `-logfile run.log/` and
 * ` run.log`); outside it, the path that the option's reading opens (`/tmp/m.asnb` for `-out /var/run/../tmp/m.asnb`,
 * `/var/tmp/run.log` for `-logfile /var/run/../tmp/run.log`). `directory`, the paths of the files of the run's
 * directory (`DirectoryFile.name`), gives its folders (`RunFolders`): a name through a folder that the run's directory
 * does not have or through one of its files (`nosub/../m.asnb`, `input.fa/../m.asnb`, `-logfile nosub/../run.log`), a
 * folder of the run (`sub`) and a directory (`m.asnb/`, `/proc/self/cwd`) open no file. Undefined there, for `-` and the
 * names of `-logfile` that keep no messages (`""`, `/dev/null`), and for an `-out` that the engine opens as the run's
 * standard output (`/dev/stdout`). Without `directory`, no folder is looked up.
 *
 * The model of the names is the app's (`walkedPath`), which the engine knows better (WW4h, 2026-11-28): folders outside
 * the run's directory are present (above it, a home's folders, as docs/web/abi_v2.md §4 has it: `../nosub/../m.asnb`
 * is `../m.asnb` on the engine too; outside the working directory's tree, the last folder of a name also where it is
 * a folder of root's that the engine's model does not list, `/etc/x/m.asnb`, which the engine refuses), the devices and
 * the files of procfs are files (`/dev/null`, `/dev/stderr`: the engine loses or refuses their writes), a file of the
 * run's directory is named (`-out input.fa`: LOSAT Web refuses it), and a `-logfile` name is not checked against the
 * system's `PATH_MAX`.
 */
export function runFileName(option: '-out' | '-logfile', value: string, directory?: readonly string[]): string | undefined {
  const folders = directory === undefined ? undefined : runFolders(directory);
  return (option === '-out' ? outputFile(value, folders) : logFile(value, folders))?.name;
}

/**
 * Whether the engine opens the output file name `name` as the run's standard output, as the command line on Linux
 * does (`OutputName::Stdout` of `run_files.rs`'s `output_name`): a name whose walk ends at the process's or the
 * thread's descriptor 1 (`/dev/stdout`, `/dev/fd/1`, `/proc/self/fd/1`, `/proc/thread-self/fd/1`, or a path to one of
 * them such as `//dev/./stdout` or `/proc/self/root/dev/stdout`). A relative name never is: the working directory is
 * deeper than its `..` reach (`WORKING_TREE`). A name that the system refuses fails the run instead (review of WW4c,
 * F5; the list in `web/adapter/tests/standard_output_names.tsv` is checked against the engine and this function).
 */
export function isStandardOutputName(name: string): boolean {
  const parts = name.split('/');
  if (['', '.', '..'].includes(parts[parts.length - 1]!) || byteLength(name) >= PATH_MAX) return false;
  const path = walkedPath(name, workingDirectory(name), 'output');
  return path === `${PROC_SELF}/fd/1` || path === `${PROC_THREAD}/fd/1`;
}

/** Identifies which option(s) (`-out`, `-logfile`) named an output file produced by a tool run (`runFileNamed`). */
export function toolFileOptionLabel(argv: readonly string[], fileName: string): string | undefined {
  const out = toolOptionValue(argv, '-out');
  const log = toolOptionValue(argv, '-logfile');
  const matchesOut = out !== undefined && runFileNamed('-out', out, fileName);
  const matchesLog = log !== undefined && runFileNamed('-logfile', log, fileName);
  if (matchesOut && matchesLog) return '-out, -logfile';
  if (matchesOut) return '-out';
  if (matchesLog) return '-logfile';
  return undefined;
}

/** Whether `fileName` is the counts output file of WindowMasker `-mk_counts` or `-convert` (eligible for "Use in BLASTN" / "Mask with these counts"). */
export function isCountsOutputFile(stage: ToolStage, argv: readonly string[], fileName: string, tool: ToolId = 'windowmasker'): boolean {
  if (tool !== 'windowmasker' || (stage !== 'mk_counts' && stage !== 'convert')) return false;
  const out = toolOptionValue(argv, '-out');
  return out !== undefined && runFileNamed('-out', out, fileName);
}

/**
 * The `-outfmt` values of the masking tools that write mask data for makeblastdb's `-mask_data`, with an extension for a
 * file of each. makeblastdb reads ASN.1 binary and text only: a file in another encoding (`maskinfo_xml`) is refused with
 * "Unknown encoding for mask data in '<file>'" (exit 1; NCBI makeblastdb.cpp:160-181, LOSAT's
 * `LOSAT/src/writedb/mask_info/reader.rs`), so no hand-over is offered for it.
 */
const MASK_DATA_FORMATS: Readonly<Record<string, string>> = Object.freeze({
  maskinfo_asn1_bin: 'asnb',
  maskinfo_asn1_text: 'asnt',
});

/** The tool runs that mask with a `-outfmt`: WindowMasker's Mask (`-ustat`) and every tool of the Masking tab. */
function masks(tool: ToolId, stage: ToolStage): boolean {
  return isMaskingTool(tool) || (tool === 'windowmasker' && stage === 'mask');
}

/**
 * The `-outfmt` default that `-xmlhelp` gives a run that masks (`masks`), for the run to record at submit: the argv
 * names `-outfmt` only to change it, and the run is judged (`maskDataName`) from its own record, not from the form's
 * descriptions. Undefined for another run, or when the description (or its `-outfmt`) is not known.
 */
export function maskOutfmtDefault(tool: ToolId, stage: ToolStage, description: ToolDescription | undefined): string | undefined {
  return masks(tool, stage) ? description?.parameters.find((param) => param.flag === '-outfmt')?.defaultValue : undefined;
}

/**
 * The name under which an output of a tool run goes to makeblastdb's `-mask_data` ("Use as -mask_data in makeblastdb"),
 * or undefined for an output that is not mask data: the `-out` file (`runFileNamed`: any spelling of it; under the name
 * that the engine gives the file, `handedOverName`) of a masking run whose effective `-outfmt` writes mask data that
 * makeblastdb reads (`maskinfo_asn1_bin`, `maskinfo_asn1_text`; not `maskinfo_xml`, see `MASK_DATA_FORMATS`), or
 * its standard output when it has no `-out` or an `-out` that the engine opens as the standard output
 * (`isStandardOutputName`: `/dev/stdout`, `/dev/fd/1`, …), named for the run (`windowmasker-run3.asnb`, `convert2blastmask-run4.asnt`). The effective `-outfmt` is the argv's
 * value, else the run's `outfmtDefault` (`maskOutfmtDefault`). The one rule for every masking tool.
 */
export function maskDataName(
  run: {
    readonly tool: ToolId;
    readonly stage: ToolStage;
    readonly argv: readonly string[];
    readonly number: number;
    readonly outfmtDefault?: string;
  },
  entry: { readonly key: string; readonly name: string },
): string | undefined {
  if (!masks(run.tool, run.stage)) return undefined;
  const extension = MASK_DATA_FORMATS[(toolOptionValue(run.argv, '-outfmt') ?? run.outfmtDefault ?? '').trim()];
  if (extension === undefined) return undefined;
  const given = toolOptionValue(run.argv, '-out');
  if (given === undefined || given === '-' || isStandardOutputName(given)) {
    return entry.key === 'stdout' ? `${run.tool}-run${run.number}.${extension}` : undefined;
  }
  return entry.key !== 'stdout' && entry.key !== 'stderr' && runFileNamed('-out', given, entry.name) ? handedOverName(entry.name) : undefined;
}

/**
 * The name in another run's directory of a run's file that is handed over to it (the name that the engine gave the file,
 * `runFileNamed`): as makeblastdb's `-mask_data` (`maskDataName`), WindowMasker's `-ustat` or `-convert` input ("Mask with
 * these counts"), BLASTN's `-window_masker_db` ("Use in BLASTN"), or a file of makeblastdb's database ("Use as Database",
 * "Download all"). The file's path where it is a file of its run's directory (`m.asnb`, `sub/m.asnb`), else its name
 * alone (`../m.asnb` and `/tmp/m.asnb` are `m.asnb`), as no run directory holds a path above it or from the root.
 */
export function handedOverName(name: string): string {
  return name.startsWith('/') || name.split('/').includes('..') ? name.slice(name.lastIndexOf('/') + 1) : name;
}

function isOutsideRunPath(name: string): boolean {
  return name.startsWith('/') || name.split('/').includes('..');
}

function pathParentPrefixes(path: string): string[] {
  const parts = path.split('/');
  const prefixes: string[] = [];
  let current = '';
  for (let i = 0; i < parts.length - 1; i++) {
    current = current === '' ? parts[i]! : `${current}/${parts[i]!}`;
    prefixes.push(current);
  }
  return prefixes;
}

/**
 * Hand-over paths for every file a single tool run wrote ("Download all" tar archive and "Use as Database" `runN/`
 * directory): files inside the run's directory keep their relative paths; outside files (`../db`, `/tmp/x/m`) are
 * grouped by their outside folder and kept flat (`handedOverName`) when free of collisions, with the primary BLAST
 * database's folder kept flat first so multi-volume aliases stay beside their volumes. Any outside folder whose
 * flattened names collide with an already-claimed file or folder (e.g. `-gi_mask_name m,../m` or `../m,/tmp/x/m`)
 * is placed intact under a fresh `outside-N/` folder so no file is dropped or overwritten.
 */
export function handedOverRunFiles(names: readonly string[]): readonly string[] {
  const result = new Array<string>(names.length);
  const usedFiles = new Set<string>();
  const usedDirs = new Set<string>();
  const usedTop = new Set<string>();

  const conflicts = (candidate: string): boolean => {
    if (usedFiles.has(candidate) || usedDirs.has(candidate)) return true;
    for (const prefix of pathParentPrefixes(candidate)) {
      if (usedFiles.has(prefix)) return true;
    }
    return false;
  };
  const claim = (path: string): void => {
    usedFiles.add(path);
    const slash = path.indexOf('/');
    usedTop.add(slash < 0 ? path : path.slice(0, slash));
    for (const prefix of pathParentPrefixes(path)) usedDirs.add(prefix);
  };

  const outsideGroups = new Map<string, Array<{ readonly index: number; readonly base: string }>>();
  for (const [index, name] of names.entries()) {
    if (!isOutsideRunPath(name)) {
      result[index] = name;
      claim(name);
      continue;
    }
    const slash = name.lastIndexOf('/');
    const folder = name.slice(0, slash);
    const base = name.slice(slash + 1);
    const group = outsideGroups.get(folder);
    if (group === undefined) outsideGroups.set(folder, [{ index, base }]);
    else group.push({ index, base });
  }

  const primary = primaryBlastDb(names);
  const primaryFolder =
    primary !== undefined && isOutsideRunPath(primary.name)
      ? primary.name.slice(0, primary.name.lastIndexOf('/'))
      : undefined;
  const orderedFolders = [...outsideGroups.keys()];
  if (primaryFolder !== undefined && outsideGroups.has(primaryFolder)) {
    orderedFolders.splice(orderedFolders.indexOf(primaryFolder), 1);
    orderedFolders.unshift(primaryFolder);
  }

  let nextOutside = 1;
  for (const folder of orderedFolders) {
    const items = outsideGroups.get(folder)!;
    const seenInGroup = new Set<string>();
    const fitsFlat = items.every(({ base }) => {
      if (seenInGroup.has(base) || conflicts(base)) return false;
      seenInGroup.add(base);
      return true;
    });
    if (fitsFlat) {
      for (const { index, base } of items) {
        result[index] = base;
        claim(base);
      }
      continue;
    }
    while (usedTop.has(`outside-${nextOutside}`)) nextOutside++;
    const prefix = `outside-${nextOutside++}`;
    for (const { index, base } of items) {
      const placed = `${prefix}/${base}`;
      result[index] = placed;
      claim(placed);
    }
  }

  return result;
}

/**
 * Extracts the concise error line from a `validateTool` refusal message.
 * NCBI `ncbi_app::args` errors prefix the error line with a multi-line `USAGE ... ========`
 * block; stripping everything up to the `========` rule leaves the verbatim CLI error sentence.
 */
export function toolValidationSummary(message: string): string {
  const sep = /^={8,}$/m.exec(message);
  const tail = sep === null ? message : message.slice(sep.index + sep[0].length);
  const first = tail
    .split(/\r?\n/)
    .map((line) => line.trim())
    .find((line) => line !== '');
  return first ?? message.trim();
}

/**
 * Maps a `validateTool` refusal message to the form fields and/or "Additional options" it names.
 * Handles both NCBI `ncbi_app::args` phrasing (`Argument "unit"`, `Incompatible with argument: \`dust'`,
 * `Unknown argument: "foo"`, `defined already: window`) and `-flag` tokens.
 */
export function refusedToolFields(
  message: string,
  extra: string,
): { readonly extra: boolean; readonly flags: ReadonlySet<string> } {
  const summary = toolValidationSummary(message);
  const named = new Set<string>();
  for (const match of summary.matchAll(/(?:^|[^\w-])(-[A-Za-z][A-Za-z0-9_]*)/g)) named.add(match[1]!);
  for (const match of summary.matchAll(/\bArgument\s+"([A-Za-z][A-Za-z0-9_]*)"/g)) named.add(`-${match[1]!}`);
  for (const match of summary.matchAll(/\bIncompatible with argument:\s+`([A-Za-z][A-Za-z0-9_]*)'/g)) named.add(`-${match[1]!}`);
  for (const match of summary.matchAll(/\bdefined already:\s+([A-Za-z][A-Za-z0-9_]*)\b/g)) named.add(`-${match[1]!}`);
  for (const match of summary.matchAll(/\bUnknown argument:\s+"([^"]+)"/g)) {
    const raw = match[1]!;
    named.add(raw.startsWith('-') ? raw : `-${raw}`);
  }

  let words: readonly string[];
  try {
    words = splitOptions(extra);
  } catch {
    words = [];
  }
  const typed = words.map((word) => word.split('=', 1)[0]!);
  const extraMatchesWord = (word: string): boolean => {
    if (word === '') return false;
    const bare = word.startsWith('-') ? word.slice(1) : word;
    return (
      named.has(word) ||
      named.has(`-${bare}`) ||
      summary.includes(`"${word}"`) ||
      summary.includes(`"${bare}"`) ||
      summary.includes(`'${word}'`) ||
      summary.includes(`\`${bare}'`)
    );
  };
  const extraRefused =
    message.startsWith('Additional options') ||
    typed.some(extraMatchesWord) ||
    words.some(extraMatchesWord) ||
    (summary.includes('Registry file') && typed.includes('-conffile'));
  return {
    extra: extraRefused,
    flags: new Set([...named].filter((flag) => !typed.includes(flag))),
  };
}
