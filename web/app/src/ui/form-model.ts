// Shared form model for ParameterField, ParameterForm and ParameterPair (WW3b DESIGN §2.3):
// both the Search form (`searchFormModel`) and tool forms provide one, so one field component
// draws every option with its defaults, changed marker, help tip and refusal marks.
import type { ToolParameterDescription } from 'losat/domain';
import type { ParameterDescription } from 'losat/ports';
import type { BlastFormatterDraft, BlastFormatterDraftState } from '../application/blast-formatter-draft';
import { CONFFILE_FLAG, registryName, STRATEGY_FLAG, strategyNameOf } from '../application/conffile';
import type { CountsLoader } from '../application/counts';
import type { DatabasePickDraft, DraftState, SearchDraft } from '../application/draft';
import type { MakeblastdbDraft, MakeblastdbDraftState } from '../application/makeblastdb-draft';
import type { MaskingDraft, MaskingDraftState } from '../application/masking-draft';
import type { ToolDraft, ToolDraftState } from '../application/tool-draft';
import type { ToolFormState } from '../application/tool-draft-core';
import {
  fieldList,
  knownDefault,
  pairEntries,
  pairList,
  pairRows,
  pairValue,
  sectionShown,
  sectionsAt,
  type FieldValue,
  type FormValues,
  type KnownDefault,
  type PairRow,
} from '../domain/parameters';
import { clearingNoTaxidExpansionHelps, NO_TAXID_EXPANSION_FLAG, windowMaskerTaxidBlockers } from '../domain/blast-db';
import { programById, type ParameterField, type ParameterSection } from '../domain/programs';
import { refusedToolFields } from '../domain/tool-argv';
import {
  allBlastFormatterParameters,
  allMaskingParameters,
  allStageParameters,
  blastFormatterOptionParameters,
  makeblastdbOptionSections,
  makeblastdbParameters,
  maskingOptionParameters,
  stageOptionParameters,
  toToolEngineOption,
  toToolParameterField,
  WINDOWMASKER_VERSION_FLAGS,
} from '../domain/tools';
import { refusal, REFUSAL_ID } from './refusal';

export interface FormRefusal {
  readonly extra: boolean;
  readonly flags: ReadonlySet<string>;
}

/** A file that an option of "Additional options" names, and the one chosen for it. */
export interface NamedFileField {
  readonly key: 'conffile' | 'strategy';
  readonly flag: string;
  /** The name that the option gives. */
  readonly name: string;
  readonly file: File | undefined;
  readonly help: string;
  /** What the search does with the form once the file is chosen. */
  readonly note?: string;
  setFile(file: File | undefined): void;
}

export interface FormModel {
  /** Identifies the form's current mode/stage so Vue keys controls separately across switches. */
  readonly key: string;
  readonly values: FormValues;
  readonly options: readonly ParameterDescription[] | undefined;
  readonly files: Readonly<Record<string, File>>;
  knownDefault(flag: string): KnownDefault | undefined;
  fieldList(field: ParameterField): readonly string[];
  readonly refusal: FormRefusal | undefined;
  /** DOM id of the refusal message element that refused controls point to via `aria-describedby`. */
  readonly refusalId?: string;
  /** Prefix for control DOM ids and `data-testid`s (`'param'` for Search). */
  readonly idPrefix?: string;
  readonly descriptionError?: string;
  readonly descriptionUnavailable?: boolean;
  setField(flag: string, value: FieldValue): void;
  setFile(flag: string, file: File | undefined): void;

  // --- Optional capabilities used by Search (and/or tool forms) ---
  readonly sections?: readonly ParameterSection[];
  readonly extra?: string;
  readonly extraHelp?: string;
  setExtra?(text: string): void;
  /** The files that Additional options name (`-conffile`, `-import_search_strategy`), a row for each. */
  readonly namedFiles?: readonly NamedFileField[];
  readonly queryGencodes?: readonly number[];
  readonly subjectGencodes?: readonly number[];
  taxidFieldOf?(flag: string): ParameterField | undefined;
  setRepeats?(mode: 'off' | 'taxid' | 'file'): void;
  setTaxid?(text: string): void;
  readonly counts?: CountsLoader;
  /** Optional shortcut on BLASTN's repeats row when Counts file is chosen. */
  onMakeCounts?(): void;
  /** The database filters set beside which BLASTN `-window_masker_taxid` ends with an error (`windowMaskerTaxidBlockers`). */
  readonly windowMaskerTaxidBlockers?: readonly string[];
  /** Clears `-no_taxid_expansion` in Database filters; absent while `-window_masker_taxid` could not run after that. */
  clearNoTaxidExpansion?(): void;
  /** Local repeats database state/actions for BLASTN `-filtering_db` (RG-D4 W2). */
  readonly filteringDb?: DatabasePickDraft;
  setFilteringDbEnabled?(enabled: boolean): void;
  setFilteringDbFiles?(files: readonly File[]): void;
  selectFilteringDb?(name: string): void;
  clearFilteringDb?(): void;
  pairOf?(row: string | undefined, fields: readonly ParameterField[]): PairRow | undefined;
  pairList?(pair: PairRow): readonly string[];
  pairValue?(pair: PairRow): string;
  setPair?(pair: PairRow, value: string): void;
}

const SEARCH_EXTRA_HELP = 'Other options of the losat command line, written as there: -qcov_hsp_perc 50 -ungapped';

export interface SearchFormModelOptions {
  readonly counts?: CountsLoader | undefined;
  readonly onMakeCounts?: (() => void) | undefined;
}

function descriptionFields(state: { readonly descriptionError?: string; readonly descriptionUnavailable?: boolean }) {
  return {
    ...(state.descriptionError === undefined ? {} : { descriptionError: state.descriptionError }),
    ...(state.descriptionUnavailable === undefined ? {} : { descriptionUnavailable: state.descriptionUnavailable }),
  };
}

function draftActions(draft: { setField(flag: string, value: FieldValue): void; setExtra(text: string): void }) {
  return {
    setField: (flag: string, value: FieldValue) => draft.setField(flag, value),
    setExtra: (text: string) => draft.setExtra(text),
  };
}

/** The files that the search's Additional options name: of `-conffile` as the engine's start read it, and of `-import_search_strategy` for a program that has it. */
function namedFiles(draft: SearchDraft, state: DraftState): readonly NamedFileField[] {
  const conffile = registryName(state.start);
  const strategy = state.description?.parameters.some((option) => option.flag === STRATEGY_FLAG) === true ? strategyNameOf(state.extra[state.program]) : undefined;
  return [
    ...(conffile === undefined
      ? []
      : [
          {
            key: 'conffile' as const,
            flag: CONFFILE_FLAG,
            name: conffile,
            file: state.conffiles[state.program],
            help: "The settings file that the losat command line reads with -conffile, in place of the program's .ini file: the search reads the file chosen here under the name in Additional options.",
            setFile: (file: File | undefined) => draft.setConffile(file),
          },
        ]),
    ...(strategy === undefined
      ? []
      : [
          {
            key: 'strategy' as const,
            flag: STRATEGY_FLAG,
            name: strategy,
            file: state.strategies[state.program],
            help: 'A search strategy, as a search with -export_search_strategy writes it: the search reads the file chosen here under the name in Additional options.',
            note: "The search takes its program and its options from this file, and the Query and the Subject from the form. The results name the program, and their warnings name the options of the form that were not used. The query and the subject that are in the file are not used here: to search with them, use the command line.",
            setFile: (file: File | undefined) => draft.setStrategy(file),
          },
        ]),
  ];
}

/** Adapts `SearchDraft` + `DraftState` into a `FormModel` for ParameterField / ParameterForm / ParameterPair. */
export function searchFormModel(draft: SearchDraft, state: DraftState, extras: SearchFormModelOptions = {}): FormModel {
  const program = programById(state.program);
  const options = state.description?.parameters;
  const values = state.values[state.program];
  const files = state.files[state.program];
  const sections =
    state.descriptionUnavailable === true
      ? []
      : sectionsAt(program, options, 'algorithm').filter((section) => sectionShown(section, values, options));
  const currentRefusal = refusal(state);
  const taxidBlockers = windowMaskerTaxidBlockers(state);

  return {
    key: state.program,
    values,
    options,
    files,
    knownDefault: (flag) => knownDefault(program, flag, values, options),
    fieldList: (field) => fieldList(field, values, options),
    refusal: currentRefusal,
    refusalId: REFUSAL_ID,
    idPrefix: 'param',
    ...descriptionFields(state),
    ...draftActions(draft),
    setFile: (flag, file) => draft.setFile(flag, file),
    sections,
    extra: state.extra[state.program],
    extraHelp: SEARCH_EXTRA_HELP,
    namedFiles: namedFiles(draft, state),
    ...(state.description?.queryGencodes === undefined ? {} : { queryGencodes: state.description.queryGencodes }),
    ...(state.description?.subjectGencodes === undefined ? {} : { subjectGencodes: state.description.subjectGencodes }),
    taxidFieldOf: (flag) =>
      options?.some((option) => option.flag === flag) === false
        ? undefined
        : program.sections.flatMap((section) => section.fields).find((field) => field.flag === flag),
    setRepeats: (mode) => draft.setRepeats(mode),
    setTaxid: (text) => draft.setTaxid(text),
    ...(extras.counts === undefined ? {} : { counts: extras.counts }),
    ...(extras.onMakeCounts === undefined ? {} : { onMakeCounts: extras.onMakeCounts }),
    windowMaskerTaxidBlockers: taxidBlockers,
    ...(clearingNoTaxidExpansionHelps(taxidBlockers)
      ? { clearNoTaxidExpansion: () => draft.setDatabaseFilter(NO_TAXID_EXPANSION_FLAG, false) }
      : {}),
    filteringDb: state.filteringDb,
    setFilteringDbEnabled: (enabled) => draft.setFilteringDbEnabled(enabled),
    setFilteringDbFiles: (picked) => void draft.setFilteringDbFiles(picked),
    selectFilteringDb: (name) => draft.selectFilteringDb(name),
    clearFilteringDb: () => draft.clearFilteringDb(),
    pairOf: (row, fields) => {
      const pair = pairRows(program).find((entry) => entry.row === row);
      return pair !== undefined && fields.length === 2 && fields.every((field) => pair.flags.includes(field.flag)) ? pair : undefined;
    },
    pairList: (pair) => pairList(program, pair, values, options),
    pairValue: (pair) => pairValue(program, pair, values, options),
    setPair: (pair, value) => draft.setFields(pairEntries(program, pair, value, values, options)),
  };
}

/** DOM id of the WindowMasker argv refusal element, pointed to by refused fields via `aria-describedby`. */
export const WM_REFUSAL_ID = 'wm-argv-validation-message';

const WM_EXTRA_HELP =
  'Other options of the losat windowmasker command line, written as there: -logfile run.log -conffile app.ini -h -version-full';

/** DOM id of the Format Archive argv refusal element, pointed to by refused fields via `aria-describedby`. */
export const BF_REFUSAL_ID = 'bf-argv-validation-message';

const BF_EXTRA_HELP =
  'Other options of the losat blast_formatter command line, written as there: -logfile run.log -conffile app.ini -h -version';

/** DOM id of the Masking argv refusal element, pointed to by refused fields via `aria-describedby`. */
export const MS_REFUSAL_ID = 'ms-argv-validation-message';

/** What a tool tab's form model takes from its draft besides the state that every tool draft holds. */
interface ToolFormParts {
  readonly key: string;
  readonly idPrefix: string;
  readonly refusalId: string;
  readonly extraHelp: string;
  readonly values: FormValues;
  readonly extra: string;
  /** Every option of the form (its blocks' too), for the defaults and the help. */
  readonly all: readonly ToolParameterDescription[];
  /** The options of the form's options section. */
  readonly shown: readonly ToolParameterDescription[];
  /** The form's options in sections of their own (makeblastdb's groups), in place of one "Options" section of `shown`. */
  readonly sections?: readonly { readonly title: string; readonly parameters: readonly ToolParameterDescription[] }[];
  readonly setFile: (flag: string, file: File | undefined) => void;
}

/** A tool draft as a `FormModel` driven by `-xmlhelp` (WindowMasker, Masking, Format Archive, makeblastdb). */
function toolFormModel(
  draft: { setField(flag: string, value: FieldValue): void; setExtra(text: string): void },
  state: ToolFormState,
  parts: ToolFormParts,
): FormModel {
  const options: readonly ParameterDescription[] | undefined =
    state.description === undefined ? undefined : parts.all.map(toToolEngineOption);
  const grouped = parts.sections ?? [{ title: 'Options', parameters: parts.shown }];
  const sections: readonly ParameterSection[] =
    state.descriptionUnavailable === true
      ? []
      : grouped
          .map((section): ParameterSection => ({ title: section.title, placement: 'algorithm', fields: section.parameters.map(toToolParameterField) }))
          .filter((section) => section.fields.length > 0);
  const files: Record<string, File> = {};
  for (const entry of state.runFiles) {
    if (entry.flag !== undefined) files[entry.flag] = entry.file;
  }
  return {
    key: parts.key,
    values: parts.values,
    options,
    files,
    knownDefault: (flag) => {
      const def = options?.find((option) => option.flag === flag)?.defaultValue;
      return def === undefined ? undefined : { defaultValue: def };
    },
    fieldList: () => [],
    refusal: state.validation.state === 'invalid' ? refusedToolFields(state.validation.message, parts.extra) : undefined,
    refusalId: parts.refusalId,
    idPrefix: parts.idPrefix,
    ...descriptionFields(state),
    ...draftActions(draft),
    setFile: parts.setFile,
    sections,
    extra: parts.extra,
    extraHelp: parts.extraHelp,
  };
}

/** Adapts `ToolDraft` + `ToolDraftState` into a `FormModel` driven by `-xmlhelp`. */
export function windowMaskerFormModel(draft: ToolDraft, state: ToolDraftState): FormModel {
  const stage = state.stage;
  return toolFormModel(draft, state, {
    key: `wm-${stage}`,
    idPrefix: 'wm-param',
    refusalId: WM_REFUSAL_ID,
    extraHelp: WM_EXTRA_HELP,
    values: state.values[stage],
    extra: state.extra[stage],
    all: allStageParameters(state.description, stage),
    shown: stageOptionParameters(state.description, stage),
    setFile: (flag, file) => draft.setOptionFile(flag, file),
  });
}

/** Adapts `BlastFormatterDraft` + `BlastFormatterDraftState` into a `FormModel` driven by `-xmlhelp`. */
export function blastFormatterFormModel(draft: BlastFormatterDraft, state: BlastFormatterDraftState): FormModel {
  return toolFormModel(draft, state, {
    key: 'bf-format',
    idPrefix: 'bf-param',
    refusalId: BF_REFUSAL_ID,
    extraHelp: BF_EXTRA_HELP,
    values: state.values,
    extra: state.extra,
    all: allBlastFormatterParameters(state.description),
    shown: blastFormatterOptionParameters(state.description),
    setFile: () => undefined,
  });
}

/** Adapts `MaskingDraft` + `MaskingDraftState` into a `FormModel` driven by the `-xmlhelp` of the tool shown. */
export function maskingFormModel(draft: MaskingDraft, state: MaskingDraftState): FormModel {
  const { tool, description } = state;
  // The tool's own version word (convert2blastmask has -version, dustmasker and segmasker -version-full).
  const version = description?.parameters.find((param) => WINDOWMASKER_VERSION_FLAGS.has(param.flag))?.flag ?? '-version';
  return toolFormModel(draft, state, {
    key: `ms-${tool}`,
    idPrefix: 'ms-param',
    refusalId: MS_REFUSAL_ID,
    extraHelp: `Other options of the losat ${tool} command line, written as there: -logfile run.log -conffile app.ini -h ${version}`,
    values: state.values[tool],
    extra: state.extra[tool],
    all: allMaskingParameters(description, tool),
    shown: maskingOptionParameters(description, tool),
    setFile: () => undefined,
  });
}

/** DOM id of the makeblastdb argv refusal element, pointed to by refused fields via `aria-describedby`. */
export const MK_REFUSAL_ID = 'mk-argv-validation-message';

const MK_EXTRA_HELP =
  'Other options of the losat makeblastdb command line, written as there: -randomize -logfile run.log -conffile app.ini -help-full -version';

/** Adapts `MakeblastdbDraft` + `MakeblastdbDraftState` into a `FormModel` driven by `-xmlhelp`, its options in the groups of `-help`. */
export function makeblastdbFormModel(draft: MakeblastdbDraft, state: MakeblastdbDraftState): FormModel {
  const sections = makeblastdbOptionSections(state.description);
  return toolFormModel(draft, state, {
    key: 'mk-build',
    idPrefix: 'mk-param',
    refusalId: MK_REFUSAL_ID,
    extraHelp: MK_EXTRA_HELP,
    values: state.values,
    extra: state.extra,
    all: makeblastdbParameters(state.description),
    shown: sections.flatMap((section) => section.parameters),
    sections,
    setFile: (flag, file) => draft.setOptionFile(flag, file),
  });
}
