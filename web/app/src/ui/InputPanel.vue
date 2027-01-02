<script setup lang="ts">
// A role's block ("Enter Query Sequence", "Enter Subject Sequence"), in the order of NCBI's
// two-sequence page: the paste box (FASTA, or accessions to fetch) with its subrange beside it, "Or, upload file", the
// role's genetic code (BLASTX, TBLASTN, TBLASTX), the Job Title (query), then LOSAT's own parts: the
// inputs with their records, and Combined / Separate. A file dropped anywhere on the block is
// opened.
import { computed, nextTick, ref, watch } from 'vue';
import type { InputRole } from 'losat/domain';
import { readingProgram, subjectForDatabase, type DraftState, type SearchDraft } from '../application/draft';
import { groupSite, raceChoice } from '../application/source-race';
import type { SubjectDatabase } from '../application/subject-database';
import {
  accessionLines,
  FETCH_SOURCES,
  fetchGroups,
  RACE_RECORDS,
  servingSources,
  sourceLabel,
  sourceList,
  type FetchChoice,
  type FetchGroup,
  type FetchSourceId,
} from '../domain/accession';
import { sectionsAt, writtenValue } from '../domain/parameters';
import {
  ALL_DB_FILTER_FLAGS,
  DB_BOOL_FILTER_FIELDS,
  DB_HARD_MASK_FLAG,
  DB_ID_LIST_FILE_FIELDS,
  DB_SOFT_MASK_FLAG,
  DB_TAXONOMY_FILE_FIELDS,
  DB_TAXONOMY_TEXT_FIELDS,
  NO_TAXID_EXPANSION_FLAG,
  dbMaskMissingMessage,
  dbMaskPlaceholder,
  dbMaskState,
  isDatabaseFilterSet,
  isWindowMaskerTaxidActive,
  noTaxidExpansionConflicts,
  windowMaskerTaxidBlockers,
  type DatabaseFilterField,
  type DbMaskMode,
} from '../domain/blast-db';
import { programById, querySourcesOf, residueUnit, sequenceKind } from '../domain/programs';
import DatabasePicker from './DatabasePicker.vue';
import { formatBytes, optionHelp } from './format';
import HelpTip from './HelpTip.vue';
import { searchFormModel } from './form-model';
import LosatLoader from './LosatLoader.vue';
import MakeDatabase from './MakeDatabase.vue';
import ParameterField from './ParameterField.vue';
import { REFUSAL_ID, refusedMark } from './refusal';
import RegionPicker from './RegionPicker.vue';
import SourceCard from './SourceCard.vue';
import { strategyInputText } from './strategy-input';
import { holdFocus, rowControl, useKeepFocus } from './useKeepFocus';

const props = defineProps<{ draft: SearchDraft; state: DraftState; role: InputRole; subjectDatabase: SubjectDatabase }>();
const formModel = computed(() => searchFormModel(props.draft, props.state));
const title = computed(() => (props.role === 'query' ? 'Query' : 'Subject'));
const roleState = computed(() => props.state[props.role]);
const program = computed(() => programById(props.state.program));
/** The kind of the sequences, as the program that reads them does. */
const kind = computed(() => sequenceKind(programById(readingProgram(props.state)), props.role));
const dragging = ref(false);
const fileInput = ref<HTMLInputElement | null>(null);
const openButton = ref<HTMLButtonElement | null>(null);
const sourceItems = ref<HTMLElement | null>(null);
const pasteBox = ref<HTMLTextAreaElement | null>(null);
const fetchRow = ref<HTMLElement | null>(null);
const fetchButton = ref<HTMLButtonElement | null>(null);
const fetchGroupList = ref<HTMLElement | null>(null);
const queryFilePick = ref<HTMLElement | null>(null);
const dbFilters = ref<HTMLElement | null>(null);

/**
 * Removes an input; the focus goes to the input that takes its place in the list, or to "Open FASTA
 * files…" when it was the last one, and not to the page's body (WA2-AX-04).
 */
async function removeSource(key: string): Promise<void> {
  const at = roleState.value.sources.findIndex((source) => source.key === key);
  props.draft.removeSource(props.role, key);
  await nextTick();
  (rowControl(sourceItems.value, at, '.source-remove') ?? openButton.value)?.focus();
}

/**
 * The controls that leave, or turn disabled, as they are pressed give the focus on them to the control that takes their
 * place, and not to the page's body (WA2-AX-04); `within` says where it goes, as the update starts:
 * - the query file's Remove (-in_msa, -in_pssm) and a database filter file's Remove: the first button of its row, which
 *   chooses a file again (Choose MSA file…, Choose PSSM file…, Choose file…);
 * - -no_taxid_expansion, unchecked while it cannot be checked again: the note under it that says why (holdFocus);
 * - Fetch and its row, which go as the records fill the box, and a group's Fetch, made disabled as its records come
 *   ("Fetched"): the first group's Fetch that can still be pressed, else the row's Fetch where the row stays (its "from"
 *   select, disabled while the other box fetches), else the box (all came: the groups go). While they fetch they are
 *   aria-disabled and keep the focus (onFetch, onGroupFetch).
 */
useKeepFocus(
  (focus): (() => void) | undefined => {
    const filePick =
      queryFilePick.value?.contains(focus) === true
        ? queryFilePick.value
        : dbFilters.value?.contains(focus) === true
          ? focus.closest<HTMLElement>('.file-pick')
          : null;
    if (filePick !== null) return () => filePick.querySelector<HTMLElement>('button')?.focus();
    if (focus.id === dbFilterId(NO_TAXID_EXPANSION_FLAG) && dbFilters.value?.contains(focus) === true) {
      const row = focus.closest('.param-control');
      return () => {
        const note = row?.querySelector<HTMLElement>('.db-conflict-note');
        if (note) holdFocus(note);
      };
    }
    if (fetchRow.value?.contains(focus) === true || fetchGroupList.value?.contains(focus) === true)
      return () => (fetchGroupList.value?.querySelector<HTMLElement>('button:not(:disabled)') ?? fetchButton.value ?? pasteBox.value)?.focus();
    return undefined;
  },
  (place) => place(),
);

/**
 * Puts each accession of the box on its own line (WA2-OP-04): the pasted input's card goes, and the
 * focus goes to the Fetch that now takes them, not to the page's body.
 */
async function splitAccessions(): Promise<void> {
  props.draft.splitAccessions(props.role);
  await nextTick();
  (fetchButton.value ?? fetchGroupList.value?.querySelector<HTMLButtonElement>('button'))?.focus();
}

/** The box's accessions, when it holds accessions only: "Fetch" brings their FASTA into it. */
const accessions = computed(() => accessionLines(roleState.value.paste));
const fetchState = computed(() => roleState.value.fetch);
const busy = (role: InputRole) => {
  const state = props.state[role].fetch?.state;
  return state === 'fetching' || state === 'racing';
};
const fetchBusy = computed(() => busy(props.role));
/** The choice is shared by both boxes: it stays while either fetches, so that each line names where its fetch goes. */
const choiceLocked = computed(() => busy('query') || busy('subject'));
/** The sources that serve the box's accessions, and where "Fastest" sends them (once the race says). */
const serving = computed(() => (accessions.value === undefined ? [] : servingSources(kind.value, accessions.value)));
const fastest = computed(() =>
  serving.value.length === 1 ? serving.value[0] : raceChoice(props.state.race[kind.value], serving.value),
);
/** A box that no one site serves: its groups, each with a Fetch of its own that names its site (line WF-5). */
const groups = computed(() =>
  accessions.value === undefined || serving.value.length > 0 ? [] : fetchGroups(kind.value, accessions.value),
);
/** The sites picked in the groups' selects, by the group's sites, for this text of the box. */
const picked = ref<Record<string, FetchSourceId>>({});
watch(
  () => roleState.value.paste,
  () => (picked.value = {}),
);
const groupKey = (group: FetchGroup) => group.sources.join(',');
const groupCame = (group: FetchGroup) => group.lines.every((line) => roleState.value.fetched?.[line] !== undefined);
/** A group's site: where it came from, else the one picked, else where it starts (groupSite). */
function groupSource(group: FetchGroup): FetchSourceId {
  const came = roleState.value.fetched?.[group.lines[0]!]?.source;
  if (came !== undefined) return came;
  const pick = picked.value[groupKey(group)];
  return pick !== undefined && group.sources.includes(pick)
    ? pick
    : groupSite(group.sources, props.state.fetchSource, props.state.race[kind.value]);
}
/** "C_AA004835.1", "P12345 and 1 more": each group names its first accession, which no other group has. */
const groupName = (group: FetchGroup) =>
  group.accessions.length === 1 ? group.accessions[0]! : `${group.accessions[0]!} and ${group.accessions.length - 1} more`;
function pick(group: FetchGroup, source: FetchSourceId): void {
  picked.value = { ...picked.value, [groupKey(group)]: source };
}
function onGroupSource(group: FetchGroup, event: Event): void {
  pick(group, (event.target as HTMLSelectElement).value as FetchSourceId);
  props.draft.clearFetchFailure(props.role);
}
/**
 * Fetch and a group's Fetch are aria-disabled, not disabled, while the box's accessions are fetched: the focus stays on
 * the one pressed (a button made disabled loses it to the page's body), and a press then does nothing (WA2-AX-04).
 */
function onFetch(): void {
  if (!fetchBusy.value) props.draft.fetchAccessions(props.role);
}
function onGroupFetch(group: FetchGroup, index: number): void {
  if (fetchBusy.value) return;
  // The site pressed stays on the row while the group is fetched, whatever the race says meanwhile.
  const source = groupSource(group);
  pick(group, source);
  props.draft.fetchGroup(props.role, index, source);
}
/** The in-place sentence: where Fetch sends the accessions. */
const fetchNote = computed(() => {
  const noun = accessions.value?.length === 1 ? 'accession' : 'accessions';
  const choice = props.state.fetchSource;
  if (serving.value.length === 0) return 'No one site has all of these accessions';
  if (choice !== 'fastest') return `Sends the ${noun} to ${sourceLabel(choice)}`;
  if (fastest.value !== undefined) return `Sends the ${noun} to ${sourceLabel(fastest.value)}`;
  return `Sends the ${noun} to the fastest of ${sourceList(serving.value, 'and')}`;
});
const fetchHelp = computed(() => {
  const records = RACE_RECORDS[kind.value];
  const record = records.ebi === records.ncbi ? records.ncbi : `${records.ncbi}, at UniProt ${records.ebi}`;
  return (
    'Fetch sends only the accessions, to the site chosen here, and writes the FASTA it gets into the box. Sequences, ' +
    'files and results stay in this browser. EBI answers from ENA for nucleotides and from UniProt for proteins, CNCB ' +
    `from GenBase. Fastest: the first fetch asks each site for one public record (${record}) and sends the ` +
    'accessions to the first that answers; this tab keeps that order.'
  );
});

/** The inputs that have a card: not a box of spaces, where the search strategy file's input is searched. */
const shownSources = computed(() => {
  void props.state;
  return props.draft.ownSources(props.role);
});
const readySources = computed(() => roleState.value.sources.filter((source) => source.status === 'ready'));
/** The Subject FASTA that `Make database` is offered for: on its card for one input, under the cards for several (Combined). */
const databaseOffer = computed(() => (props.role === 'subject' ? subjectForDatabase(props.state) : undefined));
const regionRecord = computed(() => {
  void props.state;
  return props.draft.regionRecord(props.role);
});
const regionReading = computed(() => {
  void props.state;
  return props.draft.readRecord(props.role) === undefined;
});
const region = computed(() => {
  void props.state;
  return props.draft.region(props.role);
});

/** What the search takes from its search strategy file for the role, or searches in its place (`state` for its changes). */
const strategyInput = computed(() => (props.state.supply === undefined ? undefined : strategyInputText(props.draft, props.role)));
/** Whether this panel is showing the local BLAST database picker (`-db`) instead of FASTA inputs. */
const isDatabase = computed(() => props.role === 'subject' && props.state.subjectSource === 'database');
/** Query input sources supported by the current program (`fasta`, plus `msa`/`pssm` for psiblast, `pssm` for tblastn). */
const querySources = computed(() => (props.role === 'query' ? querySourcesOf(props.state.program) : []));
/** Whether this panel is showing a PSSM (`-in_pssm`) or MSA (`-in_msa`) file picker instead of FASTA inputs. */
const isQueryFile = computed(() => props.role === 'query' && props.state.querySource !== 'fasta');
const queryFileFlag = computed<'-in_pssm' | '-in_msa'>(() => (props.state.querySource === 'msa' ? '-in_msa' : '-in_pssm'));
const queryFileInput = ref<HTMLInputElement | null>(null);

function onQueryFile(event: Event): void {
  const input = event.target as HTMLInputElement;
  const file = input.files?.[0];
  if (file !== undefined) props.draft.setQueryFile(file);
  input.value = '';
}

const legendTitle = computed(() => {
  if (isDatabase.value) return 'Choose Subject Database';
  if (isQueryFile.value) return props.state.querySource === 'msa' ? 'Choose Query MSA' : 'Choose Query PSSM';
  return `Enter ${title.value} Sequence`;
});

/** Database filter options accepted by the current program's engine `describe`. */
const describedFlags = computed(() => {
  const params = props.state.description?.parameters;
  return params === undefined ? undefined : new Set(params.map((p) => p.flag));
});
function isDescribedFlag(flag: string): boolean {
  return describedFlags.value === undefined || describedFlags.value.has(flag);
}
const hasDbMasking = computed(() => isDescribedFlag(DB_SOFT_MASK_FLAG) || isDescribedFlag(DB_HARD_MASK_FLAG));
const dbMask = computed(() => dbMaskState(props.state.database.filterValues));
const dbMaskAlgorithmLabel = computed(() =>
  dbMask.value.mode === 'soft' ? 'Database soft mask algorithm ID or name' : 'Database hard mask algorithm ID or name',
);
const dbMaskCombinedHelp = computed(() => {
  const parts: string[] = [];
  if (isDescribedFlag(DB_SOFT_MASK_FLAG)) {
    const soft = dbOptionHelp(DB_SOFT_MASK_FLAG);
    if (soft) parts.push(`Soft mask (-db_soft_mask): ${soft}`);
  }
  if (isDescribedFlag(DB_HARD_MASK_FLAG)) {
    const hard = dbOptionHelp(DB_HARD_MASK_FLAG);
    if (hard) parts.push(`Hard mask (-db_hard_mask): ${hard}`);
  }
  return parts.join(' ');
});

const dbFilterGroups = computed(() => {
  const allowed = (fields: readonly DatabaseFilterField[]) => fields.filter((f) => isDescribedFlag(f.flag));
  const taxonomy = [
    ...allowed(DB_TAXONOMY_TEXT_FIELDS),
    ...allowed(DB_TAXONOMY_FILE_FIELDS),
    ...allowed(DB_BOOL_FILTER_FIELDS),
  ];
  const idLists = allowed(DB_ID_LIST_FILE_FIELDS);
  const hasIpg = idLists.some((f) => f.flag === '-ipglist' || f.flag === '-negative_ipglist');
  return [
    ...(taxonomy.length > 0 ? [{ id: 'taxonomy', title: 'Taxonomy filtering', fields: taxonomy }] : []),
    ...(idLists.length > 0
      ? [{ id: 'lists', title: hasIpg ? 'Sequence, GI and IPG lists' : 'Sequence and GI lists', fields: idLists }]
      : []),
  ];
});

const noTaxidConflicts = computed(() =>
  noTaxidExpansionConflicts({
    program: props.state.program,
    values: props.state.values[props.state.program],
    filterFiles: props.state.database.filterFiles,
  }),
);
const noTaxidChecked = computed(() => props.state.database.filterValues[NO_TAXID_EXPANSION_FLAG] === true);
const noTaxidConflictActive = computed(() => noTaxidChecked.value && noTaxidConflicts.value.length > 0);
/** The taxonomy lists set beside BLASTN's `-window_masker_taxid`, with which NCBI refuses each of them. */
const taxidListConflicts = computed(() =>
  isWindowMaskerTaxidActive(props.state.program, props.state.values[props.state.program])
    ? windowMaskerTaxidBlockers(props.state).filter((flag) => flag !== NO_TAXID_EXPANSION_FLAG)
    : [],
);

function dbFilterId(flag: string): string {
  return `db-filter-${flag.slice(1)}`;
}
/** The name of the option's file that "Edit Search" asks for. */
function askedFilterFile(flag: string): string | undefined {
  return props.state.database.filterFilesAsked?.[flag];
}
/** The message of a filter that cannot stay as it is: the engine's refusal of the argv, or the note under the filter. */
function dbRefusalId(flag: string): string | undefined {
  if (formModel.value.refusal?.flags.has(flag) === true) return REFUSAL_ID;
  return taxidListConflicts.value.includes(flag) ? `${dbFilterId(flag)}-conflict` : undefined;
}
function dbRefusedMark(flag: string) {
  const refusalId = dbRefusalId(flag);
  return refusedMark(refusalId !== undefined, refusalId);
}
function dbFileButtonAria(flag: string): { readonly 'aria-invalid'?: 'true'; readonly 'aria-describedby': string } {
  const labelId = `${dbFilterId(flag)}-label`;
  const refusalId = dbRefusalId(flag);
  return refusalId !== undefined
    ? { 'aria-invalid': 'true', 'aria-describedby': `${labelId} ${refusalId}` }
    : { 'aria-describedby': labelId };
}
const activeDbFilterCount = computed(
  () =>
    (hasDbMasking.value && dbMask.value.mode !== 'none' ? 1 : 0) +
    dbFilterGroups.value.flatMap((group) => group.fields).filter((field) => isDatabaseFilterSet(field, props.state.database)).length,
);

const dbFiltersOpen = ref(false);
const hasDbFilterRefusal = computed(
  () =>
    isDatabase.value &&
    (noTaxidConflictActive.value ||
      taxidListConflicts.value.length > 0 ||
      [...(formModel.value.refusal?.flags ?? [])].some((flag) => ALL_DB_FILTER_FLAGS.has(flag))),
);
watch(
  hasDbFilterRefusal,
  (refused) => {
    if (refused) dbFiltersOpen.value = true;
  },
  { immediate: true },
);
// A file to choose again is in the section.
watch(
  () => isDatabase.value && Object.keys(props.state.database.filterFilesAsked ?? {}).length > 0,
  (asked) => {
    if (asked) dbFiltersOpen.value = true;
  },
  { immediate: true },
);
watch(
  () => props.state.message,
  (message) => {
    if (
      isDatabase.value &&
      (message?.text === dbMaskMissingMessage('soft') || message?.text === dbMaskMissingMessage('hard'))
    ) {
      dbFiltersOpen.value = true;
    }
  },
);
function onDbFiltersToggle(event: Event): void {
  dbFiltersOpen.value = (event.target as HTMLDetailsElement).open;
}
function onDbMaskMode(event: Event): void {
  const mode = (event.target as HTMLSelectElement).value as DbMaskMode;
  props.draft.setDatabaseMask(mode);
}
function onDbMaskAlgorithm(event: Event): void {
  props.draft.setDatabaseMaskAlgorithm((event.target as HTMLInputElement).value);
}

const dbFilterFileInputs = ref<Record<string, HTMLInputElement | null>>({});

function setDbFilterInputRef(flag: string, el: unknown): void {
  dbFilterFileInputs.value[flag] = el instanceof HTMLInputElement ? el : null;
}

function onDbFilterFile(flag: string, event: Event): void {
  const input = event.target as HTMLInputElement;
  const file = input.files?.[0];
  if (file !== undefined) props.draft.setDatabaseFilterFile(flag, file);
  input.value = '';
}

function dbOptionHelp(flag: string): string {
  const option = props.state.description?.parameters.find((p) => p.flag === flag);
  return optionHelp(option?.help);
}

/** The role's genetic code (the query's of BLASTX and TBLASTX, the subjects' of TBLASTN and TBLASTX). */
const codeFields = computed(() =>
  sectionsAt(program.value, props.state.description?.parameters, props.role).flatMap((section) => section.fields),
);
/** A subject genetic code other than the default: LOSAT's approved exception applies only to local `-subject`, not `-db`. */
const subjectCodeNote = computed(() => {
  if (isDatabase.value) return false;
  const field = codeFields.value.find((f) => f.flag === '-db_gencode');
  if (props.role !== 'subject' || field === undefined) return false;
  const option = props.state.description?.parameters.find((o) => o.flag === field.flag);
  return writtenValue(field, props.state.values[props.state.program][field.flag], option) !== undefined;
});

function onPaste(event: Event): void {
  props.draft.setPaste(props.role, (event.target as HTMLTextAreaElement).value);
}

function onFetchSource(event: Event): void {
  props.draft.setFetchSource((event.target as HTMLSelectElement).value as FetchChoice);
}

function onFiles(event: Event): void {
  const input = event.target as HTMLInputElement;
  props.draft.addFiles(props.role, [...(input.files ?? [])]);
  input.value = '';
}

function onDrop(event: DragEvent): void {
  dragging.value = false;
  if (isDatabase.value) return;
  const files = [...(event.dataTransfer?.files ?? [])];
  if (isQueryFile.value) {
    if (files[0] !== undefined) props.draft.setQueryFile(files[0]);
    return;
  }
  if (files.length > 0) props.draft.addFiles(props.role, files);
}
</script>

<template>
  <fieldset
    class="search-block input-panel"
    :class="{ dragging }"
    :data-testid="`${role}-panel`"
    @dragover.prevent="dragging = true"
    @dragleave.self="dragging = false"
    @drop.prevent.stop="onDrop"
  >
    <legend>{{ legendTitle }}</legend>

    <div v-if="role === 'query' && querySources.length > 1" class="subject-source" role="radiogroup" aria-label="Query source" data-testid="query-source">
      <label class="subject-source-option">
        <input
          type="radio"
          name="query-source"
          value="fasta"
          :checked="state.querySource === 'fasta'"
          data-testid="query-source-fasta"
          @change="draft.setQuerySource('fasta')"
        />
        FASTA sequences
      </label>
      <label v-if="querySources.includes('msa')" class="subject-source-option">
        <input
          type="radio"
          name="query-source"
          value="msa"
          :checked="state.querySource === 'msa'"
          data-testid="query-source-msa"
          @change="draft.setQuerySource('msa')"
        />
        MSA <span class="flag">-in_msa</span>
      </label>
      <label v-if="querySources.includes('pssm')" class="subject-source-option">
        <input
          type="radio"
          name="query-source"
          value="pssm"
          :checked="state.querySource === 'pssm'"
          data-testid="query-source-pssm"
          @change="draft.setQuerySource('pssm')"
        />
        PSSM <span class="flag">-in_pssm</span>
      </label>
    </div>

    <div v-if="role === 'subject'" class="subject-source" role="radiogroup" aria-label="Subject source" data-testid="subject-source">
      <label class="subject-source-option">
        <input
          type="radio"
          name="subject-source"
          value="fasta"
          :checked="!isDatabase"
          data-testid="subject-source-fasta"
          @change="draft.setSubjectSource('fasta')"
        />
        FASTA sequences
      </label>
      <label class="subject-source-option">
        <input
          type="radio"
          name="subject-source"
          value="database"
          :checked="isDatabase"
          data-testid="subject-source-database"
          @change="draft.setSubjectSource('database')"
        />
        Database <span class="flag">-db</span>
      </label>
    </div>

    <p v-if="strategyInput !== undefined" class="note" role="status" :data-testid="`${role}-strategy`">{{ strategyInput }}</p>

    <template v-if="isQueryFile">
      <div class="subject-db-block" data-testid="query-file-block">
        <div class="entry-label">
          <span>{{ state.querySource === 'msa' ? 'Multiple sequence alignment' : 'PSSM checkpoint (ASN.1)' }}</span>
          <span class="kind">{{ queryFileFlag }}</span>
          <HelpTip
            v-if="dbOptionHelp(queryFileFlag)"
            :id="`query-file-${state.querySource}`"
            :label="`About ${queryFileFlag}`"
            :text="dbOptionHelp(queryFileFlag)"
          />
        </div>
        <div class="db-picker" data-testid="query-file-picker">
          <div ref="queryFilePick" class="db-picker-actions">
            <button type="button" data-testid="query-file-choose" @click="queryFileInput?.click()">
              {{ state.queryFile.file ? 'Change file…' : state.querySource === 'msa' ? 'Choose MSA file…' : 'Choose PSSM file…' }}
            </button>
            <input
              ref="queryFileInput"
              class="visually-hidden"
              type="file"
              tabindex="-1"
              aria-hidden="true"
              :aria-label="state.querySource === 'msa' ? 'Choose MSA file' : 'Choose PSSM file'"
              data-testid="query-file-input"
              @change="onQueryFile"
            />
            <span v-if="!state.queryFile.file" class="hint">or drop a file here</span>
            <template v-else>
              <span class="file-name" data-testid="query-file-name">
                {{ state.queryFile.file.name }} ({{ formatBytes(state.queryFile.file.size) }})
              </span>
              <button type="button" class="link" data-testid="query-file-remove" @click="draft.setQueryFile(undefined)">Remove</button>
            </template>
          </div>
        </div>
      </div>

      <template v-if="state.querySource === 'msa'">
        <div class="param-row" :class="{ changed: state.queryFile.msaMasterIdx.trim() !== '' && !state.queryFile.ignoreMsaMaster }">
          <label class="param-label" for="query-msa-master-idx">
            MSA master sequence index <span class="flag">-msa_master_idx</span>
          </label>
          <div class="param-control">
            <span class="control-tip">
              <input
                id="query-msa-master-idx"
                type="text"
                inputmode="numeric"
                autocomplete="off"
                spellcheck="false"
                placeholder="1"
                :disabled="state.queryFile.ignoreMsaMaster"
                :value="state.queryFile.msaMasterIdx"
                data-testid="query-msa-master-idx"
                @input="draft.setMsaMasterIdx(($event.target as HTMLInputElement).value)"
              />
              <HelpTip
                v-if="dbOptionHelp('-msa_master_idx')"
                id="query-msa-master-idx"
                label="About -msa_master_idx"
                :text="dbOptionHelp('-msa_master_idx')"
              />
            </span>
          </div>
        </div>
        <div class="param-row" :class="{ changed: state.queryFile.ignoreMsaMaster }">
          <label class="param-label" for="query-ignore-msa-master">
            Ignore MSA master sequence <span class="flag">-ignore_msa_master</span>
          </label>
          <div class="param-control">
            <span class="control-tip">
              <input
                id="query-ignore-msa-master"
                type="checkbox"
                :checked="state.queryFile.ignoreMsaMaster"
                data-testid="query-ignore-msa-master"
                @change="draft.setIgnoreMsaMaster(($event.target as HTMLInputElement).checked)"
              />
              <HelpTip
                v-if="dbOptionHelp('-ignore_msa_master')"
                id="query-ignore-msa-master"
                label="About -ignore_msa_master"
                :text="dbOptionHelp('-ignore_msa_master')"
              />
            </span>
          </div>
        </div>
      </template>

      <div class="param-row">
        <label class="param-label" for="job-title">Job Title</label>
        <div class="param-control fill">
          <input
            id="job-title"
            type="text"
            autocomplete="off"
            :value="state.title"
            aria-describedby="job-title-help"
            data-testid="job-title"
            @input="draft.setTitle(($event.target as HTMLInputElement).value)"
          />
          <p id="job-title-help" class="help">Enter a descriptive title for your search</p>
        </div>
      </div>
    </template>

    <template v-else-if="isDatabase">
      <div class="subject-db-block" data-testid="subject-db-block">
        <div class="entry-label">
          <span>Local BLAST database</span>
          <span class="kind">{{ program.subject }}</span>
        </div>
        <DatabasePicker
          :pick="state.database"
          flag="-db"
          :molecule-kind="program.subject"
          :context-label="program.label"
          test-id-prefix="subject-db"
          @files="draft.setSubjectDatabaseFiles($event)"
          @select="draft.selectSubjectDatabase($event)"
          @clear="draft.clearSubjectDatabase()"
        />
      </div>

      <ParameterField v-for="field in codeFields" :key="field.flag" :model="formModel" :field="field" />

      <details ref="dbFilters" class="db-filters" :open="dbFiltersOpen" data-testid="subject-db-filters" @toggle="onDbFiltersToggle">
        <summary data-testid="subject-db-filters-toggle">
          Database masking and filters
          <span v-if="activeDbFilterCount > 0" class="muted" data-testid="subject-db-filters-count">({{ activeDbFilterCount }} set)</span>
        </summary>
        <div class="db-filter-rows">
          <div v-if="hasDbMasking" class="db-filter-group" data-testid="db-mask-group">
            <p class="db-filter-group-title">Database masking</p>
            <div class="param-row" :class="{ changed: dbMask.mode !== 'none' }" data-testid="db-mask-row">
              <label for="db-mask-mode" class="param-label">
                <span v-if="dbMask.mode !== 'none'" class="changed-mark" aria-hidden="true">♦</span>
                Database masking
                <span v-if="dbMask.flag" class="flag" data-testid="db-mask-flag">{{ dbMask.flag }}</span>
                <span v-if="dbMask.mode !== 'none'" class="visually-hidden">, set</span>
              </label>
              <div class="param-control db-mask-control">
                <span :class="dbMask.mode === 'none' ? 'control-tip' : undefined">
                  <span class="select-clip">
                    <select id="db-mask-mode" :value="dbMask.mode" data-testid="db-mask-mode" @change="onDbMaskMode">
                      <option value="none">None</option>
                      <option v-if="isDescribedFlag(DB_SOFT_MASK_FLAG)" value="soft">Soft mask (-db_soft_mask)</option>
                      <option v-if="isDescribedFlag(DB_HARD_MASK_FLAG)" value="hard">Hard mask (-db_hard_mask)</option>
                    </select>
                  </span>
                  <HelpTip
                    v-if="dbMask.mode === 'none' && dbMaskCombinedHelp"
                    id="db-mask"
                    label="About database masking"
                    :text="dbMaskCombinedHelp"
                  />
                </span>
                <template v-if="dbMask.mode !== 'none'">
                  <span class="control-tip">
                    <input
                      id="db-mask-algorithm"
                      type="text"
                      autocomplete="off"
                      spellcheck="false"
                      :aria-label="dbMaskAlgorithmLabel"
                      :placeholder="dbMaskPlaceholder(program.subject)"
                      :value="dbMask.value"
                      v-bind="dbRefusedMark(dbMask.flag!)"
                      data-testid="db-mask-algorithm"
                      @input="onDbMaskAlgorithm"
                    />
                    <HelpTip
                      v-if="dbOptionHelp(dbMask.flag!)"
                      :id="dbFilterId(dbMask.flag!)"
                      :label="`About ${dbMask.flag}`"
                      :text="dbOptionHelp(dbMask.flag!)"
                    />
                  </span>
                  <span v-if="dbMask.value.trim() === ''" class="file-missing db-mask-missing" role="status" data-testid="db-mask-missing">
                    {{ dbMaskMissingMessage(dbMask.mode) }}
                  </span>
                </template>
              </div>
            </div>
          </div>

          <div v-for="group in dbFilterGroups" :key="group.id" class="db-filter-group" :data-testid="`db-filter-group-${group.id}`">
            <p class="db-filter-group-title">{{ group.title }}</p>
            <div
              v-for="field in group.fields"
              :key="field.flag"
              class="param-row"
              :class="{ changed: isDatabaseFilterSet(field, state.database) }"
            >
              <component
                :is="field.kind === 'file' ? 'span' : 'label'"
                :id="field.kind === 'file' ? `${dbFilterId(field.flag)}-label` : undefined"
                :for="field.kind === 'file' ? undefined : dbFilterId(field.flag)"
                class="param-label"
              >
                <span v-if="isDatabaseFilterSet(field, state.database)" class="changed-mark" aria-hidden="true">♦</span>
                {{ field.label }} <span class="flag">{{ field.flag }}</span>
                <span v-if="isDatabaseFilterSet(field, state.database)" class="visually-hidden">, set</span>
              </component>
              <div class="param-control">
                <span v-if="field.kind === 'file'" class="file-pick">
                  <template v-if="isDatabaseFilterSet(field, state.database)">
                    <button
                      type="button"
                      v-bind="dbFileButtonAria(field.flag)"
                      :data-testid="`${dbFilterId(field.flag)}-choose`"
                      @click="dbFilterFileInputs[field.flag]?.click()"
                    >
                      {{ state.database.filterFiles[field.flag] ? 'Change file…' : 'Choose file…' }}
                    </button>
                    <span :class="dbOptionHelp(field.flag) ? 'hint-line' : 'text-line'">
                      <span v-if="askedFilterFile(field.flag) !== undefined" :data-testid="`${dbFilterId(field.flag)}-asked`">
                        Choose <span class="file-name">{{ askedFilterFile(field.flag) }}</span> again.
                      </span>
                      <span v-else class="file-name" :data-testid="`${dbFilterId(field.flag)}-name`">
                        {{ state.database.filterFiles[field.flag]!.name }} ({{ formatBytes(state.database.filterFiles[field.flag]!.size) }})
                      </span><wbr />
                      <button
                        type="button"
                        class="link"
                        :data-testid="`${dbFilterId(field.flag)}-remove`"
                        @click="draft.setDatabaseFilterFile(field.flag, undefined)"
                      >
                        Remove
                      </button>
                      <HelpTip
                        v-if="dbOptionHelp(field.flag)"
                        :id="dbFilterId(field.flag)"
                        :label="`About ${field.flag}`"
                        :text="dbOptionHelp(field.flag)"
                      />
                    </span>
                  </template>
                  <span v-else class="control-tip">
                    <button
                      type="button"
                      v-bind="dbFileButtonAria(field.flag)"
                      :data-testid="`${dbFilterId(field.flag)}-choose`"
                      @click="dbFilterFileInputs[field.flag]?.click()"
                    >
                      Choose file…
                    </button>
                    <HelpTip
                      v-if="dbOptionHelp(field.flag)"
                      :id="dbFilterId(field.flag)"
                      :label="`About ${field.flag}`"
                      :text="dbOptionHelp(field.flag)"
                    />
                  </span>
                  <input
                    :ref="(el) => setDbFilterInputRef(field.flag, el)"
                    class="visually-hidden"
                    type="file"
                    tabindex="-1"
                    aria-hidden="true"
                    :aria-label="`Choose ${field.label} file`"
                    :data-testid="`${dbFilterId(field.flag)}-input`"
                    @change="onDbFilterFile(field.flag, $event)"
                  />
                </span>
                <template v-else-if="field.kind === 'flag'">
                  <span class="control-tip">
                    <input
                      :id="dbFilterId(field.flag)"
                      type="checkbox"
                      :checked="state.database.filterValues[field.flag] === true"
                      :disabled="field.flag === NO_TAXID_EXPANSION_FLAG && noTaxidConflicts.length > 0 && !noTaxidChecked"
                      v-bind="dbRefusedMark(field.flag)"
                      :data-testid="dbFilterId(field.flag)"
                      @change="draft.setDatabaseFilter(field.flag, ($event.target as HTMLInputElement).checked)"
                    />
                    <HelpTip
                      v-if="dbOptionHelp(field.flag)"
                      :id="dbFilterId(field.flag)"
                      :label="`About ${field.flag}`"
                      :text="dbOptionHelp(field.flag)"
                    />
                  </span>
                  <p
                    v-if="field.flag === NO_TAXID_EXPANSION_FLAG && noTaxidConflictActive"
                    class="error db-conflict-note"
                    role="alert"
                    data-testid="db-filter-no_taxid_expansion-conflict"
                  >
                    Incompatible with <code>{{ noTaxidConflicts.join(', ') }}</code>.
                  </p>
                  <p
                    v-else-if="field.flag === NO_TAXID_EXPANSION_FLAG && noTaxidConflicts.length > 0"
                    class="muted db-conflict-note"
                    data-testid="db-filter-no_taxid_expansion-disabled-note"
                  >
                    Unavailable while <code>{{ noTaxidConflicts.join(', ') }}</code> is set.
                  </p>
                </template>
                <span v-else class="control-tip">
                  <input
                    :id="dbFilterId(field.flag)"
                    type="text"
                    autocomplete="off"
                    spellcheck="false"
                    :placeholder="field.placeholder ?? ''"
                    :value="typeof state.database.filterValues[field.flag] === 'string' ? state.database.filterValues[field.flag] : ''"
                    v-bind="dbRefusedMark(field.flag)"
                    :data-testid="dbFilterId(field.flag)"
                    @input="draft.setDatabaseFilter(field.flag, ($event.target as HTMLInputElement).value)"
                  />
                  <HelpTip
                    v-if="dbOptionHelp(field.flag)"
                    :id="dbFilterId(field.flag)"
                    :label="`About ${field.flag}`"
                    :text="dbOptionHelp(field.flag)"
                  />
                </span>
                <p
                  v-if="taxidListConflicts.includes(field.flag)"
                  :id="`${dbFilterId(field.flag)}-conflict`"
                  class="error db-conflict-note"
                  role="alert"
                  :data-testid="`${dbFilterId(field.flag)}-conflict`"
                >
                  Incompatible with <code>-window_masker_taxid</code>.
                </p>
              </div>
            </div>
          </div>
        </div>
      </details>
    </template>

    <template v-else>
    <div class="entry">
      <div class="entry-paste">
        <div class="entry-label">
          <label :for="`${role}-input`">Enter accession number(s) or FASTA sequence(s)</label>
          <span class="kind">{{ kind }}</span>
          <button type="button" class="link" :data-testid="`${role}-clear`" @click="draft.setPaste(role, '')">Clear</button>
        </div>
        <textarea
          :id="`${role}-input`"
          ref="pasteBox"
          :value="roleState.paste"
          rows="5"
          spellcheck="false"
          autocomplete="off"
          :data-testid="`${role}-input`"
          @input="onPaste"
        />
        <div v-if="accessions" ref="fetchRow" class="fetch-row" :data-testid="`${role}-fetch-row`">
          <template v-if="groups.length === 0">
            <button
              ref="fetchButton"
              type="button"
              :aria-disabled="fetchBusy || undefined"
              :data-testid="`${role}-fetch`"
              @click="onFetch"
            >
              Fetch
            </button>
            <label>
              from
              <select
                :value="state.fetchSource"
                :disabled="choiceLocked"
                :data-testid="`${role}-fetch-source`"
                @change="onFetchSource"
              >
                <option value="fastest">Fastest{{ fastest === undefined ? '' : ` (${sourceLabel(fastest)})` }}</option>
                <option v-for="source in FETCH_SOURCES" :key="source.id" :value="source.id">{{ source.label }}</option>
              </select>
            </label>
          </template>
          <span class="hint-line">
            <span class="hint" :data-testid="`${role}-fetch-note`">{{ fetchNote }}</span>
            <HelpTip :id="`${role}-fetch`" label="About fetching accessions" :text="fetchHelp" />
          </span>
        </div>
        <ul v-if="groups.length > 0" ref="fetchGroupList" class="fetch-groups" :data-testid="`${role}-fetch-groups`">
          <li v-for="(group, index) in groups" :key="groupKey(group)" :data-testid="`${role}-fetch-group-${index}`">
            <button
              type="button"
              :disabled="groupCame(group)"
              :aria-disabled="fetchBusy || undefined"
              :aria-label="`${groupCame(group) ? 'Fetched' : 'Fetch'} ${groupName(group)} from ${sourceLabel(groupSource(group))}`"
              :title="group.accessions.length > 1 ? group.accessions.join(', ') : undefined"
              :data-testid="`${role}-fetch-group-${index}-button`"
              @click="onGroupFetch(group, index)"
            >
              {{ groupCame(group) ? 'Fetched' : 'Fetch' }} {{ groupName(group) }}
            </button>
            <!-- The button's name already says where it sends. -->
            <span aria-hidden="true">from</span>
            <select
              v-if="group.sources.length > 1"
              :value="groupSource(group)"
              :disabled="fetchBusy || groupCame(group)"
              :aria-label="`Site for ${groupName(group)}`"
              :data-testid="`${role}-fetch-group-${index}-source`"
              @change="onGroupSource(group, $event)"
            >
              <option v-for="source in group.sources" :key="source" :value="source">{{ sourceLabel(source) }}</option>
            </select>
            <span v-else aria-hidden="true">{{ sourceLabel(group.sources[0]!) }}</span>
          </li>
        </ul>
        <p v-if="fetchState?.state === 'racing'" class="muted" role="status" :data-testid="`${role}-fetch-status`">
          <LosatLoader />Finding the fastest site…
        </p>
        <p
          v-else-if="fetchState?.state === 'fetching'"
          class="muted"
          role="status"
          :data-testid="`${role}-fetch-status`"
        >
          <LosatLoader />Fetching {{ fetchState.done + 1 }} of {{ fetchState.total }} from {{ sourceLabel(fetchState.source) }}…
        </p>
        <p v-else-if="fetchState?.state === 'failed'" class="error" role="alert" :data-testid="`${role}-fetch-error`">
          {{ fetchState.message }}
        </p>
      </div>
      <div class="entry-subrange">
        <RegionPicker
          v-if="regionRecord"
          :draft="draft"
          :role="role"
          :title="`${title} subrange`"
          :record="regionRecord"
          :reading="regionReading"
          :region="region"
          :unit="residueUnit(kind)"
        />
        <!-- With no single record, no subrange: nothing says so (stop-describing-ui rule 7). -->
      </div>
    </div>

    <div class="param-row file-row">
      <span class="param-label">Or, upload file</span>
      <div class="param-control dropzone" :data-testid="`${role}-dropzone`">
        <button ref="openButton" type="button" :data-testid="`${role}-open`" @click="fileInput?.click()">Open FASTA files…</button>
        <!-- Opened by the button: out of the accessibility tree, where it was a second button (WA2-AX-13). -->
        <input
          ref="fileInput"
          class="visually-hidden"
          type="file"
          multiple
          tabindex="-1"
          aria-hidden="true"
          :aria-label="`Open ${title.toLowerCase()} FASTA files`"
          :data-testid="`${role}-files`"
          @change="onFiles"
        />
        <span class="hint">or drop files here</span>
      </div>
    </div>

    <ParameterField v-for="field in codeFields" :key="field.flag" :model="formModel" :field="field" />
    <p v-if="subjectCodeNote" class="note" data-testid="subject-gencode-note">
      Results with this code can differ from NCBI BLAST+, which translates local subjects otherwise (approved LOSAT exception).
    </p>

    <div v-if="role === 'query'" class="param-row">
      <label class="param-label" for="job-title">Job Title</label>
      <div class="param-control fill">
        <input
          id="job-title"
          type="text"
          autocomplete="off"
          :value="state.title"
          aria-describedby="job-title-help"
          data-testid="job-title"
          @input="draft.setTitle(($event.target as HTMLInputElement).value)"
        />
        <p id="job-title-help" class="help">Enter a descriptive title for your search</p>
      </div>
    </div>

    <ul v-if="shownSources.length > 0" ref="sourceItems" class="sources">
      <SourceCard
        v-for="source in shownSources"
        :key="source.key"
        :draft="draft"
        :state="state"
        :role="role"
        :source="source"
        :index="roleState.sources.indexOf(source)"
        :subject-database="subjectDatabase"
        :database-offer="databaseOffer?.sources.length === 1 ? databaseOffer : undefined"
        @remove="removeSource(source.key)"
        @split-accessions="splitAccessions"
      />
    </ul>
    <MakeDatabase
      v-if="databaseOffer !== undefined && databaseOffer.sources.length > 1"
      :subject-database="subjectDatabase"
      :offer="databaseOffer"
      testid="subject-make-db"
    />

    <fieldset v-if="readySources.length > 1" class="mode" :data-testid="`${role}-mode`">
      <legend>Several {{ title.toLowerCase() }} inputs</legend>
      <label>
        <input
          type="radio"
          :name="`${role}-mode`"
          value="combined"
          :checked="roleState.mode === 'combined'"
          :data-testid="`${role}-mode-combined`"
          @change="draft.setMode(role, 'combined')"
        />
        Combined: one search of all
      </label>
      <label>
        <input
          type="radio"
          :name="`${role}-mode`"
          value="separate"
          :checked="roleState.mode === 'separate'"
          :data-testid="`${role}-mode-separate`"
          @change="draft.setMode(role, 'separate')"
        />
        Separate: one search for each
      </label>
    </fieldset>
    </template>
  </fieldset>
</template>
