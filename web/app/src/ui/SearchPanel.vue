<script setup lang="ts">
// The search screen in the order of NCBI BLAST's two-sequence page (docs/web/ncbi_ui_mapping.md
// §1): the mode tabs and sentence, "Enter Query Sequence", "Enter Subject Sequence",
// "Task Selection" (NCBI's "Program Selection"), the "Run LOSAT" button (NCBI's BLAST button) with the line that says
// what it searches, and "Algorithm parameters", which opens and closes, with a second button
// below it. LOSAT's own controls (threads, keep searching while away) are under the first button, with
// the engine's refusal of the options when there is one. "Run LOSAT" starts the search and the
// page goes to its results (`submitted`), as NCBI's BLAST button does. Explanatory copy follows
// stop-describing-ui (Owner, 2026-11-02): NCBI's sentences stay, LOSAT's explanations go.
import { computed, nextTick, ref, watch } from 'vue';
import type { InputRole } from 'losat/domain';
import type { Attention, AttentionState } from '../application/attention';
import { givenOptions, hasInput, strategyProgram, type SearchDraft } from '../application/draft';
import type { CountsLoader } from '../application/counts';
import type { EngineDownloads } from '../application/engine-downloads';
import type { ExampleLoader } from '../application/examples';
import { leftOutWords, type SearchSettingsFiles, type SettingsMessage as SettingsMessageText } from '../application/search-settings';
import type { Store } from '../application/store';
import type { SubjectDatabase } from '../application/subject-database';
import { changedFields, effectiveValue, placementFlags, sectionsAt } from '../domain/parameters';
import {
  BLASTP_TASK_CHOICES,
  MODE_TABS,
  modeTabOf,
  printSummaryParts,
  programById,
  PSIBLAST_ALGORITHM_LABEL,
  searchSummaryParts,
  strategySummaryParts,
} from '../domain/programs';
import { threadLimit } from '../domain/settings-file';
import { announceMessages } from './announcer';
import { searchFormModel } from './form-model';
import { REFUSAL_ID } from './refusal';
import { useEngineWait } from './useEngineWait';
import { useKeepFocus } from './useKeepFocus';
import { useStore } from './useStore';
import EngineWait from './EngineWait.vue';
import ExampleLine from './ExampleLine.vue';
import HelpTip from './HelpTip.vue';
import { focusSubjectDatabase } from './focus';
import InputPanel from './InputPanel.vue';
import LosatLoader from './LosatLoader.vue';
import ParameterField from './ParameterField.vue';
import ParameterForm from './ParameterForm.vue';
import SettingsMessage from './SettingsMessage.vue';
import StartCancel from './StartCancel.vue';

const props = defineProps<{
  draft: SearchDraft;
  settings: SearchSettingsFiles;
  examples: ExampleLoader;
  /** Whether runs hold results, which a reload loses. */
  resultsHeld: boolean;
  counts: CountsLoader;
  subjectDatabase: SubjectDatabase;
  engineDownloads: Store<EngineDownloads>;
  attention: Attention;
  attentionState: AttentionState;
  /** Whether the tab is shown: the form stays in the page, hidden, while another tab is (AppView). */
  shown: boolean;
}>();
/** A search was started, or the user clicked "Make counts…" in BLASTN's repeats row. */
const emit = defineEmits<{ submitted: [runId: string]; 'make-counts': [] }>();
const state = useStore(props.draft.state);
const settingsState = useStore(props.settings.state);
const formModel = computed(() =>
  searchFormModel(props.draft, state.value, {
    counts: props.counts,
    onMakeCounts: () => emit('make-counts'),
  }),
);
const program = computed(() => programById(state.value.program));
const options = computed(() => state.value.description?.parameters);
const values = computed(() => state.value.values[state.value.program]);
const roles: readonly InputRole[] = ['query', 'subject'];

/** Threads offered besides Auto. */
const threadChoices = Array.from({ length: threadLimit(navigator.hardwareConcurrency) }, (_, i) => i + 1);

const runCount = computed(() => {
  void state.value; // recompute with the draft
  return props.draft.runCount();
});
/**
 * The button runs LOSAT (the Owner's words, 2026-10-10: not "BLAST", which names NCBI's
 * service), and says how many runs separate searches make.
 */
const buttonLabel = computed(() => {
  if (state.value.submitting) return 'Starting…';
  return runCount.value > 1 ? `Run LOSAT (${runCount.value} runs)` : 'Run LOSAT';
});
/**
 * Whether the engine's describe of the program has come. It comes after the page or the
 * program changes, and adds the task's help and the task to the line next to the button,
 * which moves the controls below them; the E2E tests wait for it before they click.
 */
const describeState = computed(() => {
  if (state.value.description !== undefined) return 'ready';
  return state.value.descriptionError === undefined ? 'loading' : 'failed';
});
/** What the form waits for of the engine, beside Run LOSAT. */
const engineWait = useEngineWait('search', props, () => describeState.value === 'loading');
const taskFields = computed(() => sectionsAt(program.value, options.value, 'program').flatMap((section) => section.fields));
const blastpTaskField = programById('blastp').sections[0]!.fields[0]!;
const proteinAlgorithmChoices = [...BLASTP_TASK_CHOICES, 'psiblast'] as const;
const proteinAlgorithmLabel = (choice: string): string =>
  choice === 'psiblast' ? PSIBLAST_ALGORITHM_LABEL : (blastpTaskField.choiceLabels?.[choice] ?? choice);
const taskSelection = ref<HTMLFieldSetElement>();
/**
 * The Algorithm radio that switches between BLASTP and PSI-BLAST (PSI-BLAST in blastp's -task row; BLASTP, -fast or
 * -short in psiblast's) goes as it is chosen: the fieldset draws the other program's row. The focus on it goes to the
 * radio chosen in that row, and not to the page's body (WA2-AX-04): the arrow keys and Tab go on from there.
 */
useKeepFocus(taskSelection, () => taskSelection.value?.querySelector<HTMLElement>('input[name="param-task"]:checked')?.focus());
const activeModeTab = computed(() => modeTabOf(state.value.program));
const summaryParts = computed(() => {
  void state.value; // recompute with the draft
  // A draft whose argv prints the command line's help or version says so, not that it searches (line WQA's D20, 2026-11-23),
  // from the answer that the button's count reads, so both change together (line WQA's D33, R2 L-c).
  const prints = props.draft.shownPrintsKind();
  if (prints !== null) return printSummaryParts(program.value, prints);
  const database =
    state.value.subjectSource === 'database'
      ? state.value.database.selected === undefined
        ? {}
        : { name: state.value.database.selected }
      : undefined;
  const queryFile =
    state.value.querySource !== 'fasta'
      ? {
          flag: state.value.querySource === 'msa' ? ('-in_msa' as const) : ('-in_pssm' as const),
          ...(state.value.queryFile.file === undefined ? {} : { name: state.value.queryFile.file.name }),
        }
      : undefined;
  // The search takes its program and its task from the search strategy file.
  const searching = strategyProgram(state.value);
  if (searching !== undefined) {
    // No database that the form has can be searched by a program that searches the other kind.
    const searched = database !== undefined && props.draft.otherKindOfDatabase() !== undefined ? {} : database;
    return strategySummaryParts(programById(searching), searched, queryFile);
  }
  return searchSummaryParts(program.value, effectiveValue('-task', values.value, options.value), database, queryFile);
});
/**
 * The Algorithm parameters that differ from the engine's defaults ("♦"); the words of
 * "Additional options" count as one.
 */
const changed = computed(
  () =>
    changedFields(program.value, values.value, options.value, 'algorithm') +
    (state.value.extra[state.value.program].trim() === '' ? 0 : 1),
);
/**
 * "Algorithm parameters" starts closed, as on NCBI's page, unless one of its values is
 * written to the argv; a program whose values differ from the defaults opens it when it is
 * chosen, so that no written value is hidden from view. It never closes by itself.
 */
const open = ref(changed.value > 0);
watch(
  () => state.value.program,
  () => {
    if (changed.value > 0) open.value = true;
  },
);
/** Where the latest search was asked for: its message is shown next to that button, while it is shown. */
const submittedFrom = ref<'top' | 'bottom'>('top');
/** The two buttons, which get the focus of the Cancel beside them as it goes. */
const runTop = ref<HTMLButtonElement>();
const runBottom = ref<HTMLButtonElement>();
const messageBelow = computed(() => submittedFrom.value === 'bottom' && open.value);

/**
 * "Run LOSAT" is marked aria-disabled, not disabled, while the search starts: the focus stays on
 * it (Chromium drops the focus of a button that becomes disabled), and a press then does nothing
 * (WA2-AX-04). Why a search cannot start is told as an alert (WA2-AX-03).
 */
async function submit(from: 'top' | 'bottom'): Promise<void> {
  if (state.value.submitting) return;
  submittedFrom.value = from;
  const result = await props.draft.submit();
  const first = result.ok ? result.runIds?.[0] : undefined;
  if (first === undefined) return;
  props.settings.dismiss();
  emit('submitted', first);
}

announceMessages(() => state.value.message);

// --- "Save settings", "Load settings…" and "Edit Search" ----------------------------------

const settingsInput = ref<HTMLInputElement>();
/** Gets the focus of the Cancel beside it as that goes. */
const settingsLoad = ref<HTMLButtonElement>();
/** Settings are on their way into the form, also those of an "Edit Search" that still reads, or its search is starting: none may change under another. */
const settingsBusy = computed(() => settingsState.value.busy || settingsState.value.asking === true || state.value.submitting);
const settingsMessage = (from: SettingsMessageText['from']): SettingsMessageText | undefined => {
  const message = settingsState.value.message;
  return message?.from === from ? message : undefined;
};
announceMessages(() => {
  const message = settingsState.value.message;
  if (message === undefined) return undefined;
  const { kind, text, notApplied } = message;
  return { kind: kind === 'error' ? 'error' : 'info', text: notApplied.length === 0 ? text : `${text} ${leftOutWords(message)} ${notApplied.join('; ')}` };
});

function onSettingsFile(event: Event): void {
  const input = event.target as HTMLInputElement;
  const file = input.files?.[0];
  // The same file can be chosen again.
  input.value = '';
  if (file !== undefined && !settingsBusy.value) void props.settings.load(file);
}

// The values of a file or a run are in view, as those of a program that is chosen (`open`).
watch(
  () => settingsState.value.busy,
  (busy) => {
    if (!busy && settingsState.value.message?.kind !== 'error' && changed.value > 0) open.value = true;
  },
);
// What "Edit Search" asked for is not asked for once it is chosen.
watch(state, (now, before) => props.settings.given(roles.filter((role) => hasInput(now, role)), givenOptions(before, now)));
// Another program's form: what was said of the last one is over.
watch(
  () => state.value.program,
  () => {
    if (!settingsState.value.busy) props.settings.dismiss();
  },
);

function restoreDefaults(): void {
  props.draft.resetFields(placementFlags(program.value, 'algorithm'));
  props.draft.setExtra('');
  // The files that Additional options named go with them (line RG E1w-3b).
  props.draft.setConffile(undefined);
  props.draft.setStrategy(undefined);
  // What was said of a settings file was about the values that go.
  if (settingsMessage('file') !== undefined) props.settings.dismiss();
}

function onThreads(event: Event): void {
  const value = (event.target as HTMLSelectElement).value;
  props.draft.setThreads(value === 'auto' ? 'auto' : Number(value));
}

/** Opens Algorithm parameters and moves focus to BLASTN's repeats row ("Use in BLASTN"). */
async function focusRepeats(): Promise<void> {
  open.value = true;
  await nextTick();
  const target = document.getElementById('param-window_masker_db');
  target?.scrollIntoView({ block: 'center' });
  target?.focus({ preventScroll: true });
}
/** Moves focus to the subject's database ("Use as Database (-db)" on a makeblastdb run): its source, with the database in view. */
function focusDatabase(): void {
  focusSubjectDatabase();
}

/** Opens Algorithm parameters and moves focus to BLASTN's repeats database ("Use as Repeats database (-filtering_db)"). */
async function focusFilteringDb(): Promise<void> {
  open.value = true;
  await nextTick();
  const target = document.getElementById('param-filtering_db');
  target?.scrollIntoView({ block: 'center' });
  target?.focus({ preventScroll: true });
}
defineExpose({ focusRepeats, focusDatabase, focusFilteringDb });
</script>

<template>
  <div class="search-panel" data-testid="search-panel" :data-describe="describeState">
    <h2 class="visually-hidden">Search</h2>
    <SettingsMessage v-if="settingsMessage('run')" :message="settingsMessage('run')!" />
    <fieldset class="program-tabs" data-testid="program-tabs">
      <legend class="visually-hidden">Mode</legend>
      <label
        v-for="p in MODE_TABS"
        :key="p.id"
        class="program-tab"
        :class="{ selected: activeModeTab === p.id }"
      >
        <input
          type="radio"
          name="program"
          :value="p.id"
          :checked="activeModeTab === p.id"
          :data-testid="`program-${p.id}`"
          @change="draft.setProgram(p.id)"
        />
        {{ p.label }}
      </label>
    </fieldset>
    <p class="program-summary" data-testid="program-summary">{{ program.summary }}</p>
    <ExampleLine :examples="examples" :program="state.program" :results-held="resultsHeld" />

    <InputPanel v-for="role in roles" :key="role" :draft="draft" :state="state" :role="role" :subject-database="subjectDatabase" />

    <fieldset
      v-if="taskFields.length > 0 || state.program === 'psiblast'"
      ref="taskSelection"
      class="search-block"
      data-testid="program-selection"
    >
      <legend>Task Selection</legend>
      <template v-if="state.program === 'psiblast'">
        <div class="param-row" data-kind="radio" data-testid="param-task-field">
          <span id="param-task-label" class="param-label">Algorithm</span>
          <div class="param-control">
            <div class="radios" role="radiogroup" aria-labelledby="param-task-label" data-testid="param-task">
              <label v-for="choice in proteinAlgorithmChoices" :key="choice" class="radio">
                <input
                  type="radio"
                  name="param-task"
                  :value="choice"
                  :checked="choice === 'psiblast'"
                  :data-testid="`param-task-${choice}`"
                  @change="draft.selectProteinAlgorithm(choice)"
                />
                {{ proteinAlgorithmLabel(choice) }}
              </label>
            </div>
          </div>
        </div>
        <!-- PSI-BLAST's own Task Selection fields (Iterations) follow its Algorithm radios. -->
        <ParameterField v-for="field in taskFields" :key="field.flag" :model="formModel" :field="field" />
      </template>
      <ParameterField v-for="field in taskFields" v-else :key="field.flag" :model="formModel" :field="field">
        <template v-if="state.program === 'blastp' && field.flag === '-task'" #after-radios>
          <label class="radio">
            <input
              type="radio"
              name="param-task"
              value="psiblast"
              :checked="false"
              data-testid="param-task-psiblast"
              @change="draft.selectProteinAlgorithm('psiblast')"
            />
            {{ PSIBLAST_ALGORITHM_LABEL }}
          </label>
        </template>
      </ParameterField>
    </fieldset>

    <div class="blast-row">
      <button
        ref="runTop"
        class="primary-action"
        data-testid="run-losat"
        :aria-disabled="state.submitting || undefined"
        @click="submit('top')"
      >
        <LosatLoader v-if="state.submitting" />{{ buttonLabel }}
      </button>
      <StartCancel :starting="state.submitting && !messageBelow" @cancel="draft.cancelSubmit()" @focus-lost="runTop?.focus()" />
      <p class="search-summary-line" data-testid="search-summary-line">
        <template v-for="(part, index) in summaryParts" :key="index"><strong v-if="part.strong">{{ part.text }}</strong><template v-else>{{ part.text }}</template></template>
      </p>
      <EngineWait :words="engineWait" />
    </div>

    <div class="blast-notes">
      <div class="run-options">
        <label>
          Threads
          <select data-testid="threads" :value="String(state.threads)" @change="onThreads">
            <option value="auto">Auto</option>
            <option v-for="n in threadChoices" :key="n" :value="String(n)">{{ n }}</option>
          </select>
        </label>
        <!-- The screen wake lock, on unless turned off; the choice is shown on handheld devices, whose
             screens turn off by themselves and end the search (docs/web/ncbi_ui_mapping.md §4, DW-41). -->
        <template v-if="attentionState.wakeLock !== 'unsupported' && attentionState.handheld">
          <span class="control-tip">
            <label class="flag-label" :data-wake-lock="attentionState.wakeLock">
              <input
                type="checkbox"
                :checked="attentionState.keepAwake"
                data-testid="keep-awake"
                @change="attention.setKeepAwake(($event.target as HTMLInputElement).checked)"
              />
              Keep searching while you're away
            </label>
            <HelpTip
              id="keep-awake"
              label="About keeping the search going"
              text="Keeps the screen on until the search ends. A phone or tablet ends the search when its screen turns off; switching to another app can end it too."
            />
          </span>
          <span v-if="attentionState.wakeLock === 'failed'" class="warning" data-testid="wake-lock-failed">
            The browser did not keep the screen on: {{ attentionState.wakeLockError }}
          </span>
        </template>
      </div>
      <!-- The engine's verdict on the options: only a refusal is shown (stop-describing-ui rule 7). The
           fields that it names point to it (refusal.ts, WA2-AX-05). -->
      <p class="validation" :data-state="state.validation.state" data-testid="argv-validation" aria-live="polite">
        <span v-if="state.validation.state === 'invalid'" :id="REFUSAL_ID" class="error">{{ state.validation.message }}</span>
      </p>
      <p v-if="state.message && !messageBelow" class="error" data-testid="search-message">
        {{ state.message.text }}
      </p>
    </div>

    <section class="algorithm-parameters" data-testid="algorithm-parameters">
      <h3 class="parameters-heading">
        <button
          type="button"
          class="parameters-bar"
          :aria-expanded="open"
          aria-controls="algorithm-parameters-body"
          data-testid="algorithm-parameters-toggle"
          @click="open = !open"
        >
          <span class="bar-mark" aria-hidden="true">{{ open ? '−' : '+' }}</span>
          Algorithm parameters
          <span v-if="changed > 0" class="bar-count" data-testid="algorithm-parameters-changed">({{ changed }} changed)</span>
        </button>
      </h3>
      <div v-if="open" id="algorithm-parameters-body" class="parameters-body">
        <!-- Options that were not read have no values to mark or restore (ParameterForm; the review of D1, L1). -->
        <div v-if="!state.descriptionUnavailable" class="parameters-tools">
          <p class="parameters-note">
            Parameter values that differ from the default are highlighted in yellow and marked with
            <span aria-hidden="true">♦</span><span class="visually-hidden">a diamond</span> sign
          </p>
          <div class="parameters-actions">
            <button type="button" data-testid="restore-defaults" @click="restoreDefaults">Restore default search parameters</button>
            <button type="button" data-testid="settings-save" :aria-disabled="settingsBusy || undefined" @click="settingsBusy || settings.save()">Save settings</button>
            <button ref="settingsLoad" type="button" data-testid="settings-load" :aria-disabled="settingsBusy || undefined" @click="settingsBusy || settingsInput?.click()">
              Load settings…
            </button>
            <StartCancel
              data-testid="settings-cancel"
              :starting="settingsState.reading === true"
              says="Loading settings…"
              @cancel="settings.cancelLoad()"
              @focus-lost="settingsLoad?.focus()"
            />
            <!-- Opened by the button: out of the accessibility tree, as the inputs' file field (WA2-AX-13). -->
            <input
              ref="settingsInput"
              class="visually-hidden"
              type="file"
              accept=".json,application/json"
              tabindex="-1"
              aria-hidden="true"
              aria-label="A settings file"
              data-testid="settings-file"
              @change="onSettingsFile"
            />
          </div>
        </div>
        <SettingsMessage v-if="settingsMessage('file')" :message="settingsMessage('file')!" />
        <ParameterForm :model="formModel" />
        <div class="blast-row">
          <button
            ref="runBottom"
            class="primary-action"
            data-testid="run-losat-bottom"
            :aria-disabled="state.submitting || undefined"
            @click="submit('bottom')"
          >
            <LosatLoader v-if="state.submitting" />{{ buttonLabel }}
          </button>
          <StartCancel :starting="state.submitting && messageBelow" @cancel="draft.cancelSubmit()" @focus-lost="runBottom?.focus()" />
          <p class="search-summary-line">
            <template v-for="(part, index) in summaryParts" :key="index"><strong v-if="part.strong">{{ part.text }}</strong><template v-else>{{ part.text }}</template></template>
          </p>
        </div>
        <p v-if="state.message && messageBelow" class="error" data-testid="search-message">
          {{ state.message.text }}
        </p>
      </div>
    </section>
  </div>
</template>
