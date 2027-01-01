<script setup lang="ts">
// The WindowMasker main tab (WW3b DESIGN §1-§2):
// Stage switcher (Make counts | Mask | Convert counts), NCBI help sentence, Input / Counts / Output
// blocks, Run LOSAT with live command preview, in-place validateTool refusals, and collapsible
// "WindowMasker options" showing every stage option from `-xmlhelp` plus "Files of the run" and
// "Additional options".
import { computed, ref, watch } from 'vue';
import type { CountsLoader } from '../application/counts';
import type { Coordinator } from '../application/coordinator';
import type { EngineDownloads } from '../application/engine-downloads';
import type { Store } from '../application/store';
import type { ToolDraft } from '../application/tool-draft';
import { changedToolOptionsCount, toolValidationSummary } from '../domain/tool-argv';
import {
  stageBlockParameter,
  toolTakesValue,
  toToolParameterField,
  WINDOWMASKER_STAGES,
  windowMaskerStageSummary,
} from '../domain/tools';
import { announce, announceMessages } from './announcer';
import { windowMaskerFormModel, WM_REFUSAL_ID } from './form-model';
import OptionName from './OptionName.vue';
import ParameterField from './ParameterField.vue';
import ParameterForm from './ParameterForm.vue';
import ToolInputs from './ToolInputs.vue';
import ToolRunBar from './ToolRunBar.vue';
import ToolRunFiles from './ToolRunFiles.vue';
import { useEngineWait } from './useEngineWait';
import { useStore } from './useStore';

const props = defineProps<{
  draft: ToolDraft;
  coordinator: Coordinator;
  counts: CountsLoader;
  /** Whether the tab is shown: the tool panels stay in the page, hidden, while another tab is (AppView). */
  shown: boolean;
  engineDownloads?: Store<EngineDownloads>;
}>();

const emit = defineEmits<{ submitted: [runId: string] }>();

const state = useStore(props.draft.state);
const appState = useStore(props.coordinator.state);
const countsState = useStore(props.counts.state);
const formModel = computed(() => windowMaskerFormModel(props.draft, state.value));

const describeState = computed(() => {
  if (state.value.description !== undefined) return 'ready';
  return state.value.descriptionError === undefined ? 'loading' : 'failed';
});
/** What the form waits for of the engine, in the row of Run LOSAT that was pressed last, where its message goes. */
const engineWait = useEngineWait('tool', props, () => describeState.value === 'loading');

const stageSummary = computed(() => windowMaskerStageSummary(state.value.stage, state.value.description));

const sessionCounts = computed(() => {
  void appState.value.runs;
  return props.coordinator.sessionMadeCounts();
});

const formatField = computed(() => {
  const flag = state.value.stage === 'mask' ? '-outfmt' : '-sformat';
  const param = stageBlockParameter(state.value.description, state.value.stage, flag);
  return param === undefined ? undefined : toToolParameterField(param);
});

const commandWords = computed(() => props.draft.previewCommandWords(state.value));
const takesValue = computed(() => toolTakesValue(state.value.description));

const runCount = computed(() => props.draft.runCount(state.value));

const buttonLabel = computed(() => {
  if (state.value.submitting) return 'Starting…';
  return runCount.value > 1 ? `Run LOSAT (${runCount.value} runs)` : 'Run LOSAT';
});

const changed = computed(() =>
  changedToolOptionsCount(
    state.value.stage,
    state.value.values[state.value.stage],
    state.value.extra[state.value.stage],
    state.value.description,
  ),
);

const open = ref(changed.value > 0);
watch(
  () => state.value.stage,
  () => {
    if (changed.value > 0) open.value = true;
  },
);

const submittedFrom = ref<'top' | 'bottom'>('top');
const messageBelow = computed(() => submittedFrom.value === 'bottom' && open.value);

async function submit(from: 'top' | 'bottom'): Promise<void> {
  if (state.value.submitting) return;
  submittedFrom.value = from;
  const result = await props.draft.submit();
  const first = result.ok ? result.runIds?.[0] : undefined;
  if (first !== undefined) emit('submitted', first);
}

announceMessages(() => state.value.message);
// A failed read of the saved counts is told as an alert, as the app's other failures are; here, where the tab's state is,
// once (the counts pickers mount with their stage). Like the form's message, the failure shown when the panel goes into
// the page (its code loads after the first paint) is told then. Only while the tab is shown: the list is also read after
// a Save in the Results tab, a download of the Search tab's counts line and another tab's change, and a failure told
// there would seem to be that work's (after "Saved for taxonomy ID 562."); a visit of the tab reads the list again and
// tells its failure then (WUX-WMF-USTAT).
watch(
  () => countsState.value.listRead,
  (read) => {
    if (read.state === 'failed' && props.shown) announce(read.message, 'alert');
  },
  { immediate: true },
);

</script>

<template>
  <div class="search-panel wm-panel" data-testid="wm-panel" :data-describe="describeState">
    <h2 class="visually-hidden">WindowMasker</h2>

    <fieldset class="program-tabs" data-testid="wm-stage-tabs">
      <legend class="visually-hidden">WindowMasker stage</legend>
      <label
        v-for="stage in WINDOWMASKER_STAGES"
        :key="stage.id"
        class="program-tab"
        :class="{ selected: state.stage === stage.id }"
      >
        <input
          type="radio"
          name="wm-stage"
          :value="stage.id"
          :checked="state.stage === stage.id"
          :data-testid="`wm-stage-${stage.id}`"
          @change="draft.setStage(stage.id)"
        />
        {{ stage.label }}
      </label>
    </fieldset>
    <p class="program-summary" data-testid="wm-stage-summary">{{ stageSummary }}</p>

    <ToolInputs
      :draft="draft"
      :state="state"
      :session-counts="sessionCounts"
      :saved-counts="countsState.list"
      :saved-counts-read="countsState.listRead"
      :model="formModel"
      @read-saved-counts="counts.refreshList()"
    />

    <fieldset class="search-block" data-testid="wm-output-block">
      <legend>Output</legend>
      <div class="param-row">
        <label class="param-label" for="wm-out">
          <OptionName class="flag" name="-out" />
        </label>
        <div class="param-control">
          <input
            id="wm-out"
            type="text"
            autocomplete="off"
            spellcheck="false"
            placeholder="- (standard output)"
            :value="state.outNames[state.stage]"
            data-testid="wm-out"
            @input="draft.setOutName(($event.target as HTMLInputElement).value)"
          />
          <span class="param-hint">Type <code>-</code> for standard output</span>
        </div>
      </div>
      <ParameterField v-if="formatField" :model="formModel" :field="formatField" />
    </fieldset>

    <ToolRunBar
      :submitting="state.submitting"
      :starting="state.submitting && !messageBelow"
      :button-label="buttonLabel"
      button-test-id="wm-run-losat"
      :command-words="commandWords"
      :takes-value="takesValue"
      command-test-id="wm-command"
      :engine-wait="messageBelow ? undefined : engineWait"
      @run="submit('top')"
      @cancel="draft.cancelSubmit()"
    />

    <div class="blast-notes">
      <p class="validation" :data-state="state.validation.state" data-testid="wm-argv-validation" aria-live="polite">
        <span v-if="state.validation.state === 'invalid'" :id="WM_REFUSAL_ID" class="error">{{ toolValidationSummary(state.validation.message) }}</span>
      </p>
      <p v-if="state.message && !messageBelow" class="error" data-testid="wm-message">{{ state.message.text }}</p>
    </div>

    <section class="algorithm-parameters" data-testid="wm-options">
      <h3 class="parameters-heading">
        <button
          type="button"
          class="parameters-bar"
          :aria-expanded="open"
          aria-controls="wm-options-body"
          data-testid="wm-options-toggle"
          @click="open = !open"
        >
          <span class="bar-mark" aria-hidden="true">{{ open ? '−' : '+' }}</span>
          WindowMasker options
          <span v-if="changed > 0" class="bar-count" data-testid="wm-options-changed">({{ changed }} changed)</span>
        </button>
      </h3>
      <div v-if="open" id="wm-options-body" class="parameters-body">
        <div v-if="!state.descriptionUnavailable" class="parameters-tools">
          <p class="parameters-note">
            Parameter values that differ from the default are highlighted in yellow and marked with
            <span aria-hidden="true">♦</span><span class="visually-hidden">a diamond</span> sign
          </p>
          <button type="button" data-testid="wm-restore-defaults" @click="draft.resetOptions()">
            Restore default options
          </button>
        </div>
        <ParameterForm :model="formModel" test-id="wm-parameter-form">
          <template #before-extra>
            <div class="search-block parameter-section" data-testid="wm-run-files">
              <div class="section-legend">Files of the run</div>
              <ToolRunFiles :draft="draft" :files="state.runFiles" :error="state.runFilesError" prefix="wm"
                ><OptionName name="-ids" />, <OptionName name="-exclude_ids" />, <OptionName name="-conffile" />, <OptionName name="-fa_list" />, BLAST databases</ToolRunFiles
              >
            </div>
          </template>
        </ParameterForm>
        <ToolRunBar
          :submitting="state.submitting"
          :starting="state.submitting && messageBelow"
          :button-label="buttonLabel"
          button-test-id="wm-run-losat-bottom"
          :command-words="commandWords"
          :takes-value="takesValue"
          :engine-wait="messageBelow ? engineWait : undefined"
          @run="submit('bottom')"
          @cancel="draft.cancelSubmit()"
        />
        <p v-if="state.message && messageBelow" class="error" data-testid="wm-message">{{ state.message.text }}</p>
      </div>
    </section>
  </div>
</template>
