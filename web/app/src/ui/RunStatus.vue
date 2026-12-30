<script setup lang="ts">
// The status of a run that has not finished, on its own results page (NCBI's "Status:
// Searching" page while a job runs): its phase and elapsed time (not progress by query, DW-5),
// what it waits for, and its Cancel. The run's record (engine path, threads, phases) is in Run
// details once it completes. A run that waits for the engine's files shows how much of them came, and
// a tool run how much of its input it has read. A screen reader is told the phase when it changes, and
// once that the engine downloads (not the elapsed time, the bytes, the input read, or the phase of a
// run that the page just shows, unless it waits for another run: that says why it has not started);
// a run that ends is told by run-announcements.ts.
import { computed, onUnmounted, ref, watch, watchEffect } from 'vue';
import type { AnyRunView, Coordinator } from '../application/coordinator';
import { isToolRun } from '../application/run-kept';
import { isTerminal, type RunStatus } from '../domain/run';
import { withUnit } from '../domain/units';
import { announce } from './announcer';
import { formatDuration } from './format';
import LosatLoader from './LosatLoader.vue';
import { DOWNLOADING_ENGINE, engineDownloadWords, filesWaiting, inputReadWords, phaseLabel, tabWarning, waitingFor } from './run-phase';
import { useKeepFocus } from './useKeepFocus';
import { useStore } from './useStore';

const props = defineProps<{ coordinator: Coordinator; run: AnyRunView; runs: readonly AnyRunView[] }>();
/** The focus was on a button that left (Cancel, or the whole block as the run ended): the panel moves it (WA2-AX-04). */
const emit = defineEmits<{ 'focus-lost': [] }>();
const root = ref<HTMLElement>();

/** A run that prints the command line's help or version runs no search (line WQA's D20 round 3). */
const printed = computed(() => props.run.snapshot.prints !== undefined);
const tool = computed(() => isToolRun(props.run));
const label = (status: RunStatus) => phaseLabel(status, printed.value, tool.value);

const now = ref(Date.now());
let timer: ReturnType<typeof setInterval> | undefined;
const ticking = computed(() => props.run.record.startedAt !== undefined && !isTerminal(props.run.status));
watchEffect(() => {
  if (ticking.value && timer === undefined) {
    timer = setInterval(() => (now.value = Date.now()), 1000);
  } else if (!ticking.value && timer !== undefined) {
    clearInterval(timer);
    timer = undefined;
  }
});
onUnmounted(() => clearInterval(timer));

const elapsed = computed(() => {
  const { startedAt, endedAt } = props.run.record;
  return startedAt === undefined ? undefined : formatDuration((endedAt ?? now.value) - startedAt);
});

/** The share of a running tool's input that it has read, where it has one. */
const inputRead = computed(() => {
  const { run } = props;
  return isToolRun(run) && run.status === 'running' && run.inputRead !== undefined ? inputReadWords(run.inputRead) : undefined;
});

/** How much came of the engine's files, while the run waits for their download. */
const engineDownload = computed(() => {
  const { status, engineDownload: progress } = props.run;
  return status === 'preparing' && progress !== undefined ? engineDownloadWords(progress) : undefined;
});
/** What the line says beside the time: a run waits for the engine before it reads its input. */
const more = computed(() => {
  if (engineDownload.value !== undefined) return { id: 'run-status-download', words: engineDownload.value };
  return inputRead.value === undefined ? undefined : { id: 'run-status-input', words: inputRead.value };
});
watch([() => props.run.snapshot.runId, () => engineDownload.value !== undefined], ([runId, downloads], [before]) => {
  if (downloads && runId === before) announce(DOWNLOADING_ENGINE);
});

/** Until it ends: a run whose results the Data worker does not commit can be ended too (line WQA's sweep, D2). */
const cancellable = (run: AnyRunView) => !isTerminal(run.status);

const app = useStore(props.coordinator.state);
/**
 * What has the engine while this run waits (runs, the outputs made from runs' archives and the self-test take it one at a
 * time; `waitingFor`): `Waiting for run 3`, `Waiting for outfmt 5 of run 3`, `Waiting for the sequences
 * of run 3` or `Waiting for the self-test`.
 */
const waiting = computed(() => (props.run.status === 'queued' ? waitingFor(props.runs, app.value.formats, app.value.letters, app.value.selfTest) : undefined));
/** A run of a group shows the group's cancel while another of its runs can still be cancelled. */
const groupCancellable = computed(() => {
  const group = props.run.snapshot.group;
  if (group === undefined) return false;
  return props.runs.some((other) => other.snapshot.group?.groupId === group.groupId && other !== props.run && cancellable(other));
});

const phase = computed(() => waiting.value ?? filesWaiting(props.run) ?? label(props.run.status));
watch(
  [() => props.run.snapshot.runId, phase],
  ([runId, text], [before]) => {
    const shown = before === undefined ? waiting.value !== undefined : runId === before;
    if (shown && !isTerminal(props.run.status)) announce(`Status: ${text}`);
  },
  { immediate: true },
);

useKeepFocus(root, () => emit('focus-lost'), { unmount: true });

const phaseTimes = computed(() => {
  const { startedAt, phaseTimes: times } = props.run.record;
  if (startedAt === undefined || times === undefined) return '';
  return (['preparing', 'running', 'finalizing'] as const)
    .filter((phase) => times[phase] !== undefined)
    .map((phase) => `${label(phase)} at ${withUnit(((times[phase]! - startedAt) / 1000).toFixed(1), 's')}`)
    .join(', ');
});
</script>

<template>
  <div ref="root" class="run-status" :data-status="run.status" data-testid="run-status" :data-run="run.snapshot.number">
    <p class="run-status-line">
      <span class="muted">Status:</span>
      <span class="phase" data-testid="run-status-phase"><LosatLoader v-if="!isTerminal(run.status)" />{{ phase }}</span>
      <!-- What comes beside the time while the run goes on takes a row of its own under a narrow line, without the "·", and
           never moves Cancel (.run-status-more). -->
      <span v-if="elapsed" class="elapsed muted run-status-time">
        <span data-testid="run-status-elapsed">{{ elapsed }}</span>
        <template v-if="more"><span class="run-status-dot"> · </span><span class="run-status-more" :data-testid="more.id">{{ more.words }}</span></template>
      </span>
      <span class="run-status-actions">
        <button v-if="groupCancellable" type="button" class="link" data-testid="run-status-cancel-group" @click="coordinator.cancelGroup(run.snapshot.group!.groupId)">
          Cancel the group
        </button>
        <button v-if="cancellable(run)" type="button" data-testid="run-status-cancel" @click="coordinator.cancel(run.snapshot.runId)">Cancel</button>
      </span>
    </p>
    <p v-if="phaseTimes" class="muted small" data-testid="run-status-phases">{{ phaseTimes }}</p>
    <!-- The one consequence that matters while a search runs (stop-describing-ui rule 3). -->
    <p class="muted small run-status-warning" data-testid="run-status-tab-warning">
      <!-- feather-icons 4.29.2: dist/icons/alert-triangle.svg, coordinates rounded (MIT License: THIRD_PARTY_NOTICES, section 9 (Feather)).
           Its round caps draw the dot of the "!" (the subpath "h.01"). -->
      <svg aria-hidden="true" width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"><path d="M12 9v4m0 4h.01M10.3 3.9 1.8 18a2 2 0 0 0 1.7 3h17a2 2 0 0 0 1.7-3L13.7 3.9a2 2 0 0 0-3.4 0z" /></svg>
      {{ tabWarning(printed, tool) }}
    </p>
  </div>
</template>
