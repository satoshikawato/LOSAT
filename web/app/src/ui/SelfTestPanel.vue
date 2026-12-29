<script setup lang="ts">
// "Test this browser" (REQ-19): what the button of the same name in the footer opens, over the footer. The user starts and
// cancels the self-test here (application/self-test.ts), and reads what each of its searches gave. A screen reader is told
// that it started, how it ended, and why it did not start, once each; the table's changes are not told.
import { computed, ref, useId, watch } from 'vue';
import type { HeldBySession } from '../application/attention';
import type { SelfTest, SelfTestCase } from '../application/self-test';
import { adviceSentence, problemSentence } from '../application/self-test-words';
import { programById } from '../domain/programs';
import { NCBI_BLAST_VERSION } from '../domain/small-example-digests';
import { announce } from './announcer';
import LosatLoader from './LosatLoader.vue';
import { holdFocus, useKeepFocus } from './useKeepFocus';
import { useStore } from './useStore';

const props = defineProps<{
  selfTest: SelfTest;
  /** The version of LOSAT and the id of the release that this tab runs, as the footer shows them. */
  version: string;
  /** Undefined in a page of no release (`vite dev`). */
  release: string | undefined;
  /** What this session holds that a reload loses. */
  held: HeldBySession;
}>();
defineEmits<{ close: [] }>();
const NCBI_BLAST = `NCBI BLAST+ ${NCBI_BLAST_VERSION}`;
const ISSUES = 'https://github.com/satoshikawato/LOSAT/issues';

const titleId = useId();
const title = ref<HTMLElement>();
const start = ref<HTMLElement>();
/** Start, Cancel, and the line on how far the self-test is, how it ended or why it did not start. */
const controls = ref<HTMLElement>();
defineExpose({
  // The panel opens where the footer was, at the end of the page: its text and Start come into view with the heading,
  // which takes the focus only while it holds it (holdFocus): a click on it focuses nothing.
  showHeading: () => {
    if (title.value === undefined) return;
    holdFocus(title.value);
    title.value.closest('section')?.scrollIntoView({ block: 'nearest' });
  },
});

const state = useStore(props.selfTest.state);
const active = computed(() => state.value.status === 'loading' || state.value.status === 'running');
const problem = computed(() => (active.value || state.value.problem === undefined ? undefined : problemSentence(state.value.problem, props.held)));
/** How far it is, then how it ended. */
const summary = computed(() => {
  const { cases, summary: ended } = state.value;
  return ended ?? `${cases.filter((entry) => entry.state === 'done').length} of ${cases.length} searches done.`;
});
const different = computed(() => state.value.cases.filter(({ outcome }) => outcome?.kind === 'different'));
const failed = computed(() => state.value.cases.filter(({ outcome }) => outcome?.kind === 'failed'));

watch(state, (now, before) => {
  if (now.status === 'running' && before.status !== 'running') announce(`The self-test started: ${now.cases.length} searches.`);
  if (now.status === 'loading' || now.status === 'running' || (before.status !== 'loading' && before.status !== 'running')) return;
  announce(problem.value ?? summary.value, problem.value === undefined ? 'status' : 'alert');
}, { flush: 'pre' });
/** Cancel leaves with the end, pressed or not: the focus on it goes to Start (WA2-AX-04). */
useKeepFocus(controls, () => start.value?.focus());

// A press on Start puts Cancel and then a line under it. Start can stand at the lower edge of the window: they come into view.
watch(state, (now, before) => {
  if (now.status === 'loading' || before.status === 'loading') controls.value?.scrollIntoView({ block: 'nearest' });
}, { flush: 'post' });

const mode = ({ program }: SelfTestCase): string => programById(program).label;
/** The threads that the search was asked for, and those that it had, when they are others. */
const threads = ({ threads: asked, runtime }: SelfTestCase): string =>
  runtime === undefined || runtime.threads === asked ? String(asked) : `${runtime.threads} (asked for ${asked})`;

const STATES = { waiting: 'Waiting', running: 'Searching…', cancelled: 'Cancelled', done: '' } as const;
function outcome({ state: phase, outcome: ended }: SelfTestCase): string {
  switch (ended?.kind) {
    case undefined:
      return STATES[phase];
    case 'same':
      return 'Same as NCBI BLAST+';
    case 'different':
      return `Differs from NCBI BLAST+ in outfmt ${ended.formats.map(({ format }) => format).join(', ')}`;
    case 'failed':
      return `Failed: ${ended.message}`;
  }
}

/** What a report of a difference or a failure needs. It is shown to be copied; nothing sends it. */
const report = computed(() =>
  [
    `LOSAT ${props.version}${props.release === undefined ? '' : `, release ${props.release}`}`,
    navigator.userAgent,
    ...[...different.value, ...failed.value].flatMap((entry) => {
      const { outcome: ended, runtime } = entry;
      const search = `${mode(entry)}, threads: ${threads(entry)}${runtime === undefined ? '' : `, ${runtime.path}, ${runtime.engineBuild}`}`;
      if (ended?.kind === 'failed') return [`${search}: ${ended.message}`];
      return ended?.kind === 'different' ? [search, ...ended.formats.map(({ format, expected, got }) => `outfmt ${format}: SHA-256 ${got}\nexpected: ${expected}`)] : [];
    }),
  ].join('\n'),
);
</script>

<template>
  <section class="page-part" :aria-labelledby="titleId" data-testid="self-test-panel" :data-status="state.status">
    <div class="page-part-head">
      <h2 :id="titleId" ref="title">Test this browser</h2>
      <button type="button" class="link" data-testid="self-test-close" @click="$emit('close')">Close</button>
    </div>
    <p>
      Runs the small example of each mode in this browser, on the threads that a large search uses and on one thread, and
      compares outfmt 0, 6 and 7 with the outputs of {{ NCBI_BLAST }}. It takes some seconds and sends nothing.
    </p>
    <p>LOSAT states its own version in the first line of outfmt 0 and 7. Everything else must be the same.</p>
    <div ref="controls" class="self-test-controls">
      <div class="self-test-actions">
        <button ref="start" type="button" class="primary-action" :aria-disabled="active || undefined" data-testid="self-test-start" @click="selfTest.start()">
          <LosatLoader v-if="active" />Start
        </button>
        <button v-if="active" type="button" data-testid="self-test-cancel" @click="selfTest.cancel()">Cancel</button>
      </div>
      <p v-if="problem" class="error" data-testid="self-test-problem">{{ problem }}</p>
      <p v-if="state.cases.length > 0 || state.summary" class="self-test-summary" data-testid="self-test-summary">{{ summary }}</p>
    </div>
    <div v-if="different.length + failed.length > 0" class="warning" data-testid="self-test-advice">
      <p>
        {{ adviceSentence(different.length > 0, held) }} If it ends the same way, use another browser, and please report it
        with the text below at <a :href="ISSUES" target="_blank" rel="noopener">{{ ISSUES.replace('https://', '') }}</a>.
      </p>
      <pre role="group" aria-label="Text for the report" data-testid="self-test-report">{{ report }}</pre>
    </div>
    <table v-if="state.cases.length > 0" class="self-test-cases" data-testid="self-test-cases">
      <thead>
        <tr><th scope="col">Mode</th><th scope="col">Threads</th><th scope="col">Outputs</th></tr>
      </thead>
      <tbody>
        <tr v-for="(entry, index) in state.cases" :key="index" :data-outcome="entry.outcome?.kind ?? entry.state">
          <th scope="row">{{ mode(entry) }}</th>
          <td>{{ threads(entry) }}</td>
          <td :class="{ ok: entry.outcome?.kind === 'same', error: entry.outcome && entry.outcome.kind !== 'same' }">
            <LosatLoader v-if="entry.state === 'running'" />{{ outcome(entry) }}
          </td>
        </tr>
      </tbody>
    </table>
  </section>
</template>
