<script setup lang="ts">
// A file of the "Download" of the Descriptions or of the Alignments (fasta-files.ts): while one is written, what it does, how
// far it is, and its Cancel, in every place (each table of a PHI-BLAST round has one), as the next file waits for it; then its
// result where it was asked: its name, size and count, the HSPs (or the descriptions) that it does not have and why, and the
// sequences that a record's end cut.
import { computed, ref } from 'vue';
import type { NoDescriptions, NotWritten } from '../application/sequence-files';
import type { Interval } from '../domain/coordinates';
import { savedText, shorterText, type FastaFiles } from './fasta-files';
import { formatCount, formatCounted } from './format';
import LosatLoader from './LosatLoader.vue';
import { useKeepFocus } from './useKeepFocus';

const props = defineProps<{ files: FastaFiles; place: string }>();
/** The focus was on Cancel, which left: the parent moves it to its download button (WA2-AX-04). */
const emit = defineEmits<{ 'focus-lost': [] }>();
const root = ref<HTMLElement | null>(null);
/** The items of a list that are shown; the rest are counted. */
const LISTED = 20;

const phase = props.files.phase;
const far = computed(() => {
  const { progress } = props.files.state.value;
  return progress === undefined ? undefined : `${formatCount(progress.read)} of ${formatCounted(progress.records, 'record')}`;
});
const result = computed(() => (props.files.asked.value?.place === props.place ? props.files.asked.value.result : undefined));
const summary = computed(() => (result.value?.ok ? result.value.summary : undefined));
const clipped = computed(() => (summary.value !== undefined && 'clipped' in summary.value ? summary.value.clipped : []));
const problem = computed(() => (result.value === undefined ? undefined : props.files.problem(result.value)));

const listed = (items: readonly string[]) =>
  `${items.slice(0, LISTED).join(', ')}${items.length > LISTED ? ` and ${formatCount(items.length - LISTED)} more` : ''}`;
const placeOf = ({ runNumber, round, hsps }: Pick<NotWritten, 'runNumber' | 'round' | 'hsps'>) =>
  `Run ${runNumber}, ${round === 0 ? '' : `round ${round}, `}${hsps.length === 1 ? 'HSP' : 'HSPs'} ${listed(hsps)}`;
const missingOf = (entry: NotWritten | NoDescriptions) =>
  'hsps' in entry ? placeOf(entry) : `${entry.subjects.length === 1 ? 'Description' : 'Descriptions'} of ${listed(entry.subjects)}`;
/** The reason is a cell's sentence, of one subject. */
const reasonOf = (entry: NotWritten | NoDescriptions) =>
  'subjects' in entry && entry.subjects.length > 1 ? entry.reason.replace('this subject', 'these subjects') : entry.reason;
const range = ({ from, to }: Interval) => `${from} to ${to}`;

useKeepFocus(root, () => emit('focus-lost'));
</script>

<template>
  <div ref="root" class="fasta-status">
    <p v-if="phase" class="run-status-line" data-testid="fasta-progress">
      <span class="phase" data-testid="fasta-progress-phase"><LosatLoader />{{ phase }}</span>
      <span v-if="far" class="elapsed muted" data-testid="fasta-progress-far">{{ far }}</span>
      <span class="run-status-actions">
        <button type="button" data-testid="fasta-progress-cancel" @click="files.cancel()">Cancel</button>
      </span>
    </p>
    <p v-else-if="problem" class="error" data-testid="fasta-problem">{{ problem }}</p>
    <div v-else-if="summary" data-testid="fasta-summary">
      <p data-testid="fasta-saved">{{ savedText(summary) }}</p>
      <template v-if="summary.notWritten.length > 0">
        <p>Not written:</p>
        <ul>
          <li v-for="(entry, i) in summary.notWritten.slice(0, LISTED)" :key="i" data-testid="fasta-not-written">{{ missingOf(entry) }}: {{ reasonOf(entry) }}</li>
          <li v-if="summary.notWritten.length > LISTED" class="muted">and {{ formatCount(summary.notWritten.length - LISTED) }} more</li>
        </ul>
      </template>
      <!-- Common, as many a hit reaches near an end of its subject: closed until it is asked for. -->
      <details v-if="clipped.length > 0" data-testid="fasta-shorter">
        <summary>{{ shorterText(summary) }}</summary>
        <ul>
          <li v-for="(clip, i) in clipped.slice(0, LISTED)" :key="i" data-testid="fasta-clipped">
            {{ clip.name }} ({{ placeOf(clip) }}): {{ range(clip.actual) }} of {{ formatCount(clip.recordLength) }}&nbsp;{{ clip.unit }}, asked
            {{ range(clip.requested) }}
          </li>
          <li v-if="clipped.length > LISTED" class="muted">and {{ formatCount(clipped.length - LISTED) }} more</li>
        </ul>
      </details>
    </div>
  </div>
</template>
