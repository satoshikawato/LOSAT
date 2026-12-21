<script setup lang="ts">
// A FASTA file of the Descriptions or of the Candidates tab (fasta-files.ts): while one is written, what it does, how far
// it is, and its Cancel, in both places, as the next file waits for it; then its result where it was asked: its name,
// size and count, the HSPs that it does not have and why, and the sequences that a record's end cut.
import { computed, onBeforeUpdate, onUpdated, ref } from 'vue';
import type { CandidatesState, NotWritten } from '../application/candidates';
import type { Interval } from '../domain/coordinates';
import { savedText, type FastaFiles } from './fasta-files';
import { formatCount, formatCounted } from './format';
import LosatLoader from './LosatLoader.vue';

const props = defineProps<{ files: FastaFiles; state: CandidatesState; place: string }>();
/** The focus was on Cancel, which left: the parent moves it to its download button (WA2-AX-04). */
const emit = defineEmits<{ 'focus-lost': [] }>();
const root = ref<HTMLElement>();
/** The items of a list that are shown; the rest are counted. */
const LISTED = 20;

const phase = props.files.phase;
const far = computed(() => {
  const { busy, progress } = props.state;
  if (progress === undefined) return undefined;
  return `${formatCount(progress.read)} of ${formatCounted(progress.records, busy === 'sequences' ? 'record' : 'HSP')}`;
});
const result = computed(() => (props.files.asked.value?.place === props.place ? props.files.asked.value.result : undefined));
const summary = computed(() => (result.value?.ok ? result.value.summary : undefined));
const problem = computed(() => (result.value?.ok === false && !result.value.cancelled ? result.value.message : undefined));
const clipped = computed(() => (summary.value?.output === 'sequences' ? summary.value.clipped : []));
const notes = computed(() => (summary.value?.output === 'sequences' ? summary.value.notes : []));

const hspsText = (hsps: readonly string[]) =>
  `${hsps.length === 1 ? 'HSP' : 'HSPs'} ${hsps.slice(0, LISTED).join(', ')}${hsps.length > LISTED ? ` and ${formatCount(hsps.length - LISTED)} more` : ''}`;
const placeOf = ({ runNumber, round, hsps }: Pick<NotWritten, 'runNumber' | 'round' | 'hsps'>) =>
  `Run ${runNumber}, ${round === 0 ? '' : `round ${round}, `}${hspsText(hsps)}`;
const range = ({ from, to }: Interval) => `${from} to ${to}`;

const hasFocus = () => root.value?.contains(document.activeElement) === true;
let focusInside = false;
onBeforeUpdate(() => (focusInside = hasFocus()));
onUpdated(() => {
  if (focusInside && !hasFocus() && (document.activeElement === null || document.activeElement === document.body)) emit('focus-lost');
});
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
    <div v-else-if="summary" data-testid="fasta-summary" :data-output="summary.output">
      <p data-testid="fasta-saved">{{ savedText(summary) }}</p>
      <template v-if="summary.notWritten.length > 0">
        <p>Not written:</p>
        <ul>
          <li v-for="(entry, i) in summary.notWritten.slice(0, LISTED)" :key="i" data-testid="fasta-not-written">{{ placeOf(entry) }}: {{ entry.reason }}</li>
          <li v-if="summary.notWritten.length > LISTED" class="muted">and {{ formatCount(summary.notWritten.length - LISTED) }} more</li>
        </ul>
      </template>
      <template v-if="clipped.length > 0">
        <p>Shorter than asked, as the sequence ends there:</p>
        <ul>
          <li v-for="(clip, i) in clipped.slice(0, LISTED)" :key="i" data-testid="fasta-clipped">
            {{ clip.name }} ({{ placeOf(clip) }}): {{ range(clip.actual) }} of {{ formatCount(clip.recordLength) }}&nbsp;{{ clip.unit }}, asked
            {{ range(clip.requested) }}
          </li>
          <li v-if="clipped.length > LISTED" class="muted">and {{ formatCount(clipped.length - LISTED) }} more</li>
        </ul>
      </template>
      <ul v-if="notes.length > 0">
        <li v-for="(note, i) in notes.slice(0, LISTED)" :key="i" data-testid="fasta-note">{{ note }}</li>
        <li v-if="notes.length > LISTED" class="muted">and {{ formatCount(notes.length - LISTED) }} more</li>
      </ul>
    </div>
  </div>
</template>
