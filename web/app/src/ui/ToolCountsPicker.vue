<script setup lang="ts">
// Shared counts-file picker row used by WindowMasker Convert (-in) and Mask (-ustat): the row's name and its control.
// The name labels the select when there is one; else it names the "Choose file…" button with the button's own words,
// so that no label points to a control that is not there. Until the browser's saved counts have been read, the row says
// so with the counts line's words, and it says why when they could not be read, with Try again, as a section of the
// alignments that could not be read does (`CountsListRead`, in data-saved-counts too); before, a row still reading looked
// like one with nothing saved (WUX-WMF-USTAT).
import { computed, ref } from 'vue';
import type { SessionCountsEntry } from '../application/coordinator';
import type { CountsListRead } from '../application/counts';
import type { ToolCountsChoice } from '../application/tool-draft';
import { COUNTS_HOST, countsName } from '../domain/counts';
import type { SavedCountsEntry } from '../ports/counts';
import { formatBytes } from './format';
import LosatLoader from './LosatLoader.vue';
import OptionName from './OptionName.vue';
import { useKeepFocus } from './useKeepFocus';

const props = defineProps<{
  prefix: 'convert' | 'ustat';
  flag: '-in' | '-ustat';
  source: ToolCountsChoice;
  sessionCounts: readonly SessionCountsEntry[];
  savedCounts: readonly SavedCountsEntry[];
  savedCountsRead: CountsListRead;
  fileAriaLabel: string;
}>();

const emit = defineEmits<{
  'select-session': [entry: SessionCountsEntry];
  'select-saved': [entry: SavedCountsEntry];
  'choose-file': [file: File];
  clear: [];
  /** "Try again" after a failed read of the saved counts. */
  'read-again': [];
}>();

const pick = ref<HTMLElement | null>(null);
const fileInput = ref<HTMLInputElement | null>(null);
const select = ref<HTMLSelectElement | null>(null);
const chooseButton = ref<HTMLButtonElement | null>(null);
const hasCounts = computed(() => props.sessionCounts.length > 0 || props.savedCounts.length > 0);
/**
 * A control of the row that goes as it changes takes the focus with it: Try again as the saved counts are read again,
 * at its press or at another's (a save, a Delete or a download that ends, in this tab or another), Clear as the choice
 * goes, the select as the last counts go. The focus goes to the row's control (WA2-AX-04), not to the page, as the
 * counts line hands it to its box.
 */
useKeepFocus(pick, () => (select.value ?? chooseButton.value)?.focus());

function selectValue(choice: ToolCountsChoice): string {
  if (choice.kind === 'session') return `session:${choice.runId}:${choice.key}`;
  if (choice.kind === 'saved') return `saved:${choice.taxid}`;
  return '';
}

function onSelectChange(value: string): void {
  if (value === '') {
    emit('clear');
    return;
  }
  const sessionMatch = props.sessionCounts.find((entry) => `session:${entry.runId}:${entry.key}` === value);
  if (sessionMatch !== undefined) {
    emit('select-session', sessionMatch);
    return;
  }
  const savedMatch = props.savedCounts.find((entry) => `saved:${entry.taxid}` === value);
  if (savedMatch !== undefined) emit('select-saved', savedMatch);
}

function onFileChange(event: Event): void {
  const target = event.target as HTMLInputElement;
  const file = target.files?.[0];
  if (file !== undefined) emit('choose-file', file);
  target.value = '';
}
</script>

<template>
  <label v-if="hasCounts" class="param-label" :for="`wm-${prefix}-select`">Counts file <OptionName class="flag" :name="flag" /></label>
  <span v-else :id="`wm-${prefix}-label`" class="param-label">Counts file <OptionName class="flag" :name="flag" /></span>
  <div ref="pick" class="param-control wm-counts-pick" :data-testid="`wm-${prefix}-pick`" :data-saved-counts="savedCountsRead.state">
    <span v-if="hasCounts" class="select-clip">
      <select
        :id="`wm-${prefix}-select`"
        ref="select"
        :value="selectValue(source)"
        :data-testid="`wm-${prefix}-select`"
        @change="onSelectChange(($event.target as HTMLSelectElement).value)"
      >
        <option value="">Choose a counts file…</option>
        <option v-for="entry in sessionCounts" :key="`session:${entry.runId}:${entry.key}`" :value="`session:${entry.runId}:${entry.key}`">
          Run {{ entry.runNumber }}: {{ entry.name }} ({{ formatBytes(entry.size) }})
        </option>
        <option v-for="entry in savedCounts" :key="`saved:${entry.taxid}`" :value="`saved:${entry.taxid}`">
          {{ countsName(entry.taxid) }} ({{ entry.origin === 'made' ? 'made in this browser' : COUNTS_HOST }}, {{ entry.date }}, {{ formatBytes(entry.size) }})
        </option>
      </select>
    </span>
    <button
      :id="`wm-${prefix}-choose`"
      ref="chooseButton"
      type="button"
      :aria-labelledby="hasCounts ? undefined : `wm-${prefix}-choose wm-${prefix}-label`"
      :data-testid="`wm-${prefix}-choose`"
      @click="fileInput?.click()"
    >
      Choose file…
    </button>
    <input
      ref="fileInput"
      class="visually-hidden"
      type="file"
      tabindex="-1"
      aria-hidden="true"
      :aria-label="fileAriaLabel"
      :data-testid="`wm-${prefix}-file`"
      @change="onFileChange"
    />
    <span v-if="source.kind !== 'none'" class="file-name" :data-testid="`wm-${prefix}-chosen`">
      <span>
        {{ source.name }} ({{ formatBytes(source.size) }})<template v-if="source.kind === 'session'">, from run {{ source.runNumber }}</template><template v-else-if="source.kind === 'saved'">, saved for taxonomy ID {{ source.taxid }}</template>
      </span>
      <button type="button" class="link" :data-testid="`wm-${prefix}-clear`" @click="emit('clear')">Clear</button>
    </span>
    <span v-if="savedCountsRead.state === 'reading'" class="hint" :data-testid="`wm-${prefix}-saved-note`"><LosatLoader />Looking for saved counts…</span>
    <span v-else-if="savedCountsRead.state === 'failed'" class="error" :data-testid="`wm-${prefix}-saved-note`"
      >{{ savedCountsRead.message }}
      <button type="button" class="link" :data-testid="`wm-${prefix}-saved-retry`" @click="emit('read-again')">Try again</button></span
    >
  </div>
</template>
