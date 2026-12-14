<script setup lang="ts">
// The view filters (ViewState, design §11.2): they change what the lists and the dot plot
// show, never the search, and never the compatibility outputs. The E value and bit score
// filters compare the values that the lists show (docs/web/results_columns.md).
import { ref, watch } from 'vue';
import type { ResultsBrowser } from '../application/results';
import type { ViewFilters } from '../domain/result-index';

const props = defineProps<{ results: ResultsBrowser; filters: ViewFilters }>();

const evalue = ref('');
const bits = ref('');
const subject = ref('');
const problem = ref('');

// The boxes show the filters in force, also when this form is drawn again for the same run (the
// results tab shown again, the run opened again). A number keeps the text typed for it. Each box
// follows its own filter only: the boxes apply on Filter, Enter and Reset, so text typed in one and
// not applied yet stays while another filter changes ("With hits only", the query filter).
watch(
  () => props.filters.maxEValue,
  (maxEValue) => {
    if (typed(evalue.value) !== maxEValue) evalue.value = maxEValue === undefined ? '' : String(maxEValue);
  },
  { immediate: true },
);
watch(
  () => props.filters.minBitScore,
  (minBitScore) => {
    if (typed(bits.value) !== minBitScore) bits.value = minBitScore === undefined ? '' : String(minBitScore);
  },
  { immediate: true },
);
watch(
  () => props.filters.subjectText,
  (subjectText) => {
    subject.value = subjectText ?? '';
  },
  { immediate: true },
);

/** The number that a box's text gives, if any. */
function typed(text: string): number | undefined {
  const trimmed = text.trim();
  const value = Number(trimmed);
  return trimmed === '' || !Number.isFinite(value) ? undefined : value;
}

/** A number typed in a filter; empty means no filter. */
function number(text: string, name: string): number | undefined | null {
  const trimmed = text.trim();
  if (trimmed === '') return undefined;
  const value = Number(trimmed);
  if (!Number.isFinite(value)) {
    problem.value = `${name} must be a number, such as 1e-5 or 50.`;
    return null;
  }
  return value;
}

function apply(): void {
  problem.value = '';
  const maxEValue = number(evalue.value, 'E value');
  const minBitScore = number(bits.value, 'Bit score');
  if (maxEValue === null || minBitScore === null) return;
  const text = subject.value.trim();
  const next: ViewFilters = {
    ...(props.filters.queriesWithHitsOnly === undefined ? {} : { queriesWithHitsOnly: props.filters.queriesWithHitsOnly }),
    ...(props.filters.queryText === undefined ? {} : { queryText: props.filters.queryText }),
    ...(maxEValue === undefined ? {} : { maxEValue }),
    ...(minBitScore === undefined ? {} : { minBitScore }),
    ...(text === '' ? {} : { subjectText: text }),
  };
  props.results.setFilters(next);
}

/**
 * Empties every box and drops its message, also text typed and not applied yet: Reset, and "Clear the
 * filters" of the results notice, which then sets the filters itself.
 */
function emptyBoxes(): void {
  evalue.value = '';
  bits.value = '';
  subject.value = '';
  problem.value = '';
}
defineExpose({ emptyBoxes });

function clear(): void {
  emptyBoxes();
  apply();
}
</script>

<template>
  <form class="result-filters" aria-label="Filter Results" data-testid="view-filters" @submit.prevent="apply">
    <h3>Filter Results</h3>
    <div class="filter-fields">
      <label>
        E value ≤
        <input v-model="evalue" type="text" inputmode="decimal" placeholder="any" data-testid="filter-evalue" />
      </label>
      <label>
        Bit score ≥
        <input v-model="bits" type="text" inputmode="decimal" placeholder="any" data-testid="filter-bits" />
      </label>
      <label>
        Subject ID contains
        <input v-model="subject" type="search" placeholder="any" data-testid="filter-subject" />
      </label>
    </div>
    <div class="filter-actions">
      <button type="submit" class="filter-submit" data-testid="filter-apply">Filter</button>
      <button type="button" data-testid="filter-clear" @click="clear">Reset</button>
    </div>
    <p v-if="problem" class="error" role="alert" data-testid="filter-problem">{{ problem }}</p>
  </form>
</template>
