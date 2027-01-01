<script setup lang="ts">
// The queries of the run (its query records, in order), with their subject and HSP counts.
// A run of many queries is drawn a screenful at a time, and is one Tab stop (VirtualRows).
import { computed, ref } from 'vue';
import type { ResultsBrowser, ResultsState } from '../application/results';
import { runInputRecords } from '../domain/run';
import { withUnit } from '../domain/units';
import { formatCount, formatCounted } from './format';
import { usePreferredPlace } from './keep-in-place';
import VirtualRows from './VirtualRows.vue';

const props = defineProps<{ results: ResultsBrowser; state: ResultsState }>();
const ROW_PX = 30;
const selectedPosition = computed(() => props.state.queries.findIndex((query) => query.qIdx === props.state.qIdx));
const unit = computed(() => props.state.loaded?.units.query ?? '');
const total = computed(() => (props.state.loaded === undefined ? 0 : runInputRecords(props.state.loaded.run, 'query').count));

// The list keeps its place, not the row that a key is pressed on: a row that the list scrolls back into view as it is chosen
// moves in the list, and the page stays.
const picker = ref<HTMLElement | null>(null);
usePreferredPlace({ region: () => picker.value, anchor: () => picker.value });

function setText(event: Event): void {
  const queryText = (event.target as HTMLInputElement).value;
  props.results.setFilters({ ...props.state.filters, queryText });
}

function setHitsOnly(event: Event): void {
  props.results.setFilters({ ...props.state.filters, queriesWithHitsOnly: (event.target as HTMLInputElement).checked });
}
</script>

<template>
  <div ref="picker" class="query-picker">
    <h3>Results for</h3>
    <div class="record-tools">
      <label>
        <span class="visually-hidden">Find queries by ID</span>
        <input
          type="search"
          placeholder="Find by ID"
          :value="state.filters.queryText ?? ''"
          data-testid="query-filter"
          @input="setText"
        />
      </label>
      <label class="inline">
        <input type="checkbox" :checked="state.filters.queriesWithHitsOnly ?? false" data-testid="filter-hits-only" @change="setHitsOnly" />
        With hits only
      </label>
    </div>
    <p class="muted small" data-testid="query-count">{{ formatCount(state.queries.length) }} of {{ formatCount(total) }} queries</p>
    <VirtualRows
      :count="state.queries.length"
      :row-px="ROW_PX"
      :max-rows="8"
      :reveal="selectedPosition"
      :reveal-key="`${state.runId}:${state.qIdx}`"
      label="Queries"
      testid="query-list"
    >
      <template #row="{ position, tabindex }">
        <button
          type="button"
          :tabindex="tabindex"
          class="pick-row"
          :class="{ selected: state.queries[position]!.qIdx === state.qIdx, empty: state.queries[position]!.hsps === 0 }"
          :aria-pressed="state.queries[position]!.qIdx === state.qIdx"
          :data-testid="`query-row-${state.queries[position]!.qIdx}`"
          :title="state.queries[position]!.id"
          @click="results.selectQuery(state.queries[position]!.qIdx)"
        >
          <span class="record-number">#{{ state.queries[position]!.qIdx + 1 }}</span>
          <span class="record-id">{{ state.queries[position]!.id }}</span>
          <span class="pick-meta">
            {{ withUnit(formatCount(state.queries[position]!.length), unit) }} ·
            <template v-if="state.queries[position]!.hsps === 0">no hits</template>
            <template v-else
              >{{ formatCounted(state.queries[position]!.subjects, 'subject') }}, {{ formatCounted(state.queries[position]!.hsps, 'HSP') }}</template
            >
          </span>
        </button>
      </template>
    </VirtualRows>
  </div>
</template>
