<script setup lang="ts">
// The records of a source, with a box to include or leave out each one. Only the rows in
// view are drawn, so a source of many records stays responsive: a row of the record table
// (`tableRecord`) is made only for a record in view.
import { computed, onMounted, onUnmounted, ref } from 'vue';
import type { InputRole, SequenceKind } from 'losat/domain';
import type { DraftSource, SearchDraft } from '../application/draft';
import { recordsWithText, tableRecord, type DatasetRecord } from '../domain/dataset';
import { looksLikeOtherKind } from '../domain/sequence-kind';
import { formatCount } from './format';

const props = defineProps<{
  draft: SearchDraft;
  role: InputRole;
  source: DraftSource;
  kind: SequenceKind;
  /** For each record of the table, 1 where another record has its ID (`duplicateMarks`). */
  duplicates: Uint8Array;
  testid: string;
}>();

// Narrow screens (the same query as styles.css) give a row two lines: the record, then its
// tags, so that the ID and the tags are not cut off.
const NARROW = '(max-width: 800px)';
const ROW_PX = { wide: 30, narrow: 52 } as const;
const VISIBLE_ROWS = 10;
const SPARE_ROWS = 6;

const narrow = ref(false);
let narrowQuery: MediaQueryList | undefined;
const onNarrow = (event: MediaQueryListEvent) => (narrow.value = event.matches);
onMounted(() => {
  narrowQuery = window.matchMedia(NARROW);
  narrow.value = narrowQuery.matches;
  narrowQuery.addEventListener('change', onNarrow);
});
onUnmounted(() => narrowQuery?.removeEventListener('change', onNarrow));
const rowPx = computed(() => (narrow.value ? ROW_PX.narrow : ROW_PX.wide));

const filter = ref('');
const scrollTop = ref(0);
const table = computed(() => props.source.base?.records);
const excluded = computed(() => new Set(props.source.excluded));
const refused = computed(() => (props.source.check?.state === 'refused' ? props.source.check.record : undefined));
/** The records that the filter shows: every record of the table (no list is made), or the indices of those it finds. */
const shown = computed<{ readonly length: number; readonly indices?: Uint32Array }>(() => {
  if (table.value === undefined) return { length: 0 };
  const text = filter.value.trim().toLowerCase();
  if (text === '') return { length: table.value.count };
  const indices = recordsWithText(table.value, text);
  return { length: indices.length, indices };
});
const viewportPx = computed(() => Math.max(1, Math.min(shown.value.length, VISIBLE_ROWS)) * rowPx.value);
const first = computed(() => Math.max(0, Math.floor(scrollTop.value / rowPx.value) - SPARE_ROWS));
const rows = computed(() => {
  const records = table.value;
  const { length, indices } = shown.value;
  const made: DatasetRecord[] = [];
  if (records === undefined) return made;
  const last = Math.min(length, first.value + VISIBLE_ROWS + 2 * SPARE_ROWS);
  for (let k = first.value; k < last; k++) made.push(tableRecord(records, indices === undefined ? k : indices[k]!));
  return made;
});

function setShown(included: boolean): void {
  const { length, indices } = shown.value;
  props.draft.setIncluded(
    props.role,
    props.source.key,
    indices === undefined ? Array.from({ length }, (_, i) => i) : Array.from(indices),
    included,
  );
}

function toggle(index: number, event: Event): void {
  props.draft.setIncluded(props.role, props.source.key, [index], (event.target as HTMLInputElement).checked);
}
</script>

<template>
  <div class="record-list" :data-testid="`${testid}-records`">
    <div class="record-tools">
      <label>
        <span class="visually-hidden">Find records by ID</span>
        <input v-model="filter" type="search" placeholder="Find by ID" :data-testid="`${testid}-filter`" />
      </label>
      <button type="button" :data-testid="`${testid}-include-shown`" @click="setShown(true)">Include shown</button>
      <button type="button" :data-testid="`${testid}-exclude-shown`" @click="setShown(false)">Exclude shown</button>
      <span class="muted">{{ formatCount(shown.length) }} shown</span>
    </div>
    <div
      class="record-viewport"
      :style="{ height: `${viewportPx}px` }"
      @scroll="scrollTop = ($event.target as HTMLElement).scrollTop"
    >
      <div class="record-spacer" :style="{ height: `${shown.length * rowPx}px` }">
        <div
          v-for="(record, i) in rows"
          :key="record.index"
          class="record-row"
          :class="{ excluded: excluded.has(record.index), refused: refused === record.index, 'two-lines': narrow }"
          :style="{ top: `${(first + i) * rowPx}px`, height: `${rowPx}px` }"
        >
          <input
            type="checkbox"
            :checked="!excluded.has(record.index)"
            :aria-label="`Include record ${record.index + 1}, ${record.id}`"
            :data-testid="`${testid}-record-${record.index}`"
            @change="toggle(record.index, $event)"
          />
          <span class="record-number">#{{ record.index + 1 }}</span>
          <span class="record-id" :title="record.id">{{ record.id }}</span>
          <span class="record-length">{{ formatCount(record.length) }}</span>
          <span class="record-tags">
            <span v-if="duplicates[record.index] === 1" class="badge">same ID</span>
            <span v-if="looksLikeOtherKind(record.kind, kind)" class="badge warn">
              {{ kind === 'nucleotide' ? 'protein?' : 'nucleotide?' }}
            </span>
            <span v-if="refused === record.index" class="badge error" :data-testid="`${testid}-refused-tag`">refused</span>
          </span>
        </div>
      </div>
    </div>
  </div>
</template>
