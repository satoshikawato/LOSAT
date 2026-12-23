<script setup lang="ts">
// The Descriptions: the subjects of the selected query (docs/web/results_columns.md "Subject
// 一覧"), in the columns of NCBI's "Sequences producing significant alignments"
// (docs/web/ncbi_ui_mapping.md "Descriptions"): the title of the subject's outfmt 0 heading, the
// values that NCBI's table gives it, as the engine wrote them (a subject without a row in NCBI's
// table has cells empty to the eye, which say why in their title and to screen readers; a query
// without letters has Query Cover N/A, as NCBI's tabular qcovs, and no number to sort by), its
// length, and its ID last (NCBI's Accession). Sorting uses the engine's numbers; ties keep the
// engine's order.
import { computed, onMounted, ref, watch } from 'vue';
import type { OccurrenceEntry, ResultsBrowser, ResultsState } from '../application/results';
import { headingTitle } from '../domain/outfmt0';
import type { SubjectSortKey } from '../domain/result-index';
import { formatCount } from './format';
import SortButton from './SortButton.vue';
import { focusPressed } from './useSideScroll';
import VirtualRows from './VirtualRows.vue';

const props = defineProps<{
  results: ResultsBrowser;
  state: ResultsState;
  /** psiblast's PHI-BLAST round: the pattern occurrence whose description table this is (NCBI's outfmt 0 has one each). */
  occurrence?: OccurrenceEntry;
}>();
const ROW_PX = 28;
const MAX_ROWS = 10;
const subjects = computed(() => props.occurrence?.subjects ?? props.state.subjects);
const selectedPosition = computed(() => subjects.value.findIndex((subject) => subject.sIdx === props.state.sIdx));
const unit = computed(() => props.state.loaded?.units.subject ?? '');
const scroller = ref<HTMLElement>();
const gutter = ref(0);

function sortBy(key: SubjectSortKey, descending: boolean): void {
  props.results.setSubjectSort({ key, descending });
}

// The descriptions are read from outfmt 0 for the subjects in view (and a screenful more).
watch(
  () => [subjects.value, props.state.qIdx, props.state.round] as const,
  ([subjects]) => props.results.requestHeadings(subjects.slice(0, 3 * MAX_ROWS).map((subject) => subject.sIdx)),
  { immediate: true },
);
function onScroll(position: number): void {
  props.results.requestHeadings(subjects.value.slice(position, position + 2 * MAX_ROWS).map((s) => s.sIdx));
}

/**
 * The Subject ID column is as wide as its longest value at the table's type (within 10ch and 24ch
 * in styles.css; a longer ID ends in an ellipsis and has its title), so that the Description has
 * the spare width (W4b screen review L8). Only the longest IDs by their count of letters are
 * measured.
 */
const idWidth = ref<string>();
let measurer: CanvasRenderingContext2D | null | undefined;
function measureIds(): void {
  const element = scroller.value;
  if (element === undefined) return;
  measurer ??= document.createElement('canvas').getContext('2d');
  if (measurer === null) return;
  const shown = subjects.value;
  let longest = 0;
  for (const subject of shown) longest = Math.max(longest, subject.first.sseqid.length);
  const style = getComputedStyle(element);
  measurer.font = `${style.fontStyle} ${style.fontWeight} ${style.fontSize} ${style.fontFamily}`;
  let width = 0;
  let measured = 0;
  for (const subject of shown) {
    if (subject.first.sseqid.length < longest - 4) continue;
    width = Math.max(width, measurer.measureText(subject.first.sseqid).width);
    if (++measured === 64) break;
  }
  idWidth.value = `${Math.ceil(width) + 1}px`;
}
onMounted(measureIds);
watch(subjects, measureIds, { flush: 'post' });

/** The cells of the values of NCBI's table: the `data-field` of each and its value in `text`. */
const SCORE_CELLS = [
  ['maxscore', 'max_score'],
  ['totalscore', 'total_score'],
  ['querycover', 'query_cover'],
  ['evalue', 'e_value'],
  ['pident', 'percent_identity'],
] as const;
/** The title of those cells, and their words for screen readers, where NCBI's table has no row for the subject (`text` null). */
const NO_ROW = "No value: NCBI's table writes no row for this subject.";

function description(sIdx: number, inOutfmt0: boolean): string {
  if (!inOutfmt0) return 'not in outfmt 0';
  const heading = props.state.headings.get(sIdx);
  return heading === undefined ? '…' : headingTitle(heading);
}
</script>

<template>
  <div class="result-table subject-table" data-testid="subject-table" :data-occurrence="occurrence?.occurrence">
    <div class="tool-band">
      <h3>
        Sequences producing significant alignments
        <!-- The space after the caption is written out: Vue drops the whitespace between two elements on separate lines. -->
        <template v-if="occurrence !== undefined"
          ><span data-testid="subject-occurrence"
            >for pattern occurrence {{ occurrence.occurrence
            }}<template v-if="occurrence.position !== undefined"> at position {{ occurrence.position }}</template></span
          >{{ ' ' }}</template
        >
        <span class="muted small" data-testid="subject-count">{{ formatCount(subjects.length) }} shown</span>
      </h3>
    </div>
    <p v-if="occurrence !== undefined && occurrence.total === 0" class="muted small" data-testid="subject-none">
      No hits found for this pattern occurrence.
    </p>
    <div
      ref="scroller"
      class="table-scroll"
      role="grid"
      :aria-label="occurrence === undefined ? 'Subjects' : `Subjects, pattern occurrence ${occurrence.occurrence}`"
      :aria-rowcount="subjects.length + 1"
      :style="{ '--row-gutter': `${gutter}px`, '--id-width': idWidth }"
    >
      <div class="table-head subject-grid" role="row" aria-rowindex="1">
        <SortButton class="num-head" data-col="order" label="#" sort-key="order" :sort="state.subjectSort" scope="subject" @sort="sortBy" />
        <span data-col="description" role="columnheader">Description</span>
        <SortButton
          class="num-head"
          data-col="maxscore"
          label="Max Score"
          sort-key="max_score"
          :sort="state.subjectSort"
          scope="subject"
          first-descending
          @sort="sortBy"
        />
        <SortButton
          class="num-head"
          data-col="totalscore"
          label="Total Score"
          sort-key="total_score"
          :sort="state.subjectSort"
          scope="subject"
          first-descending
          @sort="sortBy"
        />
        <SortButton
          class="num-head"
          data-col="querycover"
          label="Query Cover"
          sort-key="query_cover"
          :sort="state.subjectSort"
          scope="subject"
          first-descending
          @sort="sortBy"
        />
        <SortButton class="num-head" data-col="evalue" label="E value" sort-key="e_value" :sort="state.subjectSort" scope="subject" @sort="sortBy" />
        <SortButton
          class="num-head"
          data-col="pident"
          label="Per. Ident"
          sort-key="percent_identity"
          :sort="state.subjectSort"
          scope="subject"
          first-descending
          @sort="sortBy"
        />
        <SortButton
          class="num-head"
          data-col="length"
          :label="`Length (${unit})`"
          sort-key="length"
          :sort="state.subjectSort"
          scope="subject"
          first-descending
          @sort="sortBy"
        />
        <span data-col="sseqid" role="columnheader">Subject ID</span>
      </div>
      <VirtualRows
        :count="subjects.length"
        :row-px="ROW_PX"
        :max-rows="MAX_ROWS"
        :reveal="selectedPosition"
        :reveal-key="`${state.runId}:${state.qIdx}:${state.round ?? 0}:${state.sIdx}`"
        :order-key="`${state.subjectSort.key}:${state.subjectSort.descending}`"
        kind="grid"
        testid="subject-list"
        @scroll="onScroll(Math.floor(($event.target as HTMLElement).scrollTop / ROW_PX))"
        @gutter="gutter = $event"
      >
        <template #row="{ position, tabindex }">
          <div
            v-for="subject in [subjects[position]!]"
            :key="subject.sIdx"
            role="row"
            :aria-rowindex="position + 2"
            :aria-selected="subject.sIdx === state.sIdx"
            :tabindex="tabindex"
            class="table-row subject-grid"
            :class="{ selected: subject.sIdx === state.sIdx }"
            :data-testid="`subject-row-${subject.sIdx}`"
            :data-order="subject.order"
            @mousedown="focusPressed"
            @click="results.selectSubject(subject.sIdx)"
          >
            <span role="gridcell" class="num" data-field="order" :title="String(subject.order)">{{ subject.order }}</span>
            <span
              role="gridcell"
              :class="{ muted: !subject.inOutfmt0 }"
              :title="description(subject.sIdx, subject.inOutfmt0)"
              data-field="description"
              >{{ description(subject.sIdx, subject.inOutfmt0) }}</span
            >
            <span
              v-for="[field, key] in SCORE_CELLS"
              :key="field"
              role="gridcell"
              class="num"
              :data-field="field"
              :title="subject.values?.text === null ? NO_ROW : subject.values?.text?.[key]"
              >{{ subject.values?.text?.[key] }}<span v-if="subject.values?.text === null" class="visually-hidden">{{ NO_ROW }}</span></span
            >
            <span role="gridcell" class="num" data-field="length" :title="formatCount(subject.length)">{{ formatCount(subject.length) }}</span>
            <span role="gridcell" :title="subject.first.sseqid" data-field="sseqid">{{ subject.first.sseqid }}</span>
          </div>
        </template>
      </VirtualRows>
    </div>
  </div>
</template>
