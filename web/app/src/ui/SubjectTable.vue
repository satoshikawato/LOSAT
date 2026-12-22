<script setup lang="ts">
// The Descriptions: the subjects of the selected query (docs/web/results_columns.md "Subject
// 一覧"), in the columns of NCBI's "Sequences producing significant alignments"
// (docs/web/ncbi_ui_mapping.md "Descriptions"): the title of the subject's outfmt 0 heading, the
// values that NCBI's table gives it, as the engine wrote them (a subject without a row in NCBI's
// table has cells empty to the eye, which say why in their title and to screen readers), its
// length, and its ID last (NCBI's Accession). Sorting uses the engine's numbers; ties keep the
// engine's order.
import { computed, onMounted, onUnmounted, ref, watch } from 'vue';
import type { ResultsBrowser, ResultsState, SubjectEntry } from '../application/results';
import { headingTitle } from '../domain/outfmt0';
import type { SubjectSortKey } from '../domain/result-index';
import { headerPieces, widestTexts } from './column-width';
import { formatCount } from './format';
import { SORT_MARKS } from './sort-mark';
import SortButton from './SortButton.vue';
import { focusPressed } from './useSideScroll';
import VirtualRows from './VirtualRows.vue';

const props = defineProps<{ results: ResultsBrowser; state: ResultsState }>();
const ROW_PX = 28;
const MAX_ROWS = 10;
const selectedPosition = computed(() => props.state.subjects.findIndex((subject) => subject.sIdx === props.state.sIdx));
const unit = computed(() => props.state.loaded?.units.subject ?? '');
const scroller = ref<HTMLElement>();
const band = ref<HTMLElement>();
const gutter = ref(0);

function sortBy(key: SubjectSortKey, descending: boolean): void {
  props.results.setSubjectSort({ key, descending });
}

// The descriptions are read from outfmt 0 for the subjects in view (and a screenful more).
watch(
  () => [props.state.subjects, props.state.qIdx, props.state.round] as const,
  ([subjects]) => props.results.requestHeadings(subjects.slice(0, 3 * MAX_ROWS).map((subject) => subject.sIdx)),
  { immediate: true },
);
function onScroll(position: number): void {
  props.results.requestHeadings(props.state.subjects.slice(position, position + 2 * MAX_ROWS).map((s) => s.sIdx));
}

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

/**
 * The columns of numbers and the Subject ID are as wide as the widest of their texts in the list
 * (the subjects listed for the chosen query and round, after the filters; the Subject ID since W4b
 * screen review L8): the cells' values as the rows show them, and the pieces of the header that stay whole (its words; for a header that sorts, its last word with
 * either sort mark, so that a sort does not move the columns). Each column is measured in a hidden
 * copy of the header's labels and of a row's cells, at their type, from the longest texts by their
 * count of letters (widestTexts), plus 1 px. A canvas cannot measure them: it has no tabular digits
 * ("1100" is 26 px there and 36 px in the cells, in Chromium). The Subject ID column is held within
 * 10ch and 24ch in styles.css (a longer ID ends in an ellipsis and has its title); a number is never
 * cut, so the table scrolls sideways where the numbers do not fit. On a wide screen the columns of
 * numbers keep their former widths in ch as minimums (styles.css). The Description has the rest.
 * The list is measured when its texts can change (a run opened, a query or round chosen, filters,
 * a sort), not when a subject or an HSP is chosen in it.
 */
const MEASURED: readonly (readonly [field: string, text: (subject: SubjectEntry) => string | undefined])[] = [
  ['order', (subject) => String(subject.order)],
  ...SCORE_CELLS.map(([field, key]) => [field, (subject: SubjectEntry) => subject.values?.text?.[key]] as const),
  ['length', (subject) => formatCount(subject.length)],
  ['sseqid', (subject) => subject.first.sseqid],
];
const MARKS = [SORT_MARKS.ascending, SORT_MARKS.descending];
const widths = ref<Record<string, string>>({});
/** The table was hidden (`v-show`) when it was to be measured: it is measured when it is shown. */
let unmeasured = false;
function measureColumns(): void {
  const element = scroller.value;
  if (element === undefined) return;
  unmeasured = element.getClientRects().length === 0;
  if (unmeasured) return;
  const probe = document.createElement('div');
  probe.className = 'column-probe';
  probe.setAttribute('aria-hidden', 'true');
  const head = probe.appendChild(document.createElement('div'));
  head.className = 'table-head';
  const row = probe.appendChild(document.createElement('div'));
  row.className = 'table-row';
  const add = (parent: HTMLElement, text: string, num: boolean): HTMLElement => {
    const span = parent.appendChild(document.createElement('span'));
    if (num) span.className = 'num';
    span.textContent = text;
    return span;
  };
  const spans = MEASURED.map(([field, text]) => {
    const header = element.querySelector<HTMLElement>(`.table-head > [data-col="${field}"]`);
    const label = header === null ? [] : headerPieces(headerLabel(header), header.querySelector('.sort-button') === null ? [] : MARKS);
    return [
      field,
      [...label.map((piece) => add(head, piece, false)), ...widestTexts(props.state.subjects, text).map((value) => add(row, value, field !== 'sseqid'))],
    ] as const;
  });
  element.append(probe);
  const measured = Object.fromEntries(
    spans.map(([field, list]) => [`--w-${field}`, `${Math.ceil(Math.max(0, ...list.map((span) => span.getBoundingClientRect().width))) + 1}px`]),
  );
  probe.remove();
  widths.value = measured;
}
/** A header's label as it reads, without its sort mark (aria-hidden). */
function headerLabel(header: HTMLElement): string {
  const copy = header.cloneNode(true) as HTMLElement;
  for (const hidden of copy.querySelectorAll('[aria-hidden="true"]')) hidden.remove();
  return copy.textContent ?? '';
}
let observer: ResizeObserver | undefined;
onMounted(() => {
  measureColumns();
  // The heading's band is shown and hidden with the table, and the columns' widths cannot change
  // its size (they could change the table's box, which would end the observer's frame with
  // undelivered notifications).
  observer = new ResizeObserver(() => {
    if (unmeasured) measureColumns();
  });
  if (band.value !== undefined) observer.observe(band.value);
  // A face of Inter that arrives later changes the texts' widths.
  document.fonts.addEventListener('loadingdone', measureColumns);
});
onUnmounted(() => {
  observer?.disconnect();
  document.fonts.removeEventListener('loadingdone', measureColumns);
});
watch(
  [() => props.state.loaded, () => props.state.qIdx, () => props.state.round, () => props.state.filters, () => props.state.subjectSort],
  measureColumns,
  { flush: 'post' },
);

function description(sIdx: number, inOutfmt0: boolean): string {
  if (!inOutfmt0) return 'not in outfmt 0';
  const heading = props.state.headings.get(sIdx);
  return heading === undefined ? '…' : headingTitle(heading);
}
</script>

<template>
  <div class="result-table subject-table" data-testid="subject-table">
    <div ref="band" class="tool-band">
      <h3>
        Sequences producing significant alignments
        <span class="muted small" data-testid="subject-count">{{ formatCount(state.subjects.length) }} shown</span>
      </h3>
    </div>
    <div
      ref="scroller"
      class="table-scroll"
      role="grid"
      aria-label="Subjects"
      :aria-rowcount="state.subjects.length + 1"
      :style="{ '--row-gutter': `${gutter}px`, ...widths }"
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
        :count="state.subjects.length"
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
            v-for="subject in [state.subjects[position]!]"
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
