<script setup lang="ts">
// The HSPs of the selected subject in the selected query (docs/web/results_columns.md
// "HSP 一覧"): the fields of each HSP's outfmt 6 row as written, the frames of the record,
// and the orientation that the record's coordinates and frames give. The columns of numbers are as
// wide as the HSPs listed (useColumnWidths), so that no value is cut.
import { computed, ref } from 'vue';
import { sameHsp, type HspEntry, type HspId, type ResultsBrowser, type ResultsState } from '../application/results';
import type { HspSortKey } from '../domain/result-index';
import { formatCount, framesLabel, framesText } from './format';
import { usePreferredPlace } from './keep-in-place';
import SortButton from './SortButton.vue';
import { useColumnWidths, type MeasuredColumn } from './useColumnWidths';
import { focusPressed } from './useSideScroll';
import VirtualRows from './VirtualRows.vue';

const props = defineProps<{ results: ResultsBrowser; state: ResultsState }>();
/** An HSP chosen in the table (after it is selected): the Alignments bring its Range into view. */
const emit = defineEmits<{ chosen: [id: HspId] }>();
const ROW_PX = 28;
const selectedPosition = computed(() =>
  props.state.hsps.findIndex((hsp) => sameHsp(hsp.id, props.state.hsp)),
);
const units = computed(() => props.state.loaded?.units ?? { query: '', subject: '' });
const framed = computed(() => props.state.hsps.some((hsp) => hsp.queryFrame !== undefined || hsp.subjectFrame !== undefined));
/** "Subject frame" (TBLASTN), "Query frame" (BLASTX) or "Frames (q/s)" (TBLASTX): the HSPs of a run have the same frames. */
const framesHead = computed(() => (props.state.hsps[0] === undefined ? '' : (framesLabel(props.state.hsps[0]) ?? '')));
const subject = computed(() => props.state.subjects.find((s) => s.sIdx === props.state.sIdx));
const scroller = ref<HTMLElement | null>(null);
/** The heading, which useColumnWidths watches: shown and hidden with the table, beside the scroller. */
const band = ref<HTMLElement | null>(null);
/** The hidden texts in the cells' and the labels' type that useColumnWidths watches (the last child of the scroller). */
const samples = ref<HTMLElement | null>(null);
const gutter = ref(0);
// The rows keep their place while the reader is at the table, as the notice above the results changes and the subject's
// heading comes above the table: a click chooses the row that the pointer rests on.
usePreferredPlace({ region: () => scroller.value, anchor: () => scroller.value });

function sortBy(key: HspSortKey, descending: boolean): void {
  props.results.setHspSort({ key, descending });
}

function choose(id: HspId): void {
  props.results.selectHsp(id);
  emit('chosen', id);
}

/** The texts of the cells that join two values of the record. */
const range = (start: string | undefined, end: string | undefined) => `${start}–${end}`;

/**
 * The columns of numbers (#, Bit score, E value, Identity, Length, Mismatches, Gap opens, Query,
 * Subject, Frames when shown) are each as wide as the widest of their texts in the HSPs listed and
 * of their headers' words (useColumnWidths): a value is never cut (HSP numbers from 1000 on, long
 * lengths and gap counts, 10-digit coordinates), so the table scrolls sideways where they do not
 * fit. On a wide screen they keep their former widths in ch as minimums (styles.css). The list's
 * texts change when a run is opened, a query, round or subject is chosen, or the filters change.
 * A sort of the HSPs orders the same texts (a header that sorts is measured with either mark), and
 * choosing an HSP of the subject keeps the list (results.ts, selectHsp); the list is rebuilt with
 * the same texts when the subjects are sorted or the subject chosen is chosen again.
 */
const MEASURED: readonly MeasuredColumn<HspEntry>[] = [
  { field: 'rank', text: (hsp) => String(hsp.id.rank + 1), num: true },
  ...(['bitscore', 'evalue', 'pident', 'length', 'mismatch', 'gapopen'] as const).map((field) => ({
    field,
    text: (hsp: HspEntry) => hsp.fields[field],
    num: true,
  })),
  { field: 'query', text: (hsp) => range(hsp.fields.qstart, hsp.fields.qend), num: true },
  { field: 'subject', text: (hsp) => range(hsp.fields.sstart, hsp.fields.send), num: true },
  { field: 'frames', text: (hsp) => framesText(hsp) || undefined, num: true },
];
const widths = useColumnWidths(scroller, band, samples, () => props.state.hsps, MEASURED, [
  () => props.state.loaded,
  () => props.state.qIdx,
  () => props.state.round,
  () => props.state.sIdx,
  () => props.state.filters,
]);
const ORIENTATION: Readonly<Record<HspEntry['orientation'], string>> = {
  forward: 'Forward',
  reverse: 'Reverse',
  unknown: 'Not in the record',
};
</script>

<template>
  <div class="result-table hsp-table" data-testid="hsp-table">
    <h3 ref="band">
      HSPs of {{ subject?.first.sseqid }}
      <span class="muted small" data-testid="hsp-count">{{ formatCount(state.hsps.length) }} shown</span>
    </h3>
    <div
      ref="scroller"
      class="table-scroll"
      role="grid"
      aria-label="HSPs"
      :aria-rowcount="state.hsps.length + 1"
      :style="{ '--row-gutter': `${gutter}px`, ...widths }"
    >
      <div class="table-head hsp-grid" :class="{ framed }" role="row" aria-rowindex="1">
        <SortButton class="num-head" data-col="rank" label="#" sort-key="rank" :sort="state.hspSort" scope="hsp" @sort="sortBy" />
        <SortButton
          class="num-head"
          data-col="bitscore"
          label="Bit score"
          sort-key="bitScore"
          :sort="state.hspSort"
          scope="hsp"
          first-descending
          @sort="sortBy"
        />
        <SortButton class="num-head" data-col="evalue" label="E value" sort-key="eValue" :sort="state.hspSort" scope="hsp" @sort="sortBy" />
        <span class="num-head" data-col="pident" role="columnheader">Identity (%)</span>
        <span class="num-head" data-col="length" role="columnheader">Length</span>
        <span class="num-head" data-col="mismatch" role="columnheader">Mismatches</span>
        <span class="num-head" data-col="gapopen" role="columnheader">Gap opens</span>
        <SortButton
          class="num-head"
          data-col="query"
          :label="`Query (${units.query})`"
          sort-key="qStart"
          :sort="state.hspSort"
          scope="hsp"
          @sort="sortBy"
        />
        <SortButton
          class="num-head"
          data-col="subject"
          :label="`Subject (${units.subject})`"
          sort-key="sStart"
          :sort="state.hspSort"
          scope="hsp"
          @sort="sortBy"
        />
        <span v-if="framed" class="num-head" data-col="frames" role="columnheader">{{ framesHead }}</span>
        <span data-col="orientation" role="columnheader">Orientation</span>
      </div>
      <VirtualRows
        :count="state.hsps.length"
        :row-px="ROW_PX"
        :max-rows="8"
        :reveal="selectedPosition"
        :reveal-key="`${state.runId}:${state.hsp?.qIdx}:${state.hsp?.round}:${state.hsp?.rank}`"
        :order-key="`${state.hspSort.key}:${state.hspSort.descending}`"
        kind="grid"
        testid="hsp-list"
        @gutter="gutter = $event"
      >
        <template #row="{ position, tabindex }">
          <div
            v-for="hsp in [state.hsps[position]!]"
            :key="`${hsp.id.qIdx}:${hsp.id.round}:${hsp.id.rank}`"
            role="row"
            :aria-rowindex="position + 2"
            :aria-selected="position === selectedPosition"
            :tabindex="tabindex"
            class="table-row hsp-grid"
            :class="{ framed, selected: position === selectedPosition }"
            :data-testid="`hsp-row-${hsp.id.qIdx}-${hsp.id.rank}`"
            :data-orientation="hsp.orientation"
            @mousedown="focusPressed"
            @click="choose(hsp.id)"
          >
            <span role="gridcell" class="num" data-field="rank" :title="String(hsp.id.rank + 1)">{{ hsp.id.rank + 1 }}</span>
            <span role="gridcell" class="num" data-field="bitscore" :title="hsp.fields.bitscore">{{ hsp.fields.bitscore }}</span>
            <span role="gridcell" class="num" data-field="evalue" :title="hsp.fields.evalue">{{ hsp.fields.evalue }}</span>
            <span role="gridcell" class="num" data-field="pident" :title="hsp.fields.pident">{{ hsp.fields.pident }}</span>
            <span role="gridcell" class="num" data-field="length" :title="hsp.fields.length">{{ hsp.fields.length }}</span>
            <span role="gridcell" class="num" data-field="mismatch" :title="hsp.fields.mismatch">{{ hsp.fields.mismatch }}</span>
            <span role="gridcell" class="num" data-field="gapopen" :title="hsp.fields.gapopen">{{ hsp.fields.gapopen }}</span>
            <span role="gridcell" class="num" data-field="query" :title="range(hsp.fields.qstart, hsp.fields.qend)">{{
              range(hsp.fields.qstart, hsp.fields.qend)
            }}</span>
            <span role="gridcell" class="num" data-field="subject" :title="range(hsp.fields.sstart, hsp.fields.send)">{{
              range(hsp.fields.sstart, hsp.fields.send)
            }}</span>
            <span v-if="framed" role="gridcell" class="num" data-field="frames" :title="framesText(hsp)">{{ framesText(hsp) }}</span>
            <span role="gridcell" class="orientation" :data-orientation="hsp.orientation" data-field="orientation" :title="ORIENTATION[hsp.orientation]">{{
              ORIENTATION[hsp.orientation]
            }}</span>
          </div>
        </template>
      </VirtualRows>
      <div ref="samples" class="column-probe" aria-hidden="true"><span>0</span><span class="head-sample">0</span></div>
    </div>
  </div>
</template>
