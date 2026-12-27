<script setup lang="ts">
// The Descriptions: the subjects of the selected query (docs/web/results_columns.md "Subject
// 一覧"), in the columns of NCBI's "Sequences producing significant alignments"
// (docs/web/ncbi_ui_mapping.md "Descriptions"): the title of the subject's outfmt 0 heading, the
// values that NCBI's table gives it, as the engine wrote them (a subject without a row in NCBI's
// table has cells empty to the eye, which say why in their title and to screen readers; a query
// without letters has Query Cover N/A, as NCBI's tabular qcovs without -query_loc, and no number
// to sort by), its
// length, and its ID last (NCBI's Accession). Sorting uses the engine's numbers; ties keep the
// engine's order. A check box marks a subject, as NCBI's, for the band's "Download" (the subjects' sequences as FASTA)
// and "Add to candidates"; both take every HSP of a marked subject that the table lists, also those that a view filter
// hides, of a search of FASTA subjects and of a database (-db) alike. In a PHI-BLAST round each pattern occurrence's table
// has marks and buttons of its own, and its HSPs are the occurrence's.
import { computed, nextTick, ref, watch } from 'vue';
import type { Candidates } from '../application/candidates';
import type { OccurrenceEntry, ResultsBrowser, ResultsState, SubjectEntry } from '../application/results';
import { headingTitle } from '../domain/outfmt0';
import type { SubjectSortKey } from '../domain/result-index';
import { allInCandidates, useAddToCandidates } from './add-to-candidates';
import { announce } from './announcer';
import type { FastaFiles } from './fasta-files';
import FastaDownload from './FastaDownload.vue';
import FastaFileStatus from './FastaFileStatus.vue';
import { formatCount, formatCounted } from './format';
import { usePreferredPlace } from './keep-in-place';
import SortButton from './SortButton.vue';
import { marksOf, subjectList, tablePlace, withMarks, type SubjectMarks } from './subject-marks';
import { useColumnWidths, type MeasuredColumn } from './useColumnWidths';
import { focusPressed } from './useSideScroll';
import VirtualRows from './VirtualRows.vue';

const props = defineProps<{
  results: ResultsBrowser;
  state: ResultsState;
  candidates: Candidates;
  /** The keys of the HSPs that the candidates have. */
  inCandidates: ReadonlySet<string>;
  files: FastaFiles;
  /** psiblast's PHI-BLAST round: the pattern occurrence whose description table this is (NCBI's outfmt 0 has one each). */
  occurrence?: OccurrenceEntry;
}>();
const marks = defineModel<SubjectMarks>('marks', { required: true });
const ROW_PX = 28;
const MAX_ROWS = 10;
const subjects = computed(() => props.occurrence?.subjects ?? props.state.subjects);
const selectedPosition = computed(() => subjects.value.findIndex((subject) => subject.sIdx === props.state.sIdx));
const unit = computed(() => props.state.loaded?.units.subject ?? '');
const scroller = ref<HTMLElement>();
/** The band of the heading, which useColumnWidths watches: shown and hidden with the table, beside the scroller. */
const band = ref<HTMLElement>();
/** The hidden texts in the cells' and the labels' type that useColumnWidths watches (the last child of the scroller). */
const samples = ref<HTMLElement>();
const gutter = ref(0);
// The rows keep their place while the reader is at the table, as the notice above the results changes: a click chooses the
// row that the pointer rests on.
usePreferredPlace({ region: () => scroller.value, anchor: () => scroller.value });

function sortBy(key: SubjectSortKey, descending: boolean): void {
  props.results.setSubjectSort({ key, descending });
}

/** The table among those of the list: its pattern occurrence, 0 for the one table. */
const table = computed(() => props.occurrence?.occurrence ?? 0);
const list = computed(() => subjectList(props.state));
const place = computed(() => tablePlace(props.state, table.value));
const marksHere = computed(() => marksOf(marks.value, list.value, table.value));
/** The marked subjects that the table lists, in its order: a filter that hides one takes it out of the count and of the files. */
const marked = computed(() => subjects.value.filter((subject) => marksHere.value.has(subject.sIdx)));
const markedText = computed(() => `${formatCounted(marked.value.length, 'sequence')} selected`);
const allMarked = computed(() => subjects.value.length > 0 && marked.value.length === subjects.value.length);

function mark(sIdxs: readonly number[], on: boolean): void {
  const next = new Set(marksHere.value);
  for (const sIdx of sIdxs) {
    if (on) next.add(sIdx);
    else next.delete(sIdx);
  }
  marks.value = withMarks(marks.value, list.value, table.value, next);
}
async function markAll(on: boolean): Promise<void> {
  mark(
    subjects.value.map((subject) => subject.sIdx),
    on,
  );
  // The main view has the marks: the count follows once it has given them back.
  await nextTick();
  announce(markedText.value);
}

const markedSIdxs = computed(() => marked.value.map((subject) => subject.sIdx));
/** Every HSP of the marked subjects; in a PHI-BLAST round those of this table's pattern occurrence. */
const markedHsps = computed(() => props.results.hspIdsOfSubjects(markedSIdxs.value, props.occurrence?.occurrence));
const allAdded = computed(() => allInCandidates(props.inCandidates, markedHsps.value));
const { add, refusedAt } = useAddToCandidates(props, marked);
function addMarked(): void {
  if (marked.value.length > 0 && !allAdded.value) add(markedHsps.value);
}

/** NCBI's "Download" of the marked subjects' sequences: its button gets the focus back from the file's Cancel. */
const download = ref<{ focus(): void }>();

// The descriptions are read from outfmt 0 for the subjects in view (and a screenful more): the run's stored outfmt 0,
// else the text that blast_formatter makes from the run's archive (line WPUB's DECISIONS 66, Owner 2026-12-22).
watch(
  () => [subjects.value, props.state.qIdx, props.state.round] as const,
  ([subjects]) => props.results.requestHeadings(subjects.slice(0, 3 * MAX_ROWS).map((subject) => subject.sIdx)),
  { immediate: true },
);
function onScroll(position: number): void {
  props.results.requestHeadings(subjects.value.slice(position, position + 2 * MAX_ROWS).map((s) => s.sIdx));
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
 * (the subjects listed for the chosen query and round, after the filters, or in a PHI-BLAST round
 * for the table's pattern occurrence; the Subject ID since W4b screen review L8) and of their
 * headers' words (useColumnWidths). The Subject ID column is held
 * within 10ch and 24ch in styles.css (a longer ID ends in an ellipsis and has its title); a number
 * is never cut, so the table scrolls sideways where the numbers do not fit. On a wide screen the
 * columns of numbers keep their former widths in ch as minimums (styles.css). The Description has
 * the rest. The list is measured when its texts can change (a run opened, a query or round chosen,
 * filters, a sort), not when a subject or an HSP is chosen in it.
 */
const MEASURED: readonly MeasuredColumn<SubjectEntry>[] = [
  { field: 'order', text: (subject) => String(subject.order), num: true },
  ...SCORE_CELLS.map(([field, key]) => ({ field, text: (subject: SubjectEntry) => subject.values?.text?.[key], num: true })),
  { field: 'length', text: (subject) => formatCount(subject.length), num: true },
  { field: 'sseqid', text: (subject) => subject.first.sseqid, num: false },
];
const widths = useColumnWidths(scroller, band, samples, () => subjects.value, MEASURED, [
  () => props.state.loaded,
  () => props.state.qIdx,
  () => props.state.round,
  () => props.state.filters,
  () => props.state.subjectSort,
]);

/**
 * A subject's description: the title of its heading, "…" while it is read; none while its text is made from the run's
 * archive (the cell is busy), or where it is not shown (`noHeading`, the cell's title says why).
 */
function description(subject: SubjectEntry): string {
  if (subject.noHeading !== undefined || subject.text === 'making' || subject.text === 'missing') return '';
  const heading = props.state.headings.get(subject.sIdx);
  return heading === undefined ? '…' : headingTitle(heading);
}
</script>

<template>
  <div class="result-table subject-table" data-testid="subject-table" :data-occurrence="occurrence?.occurrence">
    <div ref="band" class="tool-band">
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
      <div class="band-tools">
        <label class="check">
          <input
            type="checkbox"
            :checked="allMarked"
            :indeterminate="marked.length > 0 && !allMarked"
            :disabled="subjects.length === 0"
            data-testid="subject-mark-all"
            @change="markAll(($event.target as HTMLInputElement).checked)"
          />
          select all
        </label>
        <span class="muted" data-testid="subject-marked">{{ markedText }}</span>
        <FastaDownload
          ref="download"
          :results="results"
          :state="state"
          :files="files"
          :place="place"
          :s-idxs="markedSIdxs"
          :occurrence="occurrence?.occurrence"
          testid="subject-download"
        >
          <button type="button" :aria-disabled="marked.length === 0 || allAdded || undefined" data-testid="subject-add" @click="addMarked">
            {{ allAdded ? 'In candidates' : 'Add to candidates' }}
          </button>
        </FastaDownload>
      </div>
      <p v-if="refusedAt()" class="error" data-testid="subject-add-problem">{{ refusedAt() }}</p>
      <FastaFileStatus :files="files" :place="place" @focus-lost="download?.focus()" />
    </div>
    <p v-if="occurrence !== undefined && occurrence.total === 0" class="muted small" data-testid="subject-none">
      No hits found for this pattern occurrence.
    </p>
    <div
      ref="scroller"
      class="table-scroll marks"
      role="grid"
      :aria-label="occurrence === undefined ? 'Subjects' : `Subjects, pattern occurrence ${occurrence.occurrence}`"
      :aria-rowcount="subjects.length + 1"
      :style="{ '--row-gutter': `${gutter}px`, ...widths }"
    >
      <div class="table-head subject-grid" role="row" aria-rowindex="1">
        <span data-col="mark" role="columnheader"><span class="visually-hidden">Select</span></span>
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
            <span role="gridcell" data-field="mark" @click.stop @mousedown.stop>
              <label class="row-mark">
                <input
                  type="checkbox"
                  :checked="marksHere.has(subject.sIdx)"
                  :tabindex="tabindex"
                  :aria-label="`Select ${subject.first.sseqid}`"
                  data-row-control="mark"
                  :data-testid="`subject-mark-${subject.sIdx}`"
                  @change="mark([subject.sIdx], ($event.target as HTMLInputElement).checked)"
                />
              </label>
            </span>
            <span role="gridcell" class="num" data-field="order" :title="String(subject.order)">{{ subject.order }}</span>
            <span
              role="gridcell"
              :title="subject.noHeading ?? (description(subject) || undefined)"
              :aria-busy="subject.text === 'making' || undefined"
              data-field="description"
              >{{ description(subject) }}</span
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
      <div ref="samples" class="column-probe" aria-hidden="true"><span>0</span><span class="head-sample">0</span></div>
    </div>
  </div>
</template>
