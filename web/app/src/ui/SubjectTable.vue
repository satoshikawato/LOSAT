<script setup lang="ts">
// The Descriptions: the subjects of the selected query (docs/web/results_columns.md "Subject
// 一覧"), in the columns of NCBI's "Sequences producing significant alignments" where LOSAT has
// the values (docs/web/ncbi_ui_mapping.md "Descriptions"): the values of the subject's first HSP as
// outfmt 6 wrote them (the HSP whose score outfmt 0's description table shows), the title of its
// outfmt 0 heading, counts, and the subject's ID last (NCBI's Accession). Sorting uses the
// engine's values; ties keep the engine's order. A check box marks a subject, as NCBI's, for the band's "Download" (the
// subjects' sequences as FASTA) and "Add to candidates"; both take every HSP of a marked subject that the table lists,
// also those that a view filter hides.
import { computed, nextTick, onMounted, ref, useId, watch } from 'vue';
import type { Candidates, CandidatesState } from '../application/candidates';
import type { ResultsBrowser, ResultsState, SubjectEntry } from '../application/results';
import { headingTitle } from '../domain/outfmt0';
import type { ExtractionDirection, ExtractionRegion } from '../domain/extraction';
import { exportPrefix } from '../domain/output-format';
import type { SubjectSortKey } from '../domain/result-index';
import { allInCandidates, useAddToCandidates } from './add-to-candidates';
import { announce } from './announcer';
import type { FastaFiles } from './fasta-files';
import FastaFileStatus from './FastaFileStatus.vue';
import { formatCount, formatCounted } from './format';
import SortButton from './SortButton.vue';
import { subjectList, type SubjectMarks } from './subject-marks';
import { useOpenList } from './useOpenList';
import { focusPressed } from './useSideScroll';
import VirtualRows from './VirtualRows.vue';

const props = defineProps<{
  results: ResultsBrowser;
  state: ResultsState;
  candidates: Candidates;
  candidatesState: CandidatesState;
  /** The keys of the HSPs that the candidates have. */
  inCandidates: ReadonlySet<string>;
  files: FastaFiles;
}>();
const marks = defineModel<SubjectMarks>('marks', { required: true });
const ROW_PX = 28;
const MAX_ROWS = 10;
const selectedPosition = computed(() => props.state.subjects.findIndex((subject) => subject.sIdx === props.state.sIdx));
const unit = computed(() => props.state.loaded?.units.subject ?? '');
const scroller = ref<HTMLElement>();
const gutter = ref(0);

function sortBy(key: SubjectSortKey, descending: boolean): void {
  props.results.setSubjectSort({ key, descending });
}

const list = computed(() => subjectList(props.state));
const marksHere = computed<ReadonlySet<number>>(() => (marks.value.list === list.value ? marks.value.sIdxs : new Set()));
/** The marked subjects that the table lists, in its order: a filter that hides one takes it out of the count and of the files. */
const marked = computed(() => props.state.subjects.filter((subject) => marksHere.value.has(subject.sIdx)));
const markedText = computed(() => `${formatCounted(marked.value.length, 'sequence')} selected`);
const allMarked = computed(() => props.state.subjects.length > 0 && marked.value.length === props.state.subjects.length);

function mark(sIdxs: readonly number[], on: boolean): void {
  const next = new Set(marksHere.value);
  for (const sIdx of sIdxs) {
    if (on) next.add(sIdx);
    else next.delete(sIdx);
  }
  marks.value = { list: list.value, sIdxs: next };
}
async function markAll(on: boolean): Promise<void> {
  mark(
    props.state.subjects.map((subject) => subject.sIdx),
    on,
  );
  // The main view has the marks: the count follows once it has given them back.
  await nextTick();
  announce(markedText.value);
}

/** Every HSP of the marked subjects. */
const markedHsps = computed(() => props.results.hspIdsOfSubjects(marked.value.map((subject) => subject.sIdx)));
const allAdded = computed(() => allInCandidates(props.inCandidates, markedHsps.value));
const { add, refusedAt } = useAddToCandidates(props, marked);
function addMarked(): void {
  if (marked.value.length > 0 && !allAdded.value) add(markedHsps.value);
}

/** NCBI's items of "Download" above its Descriptions, whose files have the aligned part of a minus-strand hit as its reverse complement. */
const FILES: readonly { readonly label: string; readonly name: string; readonly region: ExtractionRegion; readonly direction: ExtractionDirection; readonly testid: string }[] = [
  { label: 'FASTA (complete sequence)', name: 'sequences', region: { kind: 'whole' }, direction: 'record', testid: 'subject-download-complete' },
  { label: 'FASTA (aligned sequences)', name: 'aligned', region: { kind: 'hit' }, direction: 'hit', testid: 'subject-download-aligned' },
];
const downloadId = useId();
const downloadButton = ref<HTMLButtonElement>();
const downloadList = ref<HTMLElement>();
const downloadOpen = useOpenList(downloadButton, downloadList);
const downloadable = computed(() => marked.value.length > 0 && props.candidatesState.busy === undefined);
watch(downloadable, (now) => {
  if (!now) downloadOpen.value = false;
});
function download({ name, region, direction }: (typeof FILES)[number]): void {
  downloadOpen.value = false;
  // The chosen item leaves the page with the list; the focus stays on "Download".
  downloadButton.value?.focus();
  const run = props.state.loaded?.run;
  if (run === undefined) return;
  props.files.extract(list.value, {
    sources: props.results.candidateSources(markedHsps.value),
    region,
    direction,
    fileName: `${exportPrefix(run.snapshot)}.${name}.fa`,
  });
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

/** The HSP count of a subject's row: the HSPs shown, and of how many when the view filters hide some. */
function hspCount(subject: SubjectEntry): string {
  const shown = formatCount(subject.rows.length);
  return subject.rows.length === subject.hspCount ? shown : `${shown}/${formatCount(subject.hspCount)}`;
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
  const subjects = props.state.subjects;
  let longest = 0;
  for (const subject of subjects) longest = Math.max(longest, subject.first.sseqid.length);
  const style = getComputedStyle(element);
  measurer.font = `${style.fontStyle} ${style.fontWeight} ${style.fontSize} ${style.fontFamily}`;
  let width = 0;
  let measured = 0;
  for (const subject of subjects) {
    if (subject.first.sseqid.length < longest - 4) continue;
    width = Math.max(width, measurer.measureText(subject.first.sseqid).width);
    if (++measured === 64) break;
  }
  idWidth.value = `${Math.ceil(width) + 1}px`;
}
onMounted(measureIds);
watch(() => props.state.subjects, measureIds, { flush: 'post' });

/** The digits of the longest number in the # column: the engine's order counts also the subjects that a view filter hides. */
const lastDigits = computed(() => String(props.state.subjects.reduce((last, { order }) => Math.max(last, order), 1)).length);

function description(sIdx: number, inOutfmt0: boolean): string {
  if (!inOutfmt0) return 'not in outfmt 0';
  const heading = props.state.headings.get(sIdx);
  return heading === undefined ? '…' : headingTitle(heading);
}
</script>

<template>
  <div class="result-table subject-table" data-testid="subject-table">
    <div class="tool-band">
      <h3>
        Sequences producing significant alignments
        <span class="muted small" data-testid="subject-count">{{ formatCount(state.subjects.length) }} shown</span>
      </h3>
      <div class="band-tools">
        <label class="check">
          <input
            type="checkbox"
            :checked="allMarked"
            :indeterminate="marked.length > 0 && !allMarked"
            data-testid="subject-mark-all"
            @change="markAll(($event.target as HTMLInputElement).checked)"
          />
          select all
        </label>
        <span class="muted" data-testid="subject-marked">{{ markedText }}</span>
        <span class="band-buttons">
          <button
            ref="downloadButton"
            type="button"
            :aria-expanded="downloadOpen"
            :aria-controls="downloadId"
            :aria-disabled="!downloadable || undefined"
            data-testid="subject-download"
            @click="downloadOpen = downloadable && !downloadOpen"
          >
            Download
          </button>
          <button type="button" :aria-disabled="marked.length === 0 || allAdded || undefined" data-testid="subject-add" @click="addMarked">
            {{ allAdded ? 'In candidates' : 'Add to candidates' }}
          </button>
        </span>
        <ul v-if="downloadOpen" :id="downloadId" ref="downloadList" class="download-list" data-testid="subject-download-menu">
          <li v-for="file in FILES" :key="file.name">
            <button type="button" :data-testid="file.testid" @click="download(file)">{{ file.label }}</button>
          </li>
        </ul>
      </div>
      <p v-if="refusedAt()" class="error" data-testid="subject-add-problem">{{ refusedAt() }}</p>
      <FastaFileStatus :files="files" :state="candidatesState" :place="list" @focus-lost="downloadButton?.focus()" />
    </div>
    <div
      ref="scroller"
      class="table-scroll"
      role="grid"
      aria-label="Subjects"
      :aria-rowcount="state.subjects.length + 1"
      :style="{ '--row-gutter': `${gutter}px`, '--id-width': idWidth, '--n-digits': lastDigits }"
    >
      <div class="table-head subject-grid" role="row" aria-rowindex="1">
        <span data-col="mark" role="columnheader"><span class="visually-hidden">Select</span></span>
        <SortButton class="num-head" data-col="order" label="#" sort-key="order" :sort="state.subjectSort" scope="subject" @sort="sortBy" />
        <span data-col="description" role="columnheader">Description</span>
        <SortButton
          class="num-head"
          data-col="bitscore"
          label="Score (bits)"
          sort-key="bitScore"
          :sort="state.subjectSort"
          scope="subject"
          first-descending
          @sort="sortBy"
        />
        <SortButton class="num-head" data-col="evalue" label="E value" sort-key="eValue" :sort="state.subjectSort" scope="subject" @sort="sortBy" />
        <SortButton
          class="num-head"
          data-col="hsps"
          label="HSPs"
          sort-key="hsps"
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
              :class="{ muted: !subject.inOutfmt0 }"
              :title="description(subject.sIdx, subject.inOutfmt0)"
              data-field="description"
              >{{ description(subject.sIdx, subject.inOutfmt0) }}</span
            >
            <span role="gridcell" class="num" data-field="bitscore" :title="subject.first.bitscore">{{ subject.first.bitscore }}</span>
            <span role="gridcell" class="num" data-field="evalue" :title="subject.first.evalue">{{ subject.first.evalue }}</span>
            <span role="gridcell" class="num" data-field="hsps" :title="hspCount(subject) + (subject.atHspLimit ? ' max' : '')">
              {{ hspCount(subject) }}<span v-if="subject.atHspLimit" class="badge" title="The subject has as many HSPs as -max_hsps keeps">max</span>
            </span>
            <span role="gridcell" class="num" data-field="length" :title="formatCount(subject.length)">{{ formatCount(subject.length) }}</span>
            <span role="gridcell" :title="subject.first.sseqid" data-field="sseqid">{{ subject.first.sseqid }}</span>
          </div>
        </template>
      </VirtualRows>
    </div>
  </div>
</template>
