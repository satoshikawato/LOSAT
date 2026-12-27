<script setup lang="ts">
// NCBI's "Download" of hit sequences as FASTA: above the Descriptions for the marked subjects (SubjectTable) and in the
// band of the shown subject in the Alignments (AlignmentsView). Its button opens the list of NCBI's files (FASTA_FILES),
// and the file chosen is asked of fasta-files.ts, for every HSP of those subjects in the shown query and round (or in one
// pattern occurrence of a PHI-BLAST round, whose table asks for its own). The buttons that the place has beside it ("Add to
// candidates") are its slot, before the list, which opens under them. The parent shows the file's state (FastaFileStatus,
// at the same `place`).
import { computed, ref, useId, watch } from 'vue';
import type { ResultsBrowser, ResultsState } from '../application/results';
import { exportPrefix } from '../domain/output-format';
import { FASTA_FILES, type FastaFileItem, type FastaFiles } from './fasta-files';
import { useOpenList } from './useOpenList';

const props = defineProps<{
  results: ResultsBrowser;
  state: ResultsState;
  files: FastaFiles;
  /** Where the file is asked (fasta-files.ts `AskedFile.place`). */
  place: string;
  /** The subjects whose sequences the file has, in its order; none: the button is aria-disabled. */
  sIdxs: readonly number[];
  /** The PHI-BLAST pattern occurrence whose HSPs the file is made from; none: those of the whole round. */
  occurrence?: number | undefined;
  /** The button's test ID; the list's and its items' follow it. */
  testid: string;
  /**
   * Where the open list goes, after what is there: AlignmentsView's box of its buttons, so that the list is under their
   * row and not part of it (that row's width is its buttons', and the list takes it); none (undefined or null, as the
   * box's template ref is before the box is in the page and after it left): the list follows the buttons.
   */
  listIn?: HTMLElement | null | undefined;
}>();
const id = useId();
const button = ref<HTMLButtonElement>();
const list = ref<HTMLElement>();
const open = useOpenList(button, list);
/** One file at a time: while one is written, the button is aria-disabled. */
const downloadable = computed(() => props.sIdxs.length > 0 && props.files.state.value.busy === undefined);
// The list belongs to its subjects: it closes when it can do nothing, and when another subject is shown.
watch(downloadable, (now) => {
  if (!now) open.value = false;
});
watch(
  () => props.place,
  () => (open.value = false),
);
defineExpose({ focus: () => button.value?.focus() });

function choose({ name, region }: FastaFileItem): void {
  open.value = false;
  // The chosen item leaves the page with the list; the focus stays on "Download".
  button.value?.focus();
  const run = props.state.loaded?.run;
  if (run === undefined) return;
  props.files.extract(props.place, {
    sources: props.results.hitSources(props.results.hspIdsOfSubjects(props.sIdxs, props.occurrence)),
    region,
    form: 'ncbi',
    fileName: `${exportPrefix(run.snapshot)}.${name}.fa`,
  });
}
</script>

<template>
  <span class="band-buttons">
    <button
      ref="button"
      type="button"
      :aria-expanded="open"
      :aria-controls="id"
      :aria-disabled="!downloadable || undefined"
      :data-testid="testid"
      @click="open = downloadable && !open"
    >
      Download
    </button>
    <slot />
  </span>
  <Teleport :to="listIn" :disabled="listIn == null">
    <ul v-if="open" :id="id" ref="list" class="download-list" :data-testid="`${testid}-menu`">
      <li v-for="file in FASTA_FILES" :key="file.item">
        <button type="button" :data-testid="`${testid}-${file.item}`" @click="choose(file)">{{ file.label }}</button>
      </li>
    </ul>
  </Teleport>
</template>
