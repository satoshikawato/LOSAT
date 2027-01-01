<script setup lang="ts">
// NCBI's "Download" of hits, their sequences as FASTA: above the Descriptions for the marked subjects (SubjectTable) and in
// the band of the shown subject in the Alignments (AlignmentsView). Its button opens the list of NCBI's files (FASTA_FILES)
// and of the one with flanks (FLANKING_FILE), whose lengths stand beside it, and above the Descriptions the table itself
// (DESCRIPTIONS_FILE), and the file chosen is asked of fasta-files.ts, a FASTA file for every HSP of those subjects in the
// shown query and round (or in one pattern occurrence of a PHI-BLAST round, whose table asks for its own). The parent shows
// the file's state (FastaFileStatus, at the same `place`).
import { computed, ref, useId, watch } from 'vue';
import type { ResultsBrowser, ResultsState } from '../application/results';
import type { ExtractionRegion } from '../domain/extraction';
import { exportPrefix } from '../domain/output-format';
import { announce } from './announcer';
import { DESCRIPTIONS_FILE, FASTA_FILES, flankOf, FLANKING_FILE, flanksOf, type FastaFiles, type FlankTexts } from './fasta-files';
import { refusedMark } from './refusal';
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
  /** The list has the table of the Descriptions too, with a row for each of `sIdxs`. */
  descriptions?: boolean;
  /** The button's test ID; the list's and its items' follow it. */
  testid: string;
  /**
   * Where the open list goes, after what is there: AlignmentsView's band, so that the list is under the row of the
   * buttons and not part of it; none (undefined or null, as the band's template ref is before the band is in the page and
   * after it left): the list follows the button.
   */
  listIn?: HTMLElement | null | undefined;
}>();
const id = useId();
const button = ref<HTMLButtonElement | null>(null);
const list = ref<HTMLElement | null>(null);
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

const SIDES = [
  { key: 'left', label: 'Left' },
  { key: 'right', label: 'Right' },
] as const;
const texts = props.files.flanks;
const errorId = `${id}-flank-error`;
const unitId = `${id}-flank-unit`;
const flanks = computed(() => flanksOf(texts.value));
const flankError = computed(() => (typeof flanks.value === 'string' ? flanks.value : undefined));
const flankMark = (side: keyof FlankTexts) =>
  typeof flankOf(texts.value[side]) === 'string' ? refusedMark(true, `${unitId} ${errorId}`) : { 'aria-describedby': unitId };
/** Another "Download" may have its list open with the same boxes: the one typed in tells what is wrong. */
function setFlank(side: keyof FlankTexts, event: Event): void {
  const before = flankError.value;
  texts.value = { ...texts.value, [side]: (event.target as HTMLInputElement).value };
  if (flankError.value !== undefined && flankError.value !== before) announce(flankError.value, 'alert');
}
function chooseFlanking(): void {
  if (typeof flanks.value !== 'string') choose(FLANKING_FILE.name, { kind: 'flanked', flanks: flanks.value });
}

function choose(name: string, region: ExtractionRegion): void {
  const fileName = chosen(`${name}.fa`);
  if (fileName === undefined) return;
  const sources = props.results.hitSources(props.results.hspIdsOfSubjects(props.sIdxs, props.occurrence));
  props.files.extract(props.place, { sources, region, fileName });
}
function chooseDescriptions(): void {
  const fileName = chosen(`${DESCRIPTIONS_FILE.name}.csv`);
  if (fileName === undefined) return;
  props.files.describe(props.place, { source: props.results.descriptions(props.sIdxs, props.occurrence), fileName });
}
/** Closes the list, and gives the name of the file that was chosen there, of the run shown. */
function chosen(name: string): string | undefined {
  open.value = false;
  // The chosen item leaves the page with the list; the focus stays on "Download".
  button.value?.focus();
  const run = props.state.loaded?.run;
  return run && `${exportPrefix(run.snapshot)}.${name}`;
}
</script>

<template>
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
  <Teleport :to="listIn" :disabled="listIn == null">
    <ul v-if="open" :id="id" ref="list" class="download-list" :data-testid="`${testid}-menu`">
      <li v-for="file in FASTA_FILES" :key="file.item">
        <button type="button" :data-testid="`${testid}-${file.item}`" @click="choose(file.name, file.region)">{{ file.label }}</button>
      </li>
      <li>
        <form class="download-flanks" @submit.prevent="chooseFlanking">
          <button
            :id="`${id}-flanking`"
            type="submit"
            :aria-disabled="flankError !== undefined || undefined"
            :aria-describedby="flankError === undefined ? undefined : errorId"
            :data-testid="`${testid}-${FLANKING_FILE.item}`"
          >
            {{ FLANKING_FILE.label }}
          </button>
          <div class="flank-boxes" role="group" :aria-labelledby="`${id}-flanking`">
            <label v-for="side in SIDES" :key="side.key">
              {{ side.label }}
              <input
                type="text"
                inputmode="numeric"
                :value="texts[side.key]"
                v-bind="flankMark(side.key)"
                :data-testid="`${testid}-flank-${side.key}`"
                @input="setFlank(side.key, $event)"
              />
            </label>
            <span :id="unitId" class="muted">{{ state.loaded?.units.subject }}</span>
          </div>
          <p v-if="flankError" :id="errorId" class="error" :data-testid="`${testid}-flank-error`">{{ flankError }}</p>
        </form>
      </li>
      <li v-if="descriptions">
        <button type="button" :data-testid="`${testid}-${DESCRIPTIONS_FILE.item}`" @click="chooseDescriptions">{{ DESCRIPTIONS_FILE.label }}</button>
      </li>
    </ul>
  </Teleport>
</template>
