<script setup lang="ts">
// "Example" under the mode tabs (line WF-2, docs/web/fetch_design.md §9): a button per set of the
// mode, each with its in-place sentence: that it needs no download ("6 sequences, no download", the
// small example, which is part of the site); or what pressing it sends ("Downloads 8.0 MB from
// ftp.ncbi.nlm.nih.gov"), or the copy saved in this browser with "Save to folder…" (or
// "Download", line WF-3) and Delete, or the download's progress with Cancel; until the storage
// has looked the set up, that it looks for a saved copy. The rest waits
// behind "?" (stop-describing-ui). A set that loads, or that cannot, is told to a screen reader
// (WA2-AX-03), and a button that cannot be pressed for a while is marked aria-disabled, so that it
// keeps the focus (WA2-AX-04).
import { computed, onBeforeUpdate, onUpdated, ref, watch } from 'vue';
import type { ProgramId } from 'losat/domain';
import { failedSentence, type ExampleLoader } from '../application/examples';
import {
  exampleById,
  exampleHost,
  exampleName,
  exampleQuerySources,
  examplesFor,
  exampleTerms,
  type DownloadExample,
  type ExampleId,
  type ExampleSet,
} from '../domain/examples';
import { answerBox, heldBox, type AnswerBox } from './answer-box';
import { announce } from './announcer';
import { formatBytes } from './format';
import HelpTip from './HelpTip.vue';
import LosatLoader from './LosatLoader.vue';
import { useStore } from './useStore';

const props = defineProps<{
  examples: ExampleLoader;
  program: ProgramId;
  /** Whether runs hold results, which a reload loses. */
  resultsHeld: boolean;
}>();
const state = useStore(props.examples.state);
const sets = computed(() => examplesFor(props.program));
const load = computed(() => state.value.load);
/** What the line says of a load that failed; undefined while none did. */
const failed = computed(() => {
  const progress = load.value?.progress;
  return progress?.state === 'failed' ? failedSentence(progress, props.resultsHeld) : undefined;
});
/** A note on a set of this mode. */
const note = computed(() => (sets.value.some((set) => set.id === state.value.note?.id) ? state.value.note : undefined));

watch(
  () => props.program,
  () => props.examples.refresh(),
  { immediate: true },
);

const help = computed(
  () =>
    'Example puts a query in the query box and a public set in the subject list. The small example comes with this page. ' +
    'Any other asks only for the file named, from the site named, and keeps the file in this browser: the next time, it is ' +
    'read from there without a request. ' +
    (props.examples.copyTo === undefined
      ? ''
      : `${props.examples.copyTo === 'folder' ? 'Save to folder…' : 'Download'} writes that file outside this browser's storage, ` +
        'which clearing the site data empties; "Open FASTA files…" opens it again. ') +
    [...sets.value.map((set) => `${set.label}: ${set.provenance}`), ...exampleTerms(props.program)].join(' ') +
    querySources(exampleQuerySources(props.program)),
);

/** The sentence on where the mode's example queries come from. */
function querySources(sources: readonly string[]): string {
  return ` ${sources.length === 1 ? 'Query' : 'Queries'}: ${sources.join('; ')}.`;
}

/**
 * Whether the storage has answered the look-up of the set's saved copy (null: none). Until it has, the sentence says that
 * it looks for a saved copy, which is true whether one is found or not: drawn as "nothing saved", a saved set read
 * "Downloads 8.0 MB from ftp.ncbi.nlm.nih.gov" without Delete for as long as the browser took to open its storage after a
 * page load, as the counts line did. Only the set's button comes before the sentence, and it always does, so no place is
 * kept meanwhile (CountsLine.vue, kept): Save and Delete come after the words. A set that is part of the site has no copy.
 */
const lookedUp = (set: ExampleSet) => set.kind === 'bundled' || state.value.saved[set.id] !== undefined;
/**
 * A Delete of the set's copy runs, this tab's or another tab's that holds the copy: the copy in the state is the one before
 * the Delete, which the line neither opens nor offers (Save, Delete) until the store has answered, or for another tab's
 * Delete until the copy was read again after it (review r3 L2 of #2023; dev said "Opening the saved copy…" of it when the
 * set was pressed meanwhile; for another tab's Delete, WUX-WMF-XTAB). The set's button cannot be pressed meanwhile:
 * pressed, it showed "Deleting the saved copy…" with Cancel, which stopped the press but not the Delete (review r4 L1 of
 * #2023).
 */
const deleting = (set: ExampleSet) => set.kind === 'download' && state.value.deleting[set.id] === true;
/** The row shows the storage's answer for the set: looked up, and no Delete of it running. */
const answered = (set: ExampleSet) => lookedUp(set) && !deleting(set);

/**
 * The words of a look-up whose answer is not known yet: true whether a copy is found or not. "Opening the saved copy…" is
 * said only of a copy that the line knows is there: on dev, a set pressed with nothing saved said it too (round 3 of #2023).
 */
const LOOKING = 'Looking for a saved copy…';
/** The words while a Delete removes the copy (this tab's or another's), until which the set's button cannot be pressed (pressable). */
const DELETING = 'Deleting the saved copy…';

/** The sentence beside a set's button. */
function sentence(set: ExampleSet): string {
  const progress = load.value?.id === set.id ? load.value.progress : undefined;
  switch (progress?.state) {
    // LOSAT is asked again before any request, or its decoders inflate the set: the offer "Downloads 8.0 MB from …", or
    // "Downloading 43 bytes of 43 bytes…", beside the loader read as a download from the set's site (the fifth review
    // of line WQA's D1 and D2, L1, 2026-11-19; its sixth review, 2026-11-20).
    case 'asking':
    case 'inflating':
      return 'Waiting for LOSAT…';
  }
  if (set.kind === 'bundled') return `${set.sequences} sequences, no download`;
  switch (progress?.state) {
    case 'downloading':
      if (progress.bytes === 0 && progress.total === undefined) return `Downloading from ${exampleHost(set)}…`;
      return `Downloading ${formatBytes(progress.bytes)}${progress.total === undefined ? '' : ` of ${formatBytes(progress.total)}`} from ${exampleHost(set)}…`;
    case 'saving':
      return 'Saving in this browser…';
  }
  if (deleting(set)) return DELETING;
  // Only a copy known to be saved is opened; a set pressed with nothing saved is looked up again first.
  if (progress?.state === 'reading') return state.value.saved[set.id] ? 'Opening the saved copy…' : LOOKING;
  const copy = state.value.saved[set.id];
  if (copy) {
    const version = copy.version ?? `saved ${new Date(copy.savedAt).toISOString().slice(0, 10)}`;
    return `Saved in this browser (${version}, ${formatBytes(copy.bytes)})`;
  }
  if (!lookedUp(set)) return LOOKING;
  return `Downloads ${formatBytes(set.downloadBytes)} from ${exampleHost(set)}`;
}

const busy = (set: ExampleSet) => {
  const progress = load.value?.id === set.id ? load.value.progress.state : undefined;
  return progress !== undefined && progress !== 'failed';
};
const copying = (set: ExampleSet) => state.value.copying === set.id || undefined;

/** The row rests on an answer: the storage's for the set, with no load and no Delete of it running. */
const rests = (set: ExampleSet) => answered(set) && !busy(set);

/**
 * The box of each row that waits for its next answer (answer-box.ts): from its answer's box on, it only grows until the
 * next answer is drawn. The words of a load or a Delete come and go in a moment, some shorter and some longer than the
 * answers around them. Drawn each with its own box, they moved what the user was looking at at every step (dev,
 * 2026-12-21): at 412 px "Waiting for LOSAT…", "Saving in this browser…" and "Deleting the saved copy…" went up beside
 * the set's button and the next words came back down, and the rows below rose and fell; at 520 and 600 px the whole list,
 * as wide as its longest row, went up beside "Example" and fell back under it; at 1280 px the "?" after the list went
 * to and fro. Taken as the row leaves each state, before it is drawn again: the page still holds that state. The box
 * holds at the page width it was taken at: a page resized meanwhile gives the row its own (heldBox; review r4 L2 of
 * #2023).
 */
const rows: Partial<Record<ExampleId, HTMLElement>> = {};
function keepRow(id: ExampleId, element: unknown): void {
  if (element instanceof HTMLElement) rows[id] = element;
  else delete rows[id];
}
const kept = ref<Partial<Record<ExampleId, AnswerBox>>>({});
watch(
  () => sets.value.map((set) => ({ id: set.id, rests: rests(set), words: sentence(set) })),
  (now, before) => {
    const boxes: Partial<Record<ExampleId, AnswerBox>> = {};
    for (const { id, rests: resting, words } of now) {
      if (resting) continue;
      const was = before.find((state) => state.id === id);
      const row = rows[id];
      const left = was !== undefined && (was.rests || was.words !== words);
      const box = left && row !== undefined ? answerBox(row, kept.value[id]) : kept.value[id];
      if (box !== undefined) boxes[id] = box;
    }
    kept.value = boxes;
  },
);
/** The box that a row keeps while it waits for its next answer. */
const keptBox = (set: ExampleSet): AnswerBox | undefined => heldBox(kept.value[set.id]);
/** A row's least height and width, from keptBox. */
function keptSize(set: ExampleSet): { minHeight: string; minWidth: string } | undefined {
  const box = keptBox(set);
  return box && { minHeight: `${box.height}px`, minWidth: `${box.width}px` };
}

// A set put into the inputs, and a load that failed, are told (with the note on the set, if any).
watch(
  () => state.value.loaded,
  (loaded) => {
    if (loaded !== undefined) announce(`${exampleName(exampleById(loaded.id))} loaded. ${note.value?.id === loaded.id ? note.value.text : ''}`);
  },
);
watch(load, () => {
  if (failed.value !== undefined) announce(failed.value, 'alert');
});

const buttons: Partial<Record<ExampleId, HTMLButtonElement>> = {};
function keepButton(id: ExampleId, element: unknown): void {
  if (element instanceof HTMLButtonElement) buttons[id] = element;
  else delete buttons[id];
}
/** Whether the set's button can be pressed: not while its load runs, nor while a Delete (this tab's or another's) removes its copy. */
const pressable = (set: ExampleSet) => !busy(set) && !deleting(set);
function press(set: ExampleSet): void {
  if (pressable(set)) props.examples.load(set.id);
}

/**
 * Cancel leaves when the load ends (pressed, or the load done), and Save / Delete when the copy is
 * deleted: the focus on one of them goes back to its set's button, not to the page's body (WA2-AX-04).
 */
let focusedSet: string | undefined;
onBeforeUpdate(() => {
  const row = document.activeElement?.closest<HTMLElement>('[data-example-set]');
  focusedSet = row?.dataset['exampleSet'];
});
onUpdated(() => {
  const active = document.activeElement;
  if (focusedSet !== undefined && (active === null || active === document.body)) buttons[focusedSet as ExampleId]?.focus();
  focusedSet = undefined;
});
function save(set: DownloadExample): void {
  if (state.value.copying !== set.id) props.examples.saveCopy(set.id);
}
function remove(set: DownloadExample): void {
  if (state.value.copying !== set.id) void props.examples.delete(set.id);
}
</script>

<template>
  <div v-if="sets.length > 0" class="example-line" data-testid="example-line">
    <span class="example-title">Example</span>
    <div class="control-tip">
      <ul class="example-sets">
        <li
          v-for="set in sets"
          :key="set.id"
          :ref="(element) => keepRow(set.id, element)"
          :style="keptSize(set)"
          :data-testid="`example-${set.id}-row`"
          :data-example-set="set.id"
        >
          <button
            :ref="(element) => keepButton(set.id, element)"
            type="button"
            :aria-disabled="!pressable(set) || undefined"
            :data-testid="`example-${set.id}`"
            @click="press(set)"
          >
            {{ set.label }}
          </button>
          <span class="example-answer" :class="{ 'own-row': keptBox(set)?.ownRow }">
            <span class="hint" :data-testid="`example-${set.id}-note`"><LosatLoader v-if="busy(set) || !answered(set)" />{{ sentence(set) }}</span>
            <button
              v-if="busy(set)"
              type="button"
              class="link"
              :data-testid="`example-${set.id}-cancel`"
              @click="examples.cancel()"
            >
              Cancel
            </button>
            <template v-else-if="set.kind === 'download' && answered(set) && state.saved[set.id]">
              <button
                v-if="examples.copyTo"
                type="button"
                class="link"
                :aria-disabled="copying(set)"
                :data-testid="`example-${set.id}-save`"
                @click="save(set)"
              >
                {{ examples.copyTo === 'folder' ? 'Save to folder…' : 'Download' }}
              </button>
              <button
                type="button"
                class="link"
                :aria-disabled="copying(set)"
                :data-testid="`example-${set.id}-delete`"
                @click="remove(set)"
              >
                Delete
              </button>
            </template>
          </span>
        </li>
      </ul>
      <HelpTip id="example" label="About the examples" :text="help" />
    </div>
    <p v-if="failed !== undefined" class="error" data-testid="example-error">{{ failed }}</p>
    <p v-if="note" class="muted" data-testid="example-note">{{ note.text }}</p>
  </div>
</template>
