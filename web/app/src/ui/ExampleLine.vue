<script setup lang="ts">
// "Example" under the mode tabs (line WF-2, docs/web/fetch_design.md §9): a button per set of the
// mode, each with its in-place sentence: what pressing it sends ("Downloads 8.0 MB from
// ftp.ncbi.nlm.nih.gov"), or the copy saved in this browser with "Save to folder…" (or
// "Download", line WF-3) and Delete, or the download's progress with Cancel; until the storage
// has looked the set up, that it looks for a saved copy. The rest waits
// behind "?" (stop-describing-ui). A set that loads, or that cannot, is told to a screen reader
// (WA2-AX-03), and a button that cannot be pressed for a while is marked aria-disabled, so that it
// keeps the focus (WA2-AX-04).
import { computed, onBeforeUpdate, onUpdated, watch } from 'vue';
import type { ProgramId } from 'losat/domain';
import type { ExampleLoader } from '../application/examples';
import { exampleById, exampleHost, exampleQuerySources, examplesFor, type ExampleId, type ExampleSet } from '../domain/examples';
import { announce } from './announcer';
import { formatBytes } from './format';
import HelpTip from './HelpTip.vue';
import LosatLoader from './LosatLoader.vue';
import { useStore } from './useStore';

const props = defineProps<{ examples: ExampleLoader; program: ProgramId }>();
const state = useStore(props.examples.state);
const sets = computed(() => examplesFor(props.program));
const load = computed(() => state.value.load);
/** A note on a set of this mode. */
const note = computed(() => (sets.value.some((set) => set.id === state.value.note?.id) ? state.value.note : undefined));

watch(
  () => props.program,
  () => props.examples.refresh(),
  { immediate: true },
);

const help = computed(
  () =>
    'Example puts a query in the query box and a public set in the subject list. It asks only for the file named, ' +
    'from the site named, and keeps the file in this browser: the next time, it is read from there without a request. ' +
    (props.examples.copyTo === undefined
      ? ''
      : `${props.examples.copyTo === 'folder' ? 'Save to folder…' : 'Download'} writes that file outside this browser's storage, ` +
        'which clearing the site data empties; "Open FASTA files…" opens it again. ') +
    sets.value.map((set) => `${set.label}: ${set.provenance}`).join(' ') +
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
 * kept meanwhile (CountsLine.vue, lastOffered): Save and Delete come after the words.
 */
const lookedUp = (set: ExampleSet) => state.value.saved[set.id] !== undefined;

/**
 * The words of a look-up whose answer is not known yet: true whether a copy is found or not. "Opening the saved copy…" is
 * said only of a copy that the line knows is there: on dev, a set pressed with nothing saved said it too (round 3 of #2023).
 */
const LOOKING = 'Looking for a saved copy…';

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
    case 'reading':
      // Only a copy known to be saved is opened; a set pressed with nothing saved is looked up again first.
      return state.value.saved[set.id] ? 'Opening the saved copy…' : LOOKING;
    case 'downloading':
      if (progress.bytes === 0 && progress.total === undefined) return `Downloading from ${exampleHost(set)}…`;
      return `Downloading ${formatBytes(progress.bytes)}${progress.total === undefined ? '' : ` of ${formatBytes(progress.total)}`} from ${exampleHost(set)}…`;
    case 'saving':
      return 'Saving in this browser…';
  }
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

// A set put into the inputs, and a load that failed, are told (with the note on the set, if any).
watch(
  () => state.value.loaded,
  (loaded) => {
    if (loaded !== undefined) announce(`Example ${exampleById(loaded.id).label} loaded. ${note.value?.id === loaded.id ? note.value.text : ''}`);
  },
);
watch(load, (now) => {
  if (now?.progress.state === 'failed') announce(now.progress.message, 'alert');
});

const buttons: Partial<Record<ExampleId, HTMLButtonElement>> = {};
function keepButton(id: ExampleId, element: unknown): void {
  if (element instanceof HTMLButtonElement) buttons[id] = element;
  else delete buttons[id];
}
function press(set: ExampleSet): void {
  if (!busy(set)) props.examples.load(set.id);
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
function save(set: ExampleSet): void {
  if (state.value.copying !== set.id) props.examples.saveCopy(set.id);
}
function remove(set: ExampleSet): void {
  if (state.value.copying !== set.id) void props.examples.delete(set.id);
}
</script>

<template>
  <div v-if="sets.length > 0" class="example-line" data-testid="example-line">
    <span class="example-title">Example</span>
    <div class="control-tip">
      <ul class="example-sets">
        <li v-for="set in sets" :key="set.id" :data-testid="`example-${set.id}-row`" :data-example-set="set.id">
          <button
            :ref="(element) => keepButton(set.id, element)"
            type="button"
            :aria-disabled="busy(set) || undefined"
            :data-testid="`example-${set.id}`"
            @click="press(set)"
          >
            {{ set.label }}
          </button>
          <span class="hint" :data-testid="`example-${set.id}-note`"><LosatLoader v-if="busy(set) || !lookedUp(set)" />{{ sentence(set) }}</span>
          <button
            v-if="busy(set)"
            type="button"
            class="link"
            :data-testid="`example-${set.id}-cancel`"
            @click="examples.cancel()"
          >
            Cancel
          </button>
          <template v-else-if="state.saved[set.id]">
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
        </li>
      </ul>
      <HelpTip id="example" label="About the examples" :text="help" />
    </div>
    <p v-if="load?.progress.state === 'failed'" class="error" data-testid="example-error">
      {{ load.progress.message }}
    </p>
    <p v-if="note" class="muted" data-testid="example-note">{{ note.text }}</p>
  </div>
</template>
