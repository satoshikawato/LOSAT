<script setup lang="ts">
// The line under the taxonomy ID box of "Species-specific repeats filter for:" (line WW2,
// docs/web/fetch_design.md §10), in the Example line's sentences: what pressing "Download" sends
// ("Downloads wmasker.obinary for 9606 from ftp.ncbi.nlm.nih.gov"), the download's progress with
// Cancel, a download that stopped with Continue and Delete, or the file saved in this browser with
// Delete. Nothing is sent before "Download" is pressed. The rest waits behind "?"
// (stop-describing-ui). A download that ends or fails is told to a screen reader, and a button that
// leaves with the focus on it hands the focus to the taxonomy ID box (WA2-AX-04).
import { computed, onBeforeUnmount, onBeforeUpdate, onUpdated, ref, watch } from 'vue';
import type { CountsLoader } from '../application/counts';
import { COUNTS_FILE, COUNTS_HOST } from '../domain/counts';
import { dateOf } from '../domain/download-sentences';
import { answerBox, heldBox, type AnswerBox } from './answer-box';
import { announce } from './announcer';
import { formatBytes } from './format';
import HelpTip from './HelpTip.vue';
import LosatLoader from './LosatLoader.vue';
import { useStore } from './useStore';

const props = defineProps<{ counts: CountsLoader; taxid: number; focusId: string }>();
const state = useStore(props.counts.state);
const root = ref<HTMLElement | null>(null);

watch(
  () => props.taxid,
  (taxid) => props.counts.refresh(taxid),
  { immediate: true },
);

const copy = computed(() => state.value.saved[props.taxid] ?? undefined);
/**
 * Whether the storage has answered the look-up of this taxonomy ID (null: nothing saved). Until it has, the line says
 * that it looks for saved counts and offers no button: drawn as "nothing saved", it showed a saved copy as missing for
 * as long as the browser took to open its storage after a page load (Firefox on a busy machine, load 28-52: a median of
 * 1.4 s, up to 18 s; line WUX, 2026-12-09). Its words are true whether a copy is found or not.
 */
const lookedUp = computed(() => state.value.saved[props.taxid] !== undefined);
/**
 * A Delete of the ID's copy runs, this tab's or another tab's that holds the copy: the copy in the state is the one before
 * the Delete, which the line neither opens nor offers until the store has answered, or for another tab's Delete until the
 * copy was read again after it (review r3 L2 of #2023; dev said "Opening the saved counts…" of it; WUX-WMF-XTAB).
 */
const deleting = computed(() => state.value.deleting[props.taxid] === true);
/** The line shows the storage's answer for the ID: looked up, and no Delete of it running. */
const answered = computed(() => lookedUp.value && !deleting.value);
/** The download of this taxonomy ID, or the failure of it. */
const progress = computed(() => (state.value.load?.taxid === props.taxid ? state.value.load.progress : undefined));
/** This tab's save of a browser-made copy for this taxonomy ID, while it writes. */
const saving = computed(() => state.value.saving[props.taxid]);
const downloading = computed(() => progress.value !== undefined && progress.value.state !== 'failed');
const busy = computed(() => saving.value !== undefined || downloading.value);
/** A download that failed, or a Delete refused in place (a run reads the copy). */
const failure = computed(() =>
  progress.value?.state === 'failed'
    ? progress.value.message
    : state.value.refusal?.taxid === props.taxid
      ? state.value.refusal.text
      : undefined,
);
const note = computed(() => (state.value.note?.taxid === props.taxid ? state.value.note.text : undefined));
/** A download that stopped after some bytes was saved. */
const partial = computed(() => (copy.value !== undefined && !copy.value.complete && copy.value.savedBytes > 0 ? copy.value : undefined));
const saved = computed(() => (copy.value?.complete === true ? copy.value : undefined));
type Offer = 'download' | 'continue';
/** The button before the sentence of a state the storage has answered: Download (nothing saved), Continue (a part saved). */
const offered = computed<Offer | undefined>(() => {
  if (!answered.value || busy.value || saved.value) return undefined;
  return partial.value ? 'continue' : 'download';
});
/**
 * The box of the line's last drawn answer: the button before its sentence, the sentence's row and the line's height.
 * While the line waits for its next answer (the next ID looked up, as each digit typed is an ID of its own, or a
 * Delete), it keeps that box: the button's place, hidden, and the sentence's own row under it, so that the sentence stays
 * where it was, and the height, so that the form below it does not rise and fall (at 390 px "Downloads wmasker.obinary
 * for 96 from" and "ftp.ncbi.nlm.nih.gov" are two rows, the look-up's words one; round 3 of #2023). A line whose last
 * answer had no button there (a saved copy, a download) keeps none, and a new line, which has drawn no answer (after a
 * page load, or the first digit in an empty box), keeps nothing: the button the answer brings then appears once (review
 * r2 N2 of #2023). The box is taken when the line leaves its answer, before the line is drawn again (a watch runs
 * before its component's render): the page still holds the answer, however soon the next keystroke comes after it
 * (review r3 L1 of #2023). The row and the height hold at the page width they were taken at: a page resized while the
 * line waits (a Delete can take seconds) gives the line its own rows, and the button keeps its place (answer-box.ts,
 * heldBox; review r4 L2 of #2023).
 */
const kept = ref<{ readonly button: Offer | undefined; readonly box: AnswerBox } | undefined>(undefined);
watch([answered, offered], ([now], [was, before]) => {
  if (was && !now && root.value !== null) kept.value = { button: before, box: answerBox(root.value) };
});
/** The button drawn before the sentence: the answer's own, else the kept place (none while busy). */
const button = computed<Offer | undefined>(() => (answered.value ? offered.value : busy.value ? undefined : kept.value?.button));
/** The box that the line keeps while it waits for its next answer (none while busy: a download draws its own rows). */
const keptBox = computed(() => (answered.value || busy.value ? undefined : heldBox(kept.value?.box)));
/**
 * The inline link action after the sentence, if any; drives `<wbr>` and the button choice together. A download that was
 * stopped keeps its progress until it has read back what it saved, without Cancel: there is nothing left to cancel.
 */
const linkAction = computed<'cancel' | 'delete' | undefined>(() => {
  if (downloading.value) return state.value.load?.stopped === true ? undefined : 'cancel';
  if (!busy.value && answered.value && (saved.value || partial.value)) return 'delete';
  return undefined;
});

const help = computed(
  () =>
    `Download asks ${COUNTS_HOST} only for the WindowMasker counts of this taxonomy ID and keeps the file in this browser; ` +
    'searches read it from there without a request.',
);

/**
 * The words of a look-up whose answer is not known yet: true whether a copy is found or not. "Opening the saved counts…"
 * is said only of a copy that the line knows is there; dev said it also for a Download pressed with nothing saved (round
 * 3 of #2023).
 */
const LOOKING = 'Looking for saved counts…';
/** The words while a Delete removes the copy (this tab's or another's), until which the line offers no Download or Continue (press). */
const DELETING = 'Deleting the saved counts…';
const sentence = computed(() => {
  if (saving.value !== undefined) {
    return `Saving the counts made by run ${saving.value.run}…`;
  }
  const now = progress.value;
  if (now?.state === 'downloading') {
    if (now.bytes === 0 && now.total === undefined) return `Downloading from ${COUNTS_HOST}…`;
    return `Downloading ${formatBytes(now.bytes)}${now.total === undefined ? '' : ` of ${formatBytes(now.total)}`} from ${COUNTS_HOST}…`;
  }
  if (deleting.value) return DELETING;
  // Only a copy known to be saved (a part, for Continue) is opened; a Download with nothing saved looks the ID up again.
  if (now?.state === 'reading') return copy.value ? 'Opening the saved counts…' : LOOKING;
  if (saved.value) {
    if (saved.value.made !== undefined) {
      const date = new Date(saved.value.made.madeAt).toISOString().slice(0, 10);
      return `${state.value.inTab[props.taxid] ? 'Made in this tab only' : 'Made in this browser'} (${date}, ${formatBytes(saved.value.size)})`;
    }
    const date = dateOf(saved.value.lastModified) ?? `saved ${new Date(saved.value.savedAt).toISOString().slice(0, 10)}`;
    // A browser that keeps nothing across sessions: the file is this tab's.
    return `${state.value.inTab[props.taxid] ? 'Kept in this tab only' : 'Saved in this browser'} (${date}, ${formatBytes(saved.value.size)})`;
  }
  if (!lookedUp.value) return LOOKING;
  if (partial.value) return `Downloaded ${formatBytes(partial.value.savedBytes)} of ${formatBytes(partial.value.size)}`;
  return `Downloads ${COUNTS_FILE} for ${props.taxid} from ${COUNTS_HOST}`;
});

function press(): void {
  if (!busy.value && answered.value) props.counts.download(props.taxid);
}

// A download runs while its line is shown, as an Example set's load does while its mode is: another
// taxonomy ID, the row unchecked or a counts file chosen stops it (what came stays; Continue asks for
// the rest), so that no download goes on without its progress and Cancel.
watch(
  () => props.taxid,
  (_now, before) => {
    if (state.value.load?.taxid === before) props.counts.cancel();
  },
);
onBeforeUnmount(() => {
  if (state.value.load?.taxid === props.taxid) props.counts.cancel();
});

watch(failure, (message) => {
  if (message !== undefined) announce(message, 'alert');
});
// A download that ends with the whole file saved is told; the saved counts found at the start are not.
watch(busy, (now, before) => {
  if (before && !now && saved.value) announce(`Counts for ${props.taxid} ${state.value.inTab[props.taxid] ? 'kept in this tab' : 'saved in this browser'}.`);
});

/** Cancel, Download / Continue and Delete come and go with the state: a focused one that leaves hands the focus to the box. */
let focusedInside = false;
onBeforeUpdate(() => {
  focusedInside = root.value !== null && root.value.contains(document.activeElement);
});
onUpdated(() => {
  const active = document.activeElement;
  if (focusedInside && (active === null || active === document.body)) document.getElementById(props.focusId)?.focus();
  focusedInside = false;
});
</script>

<template>
  <div ref="root" class="counts-line" data-testid="counts-line" :style="keptBox && { minHeight: `${keptBox.height}px` }">
    <button
      v-if="button === 'download'"
      type="button"
      :class="{ 'counts-place': !answered }"
      data-testid="counts-download"
      @click="press"
    >
      Download
    </button>
    <button
      v-else-if="button === 'continue'"
      type="button"
      :class="{ 'counts-place': !answered }"
      data-testid="counts-continue"
      @click="press"
    >
      Continue
    </button>
    <span class="hint-line" :class="{ 'own-row': keptBox?.ownRow }">
      <span class="hint" data-testid="counts-note"><LosatLoader v-if="busy || !answered" />{{ sentence }}</span><wbr v-if="linkAction !== undefined" />
      <button v-if="linkAction === 'cancel'" type="button" class="link" data-testid="counts-cancel" @click="counts.cancel()">Cancel</button>
      <button v-else-if="linkAction === 'delete'" type="button" class="link" data-testid="counts-delete" @click="void counts.delete(taxid)">Delete</button>
      <HelpTip :id="`counts-${taxid}`" label="About the counts download" :text="help" />
    </span>
    <p v-if="failure" class="error" data-testid="counts-error">{{ failure }}</p>
    <p v-if="note" class="muted" data-testid="counts-note-text">{{ note }}</p>
  </div>
</template>
