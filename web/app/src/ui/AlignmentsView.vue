<script setup lang="ts">
// The Alignments tab (S13b, docs/web/ncbi_ui_mapping.md "Alignments"), after NCBI's block of a
// subject: the selected subject's outfmt 0 heading as written, "Sequence ID", "Length" and
// "Number of Matches", the subject's HSP table, then one block per HSP in the engine's order,
// "Range n: a to b" with "Next Match", "Previous Match" and "First Match", and the HSP's outfmt 0
// section as written: the run's stored outfmt 0's, else that of the text that blast_formatter makes
// from the run's archive (line WPUB's DECISIONS 66, Owner 2026-12-22). The selected HSP's block holds W4's detail (its
// outfmt 6 row). Nothing of the alignment is drawn again here. The band of the subject has NCBI's "Download" of
// that subject's sequence as FASTA (FastaDownload.vue, as the Descriptions' for the marked subjects), and the state of
// its file, for a search of FASTA subjects and of a database (-db) alike.
// Beside NCBI's buttons, a subject's HSPs or a Range's go into the candidates.
//
// A pair may have thousands of HSPs: the blocks are the selected Range and up to 25 on each side
// (more on request), and a block reads its section only when it comes into view. Sections that
// arrive in the same frame are shown together, so that the page is measured once a frame.
import { computed, nextTick, onMounted, onUnmounted, reactive, ref, watch } from 'vue';
import type { Candidates } from '../application/candidates';
import { sameHsp, sentence, type HspId, type RangeEntry, type ResultsBrowser, type ResultsState } from '../application/results';
import { windowAround } from '../domain/result-index';
import { allInCandidates, useAddToCandidates } from './add-to-candidates';
import FastaDownload from './FastaDownload.vue';
import FastaFileStatus from './FastaFileStatus.vue';
import type { FastaFiles } from './fasta-files';
import { formatCount } from './format';
import HspTable from './HspTable.vue';
import { jumpTo, keepInPlace, listenToReader, NOWHERE, placeKept, topOf, type Place } from './keep-in-place';
import LosatLoader from './LosatLoader.vue';
import OutputText from './OutputText.vue';
import { vScrollFocus } from './scroll-focus';
import { subjectPlace } from './subject-marks';
import { holdFocus, useKeepFocus } from './useKeepFocus';

/**
 * `waiting`: what the job that makes the text from the run's archive waits for while it is in the queue (`alignmentsWaiting`);
 * `cancellable`: that job is queued or making, and its Cancel (`cancel`) ends it (review MAIN N2).
 */
const props = defineProps<{
  results: ResultsBrowser;
  state: ResultsState;
  candidates: Candidates;
  /** The keys of the HSPs that the candidates have. */
  inCandidates: ReadonlySet<string>;
  files: FastaFiles;
  waiting?: string | undefined;
  cancellable?: boolean | undefined;
}>();
const emit = defineEmits<{ cancel: [] }>();

/** Ranges shown on each side of the selected one, and added by "Show earlier/later matches". */
const REACH = 25;

const root = ref<HTMLElement>();
const subject = computed(() => props.state.subjects.find((s) => s.sIdx === props.state.sIdx));
/** The subject's position in the Descriptions' order. */
const position = computed(() => props.state.subjects.findIndex((s) => s.sIdx === props.state.sIdx));
/** The subject that NCBI's "Download" takes, and where its file is asked. */
const shownSubject = computed<readonly number[]>(() => (subject.value === undefined ? [] : [subject.value.sIdx]));
const place = computed(() => (subject.value === undefined ? '' : subjectPlace(props.state, subject.value.sIdx)));
/** Its button gets the focus back from the file's Cancel. */
const download = ref<{ focus(): void }>();
/**
 * The box of the band's buttons: their row, and under it the open list of "Download" (FastaDownload `listIn`); null once
 * it left the page (Vue's template ref).
 */
const buttons = ref<HTMLElement | null>();
const ranges = computed(() => props.state.ranges);
const selectedAt = computed(() => ranges.value.findIndex((range) => sameHsp(range.id, props.state.hsp)));
const detail = computed(() => props.state.detail);
const entry = computed(() => props.state.hsps.find((hsp) => sameHsp(hsp.id, detail.value?.id)));
/** The subject's heading in outfmt 0, as written: read with the selected HSP, or for the Descriptions; none where it is not shown (`noHeading`). */
const heading = computed(() => {
  const sIdx = props.state.sIdx;
  if (sIdx === undefined || subject.value === undefined || subject.value.noHeading !== undefined) return undefined;
  const ofSubject = detail.value !== undefined && ranges.value.some((range) => sameHsp(range.id, detail.value?.id));
  return props.state.headings.get(sIdx) ?? (ofSubject ? detail.value?.heading : undefined);
});

/** Every HSP of the subject in this query and round, also those that a view filter hides, as the Descriptions take a marked subject. */
const subjectHsps = computed(() => (subject.value === undefined ? [] : props.results.hspIdsOfSubjects([subject.value.sIdx])));
const subjectAdded = computed(() => allInCandidates(props.inCandidates, subjectHsps.value));
const isAdded = (range: RangeEntry) => allInCandidates(props.inCandidates, [range.id]);
const { add: addHsps, refusedAt } = useAddToCandidates(props, subject);
/** `at`: the Range of the button pressed; none for the subject's. */
function add(ids: readonly HspId[], at?: string): void {
  if (!allInCandidates(props.inCandidates, ids)) addHsps(ids, at);
}

// --- the window of Ranges ------------------------------------------------------------------------

const win = ref({ start: 0, end: 0 });
let inView = true;
let winDirty = false;
let observeDirty = false;
const windowKey = computed(() => `${props.state.runId}:${props.state.qIdx}:${props.state.round ?? 0}:${props.state.sIdx}:${ranges.value.length}`);
function syncWin(): void {
  winDirty = false;
  const at = selectedAt.value;
  const inside = at >= win.value.start && at < win.value.end;
  if (!inside) win.value = windowAround(Math.max(0, at), ranges.value.length, REACH);
}
// Another subject (or other filters) centres the window on the selected Range; so does a selection
// outside it. A selection inside it keeps the Ranges where they are. When the Alignments section
// is scrolled off-screen (e.g. while working in the Dot Plot below), moving the window on a
// selection change waits until the section comes back into view or reveal() runs.
watch(
  [windowKey, selectedAt],
  ([key, at], before) => {
    if (before === undefined || key !== before[0]) {
      winDirty = false;
      win.value = windowAround(Math.max(0, at), ranges.value.length, REACH);
      return;
    }
    const inside = at >= win.value.start && at < win.value.end;
    if (inside) return;
    if (!inView) {
      winDirty = true;
      return;
    }
    win.value = windowAround(Math.max(0, at), ranges.value.length, REACH);
  },
  { immediate: true },
);
const shown = computed(() => ranges.value.slice(win.value.start, win.value.end));

/**
 * Applies a change of the blocks (Ranges added above, a section read) and keeps in its place what is
 * read (keep-in-place.ts): the reader's place first (the list of queries, a plot or a table under the
 * pointer or with the focus, or the control that the last key was pressed on, "Show earlier matches"); else the Range
 * being read: the place that the last keeping kept, while nothing moved it since (placeKept: the
 * reader did not scroll, and a click of "Show earlier matches" brought Ranges onto the screen above
 * it), else rangeAnchor, measured only then. Out of view, the Alignments
 * keep only the reader's place: a block that grows above the plot moves it as much.
 */
function keepRangesInPlace(change: () => void): Promise<void> {
  if (!inView) return keepInPlace(NOWHERE, change);
  let anchor: Place | undefined;
  return keepInPlace(placeKept() ?? (() => (anchor ??= rangeAnchor())()), change);
}

/**
 * The Range being read: the first block that starts on the screen; else, where the Alignments end on
 * the screen, their end, so that what follows them stays where it is; else the block that the
 * screen's top cuts. A block that grows above it, or Ranges added above it, would push the Range
 * being read down; a block that grew at the screen's top pushed what follows down by as much
 * (2026-12-04).
 */
function rangeAnchor(): Place {
  const blocks = [...(root.value?.querySelectorAll<HTMLElement>('section.range-block') ?? [])];
  const onScreen = (y: number) => y >= 0 && y < window.innerHeight;
  const first = blocks.find((block) => onScreen(block.getBoundingClientRect().top));
  if (first !== undefined) return () => topOf(first);
  const end = root.value;
  if (end !== undefined && onScreen(end.getBoundingClientRect().bottom)) {
    return () => (end.isConnected ? end.getBoundingClientRect().bottom : undefined);
  }
  const cut = blocks.find((block) => block.getBoundingClientRect().top < 0 && block.getBoundingClientRect().bottom > 0);
  return () => topOf(cut);
}

/** The first Range that the last "Show earlier matches" or "Show later matches" brought (`useKeepFocus` below). */
let brought: RangeEntry | undefined;
function showEarlier(): void {
  const start = Math.max(0, win.value.start - REACH);
  brought = ranges.value[start];
  void keepRangesInPlace(() => (win.value = { start, end: win.value.end }));
}
function showLater(): void {
  brought = ranges.value[win.value.end];
  // The reader's place only: pressed with a key, the button keeps its place and the Ranges it brings come above it; with
  // the mouse, the page stays.
  void keepInPlace(NOWHERE, () => (win.value = { start: win.value.start, end: Math.min(ranges.value.length, win.value.end + REACH) }));
}

// --- moving the selection ------------------------------------------------------------------------

const key = (id: HspId) => `${id.qIdx}-${id.rank}`;
/** Cache key including round so switching PSI-BLAST iterations never reuses another round's section. */
const sectionKey = (id: HspId) => `${id.qIdx}-${id.round}-${id.rank}`;

/**
 * Brings an HSP's Range into view (the HSP chosen in the table, the plots or by the Range's
 * buttons); with `focus`, the keyboard's focus moves to its label too.
 */
async function reveal(id: HspId, focus = false): Promise<void> {
  if (winDirty) syncWin();
  flushArrived();
  await nextTick();
  const label = labelOf(id);
  if (label === undefined) return;
  jumpTo(label);
  if (focus) holdFocus(label);
}
/** The label of a Range shown ("Range 2: 1 to 120"), which takes the focus moved to its Range (holdFocus). */
function labelOf(id: HspId): HTMLElement | undefined {
  return root.value?.querySelector<HTMLElement>(`[data-testid="range-${key(id)}"] .range-label`) ?? undefined;
}
defineExpose({ reveal });

function selectRange(range: RangeEntry | undefined): void {
  if (range === undefined) return;
  props.results.selectHsp(range.id);
  void reveal(range.id, true);
}

/** Previous and Next are marked aria-disabled at the ends, not disabled, so that the one pressed keeps the focus (WA2-AX-04). */
function selectSubject(offset: number): void {
  const next = props.state.subjects[position.value + offset];
  if (next !== undefined) props.results.selectSubject(next.sIdx);
}

// --- the sections, read as they come into view -------------------------------------------------------

/** Sections read for this run's Ranges, by `${qIdx}-${round}-${rank}`: the text, or null where it could not be read. */
const sections = reactive(new Map<string, string | null>());
const reading = new Set<string>();
/**
 * Failed blocks that went more than 300 px out of the window, or out of view with the Alignments: they are read again
 * when they come back into view (a read of the section clears the mark).
 */
const away = new Set<string>();

/**
 * Sections read since the last frame. They are shown together at the next frame: each one shown
 * on its own measured the page again, and a few long sections of a 5,993-HSP pair arriving after
 * a selection took 10 to 25 ms each to lay out, which held the frame back by 100 ms (W4b F1).
 */
const arrived = new Map<string, string | null>();
let arrival = 0;
function flushArrived(): void {
  if (arrived.size === 0 || arrival !== 0) return;
  arrival = requestAnimationFrame(() => {
    arrival = 0;
    const batch = [...arrived];
    arrived.clear();
    void keepRangesInPlace(() => {
      for (const [k, value] of batch) sections.set(k, value);
    });
  });
}
function arrive(k: string, text: string | null): void {
  arrived.set(k, text);
  if (!inView) return;
  flushArrived();
}

watch(
  () => props.state.runId,
  () => {
    sections.clear();
    reading.clear();
    away.clear();
    arrived.clear();
  },
);

function read(range: RangeEntry): void {
  const k = sectionKey(range.id);
  if (sections.has(k) || reading.has(k) || arrived.has(k)) return;
  reading.add(k);
  away.delete(k);
  const runId = props.state.runId;
  props.results
    .readSection(range.id)
    .then((text) => {
      if (props.state.runId === runId) arrive(k, text ?? '');
    })
    .catch(() => {
      if (props.state.runId === runId) arrive(k, null);
    })
    .finally(() => reading.delete(k));
}

/** Reads a failed section again ("Try again", or its block back in view). */
function retry(range: RangeEntry): void {
  sections.delete(sectionKey(range.id));
  read(range);
}

/** The Range of a block whose section waits to be read, or could not be read (its `data-lazy` element). */
function rangeOf(element: Element): RangeEntry | undefined {
  const k = (element as HTMLElement).dataset['range'];
  return shown.value.find((range) => key(range.id) === k);
}

let observer: IntersectionObserver | undefined;
let viewObserver: IntersectionObserver | undefined;
/** Ends the page's listening to the reader's acts, which the keeping of the Alignments' places needs (keep-in-place.ts). */
let stopListening: (() => void) | undefined;
/** Observes the blocks whose section waits to be read, or could not be read (after each change of the blocks shown). */
function observe(): void {
  if (observer === undefined || root.value === undefined) return;
  observer.disconnect();
  if (!inView) {
    observeDirty = true;
    return;
  }
  observeDirty = false;
  for (const element of root.value.querySelectorAll<HTMLElement>('[data-lazy]')) observer.observe(element);
}
/** The browser's reports on the Alignments: in view, with the 300 px below the window, or not. */
function viewChanged(entries: IntersectionObserverEntry[]): void {
  // The browser may tell several reports at once, oldest first, all on the Alignments (for example, they came into view
  // and left it again before the page took them): the last is their state now. An empty list (takeRecords with nothing
  // queued) changes nothing.
  const last = entries.at(-1);
  if (last === undefined) return;
  const visible = last.isIntersecting;
  if (visible === inView) return;
  inView = visible;
  if (!visible) {
    observer?.disconnect();
    observeDirty = true;
    return;
  }
  // While the Alignments were out of view, so were their blocks, which they did not watch: each one that could not be
  // read, also where its read failed meanwhile, is read again as it comes back into view, whether or not the browser
  // told its own leave before the Alignments' (review DEVRED finding 3).
  for (const element of root.value?.querySelectorAll<HTMLElement>('[data-lazy]') ?? []) {
    const range = rangeOf(element);
    if (range === undefined) continue;
    const k = sectionKey(range.id);
    if ((arrived.has(k) ? arrived.get(k) : sections.get(k)) === null) away.add(k);
  }
  if (winDirty) void keepRangesInPlace(syncWin);
  flushArrived();
  if (observeDirty) void nextTick(observe);
}
onMounted(() => {
  stopListening = listenToReader();
  observer = new IntersectionObserver(
    (entries) => {
      // The Alignments' report of the same frame is taken first, whatever the browser's order of the two callbacks: a
      // block's report of a frame in which the Alignments leave is not acted on (review REREAD finding 1).
      viewChanged(viewObserver?.takeRecords() ?? []);
      if (!inView) return;
      for (const item of entries) {
        const range = rangeOf(item.target);
        if (range === undefined) continue;
        const sk = sectionKey(range.id);
        if (sections.get(sk) !== null) {
          if (item.isIntersecting) read(range);
        } else if (!item.isIntersecting) away.add(sk);
        else if (away.has(sk)) retry(range);
      }
    },
    { rootMargin: '300px 0px' },
  );
  // Zero top margin so scrolling past Alignments down to Dot Plot stops observing off-screen
  // Range blocks immediately, while 300px bottom margin pre-loads ranges approaching from below.
  viewObserver = new IntersectionObserver(viewChanged, { rootMargin: '0px 0px 300px 0px' });
  if (root.value !== undefined) viewObserver.observe(root.value);
  observe();
});
onUnmounted(() => {
  stopListening?.();
  observer?.disconnect();
  viewObserver?.disconnect();
  if (arrival !== 0) cancelAnimationFrame(arrival);
});
watch([shown, () => props.state.hsp, () => sections.size], () => void nextTick(observe), { flush: 'post' });

// The subject's heading, once per subject, and again once its text is made.
watch(
  () => [props.state.sIdx, subject.value?.text] as const,
  ([sIdx, text]) => {
    if (sIdx !== undefined && text !== undefined && text !== 'missing') props.results.requestHeadings([sIdx]);
  },
  { immediate: true },
);

// Every section that could not be read is read again once the made text is made (the first time, or again after the
// notice's Try again after a cancel or a failure of the page's side; review MAIN N2), each as its block is in view.
watch(
  () => props.state.made?.phase,
  (phase) => {
    if (phase === 'ready') for (const [k, text] of [...sections]) if (text === null) sections.delete(k);
  },
);

/** The made text could not be made, for a reason that a later request may not give (a failure of the page's side, a cancel). */
const retryable = computed(() => subject.value?.text === 'missing' && props.state.made?.phase === 'failed' && !props.state.made.final);
/** Makes the text again: the first Range's section asks for it; the sections that could not be read are read again. */
function retryMade(): void {
  for (const [k, text] of [...sections]) if (text === null) sections.delete(k);
  const first = ranges.value[0];
  if (first !== undefined) retry(first);
}
/**
 * The place of the subject's made text, which its outfmt 0 heading, the notice of why it is not shown, or the line of its
 * making fills. Their Try again and Cancel leave as the job goes on (pressed, or Cancel as the job ends): the focus on one
 * of them stays in this place, which then holds the job's next words, and not on the page's body (WA2-AX-04), as a source
 * card keeps it when its buttons go (SourceCard's rewrite). Tab goes on from it to the button that came in their place.
 * The place can take the focus only while it holds it (holdFocus): a click on its text focuses nothing.
 */
const madePlace = ref<HTMLElement>();
useKeepFocus(madePlace, () => {
  if (madePlace.value !== undefined) holdFocus(madePlace.value);
});
/**
 * A Range's "Try again" leaves as it is pressed ("Reading the alignment…" comes in its place), and "Show earlier matches"
 * or "Show later matches" as the press brings the first or the last Range. The focus on one of them goes to a Range's
 * label, and not to the page's body (WA2-AX-04): Try again's own Range, or the first Range that the press brought, where
 * the button's Tab would have gone on. Tab goes on from it to the Range's buttons.
 */
useKeepFocus(
  (focus) => {
    if (root.value?.contains(focus) !== true) return undefined;
    if (focus.closest('.range-more') !== null) return () => (brought === undefined ? undefined : labelOf(brought.id));
    const label = focus.closest('section.range-block')?.querySelector<HTMLElement>('.range-label') ?? undefined;
    return label === undefined ? undefined : () => label;
  },
  (target: () => HTMLElement | undefined) => {
    const label = target();
    if (label?.isConnected === true) holdFocus(label);
  },
);
/** The name of a Range's section for a screen reader: of the run's outfmt 0, or of the text made from its archive. */
const sectionLabel = (range: RangeEntry) => (range.text === 'stored' ? `Range ${range.n} in outfmt 0` : `Range ${range.n} from the run's archive`);

/**
 * Why a Range has no alignment where its subject has text, so that no notice above the Ranges says it: in a PHI-BLAST round
 * outfmt 0 shows -num_alignments subjects of each pattern occurrence, so a subject can have its alignments in one of them only.
 */
const notShownAlone = (range: RangeEntry): string | undefined =>
  range.text === 'missing' && subject.value?.text === 'stored' && props.state.made?.phase === 'failed'
    ? sentence(`The alignment of this HSP is not shown: ${props.state.made.reason}`)
    : undefined;

const sectionState = (range: RangeEntry): 'pending' | 'ready' | 'failed' => {
  const text = sections.get(sectionKey(range.id));
  return text === undefined ? 'pending' : text === null ? 'failed' : 'ready';
};
</script>

<template>
  <div ref="root" class="alignments" data-testid="alignments">
    <div v-if="subject" class="alignments-subject" data-testid="alignments-subject" :data-subject="subject.sIdx">
      <div class="tool-band alignments-nav">
        <span class="alignments-position muted small">Subject {{ formatCount(position + 1) }} of {{ formatCount(state.subjects.length) }}</span>
        <div ref="buttons" class="alignments-buttons">
          <div class="alignments-button-row">
            <button type="button" :aria-disabled="position <= 0 || undefined" data-testid="alignments-prev-subject" @click="selectSubject(-1)">Previous</button>
            <button
              type="button"
              :aria-disabled="position >= state.subjects.length - 1 || undefined"
              data-testid="alignments-next-subject"
              @click="selectSubject(1)"
            >
              Next
            </button>
            <FastaDownload
              ref="download"
              :results="results"
              :state="state"
              :files="files"
              :place="place"
              :s-idxs="shownSubject"
              :list-in="buttons"
              testid="alignments-download"
            >
              <button
                type="button"
                :aria-label="`${subjectAdded ? 'All matches in candidates' : 'Add all matches to candidates'}: ${subject.first.sseqid}`"
                :aria-disabled="subjectAdded || undefined"
                data-testid="alignments-add-subject"
                @click="add(subjectHsps)"
              >
                {{ subjectAdded ? 'All matches in candidates' : 'Add all matches to candidates' }}
              </button>
            </FastaDownload>
          </div>
        </div>
      </div>
      <p v-if="refusedAt()" class="error" data-testid="alignments-add-problem">{{ refusedAt() }}</p>
      <FastaFileStatus :files="files" :place="place" @focus-lost="download?.focus()" />
      <div ref="madePlace" data-testid="alignments-made">
        <pre v-if="heading !== undefined" v-scroll-focus="'outfmt 0 heading'" class="output subject-heading" data-testid="detail-heading">{{ heading }}</pre>
        <p v-if="subject.noHeading !== undefined" class="notice" data-testid="alignments-not-shown">
          {{ subject.noHeading }}
          <template v-if="retryable">
            <button type="button" class="link" data-testid="alignments-retry" @click="retryMade">Try again</button></template
          >
        </p>
        <p v-else-if="subject.text === 'making' && state.made?.phase === 'making'" class="muted" aria-busy="true" data-testid="alignments-making">
          <LosatLoader /><template v-if="waiting !== undefined">{{ waiting }} before making</template><template v-else>Making</template> the
          description and alignments of this subject from the run's archive (blast_formatter)…
          <template v-if="cancellable">
            <button type="button" class="link" data-testid="alignments-cancel" @click="emit('cancel')">Cancel</button></template
          >
        </p>
      </div>
      <!-- The fields on one line of the template: the spaces between them are part of the text. -->
      <p class="alignments-summary" data-testid="alignments-summary">
        <span><strong>Sequence ID:</strong> {{ subject.first.sseqid }}</span>  <span><strong>Length:</strong> {{ formatCount(subject.length) }}</span>  <span><strong>Number of Matches:</strong> {{ formatCount(subject.hspCount) }}<template v-if="ranges.length < subject.hspCount"> ({{ formatCount(ranges.length) }} shown)</template><template v-if="subject.atHspLimit"> <span class="badge" title="The subject has as many HSPs as -max_hsps keeps" data-testid="hsp-limit">max</span></template></span>
      </p>

      <HspTable :results="results" :state="state" @chosen="reveal($event)" />

      <p v-if="win.start > 0" class="range-more">
        <button type="button" data-testid="alignments-show-earlier" @click="showEarlier">
          Show earlier matches ({{ formatCount(win.start) }} more)
        </button>
      </p>
      <section
        v-for="range in shown"
        :key="sectionKey(range.id)"
        class="range-block"
        :class="{ selected: range === ranges[selectedAt] }"
        :data-testid="`range-${key(range.id)}`"
        :data-n="range.n"
      >
        <div class="range-head">
          <div class="range-title">
            <h4 class="range-label" data-testid="range-label">Range {{ range.n }}: {{ range.from }} to {{ range.to }}</h4>
            <button
              type="button"
              class="link"
              :aria-label="`${isAdded(range) ? 'In candidates' : 'Add to candidates'}: ${subject.first.sseqid}, Range ${range.n}`"
              :aria-disabled="isAdded(range) || undefined"
              :data-testid="`range-add-${key(range.id)}`"
              @click="add([range.id], sectionKey(range.id))"
            >
              {{ isAdded(range) ? 'In candidates' : 'Add to candidates' }}
            </button>
          </div>
          <span class="range-buttons">
            <button
              type="button"
              class="link"
              :disabled="range === ranges[ranges.length - 1]"
              data-testid="range-next"
              @click="selectRange(ranges[ranges.indexOf(range) + 1])"
            >
              Next Match
            </button>
            <button
              type="button"
              class="link"
              :disabled="range === ranges[0]"
              data-testid="range-previous"
              @click="selectRange(ranges[ranges.indexOf(range) - 1])"
            >
              Previous Match
            </button>
            <button type="button" class="link" :disabled="range === ranges[0]" data-testid="range-first" @click="selectRange(ranges[0])">
              First Match
            </button>
          </span>
        </div>
        <p v-if="refusedAt(sectionKey(range.id))" class="error" data-testid="range-add-problem">{{ refusedAt(sectionKey(range.id)) }}</p>

        <!-- The selected HSP: W4's detail, with its outfmt 6 row. -->
        <div
          v-if="detail && sameHsp(range.id, detail.id)"
          class="hsp-detail"
          data-testid="hsp-detail"
          :data-hsp="`${detail.id.qIdx}:${detail.id.rank}`"
          :data-state="detail.state"
        >
          <p v-if="entry?.orientation === 'unknown'" class="notice" data-testid="detail-strand-note">
            This HSP covers one letter of each sequence, so its coordinates do not show its strand, and the HSP record does not hold
            it.<template v-if="range.text !== 'missing'"> The <code>Strand=</code> line of its outfmt 0 section below shows it.</template>
          </p>
          <!-- A subject without text: its notice above says why. -->
          <p v-if="notShownAlone(range) !== undefined" class="notice" data-testid="range-not-shown">{{ notShownAlone(range) }}</p>
          <template v-if="range.text !== 'missing'">
            <p v-if="detail.state === 'failed'" class="error" data-testid="detail-error">The HSP could not be read: {{ detail.error }}</p>
            <p v-if="detail.state === 'loading'" class="muted"><LosatLoader />Reading the alignment…</p>
            <OutputText
              v-if="detail.section !== undefined"
              :text="detail.section"
              :label="sectionLabel(range)"
              class="range-text"
              data-testid="detail-section"
            />
          </template>
          <h5 class="row-label">outfmt 6 row</h5>
          <pre v-scroll-focus="'outfmt 6 row'" class="output row-text" data-testid="detail-row">{{ detail.row }}</pre>
        </div>

        <!-- Another HSP of the subject: its section, read when the block comes into view. -->
        <template v-else-if="range.text !== 'missing'">
          <OutputText
            v-if="sectionState(range) === 'ready'"
            :text="sections.get(sectionKey(range.id)) ?? ''"
            :label="sectionLabel(range)"
            class="range-text"
            data-testid="range-section"
            data-state="ready"
          />
          <p
            v-else-if="sectionState(range) === 'failed'"
            class="error"
            data-testid="range-section"
            data-state="failed"
            data-lazy="failed"
            :data-range="key(range.id)"
          >
            The alignment could not be read.
            <button type="button" class="link" data-testid="range-retry" @click="retry(range)">Try again</button>
          </p>
          <p v-else class="range-pending muted" data-testid="range-section" data-state="pending" data-lazy="pending" :data-range="key(range.id)">
            Reading the alignment…
          </p>
        </template>
        <p v-else-if="notShownAlone(range) !== undefined" class="notice" data-testid="range-not-shown">{{ notShownAlone(range) }}</p>
      </section>
      <p v-if="win.end < ranges.length" class="range-more">
        <button type="button" data-testid="alignments-show-later" @click="showLater">
          Show later matches ({{ formatCount(ranges.length - win.end) }} more)
        </button>
      </p>
    </div>
  </div>
</template>
