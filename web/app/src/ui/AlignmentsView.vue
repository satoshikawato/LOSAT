<script setup lang="ts">
// The Alignments tab (S13b, docs/web/ncbi_ui_mapping.md "Alignments"), after NCBI's block of a
// subject: the selected subject's outfmt 0 heading as written, "Sequence ID", "Length" and
// "Number of Matches", the subject's HSP table, then one block per HSP in the engine's order,
// "Range n: a to b" with "Next Match", "Previous Match" and "First Match", and the HSP's outfmt 0
// section as written. The selected HSP's block holds W4's detail (its outfmt 6 row, and why outfmt
// 0 does not show it). Nothing of the alignment is drawn again here. The band of the subject has NCBI's "Download" of
// that subject's sequence as FASTA (FastaDownload.vue, as the Descriptions' for the marked subjects), and the state of
// its file. Beside NCBI's buttons, a subject's HSPs or a Range's go into the candidates.
//
// A pair may have thousands of HSPs: the blocks are the selected Range and up to 25 on each side
// (more on request), and a block reads its section only when it comes into view. Sections that
// arrive in the same frame are shown together, so that the page is measured once a frame.
import { computed, nextTick, onMounted, onUnmounted, reactive, ref, watch } from 'vue';
import type { Candidates } from '../application/candidates';
import { sameHsp, type HspId, type RangeEntry, type ResultsBrowser, type ResultsState } from '../application/results';
import { flagGiven, windowAround } from '../domain/result-index';
import { allInCandidates, useAddToCandidates } from './add-to-candidates';
import FastaDownload from './FastaDownload.vue';
import FastaFileStatus from './FastaFileStatus.vue';
import type { FastaFiles } from './fasta-files';
import { formatCount } from './format';
import HspTable from './HspTable.vue';
import { keepInPlace, NOWHERE, topOf, type Place } from './keep-in-place';
import { placeParts } from './message-place-text';
import PlaceWords from './PlaceWords.vue';
import LosatLoader from './LosatLoader.vue';
import OptionName from './OptionName.vue';
import OutputText from './OutputText.vue';
import { vScrollFocus } from './scroll-focus';
import { subjectPlace } from './subject-marks';

const props = defineProps<{
  results: ResultsBrowser;
  state: ResultsState;
  candidates: Candidates;
  /** The keys of the HSPs that the candidates have. */
  inCandidates: ReadonlySet<string>;
  files: FastaFiles;
}>();

/** Ranges shown on each side of the selected one, and added by "Show earlier/later matches". */
const REACH = 25;

const root = ref<HTMLElement>();
const subject = computed(() => props.state.subjects.find((s) => s.sIdx === props.state.sIdx));
/** The subject's position in the Descriptions' order. */
const position = computed(() => props.state.subjects.findIndex((s) => s.sIdx === props.state.sIdx));
/** NCBI's "Download" of the subject: the subject that it takes, and where its file is asked. */
const shownSubject = computed<readonly number[]>(() => (subject.value === undefined ? [] : [subject.value.sIdx]));
const place = computed(() => (subject.value === undefined ? '' : subjectPlace(props.state, subject.value.sIdx)));
/** Its button gets the focus back from the file's Cancel. */
const download = ref<{ focus(): void }>();
/** The box of the band's buttons: their row, and under it the open list of "Download" (FastaDownload `listIn`). */
const buttons = ref<HTMLElement>();
const ranges = computed(() => props.state.ranges);
const selectedAt = computed(() => ranges.value.findIndex((range) => sameHsp(range.id, props.state.hsp)));
const detail = computed(() => props.state.detail);
const entry = computed(() => props.state.hsps.find((hsp) => sameHsp(hsp.id, detail.value?.id)));
const limitGiven = computed(() => flagGiven(props.state.loaded?.run.snapshot.argv ?? [], '-max_target_seqs'));
/** What outfmt 0 does with -num_descriptions / -num_alignments; undefined where neither is given. */
const outfmt0 = computed(() => props.state.loaded?.limits.outfmt0);
/** -sorthits orders outfmt 0's hit list: its first subjects are not the first ones in the engine's order. */
const sorted = computed(() => props.state.loaded?.limits.sorted === true);
/** Where the error of outfmt 0 is, in words, when the run could not write it, as the engine said; undefined where it was written. */
const outfmt0Error = computed(() => {
  const loaded = props.state.loaded;
  return loaded?.outfmt0Error === undefined ? undefined : placeParts(loaded.outfmt0Error, loaded.run);
});
const plural = (count: number, one: string, many = `${one}s`) => `${formatCount(count)} ${count === 1 ? one : many}`;
/** The subjects whose alignments outfmt 0 shows, "3 subjects" or "subjects" where -num_alignments cannot be read. */
const alignedSubjects = computed(() => (outfmt0.value?.alignments === undefined ? 'subjects' : plural(outfmt0.value.alignments, 'subject')));

/** The subject's heading in outfmt 0, as written: read with the selected HSP, or for the Descriptions. */
const heading = computed(() => {
  const sIdx = props.state.sIdx;
  if (sIdx === undefined || subject.value?.inOutfmt0 !== true) return undefined;
  const ofSubject = detail.value !== undefined && ranges.value.some((range) => sameHsp(range.id, detail.value?.id));
  return props.state.headings.get(sIdx) ?? (ofSubject ? detail.value?.heading : undefined);
});

/** Every HSP of the subject in this query and round, also those that a view filter hides, as the Descriptions take a marked subject. */
const subjectHsps = computed(() => (subject.value === undefined ? [] : props.results.hspIdsOfSubject(subject.value.sIdx)));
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
 * read (keep-in-place.ts): the reader's place first (the Dot Plot under the pointer or with the
 * focus); else the Range being read (rangeAnchor), measured only then. Out of view, the Alignments
 * keep only the reader's place: a block that grows above the plot moves it as much.
 */
function keepRangesInPlace(change: () => void): Promise<void> {
  if (!inView) return keepInPlace(NOWHERE, change);
  let anchor: Place | undefined;
  return keepInPlace(() => (anchor ??= rangeAnchor())(), change);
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

function showEarlier(): void {
  void keepRangesInPlace(() => (win.value = { start: Math.max(0, win.value.start - REACH), end: win.value.end }));
}
function showLater(): void {
  win.value = { start: win.value.start, end: Math.min(ranges.value.length, win.value.end + REACH) };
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
  const label = root.value?.querySelector<HTMLElement>(`[data-testid="range-${key(id)}"] .range-label`);
  if (label === null || label === undefined) return;
  label.scrollIntoView({ block: 'start' });
  if (focus) label.focus({ preventScroll: true });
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
/** Failed blocks that left the screen: they are read again when they come back into view. */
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
  const k = sectionKey(range.id);
  away.delete(k);
  sections.delete(k);
  read(range);
}

let observer: IntersectionObserver | undefined;
let viewObserver: IntersectionObserver | undefined;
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
onMounted(() => {
  observer = new IntersectionObserver(
    (entries) => {
      if (!inView) return;
      for (const item of entries) {
        const k = (item.target as HTMLElement).dataset['range'];
        const range = shown.value.find((r) => key(r.id) === k);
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
  viewObserver = new IntersectionObserver(
    (entries) => {
      const visible = entries.some((entry) => entry.isIntersecting);
      if (visible === inView) return;
      inView = visible;
      if (!visible) {
        observer?.disconnect();
        observeDirty = true;
        return;
      }
      if (winDirty) void keepRangesInPlace(syncWin);
      flushArrived();
      if (observeDirty) void nextTick(observe);
    },
    { rootMargin: '0px 0px 300px 0px' },
  );
  if (root.value !== undefined) viewObserver.observe(root.value);
  observe();
});
onUnmounted(() => {
  observer?.disconnect();
  viewObserver?.disconnect();
  if (arrival !== 0) cancelAnimationFrame(arrival);
});
watch([shown, () => props.state.hsp, () => sections.size], () => void nextTick(observe), { flush: 'post' });

// The subject's heading, once per subject.
watch(
  () => [props.state.sIdx, subject.value?.inOutfmt0] as const,
  ([sIdx, inOutfmt0]) => {
    if (sIdx !== undefined && inOutfmt0 === true) props.results.requestHeadings([sIdx]);
  },
  { immediate: true },
);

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
      <pre v-if="heading !== undefined" v-scroll-focus="'outfmt 0 heading'" class="output subject-heading" data-testid="detail-heading">{{ heading }}</pre>
      <!-- The fields on one line of the template: the spaces between them are part of the text. -->
      <p class="alignments-summary" data-testid="alignments-summary">
        <span><strong>Sequence ID:</strong> {{ subject.first.sseqid }}</span>  <span><strong>Length:</strong> {{ formatCount(subject.length) }}</span>  <span><strong>Number of Matches:</strong> {{ formatCount(subject.hspCount) }}<template v-if="ranges.length < subject.hspCount"> ({{ formatCount(ranges.length) }} shown)</template></span>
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
            <h4 class="range-label" tabindex="-1" data-testid="range-label">Range {{ range.n }}: {{ range.from }} to {{ range.to }}</h4>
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
            it. The <code>Strand=</code> line of its outfmt 0 section below shows it.
          </p>
          <p v-if="detail.state === 'failed'" class="error" data-testid="detail-error">The HSP could not be read: {{ detail.error }}</p>
          <template v-if="range.inOutfmt0">
            <p v-if="detail.state === 'loading'" class="muted"><LosatLoader />Reading the alignment…</p>
            <OutputText
              v-if="detail.section !== undefined"
              :text="detail.section"
              :label="`Range ${range.n} in outfmt 0`"
              class="range-text"
              data-testid="detail-section"
            />
          </template>
          <p v-else-if="outfmt0Error !== undefined" class="notice" data-testid="detail-not-in-outfmt0">
            No outfmt 0 alignment is linked to this HSP: outfmt 0 could not be written, and its error is <PlaceWords :parts="outfmt0Error" />. The outfmt 6 row
            below and outfmt 7 hold the HSP.
          </p>
          <p v-else-if="outfmt0?.separate" class="notice" data-testid="detail-not-in-outfmt0">
            No outfmt 0 alignment is linked to this HSP. Its search has a hit list of its own<template v-if="outfmt0.hitList !== undefined">
              ({{ plural(outfmt0.hitList, 'subject') }} per query)</template
            >, because <OptionName name="-num_descriptions" /> and <OptionName name="-num_alignments" /> give it another size
            than outfmt 6 and 7, and it shows the alignments of its first {{ alignedSubjects }}<template v-if="sorted">
              in its order of <OptionName name="-sorthits" /></template
            >
            (<OptionName name="-num_alignments" />). Those can be other subjects, or another set of HSPs of a subject (which may
            include this one), than outfmt 6 and 7 keep. The outfmt 6 row below and outfmt 7 hold the HSP.
          </p>
          <p v-else class="notice" data-testid="detail-not-in-outfmt0">
            outfmt 0 does not show this HSP. It shows the alignments of the first {{ state.outfmt0Subjects }} subjects of this query<template
              v-if="sorted"
            >
              in its order of <OptionName name="-sorthits" /></template
            >
            (<OptionName name="-num_alignments" />: <template v-if="outfmt0?.alignments !== undefined">{{ outfmt0.alignments }}</template
            ><template v-else>250</template
            ><template v-if="limitGiven">, here <OptionName name="-max_target_seqs" /></template
            >), and this subject <template v-if="sorted">is not one of them</template><template v-else>comes after them</template>. The outfmt 6
            row below and outfmt 7 hold the HSP.
          </p>
          <h5 class="row-label">outfmt 6 row</h5>
          <pre v-scroll-focus="'outfmt 6 row'" class="output row-text" data-testid="detail-row">{{ detail.row }}</pre>
        </div>

        <!-- Another HSP of the subject: its section, read when the block comes into view. -->
        <template v-else-if="range.inOutfmt0">
          <OutputText
            v-if="sectionState(range) === 'ready'"
            :text="sections.get(sectionKey(range.id)) ?? ''"
            :label="`Range ${range.n} in outfmt 0`"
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
        <p v-else class="muted small" data-testid="range-not-in-outfmt0">outfmt 0 does not show this HSP.</p>
      </section>
      <p v-if="win.end < ranges.length" class="range-more">
        <button type="button" data-testid="alignments-show-later" @click="showLater">
          Show later matches ({{ formatCount(ranges.length - win.end) }} more)
        </button>
      </p>
    </div>
  </div>
</template>
