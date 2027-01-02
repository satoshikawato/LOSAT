<script setup lang="ts">
// What the lists of the selected query do not show, and why (design §11.2): a dry run, no hits, HSPs
// hidden by the view filters, a hit list that reached its limit (more subjects may match;
// it is not said that they do), and which subjects' alignments the run's outfmt 0 holds, the others' being shown from
// the text that blast_formatter makes from the run's archive (line WPUB's DECISIONS 66, Owner 2026-12-22).
import { computed, ref } from 'vue';
import { negativeList, noHspReason, sentence, type ResultsState } from '../application/results';
import { archiveOf } from '../application/run-kept';
import { flagGiven } from '../domain/result-index';
import { formatCount } from './format';
import { NO_HSP_TEXT } from './no-hsp-text';
import { placeParts } from './message-place-text';
import OptionName from './OptionName.vue';
import PlaceWords from './PlaceWords.vue';
import { useHeldHeight } from './keep-in-place';
import { vScrollFocus } from './scroll-focus';
import { holdFocus, useKeepFocus } from './useKeepFocus';

/**
 * `waiting`: what the job that makes the text from the run's archive waits for while it is in the queue (`alignmentsWaiting`);
 * `cancellable`: that job is queued or making, and its Cancel (`cancel`) ends it (review MAIN N2). `retry`: Try again after
 * a failure that is not the run's answer (a cancel, a failure of the page's side; `ResultsBrowser.retryMade`).
 */
const props = defineProps<{ state: ResultsState; waiting?: string | undefined; cancellable?: boolean | undefined }>();
/** `focus-lost`: the focus was on a button that left with its notice ("Clear the filters"): the panel moves it (WA2-AX-04). */
const emit = defineEmits<{ clear: []; cancel: []; retry: []; 'focus-lost': [] }>();

const totals = computed(() => props.state.queryTotals);
const limit = computed(() => props.state.loaded?.limits.maxTargetSeqs);
/** The option that sets the hit list of the tabular formats, which the HSP records and these lists follow. */
const limitFlag = computed(() => props.state.loaded?.limits.subjectFlag ?? '-max_target_seqs');
const limitGiven = computed(() => flagGiven(props.state.loaded?.run.snapshot.argv ?? [], limitFlag.value));
/** What outfmt 0 does with -num_descriptions / -num_alignments; undefined where neither is given. */
const outfmt0 = computed(() => props.state.loaded?.limits.outfmt0);
/** -sorthits orders outfmt 0's hit list: its first subjects are not the first ones in the engine's order. */
const sorted = computed(() => props.state.loaded?.limits.sorted === true);
/** Where the error of outfmt 0 is, in words, when the run could not write it, as the engine said; undefined where it was written. */
const outfmt0Error = computed(() => {
  const loaded = props.state.loaded;
  return loaded?.outfmt0Error === undefined ? undefined : placeParts(loaded.outfmt0Error, loaded.run);
});
/** Where the error of outfmt 6 and 7 is, in words, when the run could not write them, as the engine said; undefined where they were written. */
const tabularError = computed(() => {
  const loaded = props.state.loaded;
  return loaded?.tabularError === undefined ? undefined : placeParts(loaded.tabularError, loaded.run);
});
/**
 * The first pattern occurrence of psiblast's PHI-BLAST round, where it found no hits and outfmt 0 is the search of outfmt 6
 * and 7: outfmt 0 then writes "No hits found" for the query and nothing of the later occurrences, whose HSPs outfmt 6 and 7
 * hold (NCBI's `CBlastFormat::PrintPhiResult` asks only the first occurrence's results whether there are hits,
 * blast_format.cpp:2110-2116). Undefined otherwise, also where outfmt 0 could not be written.
 */
const phiFirstEmpty = computed(() => {
  const first = props.state.occurrences[0];
  const sameSearch = outfmt0.value === undefined || !outfmt0.value.separate;
  return first !== undefined && first.total === 0 && sameSearch && outfmt0Error.value === undefined ? { position: first.position } : undefined;
});
/** PHI-BLAST's round: outfmt 0 shows -num_alignments subjects of each pattern occurrence's result, not the query's first ones. */
const phiRound = computed(() => props.state.occurrences.length > 0);
const perOccurrence = computed(() => (phiRound.value ? ' for each pattern occurrence' : ''));
/** Why the selected query shows no HSP. */
const reason = computed(() => noHspReason(props.state));
/** What the engine wrote to the warnings (BLAST+'s "Query is Empty!"), as it wrote it. */
const engineWarnings = computed(() => props.state.loaded?.diagnostics.trim() ?? '');
const plural = (count: number, one: string, many = `${one}s`) => `${formatCount(count)} ${count === 1 ? one : many}`;

/**
 * The subjects of the selected query whose text the run's outfmt 0 does not hold, in words: "subjects 251 to 500" where
 * it holds the first ones in the engine's order, else "the other 3 subjects", or "this query's 500 subjects" where it
 * could not be written or, in a PHI-BLAST round, holds none (one subject: "subject 251", "the other subject", "this query's subject"); their number.
 */
const others = computed(() => {
  const all = totals.value?.subjects ?? 0;
  const stored = props.state.outfmt0Subjects;
  if (outfmt0Error.value !== undefined || (phiRound.value && stored === 0)) return { words: all === 1 ? "this query's subject" : `this query's ${plural(all, 'subject')}`, count: all };
  const count = all - stored;
  if (sorted.value || phiRound.value || outfmt0.value?.separate === true) return { words: count === 1 ? 'the other subject' : `the other ${plural(count, 'subject')}`, count };
  return { words: count === 1 ? `subject ${formatCount(all)}` : `subjects ${formatCount(stored + 1)} to ${formatCount(all)}`, count };
});
const capital = (words: string) => `${words.charAt(0).toUpperCase()}${words.slice(1)}`;
/** "description and alignments" of one subject, "descriptions and alignments" of several. */
const what = (count: number) => (count === 1 ? 'description and alignments' : 'descriptions and alignments');
/**
 * The text from the run's archive is being made, or its job waits in the queue: as the results know it (`state.made`), or
 * as the coordinator has its job (`cancellable`, ResultsPanel's `madeJob`), which a run opened again shows before a subject
 * past the stored outfmt 0 comes into view (review MAIN round 2, L3).
 */
const making = computed(() => props.state.made?.phase === 'making' || props.cancellable === true);
/**
 * What the notice says of the text made from the run's archive (`ResultsState.made`): that it is made when the subjects
 * come into view, before it is first needed (where the run has an archive that can be read); what its job waits for in
 * the queue (`waiting`), or that it is being made; not made and why; or shown from it, apart from the subjects whose
 * alignments in it are not those of the run's HSPs (`ResultsState.madeUnmatched`), which are counted and not said to be
 * shown.
 */
const madeWords = computed(() => {
  const { words, count } = others.value;
  const made = props.state.made;
  if (making.value && props.waiting !== undefined) {
    return `${props.waiting} before making the ${what(count)} of ${words} from the run's archive (blast_formatter).`;
  }
  if (making.value) return `Making the ${what(count)} of ${words} from the run's archive (blast_formatter).`;
  if (made?.phase === 'failed') return `The ${what(count)} of ${words} are not shown: ${sentence(made.reason)}`;
  const loaded = props.state.loaded;
  const archive = loaded === undefined ? undefined : archiveOf(loaded.run);
  if (made === undefined && (archive === undefined || !('output' in archive))) return '';
  if (made === undefined) return `The ${what(count)} of ${words} are made from the run's archive by blast_formatter when they come into view.`;
  const unmatched = Math.min(props.state.madeUnmatched, count);
  const notThose = (n: number) => `${n === 1 ? 'its' : 'their'} alignments in blast_formatter's text are not those of the run's HSPs.`;
  if (unmatched === 0) return `${capital(words)} ${count === 1 ? 'is' : 'are'} shown from the run's archive, formatted by blast_formatter.`;
  if (unmatched === count) return `The ${what(count)} of ${words} are not shown: ${notThose(count)}`;
  const shown = count - unmatched;
  return (
    `Of ${words}, ${formatCount(shown)} ${shown === 1 ? 'is' : 'are'} shown from the run's archive, formatted by blast_formatter. ` +
    `The ${what(unmatched)} of the other ${unmatched === 1 ? 'one' : formatCount(unmatched)} are not shown: ${notThose(unmatched)}`
  );
});
/** The negative list whose made headings of several definition lines are not shown (`ResultsState.withheldHeadings`). */
const withheldBy = computed(() => negativeList(props.state.loaded?.run.snapshot.argv ?? []) ?? '');

/**
 * A button of the notices that leaves with the focus on it does not drop the focus to the page's body (WA2-AX-04). The
 * Cancel and Try again of the text made from the run's archive leave as its job goes on (pressed, or Cancel as the job
 * ends), and their notice stays with the job's next words: it takes the focus, as a source card does when its buttons go
 * (SourceCard's rewrite), and Tab goes on from it to the button that came in their place; it can take the focus only
 * while it holds it (holdFocus). A notice that leaves with its button ("Clear the filters") hands the focus to the panel,
 * which moves it to the next control (`focus-lost`).
 */
const root = ref<HTMLElement | null>(null);
const madeNotice = ref<HTMLElement | null>(null);
useKeepFocus(
  (focus) => (madeNotice.value?.contains(focus) === true ? 'made' : root.value?.contains(focus) === true ? 'other' : undefined),
  (was) => {
    if (was === 'made' && madeNotice.value?.isConnected === true) holdFocus(madeNotice.value);
    else emit('focus-lost');
  },
);
// While the reader is at a plot, a table or a row of buttons below it, the notice does not become shorter as its words or its Cancel go: the page at
// its top could not keep what is under the pointer.
useHeldHeight(
  () => madeNotice.value,
  () => `${props.state.runId}:${props.state.qIdx}:${props.state.round ?? 0}`,
);
</script>

<template>
  <div ref="root" class="result-notices" aria-live="polite">
    <!-- A run that printed the command line's help or version searched nothing (line WQA's D14, 2026-11-20). -->
    <p v-if="reason === 'printed-help' || reason === 'printed-version'" class="notice" data-testid="results-notice" :data-kind="reason">
      {{ NO_HSP_TEXT[reason] }}
    </p>
    <p v-else-if="reason === 'dry-run'" class="notice" data-testid="results-notice" data-kind="dry-run">{{ NO_HSP_TEXT['dry-run'] }}</p>
    <div v-else-if="reason === 'empty-query'" class="notice" data-testid="results-notice" data-kind="empty-query">
      <p>{{ NO_HSP_TEXT['empty-query'] }}</p>
      <pre v-if="engineWarnings !== ''" v-scroll-focus="'Warnings'" class="output" data-testid="results-notice-engine">{{ engineWarnings }}</pre>
    </div>
    <p v-else-if="reason === 'no-tabular-hits'" class="notice" data-testid="results-notice" data-kind="no-tabular-hits">
      <OptionName name="-num_alignments" /> 0 leaves the hit list of outfmt 6 and 7 empty (the "No hits are being saved"
      error<template v-if="tabularError !== undefined">, <PlaceWords :parts="tabularError" /></template>), so this run has no HSP records; outfmt 0 is still
      written.
    </p>
    <p v-else-if="reason === 'no-tabular-output'" class="notice" data-testid="results-notice" data-kind="no-tabular-output">
      {{ NO_HSP_TEXT['no-tabular-output'] }} Their error is <PlaceWords :parts="tabularError ?? []" />.
    </p>
    <p v-else-if="reason === 'no-queries'" class="notice" data-testid="results-notice" data-kind="no-queries">
      {{ NO_HSP_TEXT['no-queries'] }}
    </p>
    <template v-else-if="totals">
      <p v-if="reason === 'no-hits'" class="notice" data-testid="results-notice" data-kind="no-hits">
        {{ NO_HSP_TEXT['no-hits'] }}
      </p>
      <p v-else-if="reason === 'filtered-out'" class="notice warn" data-testid="results-notice" data-kind="filtered-out">
        No HSPs of this query match the view filters ({{ plural(state.hidden.hsps, 'HSP') }} on
        {{ plural(state.hidden.subjects, 'subject') }} hidden).
        <button type="button" class="link" data-testid="results-notice-clear" @click="$emit('clear')">Clear the filters</button>
      </p>
      <p v-else-if="state.hidden.hsps > 0" class="notice" data-testid="results-notice" data-kind="filtered-some">
        The view filters hide {{ plural(state.hidden.hsps, 'HSP') }}
        <template v-if="state.hidden.subjects > 0">and {{ plural(state.hidden.subjects, 'subject') }}</template> of this query.
      </p>
      <p v-if="state.atSubjectLimit && limit !== undefined" class="notice" data-testid="results-notice" data-kind="subject-limit">
        This query has {{ plural(totals.subjects, 'subject') }}, the most that the search keeps
        ({{ limitGiven ? '' : 'the default of ' }}<OptionName :name="limitFlag" />: {{ formatCount(limit) }}). More
        subjects may match; a search with a larger <OptionName :name="limitFlag" /> would show them.
      </p>
      <p v-if="totals.subjects > 0 && phiFirstEmpty !== undefined" class="notice" data-testid="results-notice" data-kind="outfmt0-phi-no-hits">
        outfmt 0 writes "No hits found" for this query, because the first pattern occurrence<template v-if="phiFirstEmpty.position !== undefined">
          (at position {{ phiFirstEmpty.position }})</template
        >
        found no hits: outfmt 0 then shows none of the later occurrences' hits either. Their HSPs are in outfmt 6 and 7.
        {{ madeWords }}
      </p>
      <p
        v-else-if="totals.subjects > 0 && state.outfmt0Subjects < totals.subjects"
        ref="madeNotice"
        class="notice"
        data-testid="results-notice"
        :data-kind="outfmt0Error === undefined ? 'outfmt0-partial' : 'outfmt0-failed'"
        :data-made="state.made?.phase ?? 'none'"
      >
        <template v-if="outfmt0Error !== undefined">outfmt 0 could not be written (its error is <PlaceWords :parts="outfmt0Error" />).</template>
        <template v-else-if="outfmt0?.separate"
          >The run's outfmt 0 holds the alignments of {{ formatCount(state.outfmt0Subjects) }} of this query's
          {{ plural(totals.subjects, 'subject') }} as outfmt 6 and 7 keep their HSPs<template v-if="outfmt0.alignments !== undefined">
            (<OptionName name="-num_alignments" />: {{ formatCount(outfmt0.alignments) }}{{ perOccurrence }})</template
          >: its search has a hit list of its own<template v-if="outfmt0.hitList !== undefined">
            ({{ plural(outfmt0.hitList, 'subject') }} per query)</template
          >, because <OptionName name="-num_descriptions" /> and <OptionName name="-num_alignments" /> give it another size than outfmt 6 and
          7.</template
        >
        <template v-else-if="outfmt0 === undefined"
          ><template v-if="phiRound"
              >The run's outfmt 0 holds the alignments of {{ plural(state.outfmt0Subjects, 'subject') }} of this query's {{ formatCount(totals.subjects) }}</template
            ><template v-else>The run's outfmt 0 holds the alignments of the first {{ plural(state.outfmt0Subjects, 'subject') }} of this query</template
            ><template v-if="sorted">
            in its order of <OptionName name="-sorthits" /></template
          >
          (<OptionName name="-num_alignments" />: 250{{ perOccurrence }}, or <OptionName name="-max_target_seqs" /> when it is given).</template
        >
        <template v-else
          >The run's outfmt 0 holds the alignments of {{ plural(state.outfmt0Subjects, 'subject') }} of this query's
          {{ formatCount(totals.subjects) }}<template v-if="sorted"> in its order of <OptionName name="-sorthits" /></template
          ><template v-if="outfmt0.alignments !== undefined">
            (<OptionName name="-num_alignments" />: {{ formatCount(outfmt0.alignments) }}{{ perOccurrence }})</template
          >.</template
        >
        {{ madeWords }}
        <template v-if="cancellable">
          <button type="button" class="link" data-testid="made-cancel" @click="$emit('cancel')">Cancel</button></template
        >
        <template v-if="!making && state.made?.phase === 'failed' && !state.made.final">
          <button type="button" class="link" data-testid="made-retry" @click="$emit('retry')">Try again</button></template
        >
        <template v-if="state.withheldHeadings > 0"
          >The definition lines of {{ plural(state.withheldHeadings, 'subject') }} are not shown: with <OptionName :name="withheldBy" /> the
          search's output may leave some of {{ state.withheldHeadings === 1 ? 'its' : 'their' }} lines out, and blast_formatter writes them
          all.</template
        >
      </p>
    </template>
  </div>
</template>
