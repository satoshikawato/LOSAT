<script setup lang="ts">
// One input of a role: its name, its records, and what the engine's check says of it. The check's
// verdict and the warnings are told to a screen reader when they change (WA2-AX-03), in the
// card's words after its name; "Remove" and "Put each accession on its own line" ask the role's
// block, which moves the focus on, and the buttons that rewrite the box keep it on the card (rewrite).
import { computed, nextTick, ref, watch } from 'vue';
import { recordId, type InputRole } from 'losat/domain';
import type { DraftSource, DraftState, SearchDraft, SubjectForDatabase } from '../application/draft';
import type { SubjectDatabase } from '../application/subject-database';
import { cannotFollow, cannotFollowText, includedCountOf, noSequenceOf, queryEndBefore, readingProgram, searchesDatabases, tooLargeText } from '../application/draft';
import { accessionsOnALine, isSeqIdReason, pointsToFetch } from '../domain/accession';
import { duplicateCount as duplicatesIn, duplicateMarks, includedLetters, includedOfKind, MAKE_IN_TOOLS } from '../domain/dataset';
import { programById, residueUnit, sequenceKind } from '../domain/programs';
import { withUnit } from '../domain/units';
import { announce } from './announcer';
import { formatBytes, formatCount } from './format';
import LosatLoader from './LosatLoader.vue';
import MakeDatabase from './MakeDatabase.vue';
import RecordList from './RecordList.vue';
import { vScrollFocus } from './scroll-focus';
import { holdFocus, useKeepFocus } from './useKeepFocus';

const props = defineProps<{
  draft: SearchDraft;
  state: DraftState;
  role: InputRole;
  source: DraftSource;
  index: number;
  subjectDatabase: SubjectDatabase;
  /** The subject of `Make database`, given to the card of the one Subject FASTA input that it is offered for (subjectForDatabase). */
  databaseOffer?: SubjectForDatabase | undefined;
}>();
defineEmits<{ remove: []; splitAccessions: [] }>();

/** The program that reads the sequences, which the search strategy file can name. */
const reads = computed(() => programById(readingProgram(props.state)));
const kind = computed(() => sequenceKind(reads.value, props.role));
const unit = computed(() => residueUnit(kind.value));
// The record table's columns: each count below is one pass over them, and a record's ID is read only where it is shown.
const table = computed(() => props.source.base?.records);
const recordCount = computed(() => table.value?.count ?? 0);
const includedCount = computed(() => includedCountOf(props.source));
const totalLength = computed(() => (table.value === undefined ? 0 : includedLetters(table.value, props.source.excluded)));
const duplicates = computed(() => (table.value === undefined ? new Uint8Array(0) : duplicateMarks(table.value)));
const duplicateCount = computed(() => (table.value === undefined ? 0 : duplicatesIn(table.value)));
const otherKind = computed(() =>
  table.value === undefined ? 0 : includedOfKind(table.value, props.source.excluded, kind.value === 'nucleotide' ? 'protein' : 'nucleotide'),
);
/** The line while the source is read: the share of its bytes the scan has taken, once the first chunk is read (line WUX, 2026-12-01). */
const readingText = computed(() =>
  props.source.readPercent === undefined ? 'Reading the records…' : `Reading the records… ${props.source.readPercent}%`,
);
const otherKindName = computed(() => (kind.value === 'nucleotide' ? 'protein' : 'nucleotide'));
const programLabel = computed(() => reads.value.label);
/**
 * What runs take of the input holds no residue (an empty file, white space, deflines alone, or only
 * records without residues included): the engine reads it, and a run searches it as the command line
 * does, so the card says what that gives in place of the check mark of "Accepted", in words that fit a
 * query and a subject (line WQA's sweep, D4, 2026-11-19, and its review; `noSequenceOf`).
 */
const noSequence = computed(() => noSequenceOf(props.source));
const NO_SEQUENCE_TEXT = {
  none: 'This input has no sequence, so it adds nothing to the search, and the run may end with an error. Add a sequence or remove it.',
  excluded:
    'Only records without a sequence are included, so this input adds nothing to the search, and the run may end with an error. Include a record that has a sequence, or remove this input.',
} as const;
/** Why the engine cannot hold the input though its records were read, and what to do (`SourceCheck`'s `tooLarge`). */
const uncheckedLarge = computed(() =>
  props.source.check?.state === 'error' && props.source.check.tooLarge === true ? tooLargeText(props.state, props.role, props.source) : undefined,
);
/**
 * A subject too large to be searched as FASTA, on a card without `Make database` (several inputs, which one database is not made
 * of while one of them cannot be read or checked): the card says where a database of it is made instead. Not for a file that does not start
 * as FASTA, whose card says what it is, nor where the form could not search the database.
 */
const largeElsewhere = computed(
  () =>
    (props.source.tooLarge === true || uncheckedLarge.value !== undefined) &&
    props.source.lead === undefined &&
    props.role === 'subject' &&
    searchesDatabases(props.state) &&
    props.databaseOffer === undefined,
);
const title = computed(() => (props.source.origin === 'paste' ? `Pasted sequences (${props.source.name})` : props.source.name));
/** The role's sources when one Combined input reads them in turn (else none). */
const combined = computed(() => (props.state[props.role].mode === 'combined' ? props.state[props.role].sources : undefined));
const combinedQuery = computed(() => (props.role === 'query' ? combined.value : undefined));
/**
 * The input starts without a defline after another input of a Combined input, which no run takes: the card says only that
 * (review L-c, 2026-11-20), whatever its reader says.
 */
const followsNot = computed(
  () => props.source.check?.state === 'ok' && combined.value !== undefined && cannotFollow(combined.value, props.source),
);
/**
 * The reader's error that ends the query's records (`SourceCheck`'s `readerError`, the command line's text): a run that reads
 * that far fails with it, as the command line does, so the card warns and the run is not refused (line WQA's D10, 2026-11-19).
 */
const readerError = computed(() =>
  props.source.check?.state === 'ok' && !followsNot.value ? props.source.check.readerError : undefined,
);
/**
 * A source before this one whose reader's error ends the Combined query input: a run does not read this one, so its card
 * does not say "Accepted" (review L2, 2026-11-20).
 */
const endedBy = computed(() => (combinedQuery.value === undefined ? undefined : queryEndBefore(combinedQuery.value, props.source)));
/** A source's name in the card's sentences. */
const sourceName = (source: DraftSource) => (source.origin === 'paste' ? 'the pasted sequences' : source.name);
/**
 * What the card of an input after a reader's error says. A run does not read past that error, but it may end before it, with
 * an error of an earlier query batch (an ID repeated under -parse_deflines): correcting that error is needed to search this
 * input, and may not be enough (line WQA's D28, review r1 M1, 2026-11-27).
 */
const notSearchedText = (before: DraftSource) =>
  `Not searched: a run does not read past the error in ${sourceName(before)}, before this input. Correct that error, or choose Separate to search each input alone.`;
/** A Combined query input has sources after this one, which a run does not read past this one's error. */
const sourcesAfter = computed(() => {
  const sources = combinedQuery.value;
  return sources !== undefined && sources.findIndex((source) => source.key === props.source.key) < sources.length - 1;
});
/** The first line number that a reader's message names ("Near line 6, ..."), if any. */
const lineOf = (message: string | undefined) => {
  const found = message === undefined ? null : /\bline (\d+)/.exec(message);
  return found === null ? undefined : Number(found[1]);
};
/**
 * The warning of a reader's error, with what to do (review L2 and M-a, 2026-11-20): a run that reaches it fails there, and
 * keeps only the outputs that the command line writes before it (line WQA's sweep, D15): the reports of the query batches
 * before the error's. The records read together with the error, in its batch, have no results: a batch holds about 10000
 * letters of BLASTP's queries and one record of PSI-BLAST's, which searches one query at a time, so the records before
 * the error keep their results in PSI-BLAST and, in a query of 10000 letters or fewer, have none in BLASTP. With
 * the error in the first batch outfmt 0 keeps only its prolog (-html its page's head, outfmt 15 the start of its JSON),
 * while outfmt 5, 6 and 7 are empty. The sentence names no size, so it holds for each program (review r2 M1 and L1,
 * 2026-11-27). It says neither that the run ends with this error nor that it gives no
 * results (line WQA's D28, 2026-11-27): an error that comes before it (a query ID repeated under -parse_deflines in an
 * earlier batch) ends the run first, and an error in a later batch comes after the hits of the batches before. A batch is
 * the run's (in a Combined input, all of its inputs): the records of this input that close a batch of an earlier input's
 * records keep their results (review r1 L1). The message is the run's:
 * in a Combined input the line it names counts the inputs before this one, and with records excluded it counts the records
 * included (`SearchDraft`'s check), so the card adds this input's own line where the two differ (review L-b, 2026-11-20).
 */
const readerErrorText = (message: string) => {
  const own = lineOf(props.source.base?.readerError?.message);
  const run = lineOf(message);
  const where = own !== undefined && run !== undefined && own !== run ? ` (line ${own} of ${sourceName(props.source)})` : '';
  return [
    `A run that reaches this error fails there, as the command line does: ${message} The records searched before it keep their results; the records read together with it have none (PSI-BLAST reads one record at a time). Correct that line${where} to search this input.`,
    ...(sourcesAfter.value ? ['The run does not read the inputs after this one.'] : []),
  ].join(' ');
};
/** What the card says of an input that cannot follow another input (`followsNot`). */
const followsNotText = computed(() => `This input ${cannotFollowText(props.source)}`);
/**
 * The input cannot be read from its start: the scan failed, or the reader's error comes before its first record. The hints that
 * make its first line readable (a defline, the byte order mark) are for such an input, with the reader's message.
 */
const stopsAtStart = computed(
  () =>
    (props.source.status === 'failed' && !unread.value) ||
    (props.source.status === 'ready' && props.source.base?.readerError !== undefined && recordCount.value === 0),
);
/**
 * A pasted text of accessions only that are not one per line (WA2-OP-04): Fetch takes them one per line, so the card offers
 * to put each on its own line. It does not depend on the reader: a list with no versions (AB000001 MH011443) reads as a
 * sequence (ABMH) and a ✓, though it is a list of accessions.
 */
const splitsAccessions = computed(
  () => props.source.origin === 'paste' && props.source.status !== 'indexing' && accessionsOnALine(props.state[props.role].paste) !== undefined,
);
const hasMark = computed(() => props.source.lead !== undefined && 'mark' in props.source.lead);
/**
 * The input could not be read because a part of LOSAT could not be loaded or stopped (line WQA's sweep, D1): the card
 * does not blame the input, nor offer to change it; the page says what failed and what to do (AppView).
 */
const unread = computed(() => props.source.status === 'failed' && props.source.unavailable === true);
/** What the card says of such an input, and of one whose check could not run for the same reason. */
const UNREAD = 'Not read.';
const UNCHECKED = 'Not checked.';
/**
 * Why the engine does not take the input, in its words: its reader's refusal when the input was read, or its check's
 * refusal of an input that was read before the reader changed (a `-conffile` taken away turns the data loaders on). The
 * card's remedies for a Seq-id first line answer either (line WQA's D13 round 2, L2, 2026-11-20).
 */
const refusal = computed(() => {
  const source = props.source;
  if (source.status === 'failed') return unread.value ? undefined : source.error;
  return source.status === 'ready' && source.check?.state === 'refused' ? source.check.message : undefined;
});
/**
 * The first line of a pasted text is an accession that the engine reads as a Seq-id: Fetch takes accessions only (WA2-OP-04).
 * Not when the box is a list of accessions, whose button puts them one per line, and so says the same.
 */
const fetchHint = computed(
  () => props.source.origin === 'paste' && !splitsAccessions.value && pointsToFetch(refusal.value, props.state[props.role].paste),
);
/**
 * A pasted text whose first line the engine reads as a Seq-id (which NCBI BLAST+ would fetch) and refuses (WA2-OP-04): the
 * line is not data, and "Add the line >pasted_..." would make it the first data line, so the card puts ">" before it instead.
 */
const seqIdFirstLine = computed(
  () => props.source.origin === 'paste' && !hasMark.value && !splitsAccessions.value && isSeqIdReason(refusal.value),
);
/**
 * The other remedy of the engine's sentence on a Seq-id first line is the CLI's: `DATA_LOADERS=none` in `.ncbirc`, which
 * the browser has not. The search reads the setting from the file of `-conffile`, so the card says where it goes there
 * (line WQA's D13 round 2, L3, 2026-11-20). Not for a list of accessions, which its own press answers.
 */
const loadersHint = computed(() => !splitsAccessions.value && isSeqIdReason(refusal.value));
const LOADERS_HINT =
  'In the browser, LOSAT reads this setting from the file of -conffile, not from .ncbirc: add -conffile NAME to Additional options, and choose a file whose [BLAST] section has DATA_LOADERS=none.';
/** A pasted text that does not start with a defline and cannot be read; a byte order mark, a Seq-id and accessions on a line have their own hints. */
const needsDefline = computed(() => {
  const text = props.state[props.role].paste.trimStart();
  return (
    props.source.origin === 'paste' &&
    stopsAtStart.value &&
    !hasMark.value &&
    !seqIdFirstLine.value &&
    !splitsAccessions.value &&
    text !== '' &&
    !text.startsWith('>')
  );
});
/** The card's sentence on Fetch, for a first line that is an accession and a Seq-id to the engine. */
const FETCH_HINT = 'To fetch accessions, put only the accessions in the box, one per line.';
const refusedRecord = computed(() => (props.source.check?.state === 'refused' ? props.source.check.record : undefined));
/** Why a source that starts with a byte order mark cannot be read (WA-IN-05); the engine's message is NCBI's. */
const markHint = computed(() => {
  const lead = props.source.lead;
  if (!stopsAtStart.value || lead === undefined || !('mark' in lead)) return undefined;
  if (props.source.origin === 'paste') return 'The text starts with a byte order mark (U+FEFF).';
  return lead.mark === 'UTF-16'
    ? 'The file is UTF-16 text. Save it as plain UTF-8 or ASCII text.'
    : 'The file starts with a UTF-8 byte order mark. Save it as plain text without the mark (UTF-8 or ASCII).';
});
const FORMAT_NAMES = { GenBank: 'a GenBank flat file', EMBL: 'an EMBL or UniProt flat file', FASTQ: 'a FASTQ file' } as const;
/** Another sequence file format, which the engine reads as FASTA text as the command line does (WA-IN-04). */
const formatName = computed(() => {
  const lead = props.source.lead;
  return lead !== undefined && 'format' in lead ? FORMAT_NAMES[lead.format] : undefined;
});
const card = ref<HTMLElement | null>(null);
/**
 * Asks the draft to rewrite the box ("Add the line", "Put '>'", "Remove the byte order mark"): the input is read again, so
 * the button goes, and the focus goes to the card, which the live region then speaks of, not to the page's body (WA2-AX-04).
 * The card takes it only while it holds it (holdFocus): a click on its text focuses nothing.
 */
async function rewrite(change: () => void): Promise<void> {
  change();
  await nextTick();
  if (card.value !== null) holdFocus(card.value);
}
/**
 * "Exclude record #n" goes as it is pressed (the input is checked again without the record): the focus on it goes to the
 * card, as the rewrite's, and not to the page's body (WA2-AX-04).
 */
const refusedLine = ref<HTMLElement | null>(null);
useKeepFocus(refusedLine, () => {
  if (card.value !== null) holdFocus(card.value);
});
const testid = computed(() => `${props.role}-source-${props.index}`);

const recordsText = (count: number) => `${formatCount(count)} ${count === 1 ? 'record' : 'records'}`;
/**
 * What the card says once the input is read and checked (undefined until then), as the screen shows
 * it, and its facts without the mode's name (`key`).
 */
const verdict = computed(() => {
  const source = props.source;
  const parts: string[] = [];
  const check = source.check;
  if (source.status === 'indexing' || (source.status !== 'failed' && (check === undefined || check.state === 'pending'))) return undefined;
  const key = JSON.stringify([
    source.status,
    source.error,
    markHint.value,
    fetchHint.value,
    check?.state,
    check === undefined ? undefined : check.state === 'ok' ? [check.records, check.readerError] : 'message' in check ? check.message : undefined,
    endedBy.value?.key,
    sourcesAfter.value,
    followsNot.value,
    includedCount.value === 0,
    noSequence.value,
    otherKind.value,
    otherKind.value > 0 ? kind.value : '',
    duplicateCount.value,
    formatName.value,
    largeElsewhere.value,
  ]);
  // The hints that make the first line readable come with the card's first sentence whatever the check says, as on the
  // screen (review L1, 2026-11-20): the engine's refusal of a Seq-id first line (`refusal`), and a byte order mark
  // before the reader's first record (`stopsAtStart`).
  const hints = [
    ...(fetchHint.value ? [FETCH_HINT] : []),
    ...(loadersHint.value ? [LOADERS_HINT] : []),
    ...(markHint.value ? [markHint.value] : []),
  ];
  if (unread.value) {
    parts.push(UNREAD);
  } else if (source.tooLarge === true) {
    parts.push(tooLargeText(props.state, props.role, source), ...(largeElsewhere.value ? [MAKE_IN_TOOLS] : []), ...hints);
  } else if (source.status === 'failed') {
    parts.push(`This input cannot be read: ${source.error ?? ''}`, ...hints);
  } else if (check !== undefined) {
    if (check.state === 'ok' && endedBy.value !== undefined) parts.push(notSearchedText(endedBy.value));
    else if (followsNot.value) parts.push(followsNotText.value);
    else if (check.state === 'ok' && check.readerError !== undefined) parts.push(readerErrorText(check.readerError));
    else if (check.state === 'ok') {
      parts.push(noSequence.value ? NO_SEQUENCE_TEXT[noSequence.value] : `Accepted by the ${programLabel.value} engine: ${recordsText(check.records)}`);
    }
    else if (check.state === 'refused') parts.push(`The ${programLabel.value} engine refuses this input: ${check.message}`);
    else if (uncheckedLarge.value !== undefined) parts.push(uncheckedLarge.value, ...(largeElsewhere.value ? [MAKE_IN_TOOLS] : []));
    else if (check.state === 'error') parts.push(check.unavailable === true ? UNCHECKED : `The input could not be checked here (${check.message}).`);
    parts.push(...hints);
    if (otherKind.value > 0) {
      parts.push(
        `${formatCount(otherKind.value)} ${otherKind.value === 1 ? 'record looks' : 'records look'} like ${otherKindName.value} sequences, but ${programLabel.value} reads the ${props.role} as ${kind.value}.`,
      );
    }
    if (duplicateCount.value > 0) parts.push(`${formatCount(duplicateCount.value)} records share an ID with another record.`);
  }
  if (formatName.value) parts.push(`This looks like ${formatName.value}. LOSAT reads it as FASTA, so its text becomes sequence. Convert it to FASTA first.`);
  return { text: `${title.value}: ${parts.join(' ')}`, key };
});
/**
 * Told when it changes: not again after each check of the same input (each pause in typing, each
 * change of mode) that finds what the last one found.
 */
/** A card that shows an input already checked (mounted again) does not tell it again. */
let toldKey = verdict.value?.key;
watch(verdict, (now) => {
  if (now === undefined || now.key === toldKey) return;
  toldKey = now.key;
  announce(now.text);
});
</script>

<template>
  <li
    ref="card"
    class="source"
    :data-testid="testid"
    :data-status="source.status"
    :data-index-ms="source.indexMs"
    :data-check-ms="source.checkMs"
  >
    <div class="source-head">
      <strong class="source-name">{{ title }}</strong>
      <span class="muted">{{ formatBytes(source.size) }}</span>
      <button type="button" class="link source-remove" :data-testid="`${testid}-remove`" @click="$emit('remove')">
        Remove
      </button>
    </div>

    <p v-if="source.status === 'indexing'" class="muted" :data-testid="`${testid}-reading`">
      <LosatLoader />{{ readingText }}
    </p>
    <template v-else-if="source.status === 'failed'">
      <p v-if="unread" class="muted" :data-testid="`${testid}-unread`">{{ UNREAD }}</p>
      <template v-else-if="source.tooLarge">
        <p class="error" :data-testid="`${testid}-error`">{{ tooLargeText(state, role, source) }}</p>
        <p v-if="largeElsewhere" class="hint" :data-testid="`${testid}-large-hint`">{{ MAKE_IN_TOOLS }}</p>
        <MakeDatabase
          v-if="databaseOffer !== undefined"
          :subject-database="subjectDatabase"
          :offer="databaseOffer"
          :testid="`${testid}-make-db`"
        />
      </template>
      <p v-else class="error" :data-testid="`${testid}-error`">This input cannot be read: {{ source.error }}</p>
    </template>
    <template v-else>
      <p class="summary" :data-testid="`${testid}-summary`">
        {{ formatCount(recordCount) }} {{ recordCount === 1 ? 'record' : 'records' }}
        <template v-if="includedCount !== recordCount">({{ formatCount(includedCount) }} included)</template>
        · {{ withUnit(formatCount(totalLength), unit) }}
      </p>

      <p
        v-if="source.check?.state === 'pending'"
        class="muted"
        :data-testid="`${testid}-check`"
        data-check="pending"
      >
        <LosatLoader />Checking…
      </p>
      <p
        v-else-if="source.check?.state === 'ok' && endedBy !== undefined"
        class="warning"
        :data-testid="`${testid}-check`"
        data-check="ok"
        data-not-searched
      >
        {{ notSearchedText(endedBy) }}
      </p>
      <p
        v-else-if="followsNot"
        class="warning"
        :data-testid="`${testid}-check`"
        data-check="ok"
        data-cannot-follow
      >
        {{ followsNotText }}
      </p>
      <p
        v-else-if="readerError !== undefined"
        class="warning"
        :data-testid="`${testid}-check`"
        data-check="ok"
        data-reader-error
      >
        {{ readerErrorText(readerError) }}
      </p>
      <p
        v-else-if="source.check?.state === 'ok' && noSequence"
        class="warning"
        :data-testid="`${testid}-check`"
        data-check="ok"
        :data-sequence="noSequence"
      >
        {{ NO_SEQUENCE_TEXT[noSequence] }}
      </p>
      <p v-else-if="source.check?.state === 'ok'" class="ok" :data-testid="`${testid}-check`" data-check="ok">
        <!-- heroicons 1.0.6: outline/check.svg (MIT License: THIRD_PARTY_NOTICES, section 9 (Heroicons)). -->
        <svg aria-hidden="true" width="16" height="16" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.5"><path d="M5 13l4 4L19 7" /></svg>
        <span class="visually-hidden">Accepted by the {{ programLabel }} engine: {{ formatCount(source.check.records) }} {{ source.check.records === 1 ? 'record' : 'records' }}</span>
      </p>
      <div v-else-if="source.check?.state === 'refused'" ref="refusedLine" class="refused" :data-testid="`${testid}-check`" data-check="refused">
        <p class="error">The {{ programLabel }} engine refuses this input: {{ source.check.message }}</p>
        <button
          v-if="refusedRecord !== undefined"
          type="button"
          :data-testid="`${testid}-exclude-refused`"
          @click="draft.setIncluded(role, source.key, [refusedRecord], false)"
        >
          Exclude record #{{ refusedRecord + 1 }} ({{ table !== undefined && refusedRecord < table.count ? recordId(table, refusedRecord) : undefined }})
        </button>
      </div>
      <p v-else-if="source.check?.state === 'error' && source.check.unavailable" class="muted" :data-testid="`${testid}-check`" data-check="error">
        {{ UNCHECKED }}
      </p>
      <template v-else-if="uncheckedLarge !== undefined">
        <p class="error" :data-testid="`${testid}-check`" data-check="error" data-too-large>{{ uncheckedLarge }}</p>
        <p v-if="largeElsewhere" class="hint" :data-testid="`${testid}-large-hint`">{{ MAKE_IN_TOOLS }}</p>
      </template>
      <p v-else-if="source.check?.state === 'error'" class="error" :data-testid="`${testid}-check`" data-check="error">
        The input could not be checked here ({{ source.check.message }}).
      </p>
    </template>
    <template v-if="source.status !== 'indexing'">
      <p v-if="fetchHint" class="hint" :data-testid="`${testid}-fetch-hint`">{{ FETCH_HINT }}</p>
      <p v-if="splitsAccessions" class="hint">
        <button type="button" class="link" :data-testid="`${testid}-split-accessions`" @click="$emit('splitAccessions')">
          Put each accession on its own line
        </button>
      </p>
      <p v-if="seqIdFirstLine" class="hint">
        <button type="button" class="link" :data-testid="`${testid}-put-defline-mark`" @click="rewrite(() => draft.markFirstLineAsDefline(role))">
          Put '&gt;' before the first line
        </button>
      </p>
      <p v-if="loadersHint" class="hint" :data-testid="`${testid}-loaders-hint`">{{ LOADERS_HINT }}</p>
      <p v-if="needsDefline" class="hint">
        <button type="button" class="link" :data-testid="`${testid}-add-defline`" @click="rewrite(() => draft.addDefline(role))">
          Add the line "&gt;pasted_{{ role }}" before the sequence
        </button>
      </p>
      <p v-if="markHint" class="hint" :data-testid="`${testid}-mark`">
        {{ markHint }}
        <button
          v-if="source.origin === 'paste'"
          type="button"
          class="link"
          :data-testid="`${testid}-remove-mark`"
          @click="rewrite(() => draft.removeByteOrderMark(role))"
        >
          Remove the byte order mark
        </button>
      </p>
      <p v-if="formatName" class="warning" :data-testid="`${testid}-format-warning`">
        This looks like {{ formatName }}. LOSAT reads it as FASTA, so its text becomes sequence. Convert it to FASTA first.
      </p>
    </template>
    <template v-if="source.status === 'ready'">
      <p v-if="otherKind > 0" class="warning" :data-testid="`${testid}-kind-warning`">
        {{ formatCount(otherKind) }} {{ otherKind === 1 ? 'record looks' : 'records look' }} like {{ otherKindName }}
        sequences, but {{ programLabel }} reads the {{ role }} as {{ kind }}.
      </p>
      <p v-if="duplicateCount > 0" class="warning" :data-testid="`${testid}-duplicates`">
        {{ formatCount(duplicateCount) }} records share an ID with another record.
      </p>
      <MakeDatabase
        v-if="databaseOffer !== undefined"
        :subject-database="subjectDatabase"
        :offer="databaseOffer"
        :testid="`${testid}-make-db`"
      />

      <details v-if="source.head" class="head">
        <summary>First lines</summary>
        <pre v-scroll-focus="'First lines'" :data-testid="`${testid}-head`">{{ source.head }}</pre>
      </details>
      <!-- Closed, as NCBI shows only the file (Owner, 2026-11-02): opened to leave records out. -->
      <details class="records">
        <summary>Records</summary>
        <RecordList
          :draft="draft"
          :role="role"
          :source="source"
          :kind="kind"
          :duplicates="duplicates"
          :testid="testid"
        />
      </details>
    </template>
  </li>
</template>
