<script setup lang="ts">
// The candidates (application/candidates.ts, REQ-14): the HSPs collected from the results of completed runs, in the
// user's order, each with a note and the way back to its Range; under them the files made of the selected ones (their
// sequences, and their gapped alignments), and the runs that they come from. A window for phones shows a card for each, and
// one that the table is too wide for shows its rows in two lines.
import { computed, nextTick, ref, shallowRef, useId, watch } from 'vue';
import type { Candidate, CandidateOrder, Candidates, CandidatesState } from '../application/candidates';
import type { AnyRunView } from '../application/coordinator';
import type { HspId } from '../application/results';
import { sequencesNotWritten } from '../application/sequence-files';
import type { InputRole } from 'losat/domain';
import { interval, spanOn } from '../domain/coordinates';
import { recordLabel } from '../domain/dataset';
import type { ExtractionJoin, ExtractionRegion } from '../domain/extraction';
import { hspLabel } from '../domain/hsp-table';
import { inputLabel } from '../domain/input-parts';
import { programById } from '../domain/programs';
import { announce } from './announcer';
import CommandText from './CommandText.vue';
import { CANDIDATES_PLACE, type FastaFiles } from './fasta-files';
import FastaFileStatus from './FastaFileStatus.vue';
import { breakParts, formatCount, formatCounted, formatDateTime } from './format';
import { refusedMark } from './refusal';
import ReplaceDialog from './ReplaceDialog.vue';
import { runProgramText } from './run-phase';
import { useNarrow } from './useNarrow';
import VirtualRows from './VirtualRows.vue';

const props = defineProps<{
  candidates: Candidates;
  state: CandidatesState;
  files: FastaFiles;
  runs: readonly AnyRunView[];
  /** The tab is the one shown. */
  shown: boolean;
}>();
/** "Show in results" of a candidate. */
const emit = defineEmits<{ reveal: [id: HspId] }>();

const narrow = useNarrow();
/** The rows have two lines (styles.css, "The candidates"): the note and the buttons stand under the values. */
const twoLines = useNarrow(1199);
/** A phone shows two cards and half of the third, which is less than its window: the cut one says that the list scrolls. */
const ROWS = computed(() => (narrow.value ? { px: 212, max: 2.5 } : twoLines.value ? { px: 88, max: 6 } : { px: 46, max: 10 }));
const heading = ref<HTMLElement>();
const list = ref<InstanceType<typeof VirtualRows>>();
const gutter = ref(0);

const all = computed(() => props.state.candidates);
const selected = computed(() => props.state.selected);
const count = computed(() => all.value.length);
const chosen = computed(() => all.value.filter((candidate) => selected.value.has(candidate.key)));
const selectedText = computed(() => `${formatCount(chosen.value.length)} of ${formatCounted(count.value, 'candidate')} selected`);

const nameOf = (candidate: Candidate, role: InputRole) => {
  const { id, position } = candidate[role];
  return recordLabel(id, { role, position, source: role === 'subject' && candidate.run.database === true ? 'database' : role });
};
function rangeOf({ coordinates }: Candidate): string {
  const { from, to } = interval(coordinates.s_start, coordinates.s_end);
  return `${from} to ${to}`;
}
/** The strand of the subject; none for a protein. */
const strandOf = ({ coordinates, subject }: Candidate) => (subject.unit === 'aa' ? '' : spanOn(coordinates, 'subject', 'nucleotide').strand);
const modeOf = (candidate: Candidate) => programById(candidate.run.program).label;
const hspOf = ({ id }: Candidate) => `HSP ${hspLabel(id.qIdx, id.rank)}${id.round === 0 ? '' : `, round ${id.round}`}`;
/** What the row says of a run whose results are lost, and what its title says. */
const LOST = {
  removed: { short: 'results removed', title: 'The browser removed the results of the run.' },
  unreadable: { short: 'results not readable', title: 'The results of the run cannot be read.' },
} as const;
const lostOf = (candidate: Candidate): (typeof LOST)[keyof typeof LOST] | undefined => {
  const lost = props.state.lost.get(candidate.run.runId);
  return lost === undefined ? undefined : LOST[lost];
};

/** The order applied last; 'moved' after Up or Down, or when candidates came after a sort. */
const order = ref<CandidateOrder | 'moved'>('added');
/** Counts the sorts: the list shows its first rows after each, and stays where it is after a move. */
const sorts = ref(0);
const ORDERS: readonly { readonly value: CandidateOrder; readonly label: string }[] = [
  { value: 'added', label: 'Order added' },
  { value: 'run', label: 'Run' },
  { value: 'subject', label: 'Subject' },
];
watch(count, (now, before) => {
  if (now === 0) order.value = 'added';
  else if (now > before && order.value !== 'added') order.value = 'moved';
});
function sort(event: Event): void {
  const wanted = ORDERS.find((item) => item.value === (event.target as HTMLSelectElement).value)?.value;
  if (wanted === undefined) return;
  props.candidates.sortBy(wanted);
  order.value = wanted;
  sorts.value++;
}
/** Up and Down: the focus goes with the candidate, on the same button. */
async function move(position: number, by: -1 | 1): Promise<void> {
  const to = position + by;
  if (to < 0 || to >= count.value) return;
  props.candidates.move(props.state.candidates[position]!.key, to);
  order.value = 'moved';
  await nextTick();
  await list.value?.focusRow(to, by < 0 ? 'up' : 'down');
}
/** Candidates to remove: that of a row, by its position, or the selected ones. */
interface Removal {
  readonly candidates: readonly Candidate[];
  readonly position?: number;
}
/** The removal that waits for an answer, as notes would be lost with it, which cannot be got back. */
const asked = shallowRef<Removal & { readonly notes: number }>();
const removeButton = ref<HTMLButtonElement>();
const remove = (position: number): Promise<void> => askToRemove({ candidates: [all.value[position]!], position });
const removeSelected = (): Promise<void> => askToRemove({ candidates: chosen.value });
async function askToRemove(removal: Removal): Promise<void> {
  const notes = removal.candidates.filter(({ note }) => note.trim() !== '').length;
  if (notes > 0) asked.value = { ...removal, notes };
  else if (removal.candidates.length > 0) await removeNow(removal);
}
/** The focus: the candidate that takes the place of the one removed, else the one before it; none left, the heading. */
async function removeNow({ candidates, position }: Removal): Promise<void> {
  asked.value = undefined;
  props.candidates.remove(candidates.map(({ key }) => key));
  await nextTick();
  if (count.value === 0) heading.value?.focus();
  else if (position === undefined) removeButton.value?.focus();
  else await list.value?.focusRow(Math.min(position, count.value - 1), 'remove');
}
async function keepAsked(): Promise<void> {
  const position = asked.value?.position;
  asked.value = undefined;
  await nextTick();
  if (position === undefined) removeButton.value?.focus();
  else await list.value?.focusRow(position, 'remove');
}
// The browser's Forward shows the results: a question left open in a hidden tab would keep the whole page from being used.
watch(
  () => props.shown,
  (now) => {
    if (!now) asked.value = undefined;
  },
);
async function selectAll(event: Event): Promise<void> {
  props.candidates.selectAll((event.target as HTMLInputElement).checked);
  await nextTick();
  announce(selectedText.value);
}
const toggle = (candidate: Candidate) => props.candidates.select([candidate.key], !selected.value.has(candidate.key));

const role = ref<InputRole>('subject');
const whole = ref(false);
const flanks = ref({ left: '0', right: '0' });
const join = ref<ExtractionJoin>('separate');
/** The longest flank: longer than any sequence, and the ends of a region with it are still counted exactly. */
const MAX_FLANK = 1e15;
/** The letters that a flank's box asks for, none where it is empty, or what is wrong with it. */
function flankOf(text: string): number | string {
  if (!/^\s*\d*\s*$/.test(text)) return 'A flank is a whole number, 0 or more.';
  return Number(text) <= MAX_FLANK ? Number(text) : `A flank is at most ${formatCount(MAX_FLANK)}.`;
}
const ids = useId();
const flankErrorId = `${ids}-flank-error`;
const left = computed(() => flankOf(flanks.value.left));
const right = computed(() => flankOf(flanks.value.right));
const flankError = computed(() => (whole.value ? undefined : [left.value, right.value].find((flank) => typeof flank === 'string')));
const flankMark = (flank: number | string) => refusedMark(!whole.value && typeof flank === 'string', flankErrorId);
watch(flankError, (now) => {
  if (now !== undefined) announce(now, 'alert');
});
const region = computed<ExtractionRegion | undefined>(() => {
  if (whole.value) return { kind: 'whole' };
  if (typeof left.value === 'string' || typeof right.value === 'string') return undefined;
  return left.value === 0 && right.value === 0 ? { kind: 'hit' } : { kind: 'flanked', flanks: { left: left.value, right: right.value } };
});
const flankUnit = computed(() => {
  const units = new Set(chosen.value.map((candidate) => candidate[role.value].unit));
  return units.size === 1 ? [...units][0]! : 'nt or aa';
});
/** How "Download FASTA" writes the letters (the gapped alignments are as the search gives them); a file of proteins has no strands and no `U`. */
const letterWords = computed(() =>
  flankUnit.value === 'aa'
    ? 'Download FASTA writes the letters in upper case.'
    : 'Download FASTA writes the sequences in the direction of their records, for hits on the minus strand too, in upper case, with T for U.',
);
/** The candidates whose sequences cannot be written, and why, before a file is asked. */
const notWritten = computed(() => sequencesNotWritten(chosen.value, role.value));
const noSequences = computed(() => notWritten.value.reduce((sum, entry) => sum + entry.hsps.length, 0) === chosen.value.length);
const ready = computed(() => chosen.value.length > 0 && props.files.state.value.busy === undefined);
const sequencesReady = computed(() => ready.value && region.value !== undefined && !noSequences.value);
const downloadButton = ref<HTMLButtonElement>();
function downloadSequences(): void {
  if (!sequencesReady.value) return;
  const options = { role: role.value, region: region.value!, join: whole.value ? 'separate' : join.value } as const;
  props.files.write(CANDIDATES_PLACE, () => props.candidates.extract(options));
}
function downloadAlignments(): void {
  if (ready.value) props.files.write(CANDIDATES_PLACE, () => props.candidates.exportAlignments());
}

const origins = computed(() => {
  void all.value;
  void props.runs;
  return props.candidates.origins();
});
</script>

<template>
  <section class="candidates" data-testid="candidates">
    <h2 ref="heading" tabindex="-1">Candidates</h2>
    <p v-if="count === 0" class="muted" data-testid="candidates-empty">No candidates</p>
    <template v-else>
      <div class="result-table candidate-table">
        <div class="tool-band">
          <div class="band-tools">
            <label class="check">
              <input
                type="checkbox"
                :checked="chosen.length === count"
                :indeterminate="chosen.length > 0 && chosen.length < count"
                data-testid="candidates-select-all"
                @change="selectAll"
              />
              select all
            </label>
            <span class="muted" data-testid="candidates-selected">{{ selectedText }}</span>
            <label class="check">
              Sort by
              <select :value="order" data-testid="candidates-sort" @change="sort">
                <option v-if="order === 'moved'" value="moved" disabled>Moved by hand</option>
                <option v-for="item in ORDERS" :key="item.value" :value="item.value">{{ item.label }}</option>
              </select>
            </label>
            <button
              ref="removeButton"
              type="button"
              :aria-disabled="chosen.length === 0 || undefined"
              data-testid="candidates-remove-selected"
              @click="removeSelected"
            >
              Remove selected
            </button>
          </div>
        </div>
        <div class="table-scroll" role="grid" aria-label="Candidates" :aria-rowcount="count + 1" :style="{ '--row-gutter': `${gutter}px`, '--n-digits': String(count).length }">
          <div class="table-head candidate-grid" :class="{ 'visually-hidden': narrow }" role="row" aria-rowindex="1">
            <span role="columnheader"><span class="visually-hidden">Select</span></span>
            <span class="num-head" role="columnheader">#</span>
            <span role="columnheader">Subject and query</span>
            <span role="columnheader">Subject range</span>
            <span role="columnheader">Strand</span>
            <span class="num-head" role="columnheader">Bit score</span>
            <span class="num-head" role="columnheader">E value</span>
            <span role="columnheader">Run</span>
            <span role="columnheader" :class="{ 'visually-hidden': twoLines }">Note</span>
            <span role="columnheader" :class="{ 'visually-hidden': twoLines }"><span class="visually-hidden">Actions</span></span>
          </div>
          <VirtualRows
            ref="list"
            :count="count"
            :row-px="ROWS.px"
            :max-rows="ROWS.max"
            :order-key="String(sorts)"
            kind="grid"
            testid="candidate-list"
            @gutter="gutter = $event"
          >
            <template #row="{ position, tabindex }">
              <div
                v-for="candidate in [state.candidates[position]!]"
                :key="candidate.key"
                role="row"
                :aria-rowindex="position + 2"
                :aria-selected="selected.has(candidate.key)"
                :tabindex="tabindex"
                class="table-row candidate-grid"
                :data-testid="`candidate-${position + 1}`"
                :data-key="candidate.key"
                @click.self="toggle(candidate)"
              >
                <span role="gridcell" data-field="mark">
                  <label class="row-mark">
                    <input
                      type="checkbox"
                      :checked="selected.has(candidate.key)"
                      :tabindex="tabindex"
                      :aria-label="`Select candidate ${position + 1}`"
                      data-row-control="mark"
                      :data-testid="`candidate-mark-${position + 1}`"
                      @change="toggle(candidate)"
                    />
                  </label>
                </span>
                <span role="gridcell" class="num" data-field="n">{{ position + 1 }}</span>
                <span role="gridcell" data-field="subject">
                  <span class="candidate-id" :title="nameOf(candidate, 'subject')"
                    ><template v-for="(part, i) in narrow ? breakParts(nameOf(candidate, 'subject')) : []" :key="i">{{ part }}<wbr /></template
                    ><template v-if="!narrow">{{ nameOf(candidate, 'subject') }}</template></span
                  >
                  <span class="candidate-more muted small" :title="`query ${nameOf(candidate, 'query')}`" data-field="query"
                    >{{ hspOf(candidate) }}, query {{ nameOf(candidate, 'query') }}</span
                  >
                </span>
                <span role="gridcell" data-field="range" :title="`${rangeOf(candidate)} of ${formatCount(candidate.subject.length)} ${candidate.subject.unit}`">{{
                  rangeOf(candidate)
                }}</span>
                <span role="gridcell" data-field="strand">{{ strandOf(candidate) }}</span>
                <span role="gridcell" class="num" data-field="bitscore"><span v-if="narrow" class="muted">Bit score </span>{{ candidate.row.bitscore }}</span>
                <span role="gridcell" class="num" data-field="evalue"><span v-if="narrow" class="muted">E value </span>{{ candidate.row.evalue }}</span>
                <span role="gridcell" data-field="run" :title="lostOf(candidate)?.title ?? candidate.run.title">
                  <span>Run {{ candidate.run.number }}</span
                  >&#32;<span class="candidate-more muted small" :class="{ error: lostOf(candidate) }">{{ lostOf(candidate)?.short ?? modeOf(candidate) }}</span>
                </span>
                <span role="gridcell" data-field="note">
                  <input
                    type="text"
                    :value="candidate.note"
                    :tabindex="tabindex"
                    placeholder="Note"
                    :aria-label="`Note of candidate ${position + 1}`"
                    :data-testid="`candidate-note-${position + 1}`"
                    @input="candidates.setNote(candidate.key, ($event.target as HTMLInputElement).value)"
                  />
                </span>
                <span role="gridcell" data-field="actions">
                  <button
                    type="button"
                    :tabindex="tabindex"
                    :aria-disabled="position === 0 || undefined"
                    :aria-label="`Up: candidate ${position + 1}`"
                    data-row-control="up"
                    :data-testid="`candidate-up-${position + 1}`"
                    @click="move(position, -1)"
                  >
                    Up
                  </button>
                  <button
                    type="button"
                    :tabindex="tabindex"
                    :aria-disabled="position === count - 1 || undefined"
                    :aria-label="`Down: candidate ${position + 1}`"
                    data-row-control="down"
                    :data-testid="`candidate-down-${position + 1}`"
                    @click="move(position, 1)"
                  >
                    Down
                  </button>
                  <button
                    type="button"
                    :tabindex="tabindex"
                    :aria-disabled="lostOf(candidate) !== undefined || undefined"
                    :aria-label="`Show in results: candidate ${position + 1}`"
                    data-row-control="reveal"
                    :data-testid="`candidate-reveal-${position + 1}`"
                    @click="lostOf(candidate) === undefined && emit('reveal', candidate.id)"
                  >
                    Show in results
                  </button>
                  <button
                    type="button"
                    :tabindex="tabindex"
                    :aria-label="`Remove: candidate ${position + 1}`"
                    data-row-control="remove"
                    :data-testid="`candidate-remove-${position + 1}`"
                    @click="remove(position)"
                  >
                    Remove
                  </button>
                </span>
              </div>
            </template>
          </VirtualRows>
        </div>
      </div>

      <section class="extract" data-testid="extract-form">
        <h3>Download the selected candidates</h3>
        <div class="extract-options">
          <fieldset class="radios">
            <legend>Sequence</legend>
            <label class="radio"><input v-model="role" :name="`${ids}-role`" type="radio" value="subject" data-testid="extract-role-subject" /> Subject</label>
            <label class="radio"><input v-model="role" :name="`${ids}-role`" type="radio" value="query" data-testid="extract-role-query" /> Query</label>
          </fieldset>
          <fieldset class="radios">
            <legend>Region</legend>
            <label class="radio"><input v-model="whole" :name="`${ids}-region`" type="radio" :value="false" data-testid="extract-region-hit" /> Hit range</label>
            <div class="extract-flanks">
              <span>with flanks:</span>
              <label>Left <input v-model="flanks.left" type="text" inputmode="numeric" size="7" :disabled="whole" v-bind="flankMark(left)" data-testid="extract-flank-left" /></label>
              <label>Right <input v-model="flanks.right" type="text" inputmode="numeric" size="7" :disabled="whole" v-bind="flankMark(right)" data-testid="extract-flank-right" /></label>
              <span class="muted">{{ flankUnit }}</span>
            </div>
            <p v-if="flankError" :id="flankErrorId" class="error" data-testid="extract-flank-error">{{ flankError }}</p>
            <label class="radio"><input v-model="whole" :name="`${ids}-region`" type="radio" :value="true" data-testid="extract-region-whole" /> Complete sequence</label>
          </fieldset>
          <fieldset class="radios" :disabled="whole">
            <legend>HSPs on the same sequence</legend>
            <label class="radio"><input v-model="join" :name="`${ids}-join`" type="radio" value="separate" data-testid="extract-join-separate" /> Separate sequences</label>
            <label class="radio"><input v-model="join" :name="`${ids}-join`" type="radio" value="spanning" data-testid="extract-join-spanning" /> One region spanning them</label>
          </fieldset>
        </div>
        <p class="muted small extract-letters" data-testid="extract-letters">{{ letterWords }}</p>
        <p v-for="(entry, i) in notWritten.slice(0, 5)" :key="i" class="notice" data-testid="extract-not-written">
          Run {{ entry.runNumber }}, {{ formatCounted(entry.hsps.length, 'candidate') }}: {{ entry.reason }}
        </p>
        <div class="band-buttons">
          <button ref="downloadButton" type="button" :aria-disabled="!sequencesReady || undefined" data-testid="extract-download" @click="downloadSequences">
            Download FASTA
          </button>
          <button type="button" :aria-disabled="!ready || undefined" data-testid="extract-aligned" @click="downloadAlignments">
            Download gapped alignments (FASTA)
          </button>
        </div>
        <FastaFileStatus :files="files" :place="CANDIDATES_PLACE" @focus-lost="downloadButton?.focus()" />
      </section>

      <section class="candidate-origins" data-testid="candidate-origins">
        <h3>Runs of the candidates</h3>
        <template v-for="{ run, candidates: own } in origins" :key="run.snapshot.runId">
          <h4>
            Run {{ run.snapshot.number }}<template v-if="run.snapshot.title">: {{ run.snapshot.title }}</template
            >&#32;<span class="muted small">{{ formatCounted(own, 'candidate') }}</span>
          </h4>
          <dl class="details-list" :data-testid="`candidate-origin-${run.snapshot.number}`">
            <dt>Mode</dt>
            <dd>{{ runProgramText(run) }}</dd>
            <dt>Options</dt>
            <dd><CommandText v-if="run.snapshot.argv.length > 5" :words="run.snapshot.argv.slice(5)" /><template v-else>defaults</template></dd>
            <dt>Query</dt>
            <dd>{{ run.snapshot.queryFile?.name ?? inputLabel(run.snapshot.query) }}</dd>
            <dt>{{ run.snapshot.database ? 'Database' : 'Subject' }}</dt>
            <dd>{{ run.snapshot.database?.name ?? inputLabel(run.snapshot.subject) }}</dd>
            <dt>Build</dt>
            <dd>{{ run.record.engineBuild }}</dd>
            <dt>Submitted</dt>
            <dd>{{ formatDateTime(run.snapshot.queuedAt) }}</dd>
          </dl>
        </template>
      </section>
    </template>
    <ReplaceDialog
      name="remove-candidates"
      :open="asked !== undefined"
      :title="`Remove ${formatCounted(asked?.candidates.length ?? 0, 'candidate')}?`"
      :question="`${formatCounted(asked?.notes ?? 0, 'note')} will be lost.`"
      action="Remove"
      @confirm="asked && removeNow(asked)"
      @cancel="keepAsked"
    />
  </section>
</template>
