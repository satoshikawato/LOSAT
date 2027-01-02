<script setup lang="ts">
// The compatibility outputs of a run, byte for byte as the engine wrote them, with the CLI
// command of each format and their export (plan §5.8; the view filters never apply here). One select, "Output format",
// offers the formats of the run by BLAST+'s names, its own -outfmt value first (WUX-3 design §5.4, `formatChoices`): those
// that the run wrote are served as written, the others are made from its archive by blast_formatter when Download is
// pressed (`Coordinator.format`), and the Command: line shows the two steps that make them. "Columns" choose the format
// specifiers of 6, 7, 10 and 20 (ColumnPicker), "Delimiter" the `delim=` of 6, 7 and 10, and "SQ"/"SR" SAM's tags of 17: the
// formats, the columns and the delimiter as the engine's *describe* of the run's program gives them (`AppState.outfmts`).
// A binary output (outfmt 9, and the ZIP archive of the files of 13 and 14) is exported, not shown. An output that cannot be read, or an export that is not
// saved, says why (application/outputs.ts), and so does an output that the run could not write, which is empty, with
// where its error is (`ResultSetRef.failed`; line WQA's sweep, D7, 2026-11-19 and 2026-11-20), and a run whose archive is
// lost or cannot be read by blast_formatter, for the formats made from it (`formatProblem`, `archiveProblemParts`). After the formats, the files that the run made besides
// its outputs (the file of -logfile; line RG E1w-3b) are a tab of their own (RunFiles). A run that printed the command line's help or
// version in place of a search has that text as its one output, "Help" or "Version" (PrintedText; line WQA's D14, 2026-11-20).
import { computed, onMounted, ref, useId, watch } from 'vue';
import { runFileOption, type ToolDescription } from 'losat/domain';
import { isSupplied, searchedProgram } from '../domain/run';
import { formatCommand, madeFormat, outfmtsOfRun, runCommandInputs, sessionArchiveOf, type Coordinator, type RunView, type SessionArchiveEntry } from '../application/coordinator';
import { formatChoices } from '../application/format-choices';
import { OutputReader, OutputSaver } from '../application/outputs';
import { archiveOf, failedOutput, formatProblem, keptOutputOf } from '../application/run-kept';
import { fromText } from '../domain/input-parts';
import { commandInputsNote } from '../domain/ncbi-difference';
import { archiveOutput, isBinaryFormat, outfmtChoices, outfmtValue, outfmtWords, SAM_TAGS, storedOutputOf, tickedTags, type OutfmtWords } from '../domain/output-format';
import ColumnPicker from './ColumnPicker.vue';
import CommandText from './CommandText.vue';
import FormatProgress from './FormatProgress.vue';
import { archiveProblemParts, placeParts } from './message-place-text';
import PlaceWords from './PlaceWords.vue';
import OptionName from './OptionName.vue';
import OutputText from './OutputText.vue';
import PrintedText from './PrintedText.vue';
import RunFiles from './RunFiles.vue';
import TabList from './TabList.vue';
import { useKeepFocus } from './useKeepFocus';
import { useStore } from './useStore';

/**
 * The Outputs of a run: those of a completed run, and for a failed run the output that the CLI leaves before its error
 * (line WQA's sweep, D15, 2026-11-20), where the results page shows its `-logfile` file and warnings apart (`files` false).
 */
const props = withDefaults(defineProps<{ coordinator: Coordinator; run: RunView; files?: boolean }>(), { files: true });
const emit = defineEmits<{ 'format-archive': [entry: SessionArchiveEntry] }>();
/** The tab of the formats. */
const FORMATS = 'formats';
/** The tab of the run's files, after the formats. */
const FILES = 'run-files';
/** The tab of the text that the run printed in place of a search, its one output. */
const PRINTED = 'printed';
type Tab = typeof FORMATS | typeof FILES | typeof PRINTED;
/** The tab of the run's files is chosen (the format chosen before stays). */
const filesChosen = ref(false);
/** What the run printed in place of a search (the command line's help or version), if it did. */
const printed = computed(() => props.run.snapshot.prints);
const runFiles = computed(() => (props.files ? (props.run.record.runFiles ?? []) : []));
const app = useStore(props.coordinator.state);

/**
 * What the engine's *describe* of the run's program says of its -outfmt (`AppState.outfmts`), once read: the formats offered,
 * the columns that it knows (a word that names none is no column) and whether a format takes a delimiter.
 */
const described = computed(() => outfmtsOfRun(app.value.outfmts, props.run));
const fields = computed(() => described.value?.fields);

/** The formats offered (`formatChoices`), the run's own value first; none for a run that printed. */
const choices = computed(() => (printed.value === undefined ? formatChoices(props.run, described.value) : []));
/** The key of the format chosen; the run's own value until one is chosen. */
const chosenKey = ref<string>();
const choice = computed(() => choices.value.find((option) => option.key === chosenKey.value) ?? choices.value[0]);
/** The -outfmt value of the words chosen for the format (columns, delimiter, SAM's tags); undefined while they are the choice's own. */
const edited = ref<string>();
/**
 * What is typed in the Delimiter box, until the box is left or its text is taken (`change`): the page is drawn again while it
 * is typed (an output made or read), and Vue then writes the box's `:value` into it, in place of a text that it was not told of.
 */
const typedDelimiter = ref<string>();
/** The text left in the Delimiter box that no -outfmt value holds (`outfmtValue`), which is said beside it until the box is typed in or the value changes. */
const refusedDelimiter = ref<string>();
watch([() => props.run.snapshot.runId, () => choice.value?.key], () => {
  edited.value = undefined;
  typedDelimiter.value = undefined;
  refusedDelimiter.value = undefined;
});
/** The -outfmt value shown: the choice's own, or the one that the words chosen make. */
const value = computed(() => edited.value ?? choice.value?.value ?? '');
/**
 * The words of the value shown as the engine reads them (`outfmtWords`, with the columns it knows once its describe is read),
 * which the Columns, Delimiter and Tags show: the words chosen read again, so that they show what the value makes (a
 * `delim=` word moved first is the delimiter; a word that names no column is not one; PR #2072 review round 3).
 */
const words = computed(() => outfmtWords(value.value, fields.value));
/**
 * The words that can be chosen for the format: only where the run keeps an archive to make the value from (`archiveOf`; one
 * that is lost or cannot be read says why). A run with none (a failed run, a run whose engine wrote no archive: line WUX's D-33-1, 2026-12-09)
 * offers its kept outputs as written.
 */
const configure = computed(() => (archiveOf(props.run) === undefined ? outfmtChoices(-1) : outfmtChoices(words.value?.number ?? -1)));
/** The words shown with `next` in place of theirs become the value; false where no value holds them (`outfmtValue`), and the value stays. */
function change(next: Partial<OutfmtWords>): boolean {
  const made = words.value === undefined ? undefined : outfmtValue({ ...words.value, ...next });
  if (made !== undefined) edited.value = made;
  refusedDelimiter.value = undefined;
  return made !== undefined;
}
function typeDelimiter(text: string): void {
  typedDelimiter.value = text;
  refusedDelimiter.value = undefined;
}
/**
 * The text of the Delimiter box, without the spaces around it (a tab or a no-break space is the user's), becomes the format's delimiter: the box then shows the value's.
 * A text that cannot be one is said beside the box, which shows the value's delimiter again.
 */
function takeDelimiter(text: string): void {
  typedDelimiter.value = undefined;
  if (!change({ delimiter: text.replace(/^ +| +$/g, '') || text })) refusedDelimiter.value = text;
}
/** SAM's tags of the run's own -outfmt value (the `own` choice, `formatChoices`) as the engine reads them (`outfmtWords`), in its order. */
const ownTags = computed(() => outfmtWords(choices.value.find((option) => option.own)?.value ?? '')?.tags ?? []);
/** SAM's tags with `name` ticked or not (`tickedTags`): the run's own tags in their place in its value, others in the order ticked. */
function toggleTag(name: string, ticked: boolean): void {
  change({ tags: tickedTags(words.value?.tags ?? [], name, ticked, ownTags.value) });
}

/** blast_formatter's description: the command of a format not made yet. */
const description = ref<ToolDescription>();
onMounted(() => {
  props.coordinator.formatterDescription().then(
    (formatter) => (description.value = formatter),
    () => undefined,
  );
  // The program's formats and columns (`described`), where its queueing did not read them (they are recorded once read).
  void props.coordinator.programOutfmts(searchedProgram(props.run) ?? props.run.snapshot.program);
});
const ids = useId();

/** The kept output that is the value (`keptOutputOf`), served as written; undefined for 11 and a made value. */
const kept = computed(() => keptOutputOf(props.run, value.value, fields.value));
/** What the coordinator has of the value (`formatted`), read again as the outputs being made (and the program's columns) change. */
const known = computed(() => {
  void app.value.formats;
  void props.run.result;
  return props.coordinator.formatted(props.run.snapshot.runId, value.value);
});
/** Why the value cannot be had (`formatProblem`): it is no kept output, and the run's archive is lost or cannot be read. */
const problem = computed(() => formatProblem(props.run, value.value, fields.value));
/** The output of the value being made, or waiting to be (not the results screen's alignments, `FormatJobView.alignments`, which is no output). */
const job = computed(() =>
  app.value.formats?.find((format) => format.alignments !== true && format.runId === props.run.snapshot.runId && format.value === value.value),
);
const refused = computed(() => known.value?.kind === 'refused');
const formatSelect = ref<HTMLSelectElement | null>(null);
const exportButton = ref<HTMLButtonElement | null>(null);
/**
 * The line of the output being made leaves with its Cancel (`FormatProgress`): the focus goes to Download, which made it,
 * or to the format's select where Download cannot be pressed (the archive lost or unreadable, or the output refused as it was made).
 * The line leaves as the page is patched, before Download's `disabled`: its state decides. Download itself, made disabled
 * under the focus as blast_formatter refuses the format that its press made, gives it to the select too, where another
 * format is picked (useKeepFocus: the browser takes the focus of a disabled button to the page's body).
 */
function keepFocus(): void {
  if (problem.value === undefined && !refused.value) exportButton.value?.focus();
  else formatSelect.value?.focus();
}
useKeepFocus(exportButton, keepFocus);
/** The value is made from the archive and is not made yet, nor being made: Download makes it (line WUX's D-33-2, 2026-12-09). */
const notMade = computed(() => known.value === undefined && kept.value === undefined && problem.value === undefined && job.value === undefined);
const binary = computed(() => isBinaryFormat(value.value));
/**
 * The steps of the command of the value (`formatCommand`): one for an output that the run stored, two for one made from its
 * archive (`madeFormat`); none where blast_formatter cannot read the archive, as the command line's cannot either.
 */
const command = computed(() => {
  const served = known.value;
  if (served !== undefined && served.kind !== 'refused') return formatCommand(props.run.snapshot, served);
  if (kept.value !== undefined) return formatCommand(props.run.snapshot, { kind: 'stored', output: kept.value });
  return description.value === undefined || (problem.value !== undefined && 'unreadable' in problem.value) ? [] : madeFormat(props.run.snapshot, value.value, description.value).command;
});
/** What to do before the command where it reads an input under a name of its own (`commandInputsNote`). */
const inputsNote = computed(() => {
  const { snapshot } = props.run;
  return command.value.length === 0 ? undefined : commandInputsNote(snapshot.argv, runCommandInputs(snapshot), command.value[0]!);
});
/** Where the error of the output shown is, in words, when the run could not write it, as the engine said (it is empty); undefined where it was written. */
const notWritten = computed(() => {
  const error = kept.value === undefined ? undefined : failedOutput(props.run, kept.value);
  return error === undefined ? undefined : placeParts(error, props.run);
});
/** The run's files are shown, in place of the formats. */
const filesShown = computed(() => filesChosen.value && runFiles.value.length > 0);
/** Tabs when the formats are not alone: the printed text, or the formats, then the run's files (WA2-AX-12). */
const tabbed = computed(() => printed.value !== undefined || runFiles.value.length > 0);
const shown = computed({
  get: (): Tab => (filesShown.value ? FILES : printed.value !== undefined ? PRINTED : FORMATS),
  set: (tab: Tab) => (filesChosen.value = tab === FILES),
});
const tabs = computed(() => [
  printed.value === undefined
    ? { value: FORMATS as Tab, label: 'Formats', testid: 'format-outputs', id: `${ids}-tab-${FORMATS}`, panel: `${ids}-panel` }
    : { value: PRINTED as Tab, label: printed.value === 'help' ? 'Help' : 'Version', testid: 'format-printed', id: `${ids}-tab-${PRINTED}`, panel: `${ids}-panel` },
  ...(runFiles.value.length === 0
    ? []
    : [
        {
          value: FILES as Tab,
          label: runFiles.value.map((file) => `-${runFileOption(file)} ${file.name}`).join(', '),
          testid: 'format-run-files',
          id: `${ids}-tab-${FILES}`,
          panel: `${ids}-panel`,
          class: 'custom-output',
        },
      ]),
]);
/** The attributes of the panel shown: a tab's panel where there are tabs. */
const panel = computed(() => (tabbed.value ? { id: `${ids}-panel`, role: 'tabpanel', 'aria-labelledby': `${ids}-tab-${shown.value}` } : {}));
/**
 * The archive that "Format archive…" opens in Format Archive: the run's archive when it is the value shown (11, whichever
 * output holds it, `archiveOutput`; one that is lost or cannot be read is not offered, `sessionArchiveOf`).
 */
const archive = computed(() =>
  storedOutputOf(props.run.snapshot.argv, value.value, fields.value) === archiveOutput(props.run.snapshot.argv) ? sessionArchiveOf(props.run) : undefined,
);

const reader = new OutputReader(props.coordinator);
/**
 * The query and subject that are files of LOSAT's (pasted text, several files, records left out): the command names them, and the
 * user needs them to run it. A failed run keeps its inputs too, so its Outputs offer them as well (line WQA's D22, 2026-11-23;
 * the failed run: its review of round 5, L1).
 */
const madeInputs = computed(() =>
  (['query', 'subject'] as const).flatMap((role) => {
    const input = props.run.snapshot[role];
    // The command does not name an input that the search strategy file supplies.
    return input.from !== undefined && !isSupplied(props.run.snapshot, role) ? [{ role, name: input.name, from: fromText(input.from) }] : [];
  }),
);
const inputSaver = new OutputSaver(props.coordinator);
const inputProblem = useStore(inputSaver.problem);
const output = useStore(reader.state);
// The reader keeps the latest choice: a later one may be read first. A value is read again once it is made.
// A run that printed a text in place of a search has no output to read.
watch(
  [() => props.run, value, () => known.value?.kind, () => (known.value?.kind === 'made' ? known.value.id : '')],
  ([run, shownValue]) => {
    if (run.snapshot.prints === undefined && shownValue !== '') void reader.show(run, shownValue, !isBinaryFormat(shownValue));
  },
  { immediate: true },
);
</script>

<template>
  <div class="outputs-view" data-testid="results-outputs">
    <!-- Chosen by Enter or Space: each output shown is read from storage, the largest first (WA2-AX-12). -->
    <TabList v-if="tabbed" v-model="shown" label="Outputs" :tabs="tabs" manual />
    <div v-if="filesShown" v-bind="panel" class="outputs-panel">
      <RunFiles :key="run.snapshot.runId" :coordinator="coordinator" :run="run" />
    </div>
    <div v-else-if="printed !== undefined" v-bind="panel" class="outputs-panel">
      <PrintedText :key="run.snapshot.runId" :coordinator="coordinator" :run="run" />
    </div>
    <div v-else v-bind="panel" class="outputs-panel">
      <div class="outputs-format">
        <label class="outputs-format-label" :for="`${ids}-format`">Output format</label>
        <span class="select-clip">
          <select :id="`${ids}-format`" ref="formatSelect" :value="choice?.key" data-testid="output-format" @change="chosenKey = ($event.target as HTMLSelectElement).value">
            <option v-for="option in choices" :key="option.key" :value="option.key" :data-testid="`output-format-${option.key}`">{{ option.label }}</option>
          </select>
        </span>
      </div>
      <div v-if="configure.columns && words" class="outputs-format">
        <span :id="`${ids}-columns`" class="outputs-format-label">Columns</span>
        <ColumnPicker
          :columns="words.columns"
          :fields="fields ?? []"
          :labelledby="`${ids}-columns`"
          @update:columns="change({ columns: $event })"
        />
      </div>
      <div v-if="configure.delimiter && described?.delimiter && words" class="outputs-format">
        <label class="outputs-format-label" :for="`${ids}-delimiter`">Delimiter</label>
        <input
          :id="`${ids}-delimiter`"
          class="outputs-delimiter"
          type="text"
          spellcheck="false"
          autocomplete="off"
          :value="typedDelimiter ?? words.delimiter"
          data-testid="output-delimiter"
          @input="typeDelimiter(($event.target as HTMLInputElement).value)"
          @change="takeDelimiter(($event.target as HTMLInputElement).value)"
          @blur="typedDelimiter = undefined"
        />
        <span v-if="refusedDelimiter !== undefined" class="error small" role="alert" data-testid="output-delimiter-problem"
          >"<span class="as-typed">{{ refusedDelimiter }}</span>" is not used: a delimiter cannot be a space or have one in it.</span
        >
      </div>
      <div v-if="configure.tags && words" class="outputs-format" role="group" :aria-labelledby="`${ids}-tags`">
        <span :id="`${ids}-tags`" class="outputs-format-label">Tags</span>
        <label v-for="tag in SAM_TAGS" :key="tag.name" class="outputs-tag" :title="tag.help">
          <input
            type="checkbox"
            :checked="words.tags.includes(tag.name)"
            :data-testid="`output-tag-${tag.name}`"
            @change="toggleTag(tag.name, ($event.target as HTMLInputElement).checked)"
          />
          {{ tag.name }}
        </label>
      </div>
      <p v-if="command.length > 0" class="command">
        <!-- The command as Run details shows it: a line does not break after an option's leading hyphen (line WQA's sweep, D7, 2026-11-20).
             The steps of a made output's command are joined by `&&` (WUX-3 design §5.4). -->
        Command: <code data-testid="result-command"><template v-for="(step, i) in command" :key="i">{{ i === 0 ? '' : ' && ' }}<CommandText :words="step" /></template></code>
      </p>
      <!-- An input that the command reads under a name of its own, as Run details says it (REV-NCBICMD2 O1, O2). -->
      <p v-if="inputsNote" class="muted small as-typed" data-testid="result-command-inputs">{{ inputsNote }}</p>
      <!-- Where the command names a file that LOSAT made, the user needs it to run the command (line WQA's D22, 2026-11-23). -->
      <p v-for="made in madeInputs" :key="made.role" class="command" :data-testid="`outputs-${made.role}-file`">
        <OptionName :name="`-${made.role}`" /> {{ made.name }} is {{ made.from }}.
        <button type="button" class="link" :data-testid="`outputs-${made.role}-download`" @click="inputSaver.saveInput(run, made.role)">Download {{ made.name }}</button>
      </p>
      <p v-if="inputProblem" class="results-message error" role="alert" data-testid="outputs-input-problem">{{ inputProblem }}</p>
      <p v-if="notWritten !== undefined" class="results-message" data-testid="outputs-not-written">
        outfmt {{ value }} could not be written: its error is <PlaceWords :parts="notWritten" />.
      </p>
      <p v-if="problem !== undefined" class="results-message" data-testid="outputs-archive-problem"><PlaceWords :parts="archiveProblemParts(problem, run)" /></p>
      <OutputText
        v-if="problem === undefined && !output.failed && !binary && output.shown !== ''"
        :text="output.text"
        :label="`outfmt ${value} output`"
        data-testid="result-output"
        :data-shown="output.shown"
      />
      <p v-if="notMade" class="results-message" data-testid="outputs-not-made">Download makes this format from the search's archive.</p>
      <!-- Next to Download, whose failure it also tells; where the text would be when the text could not be read. -->
      <p v-if="problem === undefined && output.problem" class="results-message error" role="alert" data-testid="outputs-problem" :data-failed="output.failed">{{ output.problem }}</p>
      <FormatProgress v-if="job" :key="`${job.runId}:${job.value}`" :coordinator="coordinator" :job="job" @focus-lost="keepFocus" />
      <button ref="exportButton" data-testid="export-output" :disabled="problem !== undefined || refused" @click="reader.export(run, value)">Download</button>
      <button v-if="archive" type="button" class="primary-action" data-testid="format-archive-action" @click="emit('format-archive', archive)">
        Format archive…
      </button>
    </div>
  </div>
</template>
