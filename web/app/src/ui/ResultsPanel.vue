<script setup lang="ts">
// The results screen (plan §5.7, design §3.4), in the order and words of NCBI BLAST's results
// page (S13b, docs/web/ncbi_ui_mapping.md §2): the run's header block with "Filter Results"
// beside it, "Results for" (the query) and the notices, then the hits as NCBI's classic page
// shows them, on one page from top to bottom: Graphic Summary, Descriptions, Alignments of the
// selected subject, and Dot Plot (Owner, 2026-10-10, 2026-11-02 and 2026-12-01). LOSAT's Outputs
// and Run details are tabs beside Hits. A run that has not finished shows its status here
// (RunStatus) until it completes. Every view follows one selection, held by the HSP's identity
// (application/results.ts).
import { computed, nextTick, onUnmounted, ref, useId, watch } from 'vue';
import { runFileOption } from 'losat/domain';
import type { AnyRunView, Coordinator, MadeDatabase, MaskDataHandover, RunView, SessionArchiveEntry, SessionCountsEntry } from '../application/coordinator';
import { outfmtsOfRun } from '../application/coordinator';
import type { CountsLoader } from '../application/counts';
import { candidateKey, type Candidates } from '../application/candidates';
import { downloadFormats } from '../application/format-choices';
import { OutputSaver } from '../application/outputs';
import { sameHsp, type HspId, type ResultsBrowser } from '../application/results';
import { archiveOf, archiveProblem, formatProblem, isToolRun, keptOutputsWritten } from '../application/run-kept';
import { shellWords } from '../domain/argv';
import { recordName, subjectLength } from '../domain/dataset';
import { hspLabel } from '../domain/hsp-table';
import { fromText, inputLabel, leavesOut, readDifferenceText } from '../domain/input-parts';
import { programById, residueUnit } from '../domain/programs';
import { isTerminal, runInputRecord, runInputRecords, searchedProgram, type RunSnapshot } from '../domain/run';
import { toolLabel, toolRunTitle, toolStageLabel } from '../domain/tools';
import { withUnit } from '../domain/units';
import type { FastaFiles } from './fasta-files';
import type { SubjectMarks } from './subject-marks';
import { useOpenList } from './useOpenList';
import { useStore } from './useStore';
import { announce } from './announcer';
import AlignmentsView from './AlignmentsView.vue';
import CommandText from './CommandText.vue';
import DevelopmentBuild from './DevelopmentBuild.vue';
import DotPlot from './DotPlot.vue';
import { filterTexts } from './filter-text';
import { formatCount } from './format';
import { runProgramText } from './run-phase';
import FormatProgress from './FormatProgress.vue';
import GraphicSummary from './GraphicSummary.vue';
import { jumpTo, keepInPlace, NOWHERE } from './keep-in-place';
import LosatLoader from './LosatLoader.vue';
import { archiveProblemParts } from './message-place-text';
import OutputsView from './OutputsView.vue';
import QueryPicker from './QueryPicker.vue';
import ResultFilters from './ResultFilters.vue';
import ResultNotices from './ResultNotices.vue';
import RunDetails from './RunDetails.vue';
import RunFiles from './RunFiles.vue';
import RunStatus from './RunStatus.vue';
import { alignmentsWaiting } from './run-phase';
import PlaceWords from './PlaceWords.vue';
import { vScrollFocus } from './scroll-focus';
import SubjectTable from './SubjectTable.vue';
import TabList from './TabList.vue';
import ToolRunView from './ToolRunView.vue';
import { holdFocus } from './useKeepFocus';

export type ResultsView = 'hits' | 'outputs' | 'details';

const props = defineProps<{
  coordinator: Coordinator;
  results: ResultsBrowser;
  candidates: Candidates;
  files: FastaFiles;
  runs: readonly AnyRunView[];
  counts?: CountsLoader | undefined;
  /** The search form cannot take a run now (AppView). */
  editBusy: boolean;
}>();
/**
 * "Run a search" of the empty results page, "Edit Search" of a search run, or tool output actions ("Use in BLASTN", "Mask with these counts", "Use as
 * Database (-db)", "Use as Repeats database (-filtering_db)", "Use as -mask_data in makeblastdb").
 */
const emit = defineEmits<{
  search: [];
  'edit-search': [run: RunSnapshot];
  'use-in-blastn': [file: File];
  'use-taxid-in-blastn': [taxid: number];
  'mask-with-counts': [entry: SessionCountsEntry];
  'format-archive': [entry: SessionArchiveEntry];
  'use-as-database': [made: MadeDatabase];
  'use-as-repeats-database': [made: MadeDatabase];
  'use-as-mask-data': [data: MaskDataHandover];
}>();
/** The tab shown. The main view keeps it, so that another run, or the results shown again, open on the same tab. */
const view = defineModel<ResultsView>('view', { default: 'hits' });
/** The subjects marked in the Descriptions, kept by the main view as the tab is. */
const marks = defineModel<SubjectMarks>('marks', { required: true });
const candidatesState = useStore(props.candidates.state);
/** The candidates by themselves: a change of the selection changes their state, not them. */
const candidatesList = computed(() => candidatesState.value.candidates);
/** The keys of the HSPs that the candidates have ("In candidates"). */
const inCandidates = computed<ReadonlySet<string>>(() => new Set(candidatesList.value.map((candidate) => candidateKey(candidate.id))));
const toolSection = ref<'outputs' | 'details'>('outputs');
const state = useStore(props.results.state);
const heading = ref<HTMLElement>();
const alignments = ref<InstanceType<typeof AlignmentsView>>();
const filterForm = ref<InstanceType<typeof ResultFilters>>();
/** The tabs of the views: the next control after the notices, which takes the focus from a notice that left with it (AppView's Dismiss). */
const viewTabs = ref<{ focus: (options?: FocusOptions) => void }>();
const dotPlotSection = ref<HTMLElement | null>(null);
/**
 * DotPlot mounts only when the Dot Plot section comes near the window (DOT_PLOT_NEAR),
 * and stays mounted for the run so initial Hits paint costs nothing extra on large runs.
 */
const dotPlotMounted = ref(false);
/** How near to the window (px, above or below it) the section mounts DotPlot. */
const DOT_PLOT_NEAR = 300;
/** Removes the scroll listener and the observer that mount DotPlot (both, whichever mounted it). */
let removeDotPlotTriggers: (() => void) | undefined;

function stopDotPlotTriggers(): void {
  removeDotPlotTriggers?.();
  removeDotPlotTriggers = undefined;
}

// Two triggers mount it, whichever comes first. The window's scroll event (the reader scrolls down to the section) runs
// in the frame that shows the scroll, before its animation frames: the plot mounts, and DotPlot draws its first frame,
// in that frame. An observer reports in a task after the frame it saw the section in: alone, it had the plot drawn
// outside a frame and shown a frame later. The observer mounts it on every other change that brings the section near (a
// tab shown, the page above it shorter, the window taller).
// A section in a hidden pane (Outputs or Run details shown) has a box of 0 x 0 at the window's top: the scroll's test
// requires a height, where a test of its place alone found it in view, and the observer never finds it intersecting.
watch(
  [dotPlotSection, () => state.value.runId],
  ([element, runId], [, prevRunId]) => {
    if (runId !== prevRunId) dotPlotMounted.value = false;
    stopDotPlotTriggers();
    if (element == null || dotPlotMounted.value) return;
    const mount = () => {
      dotPlotMounted.value = true;
      stopDotPlotTriggers();
    };
    const near = new IntersectionObserver(
      (entries) => {
        if (entries.some((entry) => entry.isIntersecting)) mount();
      },
      { rootMargin: `${DOT_PLOT_NEAR}px 0px` },
    );
    const onScroll = () => {
      const box = element.getBoundingClientRect();
      if (box.height > 0 && box.top <= window.innerHeight + DOT_PLOT_NEAR && box.bottom >= -DOT_PLOT_NEAR) mount();
    };
    near.observe(element);
    window.addEventListener('scroll', onScroll, { passive: true });
    removeDotPlotTriggers = () => {
      near.disconnect();
      window.removeEventListener('scroll', onScroll);
    };
  },
  { flush: 'post' },
);

/**
 * Hits (Graphic Summary, Descriptions, Alignments, and Dot Plot on one page), Outputs, and Run
 * details: tabs, each with its panel (WA2-AX-12).
 */
const ids = useId();
const TABS = (
  [
    { value: 'hits', label: 'Hits', testid: 'results-view-hits' },
    { value: 'outputs', label: 'Outputs', testid: 'results-view-outputs' },
    { value: 'details', label: 'Run details', testid: 'results-view-details' },
  ] as const
).map((tab) => ({ ...tab, id: `${ids}-${tab.value}-tab`, panel: `${ids}-${tab.value}` }));
/** The attributes of a view's panel. */
const panel = (value: ResultsView) => ({ id: `${ids}-${value}`, role: 'tabpanel', 'aria-labelledby': `${ids}-${value}-tab` });

/**
 * "Download All" lists the formats of the run, as NCBI's lists its formats, by BLAST+'s names of them (its -outfmt help;
 * `downloadFormats`, WUX-3 design §5.4): those that the run wrote are saved at once, the others are made from its archive
 * by blast_formatter in turn (`Coordinator.format`, shown by FormatProgress where the list's messages are); where the
 * archive is lost or blast_formatter cannot read it (`archiveOf`), the formats made from it are disabled and the archive's message is shown once. Then the
 * files that the run made besides its outputs (the file of -logfile; line RG E1w-3b), and the query and subject that are
 * files of LOSAT's, which the command names (pasted, combined, or with records left out; line WQA's D22); the one
 * chosen is saved as one file (WA-RS-05). The list opens in the page's flow, under the run's line,
 * so that it fits a phone's width; an output that is not saved says why there, until the next
 * download or another run (WA2-BR-01).
 */
type DownloadItem = { readonly key: string; readonly label: string; readonly testid: string; readonly disabled?: true } & (
  | { readonly value: string }
  | { readonly runFile: number }
  | { readonly input: 'query' | 'subject' }
  | { readonly printed: true }
);
const app = useStore(props.coordinator.state);
/** Why the formats made from the loaded run's archive cannot be had (`archiveProblem`), told once under the list. */
const downloadsProblem = computed(() => {
  const run = loaded.value?.run;
  const problem = run === undefined || run.snapshot.prints !== undefined ? undefined : archiveProblem(archiveOf(run));
  return run !== undefined && problem !== undefined ? archiveProblemParts(problem, run) : undefined;
});
const downloads = computed(() => {
  const run = loaded.value?.run;
  // A run that printed the command line's help or version has that text alone, and the files of the run (line WQA's D14).
  const prints = run?.snapshot.prints;
  const items: DownloadItem[] =
    prints !== undefined
      ? [{ key: 'printed', printed: true, label: prints === 'help' ? 'Help' : 'Version', testid: 'results-download-printed' }]
      : run === undefined
        ? []
        : downloadFormats(run, outfmtsOfRun(app.value.outfmts, run)).map((choice): DownloadItem => ({
            key: `format-${choice.key}`,
            value: choice.value,
            label: choice.label,
            testid: `results-download-${choice.key === 'own' ? 'custom' : choice.key}`,
            ...(formatProblem(run, choice.value, outfmtsOfRun(app.value.outfmts, run)?.fields) !== undefined ? { disabled: true as const } : {}),
          }));
  // The file of a query or subject that is not a file of the user's as given, which the run's command names (line WQA's D22).
  for (const role of ['query', 'subject'] as const) {
    const input = prints === undefined ? run?.snapshot[role] : undefined;
    if (input?.from !== undefined) items.push({ key: `input-${role}`, input: role, label: `${input.name} (-${role})`, testid: `results-download-${role}` });
  }
  (run?.record.runFiles ?? []).forEach((file, index) =>
    items.push({ key: `file-${index}`, runFile: index, label: `${file.name} (-${runFileOption(file)})`, testid: `results-download-run-file-${index}` }),
  );
  return items;
});
/** The formats asked from "Download All" ("<runId>:<value>"): their making is shown under it (the Outputs show their own). */
const downloadsAsked = ref<readonly string[]>([]);
/** The outputs of the loaded run asked from "Download All" that are being made from its archive, or wait to be (`AppState.formats`). */
const downloadJobs = computed(() =>
  (app.value.formats ?? []).filter(
    (job) => job.alignments !== true && job.runId === loaded.value?.run.snapshot.runId && downloadsAsked.value.includes(`${job.runId}:${job.value}`),
  ),
);
/** What the text made from the loaded run's archive for the results screen waits for while its job is in the queue (`alignmentsWaiting`). */
const madeWaiting = computed(() => {
  const runId = loaded.value?.run.snapshot.runId;
  return runId === undefined ? undefined : alignmentsWaiting(runId, app.value);
});
/**
 * The job that makes the text of the loaded run's archive for the results screen, while it is queued or making
 * (`Coordinator.alignments`): the Cancel of the notice and of the Alignments ends it through the one stop of the jobs of
 * `AppState.formats` (`cancelFormat`, as FormatProgress's Cancel ends an output; review MAIN N2).
 */
const madeJob = computed(() => {
  const runId = loaded.value?.run.snapshot.runId;
  return (app.value.formats ?? []).find((job) => job.alignments === true && job.runId === runId);
});
function cancelMade(): void {
  if (madeJob.value !== undefined) props.coordinator.cancelFormat(madeJob.value);
}
const downloadsId = useId();
const downloadsButton = ref<HTMLButtonElement>();
const downloadsList = ref<HTMLElement>();
const downloadsOpen = useOpenList(downloadsButton, downloadsList);
const saver = new OutputSaver(props.coordinator);
const downloadProblem = useStore(saver.problem);

function download(item: DownloadItem): void {
  downloadsOpen.value = false;
  // The chosen item leaves the page with the list; the focus stays on "Download All".
  downloadsButton.value?.focus();
  const run = loaded.value?.run;
  if (run === undefined) return;
  if ('value' in item) {
    const asked = `${run.snapshot.runId}:${item.value}`;
    if (!downloadsAsked.value.includes(asked)) downloadsAsked.value = [...downloadsAsked.value, asked];
    void saver.saveFormat(run, item.value);
  }
  else if ('printed' in item) void saver.savePrinted(run);
  else if ('input' in item) void saver.saveInput(run, item.input);
  else void saver.saveRunFile(run, item.runFile);
}

onUnmounted(stopDotPlotTriggers);

/**
 * Brings the panel's heading into view and moves the focus to it (a search just started).
 * The scroll is instant: Firefox ended a smooth one early while the run was read.
 */
function showHeading(): void {
  if (heading.value !== undefined) jumpTo(heading.value);
  holdHeading();
}
/** Moves the focus to the panel's heading, which takes it only while it holds it (holdFocus): a click on it focuses nothing. */
function holdHeading(): void {
  if (heading.value !== undefined) holdFocus(heading.value);
}

/** Which view filters were cleared, as they hid the HSP that a candidate's "Show in results" asked for; until another HSP is selected. */
const filtersCleared = ref<string>();
/** Selects an HSP of the run shown and brings its Range into view, whatever the filters hide. */
async function showHsp(id: HspId): Promise<void> {
  view.value = 'hits';
  props.results.selectHsp(id);
  const { ranges, queries, filters } = state.value;
  // The list of queries has a filter of its own: a query that it hides is brought back too.
  const hidden = !ranges.some((range) => sameHsp(range.id, id)) || !queries.some((query) => query.qIdx === id.qIdx);
  if (hidden) {
    clearFilters();
    props.results.selectHsp(id);
  }
  await toAlignments(id);
  if (!hidden) return;
  const round = id.round === 0 ? '' : `, round ${id.round},`;
  filtersCleared.value = `The view filters hid HSP ${hspLabel(id.qIdx, id.rank)}${round} of run ${loaded.value?.run.snapshot.number}, so these were cleared: ${filterTexts(filters).join(', ')}.`;
  announce(filtersCleared.value);
}
watch([() => state.value.hsp, () => state.value.filters], () => (filtersCleared.value = undefined));
const editButton = ref<HTMLButtonElement>();
/** The focus back on "Edit Search", which the user took back (`ReplaceDialog`). */
function focusEditSearch(): void {
  editButton.value?.focus();
}
defineExpose({ showHeading, showHsp, focusEditSearch });

/** Every run of the working session, newest first: a run without results says why. */
const choices = computed(() => [...props.runs].reverse());
const selected = computed(() => props.runs.find((run) => run.snapshot.runId === state.value.runId));
const selectedSearch = computed(() => (selected.value !== undefined && !isToolRun(selected.value) ? selected.value : undefined));
const selectedTool = computed(() => (selected.value !== undefined && isToolRun(selected.value) ? selected.value : undefined));
const loaded = computed(() => state.value.loaded);
// The page keeps the reader's place (the list of queries, the plots' canvases and the tables' rows: `usePreferredPlace`) at
// each change of the results: the notice above them, the Range of the chosen HSP, the subject's heading and the alignment
// as it is read follow it. The store says that its state changed before Vue updates the page: a watcher in a plot would run after what
// is above it was updated, and measure the plot where that had moved it.
const keepReadersPlace = (): void => void keepInPlace(NOWHERE, () => undefined);
onUnmounted(props.results.state.subscribe(keepReadersPlace));
// The notice and the Alignments also say what the job of the made text (`madeJob`) waits for, and have its Cancel; the lines
// under "Download All" come and go with their jobs, and say why a download failed; so do the lines of a FASTA file, in the
// bands of the Descriptions and of the Alignments (FastaFileStatus). Only the coordinator, the saver and `files` tell
// these changes; the watch runs before Vue updates the panel and what it holds.
watch(
  [madeWaiting, () => madeJob.value !== undefined, () => downloadJobs.value.length, downloadProblem, () => props.files.phase.value, () => props.files.asked.value],
  keepReadersPlace,
);
/** The selected run waits or searches: its status is shown in place of its results. */
const active = computed(() => selected.value !== undefined && !isTerminal(selected.value.status));

// Another run, or the same run read again, starts with the list closed and without the reason of a download.
watch([() => state.value.runId, () => state.value.phase], () => {
  downloadsOpen.value = false;
  saver.reset();
});
watch(
  () => state.value.runId,
  () => {
    toolSection.value = 'outputs';
  },
);

// With no run chosen, show the newest completed run (or failed tool run that wrote outputs).
watch(
  () =>
    props.runs
      .filter((run) => run.status === 'completed' || (isToolRun(run) && run.record.exitStatus !== undefined))
      .at(-1)?.snapshot.runId,
  (runId) => {
    if (runId !== undefined && state.value.runId === undefined) void props.results.open(runId);
  },
  { immediate: true },
);

function runLabel(run: AnyRunView): string {
  if (isToolRun(run)) {
    const { number, tool, stage } = run.snapshot;
    const status =
      run.status === 'completed'
        ? ''
        : run.status === 'failed' && run.record.exitStatus !== undefined
          ? ` (exit status ${run.record.exitStatus})`
          : ` (${run.status === 'queued' ? 'waiting' : run.status})`;
    const suffix = tool === 'windowmasker' ? ` · ${toolStageLabel(tool, stage)}` : '';
    return `Run ${number} · ${toolLabel(tool)}${suffix}${status}`;
  }
  const { number, query, subject, database, prints, title } = run.snapshot;
  const status = run.status === 'completed' ? '' : ` (${run.status === 'queued' ? 'waiting' : run.status})`;
  // The inputs are named as the user gave them (a compressed file by its own name), a file that LOSAT made by what it is made of. A run that prints the command line's help
  // or version reads none, so it names none (line WQA's D21, the review of D20's F2, 2026-11-23).
  const target = database !== undefined ? `${database.name} (database)` : inputLabel(subject);
  const files = prints === undefined ? ` · ${inputLabel(query)} vs ${target}` : '';
  const jobTitle = title !== undefined && title.trim() !== '' ? ` · ${title.trim()}` : '';
  return `Run ${number}${jobTitle} · ${runProgramText(run)}${files}${status}`;
}

/**
 * The options of the run's argv: the words after the program and the two inputs (plan §5.3),
 * which CommandText quotes as on a command line, so that they can be typed again ("Additional options").
 */
function options(run: RunView): readonly string[] {
  return run.snapshot.argv.slice(5);
}

/** The program and the task that the search used (the run's, `RunSnapshot.task`: the argv's, or the engine's default), once the run is read. */
const programText = computed(() => {
  const run = selectedSearch.value;
  if (run === undefined) return '';
  const task = loaded.value?.run.snapshot.runId === run.snapshot.runId ? loaded.value.task : undefined;
  const label = runProgramText(run);
  // A run that printed the command line's help or version used no task (line WQA's D20 round 3, 2026-11-23).
  return task === undefined || run.snapshot.prints !== undefined ? label : `${label} (task ${task})`;
});
const units = computed(() => {
  const run = selectedSearch.value;
  const program = run === undefined ? undefined : programById(searchedProgram(run) ?? run.snapshot.program);
  return program === undefined ? { query: '', subject: '' } : { query: residueUnit(program.query), subject: residueUnit(program.subject) };
});
const plural = (count: number, one: string) => `${formatCount(count)} ${count === 1 ? one : `${one}s`}`;
/** The record of a role of the selected run when the role has only one (the summary shows its ID and letters). */
const onlyRecord = (role: 'query' | 'subject') => {
  const run = selectedSearch.value;
  return run === undefined || runInputRecords(run, role).count !== 1 ? undefined : runInputRecord(run, role, 0);
};
const onlyQuery = computed(() => onlyRecord('query'));
const onlySubject = computed(() => onlyRecord('subject'));
const subjectCount = computed(() => (selectedSearch.value === undefined ? 0 : runInputRecords(selectedSearch.value, 'subject').count));
/** What the read difference says read the inputs: the program of the run's search strategy file, if it has one. */
const strategyReader = (run: RunView) => (run.snapshot.strategy === undefined ? undefined : runProgramText(run));
/** Where the engine read the inputs of the selected run otherwise than their record tables, for each role: a pass over all their records, made once for a run. */
const readDiffs = computed(() => {
  const run = selectedSearch.value;
  const of = (role: 'query' | 'subject') =>
    run === undefined ? undefined : readDifferenceText(run.snapshot[role].records, run.record.readRecords?.[role], run.snapshot[role].from?.length ?? 1, strategyReader(run));
  return { query: of('query'), subject: of('subject') };
});
/** "Results for" (the query list) is for runs of more than one query, as NCBI's. */
const multiQuery = computed(() => (loaded.value === undefined ? 0 : runInputRecords(loaded.value.run, 'query').count) > 1);

/** "Show alignment" of the Graphic Summary and the Dot Plot: the Alignments, with the HSP's Range in view. */
async function toAlignments(id: HspId): Promise<void> {
  view.value = 'hits';
  await nextTick();
  alignments.value?.reveal(id, true);
}

/**
 * "Clear the filters" of the notice: no view filter but "With hits only", and every box of Filter
 * Results empty, also of text typed and not applied yet.
 */
function clearFilters(): void {
  filterForm.value?.emptyBoxes();
  props.results.setFilters({ queriesWithHitsOnly: state.value.filters.queriesWithHitsOnly ?? false });
}
</script>

<template>
  <section class="results" data-testid="results-panel">
    <h2 ref="heading" data-testid="results-heading">Results</h2>
    <p v-if="runs.length === 0" data-testid="results-empty">
      <button type="button" class="primary-action" data-testid="results-run-a-search" @click="emit('search')">Run a search</button>
    </p>
    <template v-else>
      <div class="results-top">
        <dl class="results-summary" data-testid="results-summary">
          <template v-if="selectedSearch?.snapshot.title">
            <dt>Job Title</dt>
            <dd class="results-title" data-testid="results-job-title">{{ selectedSearch.snapshot.title }}</dd>
          </template>
          <dt>Run</dt>
          <dd class="results-run">
            <label class="results-run-select">
              <span class="visually-hidden">Run</span>
              <select
                :value="state.runId ?? ''"
                data-testid="results-run"
                @change="results.open(($event.target as HTMLSelectElement).value)"
              >
                <option value="" disabled>Choose a run</option>
                <option
                  v-for="run in choices"
                  :key="run.snapshot.runId"
                  :value="run.snapshot.runId"
                  :data-testid="`run-${run.snapshot.number}-option`"
                  :data-status="run.status"
                >
                  {{ runLabel(run) }}
                </option>
              </select>
            </label>
            <!-- NCBI's words; its page has them at the top left, over the Job Title. -->
            <button
              v-if="selectedSearch"
              ref="editButton"
              type="button"
              class="link"
              data-testid="results-edit-search"
              :aria-disabled="editBusy || undefined"
              @click="emit('edit-search', selectedSearch.snapshot)"
            >
              Edit Search
            </button>
            <button
              v-if="state.phase === 'ready' && loaded"
              ref="downloadsButton"
              type="button"
              class="link"
              data-testid="results-download-all"
              :aria-expanded="downloadsOpen"
              :aria-controls="downloadsId"
              @click="downloadsOpen = !downloadsOpen"
            >
              Download All
            </button>
            <ul v-if="state.phase === 'ready' && loaded && downloadsOpen" :id="downloadsId" ref="downloadsList" class="download-list" data-testid="results-download-menu">
              <li v-for="item in downloads" :key="item.key">
                <button type="button" :data-testid="item.testid" :disabled="item.disabled" @click="download(item)">{{ item.label }}</button>
              </li>
            </ul>
            <p v-if="state.phase === 'ready' && loaded && downloadsOpen && downloadsProblem" class="results-message" data-testid="results-download-archive-problem">
              <PlaceWords :parts="downloadsProblem" />
            </p>
            <FormatProgress
              v-for="job in state.phase === 'ready' && loaded ? downloadJobs : []"
              :key="`${job.runId}:${job.value}`"
              :coordinator="coordinator"
              :job="job"
              @focus-lost="downloadsButton?.focus()"
            />
            <p v-if="state.phase === 'ready' && loaded && downloadProblem" class="results-message error" role="alert" data-testid="results-download-problem">
              {{ downloadProblem }}
            </p>
          </dd>
          <template v-if="selectedTool">
            <dt>Tool</dt>
            <dd class="results-program">
              <span data-testid="results-program">{{ toolRunTitle(selectedTool.snapshot.tool, selectedTool.snapshot.stage) }}</span>
              <DevelopmentBuild :run="selectedTool" compact @details="toolSection = 'details'" />
            </dd>
            <dt>Options</dt>
            <dd class="run-inputs" data-testid="results-run-options">
              <CommandText :words="selectedTool.snapshot.argv.slice(1)" :takes-value="state.takesValue" />
              <template v-if="selectedTool.snapshot.group">
                · group run {{ selectedTool.snapshot.group.position }} of {{ selectedTool.snapshot.group.size }}
              </template>
            </dd>
          </template>
          <template v-else-if="selectedSearch">
            <dt>Mode</dt>
            <dd class="results-program" data-testid="results-mode">
              <span data-testid="results-program">{{ programText }}</span>
              <DevelopmentBuild v-if="loaded" :run="loaded.run" compact @details="view = 'details'" />
            </dd>
            <dt>Options</dt>
            <dd class="run-inputs" data-testid="results-run-options">
              <CommandText v-if="options(selectedSearch).length > 0" :words="options(selectedSearch)" :takes-value="state.takesValue" />
              <template v-else>defaults</template>
              <template v-if="selectedSearch.snapshot.group">
                · group run {{ selectedSearch.snapshot.group.position }} of {{ selectedSearch.snapshot.group.size }}
              </template>
            </dd>
            <!-- Records that the run's file leaves out, or where reading the assembled input as one file differed from the per-file tables (D22, D17). -->
            <template v-for="role in ['query', 'subject'] as const" :key="role">
              <template v-if="leavesOut(selectedSearch.snapshot[role].from) || readDiffs[role] !== undefined">
                <dt>{{ role === 'query' ? 'Query' : 'Subject' }} from</dt>
                <dd>
                  <template v-if="selectedSearch.snapshot[role].from !== undefined">
                    <span :data-testid="`results-${role}-from`">{{ fromText(selectedSearch.snapshot[role].from!) }}</span>
                    <br v-if="readDiffs[role] !== undefined" />
                  </template>
                  <span v-if="readDiffs[role] !== undefined" :data-testid="`results-${role}-read-diff`">{{ readDiffs[role] }}</span>
                </dd>
              </template>
            </template>
            <!-- A run that printed the command line's help or version read no input (line WQA's D20, S3-1, 2026-11-23). -->
            <template v-if="selectedSearch.snapshot.prints === undefined">
              <template v-if="selectedSearch.snapshot.queryFile">
                <dt>Query file</dt>
                <!-- Quoted as Run details and the command write it (line WQA's D33, R2 L-d). -->
                <dd data-testid="results-query-file">
                  {{ shellWords([selectedSearch.snapshot.queryFile.flag, selectedSearch.snapshot.queryFile.name]) }}
                </dd>
              </template>
              <template v-else-if="onlyQuery !== undefined">
                <dt>Query ID</dt>
                <dd data-testid="results-query-id">{{ recordName(onlyQuery.id, 'query', 0, selectedSearch.record.shownIds) }}</dd>
                <dt>Query Length</dt>
                <dd data-testid="results-query-length">{{ withUnit(formatCount(onlyQuery.length), units.query) }}</dd>
              </template>
              <template v-if="selectedSearch.snapshot.database">
                <dt>Database</dt>
                <dd data-testid="results-database">{{ selectedSearch.snapshot.database.name }}</dd>
              </template>
              <template v-else-if="onlySubject !== undefined">
                <dt>Subject ID</dt>
                <dd data-testid="results-subject-id">{{ recordName(onlySubject.id, 'subject', 0, selectedSearch.record.shownIds) }}</dd>
                <dt>Subject Length</dt>
                <dd data-testid="results-subject-length">{{ withUnit(formatCount(subjectLength(onlySubject.length, 0, selectedSearch.record.shownIds)), units.subject) }}</dd>
              </template>
              <template v-else>
                <dt>Subjects</dt>
                <dd data-testid="results-subjects">
                  {{ inputLabel(selectedSearch.snapshot.subject) }}, {{ plural(subjectCount, 'record') }}
                </dd>
              </template>
              <template v-if="state.phase === 'ready' && state.rounds.length > 1">
                <dt>Round</dt>
                <dd class="results-round">
                  <label class="results-round-select">
                    <span class="visually-hidden">Round</span>
                    <select
                      :value="state.round"
                      data-testid="results-round"
                      @change="results.selectRound(Number(($event.target as HTMLSelectElement).value))"
                    >
                      <option v-for="r in state.rounds" :key="r" :value="r" :data-testid="`results-round-${r}`">
                        Round {{ r }}
                      </option>
                    </select>
                  </label>
                </dd>
              </template>
            </template>
          </template>
        </dl>
        <ResultFilters v-if="state.phase === 'ready' && loaded" ref="filterForm" :results="results" :filters="state.filters" />
      </div>

      <p v-if="state.phase === 'loading'" class="muted" data-testid="results-status" data-phase="loading"><LosatLoader />Reading the results…</p>
      <RunStatus
        v-else-if="state.phase === 'unavailable' && active && selected"
        :coordinator="coordinator"
        :run="selected"
        :runs="runs"
        @focus-lost="holdHeading"
      />
      <p
        v-else-if="state.phase === 'unavailable' || state.phase === 'failed'"
        class="results-message"
        :class="{ error: selected?.status === 'failed' || state.phase === 'failed' }"
        data-testid="results-status"
        :data-phase="state.phase"
        :data-run-status="selected?.status"
      >
        {{ state.message }}
      </p>
      <!-- A failed run keeps the output that the command line leaves before its error, as the Outputs of a completed
           run show it (line WQA's sweep, D15, 2026-11-20). -->
      <section
        v-if="state.phase === 'unavailable' && selectedSearch?.status === 'failed' && selectedSearch.result !== undefined && keptOutputsWritten(selectedSearch)"
        class="results-group failed-outputs"
        data-testid="results-failed-outputs"
      >
        <h3>Outputs</h3>
        <OutputsView :key="selectedSearch.snapshot.runId" :coordinator="coordinator" :run="selectedSearch" :files="false" />
      </section>
      <!-- A failed run keeps the warnings that it wrote to the command line's standard error before its
           error (NCBI's "Subject sequence contains no data" before "The average subject length is too
           short"), as the engine wrote them (line WQA's sweep, D3, 2026-11-19). -->
      <section
        v-if="state.phase === 'unavailable' && selectedSearch?.status === 'failed' && selectedSearch.record.diagnostics?.trim()"
        class="results-group failed-warnings"
        data-testid="results-failed-warnings"
      >
        <h3>Warnings</h3>
        <pre v-scroll-focus="'Warnings'" class="output" data-testid="results-failed-diagnostics">{{ selectedSearch.record.diagnostics }}</pre>
      </section>
      <!-- A failed run keeps the file of its -logfile (TBLASTX's holds NCBI's error; line RG E1w-3b). -->
      <RunFiles
        v-if="state.phase === 'unavailable' && selectedSearch?.status === 'failed' && (selectedSearch.record.runFiles?.length ?? 0) > 0"
        :key="selectedSearch.snapshot.runId"
        :coordinator="coordinator"
        :run="selectedSearch"
      />

      <ToolRunView
        v-if="state.phase === 'ready' && state.toolRun"
        :key="state.toolRun.snapshot.runId"
        v-model:section="toolSection"
        :coordinator="coordinator"
        :run="state.toolRun"
        :counts="counts"
        :takes-value="state.takesValue"
        @use-in-blastn="emit('use-in-blastn', $event)"
        @use-taxid-in-blastn="emit('use-taxid-in-blastn', $event)"
        @mask-with-counts="emit('mask-with-counts', $event)"
        @use-as-database="emit('use-as-database', $event)"
        @use-as-repeats-database="emit('use-as-repeats-database', $event)"
        @use-as-mask-data="emit('use-as-mask-data', $event)"
      />

      <template v-if="state.phase === 'ready' && loaded">
        <!-- A dry run (-dryrun), and a run that printed the command line's help or version, searched no query: its notice says so. -->
        <QueryPicker v-if="multiQuery && !loaded.run.snapshot.dryRun && !loaded.run.snapshot.prints" :results="results" :state="state" />
        <ResultNotices
          :state="state"
          :waiting="madeWaiting"
          :cancellable="madeJob !== undefined"
          @clear="clearFilters"
          @cancel="cancelMade"
          @retry="results.retryMade()"
          @focus-lost="viewTabs?.focus({ preventScroll: true })"
        />
        <p v-if="filtersCleared" class="notice" data-testid="results-filters-cleared">{{ filtersCleared }}</p>

        <TabList ref="viewTabs" v-model="view" class="results-tabs" label="Results view" :tabs="TABS" />

        <!-- NCBI's classic results page: Graphic Summary, Descriptions, Alignments, and Dot Plot on one page. -->
        <div v-show="view === 'hits'" v-bind="panel('hits')" class="hits-view" data-testid="results-hits" :data-run="loaded.run.snapshot.number">
          <template v-if="state.subjects.length > 0">
            <section class="hits-section" data-testid="section-graphic">
              <h3 class="section-heading">Graphic Summary</h3>
              <GraphicSummary :results="results" :state="state" @show-alignment="toAlignments" />
            </section>
            <section class="hits-section" data-testid="section-descriptions">
              <h3 class="section-heading">Descriptions</h3>
              <!-- PHI-BLAST's round: a table per occurrence of the pattern, as NCBI's outfmt 0 writes them. -->
              <template v-if="state.occurrences.length > 0">
                <SubjectTable
                  v-for="o in state.occurrences"
                  :key="o.occurrence"
                  v-model:marks="marks"
                  :results="results"
                  :state="state"
                  :candidates="candidates"
                  :in-candidates="inCandidates"
                  :files="files"
                  :occurrence="o"
                />
              </template>
              <SubjectTable
                v-else
                v-model:marks="marks"
                :results="results"
                :state="state"
                :candidates="candidates"
                :in-candidates="inCandidates"
                :files="files"
              />
            </section>
            <section v-if="state.hsps.length > 0" class="hits-section" data-testid="section-alignments">
              <h3 class="section-heading">Alignments</h3>
              <AlignmentsView
                ref="alignments"
                :results="results"
                :state="state"
                :candidates="candidates"
                :in-candidates="inCandidates"
                :files="files"
                :waiting="madeWaiting"
                :cancellable="madeJob !== undefined"
                @cancel="cancelMade"
              />
            </section>
            <section
              v-if="state.hsps.length > 0"
              ref="dotPlotSection"
              class="hits-section"
              :class="{ 'dotplot-placeholder': !dotPlotMounted }"
              data-testid="results-dotplot"
            >
              <h3 class="section-heading">Dot Plot</h3>
              <DotPlot
                v-if="dotPlotMounted"
                :results="results"
                :state="state"
                :candidates="candidates"
                :in-candidates="inCandidates"
                @show-alignment="toAlignments"
              />
            </section>
          </template>
        </div>
        <div v-if="view === 'outputs'" v-bind="panel('outputs')" class="results-group">
          <OutputsView :key="loaded.run.snapshot.runId" :coordinator="coordinator" :run="loaded.run" @format-archive="emit('format-archive', $event)" />
        </div>
        <div v-if="view === 'details'" v-bind="panel('details')" class="results-group">
          <RunDetails :run="loaded.run" :loaded="loaded" />
        </div>
      </template>
    </template>
  </section>
</template>
