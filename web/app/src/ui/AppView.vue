<script setup lang="ts">
import {
  computed,
  defineAsyncComponent,
  defineComponent,
  h,
  nextTick,
  onMounted,
  onUnmounted,
  ref,
  shallowRef,
  useId,
  watch,
  watchEffect,
  type Component,
  type Ref,
  type VNodeArrayChildren,
} from 'vue';
import type { Attention } from '../application/attention';
import { withRemedy, type Availability } from '../application/availability';
import type { Candidates } from '../application/candidates';
import type { BlastFormatterDraft } from '../application/blast-formatter-draft';
import type { Coordinator, MadeDatabase, MaskDataHandover, SessionArchiveEntry, SessionCountsEntry } from '../application/coordinator';
import type { SearchDraft } from '../application/draft';
import type { EngineDownloads } from '../application/engine-downloads';
import type { CountsLoader } from '../application/counts';
import type { Store } from '../application/store';
import type { SubjectDatabase } from '../application/subject-database';
import type { ExampleLoader } from '../application/examples';
import type { MakeblastdbDraft } from '../application/makeblastdb-draft';
import type { MaskingDraft } from '../application/masking-draft';
import type { ReleaseUpdates } from '../application/release';
import type { HspId, ResultsBrowser } from '../application/results';
import type { SearchSettingsFiles } from '../application/search-settings';
import type { SelfTest } from '../application/self-test';
import type { SequenceFiles } from '../application/sequence-files';
import type { ToolDraft } from '../application/tool-draft';
import type { RunSnapshot } from '../domain/run';
import { announce } from './announcer';
import { formatCount } from './format';
import { fastaFiles } from './fasta-files';
import { NO_MARKS, type SubjectMarks } from './subject-marks';
import { useStore } from './useStore';
import { holdFocus, useKeepFocus } from './useKeepFocus';
import LiveAnnouncer from './LiveAnnouncer.vue';
import LosatLoader from './LosatLoader.vue';
import LosatLogo from './LosatLogo.vue';
import type MakeblastdbPanelComponent from './MakeblastdbPanel.vue';
import { holdWhilePressed } from './press-hold';
import type ResultsPanelComponent from './ResultsPanel.vue';
import type { ResultsView } from './ResultsPanel.vue';
import ReplaceDialog from './ReplaceDialog.vue';
import ResumeNotice from './ResumeNotice.vue';
import SearchPanel from './SearchPanel.vue';
import PageFooter from './PageFooter.vue';
import { useRunAnnouncements } from './run-announcements';
import StorageStatus, { hasStorageNotice } from './StorageStatus.vue';
import { tabNavigation, type MainTab } from './tab-history';
import TabList from './TabList.vue';
import UpdateNotice from './UpdateNotice.vue';

const props = defineProps<{
  coordinator: Coordinator;
  draft: SearchDraft;
  searchSettings: SearchSettingsFiles;
  toolDraft: ToolDraft;
  maskingDraft: MaskingDraft;
  blastFormatterDraft: BlastFormatterDraft;
  makeblastdbDraft: MakeblastdbDraft;
  examples: ExampleLoader;
  counts: CountsLoader;
  subjectDatabase: SubjectDatabase;
  engineDownloads: Store<EngineDownloads>;
  results: ResultsBrowser;
  sequenceFiles: SequenceFiles;
  candidates: Candidates;
  attention: Attention;
  availability: Availability;
  selfTest: SelfTest;
  releases: ReleaseUpdates;
  /** The version of the engine (LOSAT/Cargo.toml). */
  version: string;
  usesFakeEngine: boolean;
  /** Google Analytics counts the visits of this build (docs/web/analytics.md). */
  countsVisits: boolean;
}>();
/** Search, Results, Candidates (with their number), and Tools (with sub-tabs for WindowMasker, Masking, makeblastdb, and Format Archive): tabs, each with its panel (WA2-AX-12). */
const ids = useId();
const MAIN_TABS = [
  { value: 'search', label: 'Search', testid: 'tab-search', id: `${ids}-search-tab`, panel: `${ids}-search` },
  { value: 'results', label: 'Results', testid: 'tab-results', id: `${ids}-results-tab`, panel: `${ids}-results` },
  { value: 'candidates', label: 'Candidates', testid: 'tab-candidates', id: `${ids}-candidates-tab`, panel: `${ids}-candidates` },
  { value: 'tools', label: 'Tools', testid: 'tab-tools', id: `${ids}-tools-tab`, panel: `${ids}-tools` },
] as const;
const TOOL_TABS = [
  { value: 'windowmasker', label: 'WindowMasker', testid: 'tab-windowmasker', id: `${ids}-wm-tab`, panel: `${ids}-wm` },
  { value: 'masking', label: 'Masking', testid: 'tab-masking', id: `${ids}-ms-tab`, panel: `${ids}-ms` },
  { value: 'makeblastdb', label: 'makeblastdb', testid: 'tab-makeblastdb', id: `${ids}-mk-tab`, panel: `${ids}-mk` },
  { value: 'blast_formatter', label: 'Format Archive', testid: 'tab-blast-formatter', id: `${ids}-bf-tab`, panel: `${ids}-bf` },
] as const;
/**
 * A panel whose code loads apart from the page's first code: once, on its first use or, a tab's, after the page's first
 * paint (warmUp below). A panel opened while its code still loads says so in its place once it has waited 0.4 s, as
 * "Loading the engine…" does (useEngineWait). A tab's panel that could not be loaded is said once on the page, as "The <tab>
 * tab", with the remedy (Availability.partMissing); its place is then empty, also when it had shown its loading line. One
 * that a button opens (`foldOut`) is said in its place, as nothing else on the page needs it.
 */
function lazyPanel<T extends Component>(part: string, loader: () => Promise<{ default: T }>, inPlace = false) {
  // The panel's place (its id, role and label, which the tab points to), with `content` only.
  const place = (content: () => VNodeArrayChildren) =>
    defineComponent({
      inheritAttrs: false,
      setup: (_props, { attrs }) => () =>
        h('div', { id: attrs['id'], role: attrs['role'], 'aria-labelledby': attrs['aria-labelledby'] }, content()),
    });
  const loadingComponent = place(() => [
    h('p', { class: 'muted', role: 'status', 'data-testid': 'part-loading' }, [h(LosatLoader), `Loading ${part.replace('The ', 'the ')}…`]),
  ]);
  const missing = () => withRemedy(`${part} could not be loaded.`, attentionState.value);
  // Empty for a tab: the notice above the tabs says that it could not be loaded, and what to do.
  const errorComponent = place(() => (inPlace ? [h('p', { class: 'error', 'data-testid': 'part-missing' }, missing())] : []));
  const failed = ref(false);
  let loading: Promise<T> | undefined;
  const load = (): Promise<T> =>
    (loading ??= loader().then(
      (module) => module.default,
      (error: unknown) => {
        failed.value = true;
        if (inPlace) announce(missing(), 'alert');
        else props.availability.partMissing(part);
        throw error;
      },
    ));
  return { component: defineAsyncComponent({ loader: load, loadingComponent, errorComponent, delay: 400 }), failed, load };
}
const tabName = (tab: MainTab) => `The ${[...MAIN_TABS, ...TOOL_TABS].find((each) => each.value === tab)!.label} tab`;
const resultsLazy = lazyPanel(tabName('results'), () => import('./ResultsPanel.vue'));
const ResultsPanel = resultsLazy.component;
const candidatesLazy = lazyPanel(tabName('candidates'), () => import('./CandidatesPanel.vue'));
const CandidatesPanel = candidatesLazy.component;
const WindowMaskerPanel = lazyPanel(tabName('windowmasker'), () => import('./WindowMaskerPanel.vue')).component;
const MaskingPanel = lazyPanel(tabName('masking'), () => import('./MaskingPanel.vue')).component;
const makeblastdbLazy = lazyPanel(tabName('makeblastdb'), () => import('./MakeblastdbPanel.vue'));
const MakeblastdbPanel = makeblastdbLazy.component;
const FormatArchivePanel = lazyPanel(tabName('blast_formatter'), () => import('./FormatArchivePanel.vue')).component;
const state = useStore(props.coordinator.state);
const candidatesState = useStore(props.candidates.state);
const mainTabItems = computed(() =>
  MAIN_TABS.map((each) => (each.value === 'candidates' ? { ...each, label: `Candidates (${formatCount(candidatesState.value.candidates.length)})` } : each)),
);
const attentionState = useStore(props.attention.state);
const availabilityState = useStore(props.availability.state);
const draftState = useStore(props.draft.state);
const settingsState = useStore(props.searchSettings.state);
/** The form is being filled or read, or its search is starting: "Edit Search" waits, so that it changes neither. */
const editBusy = computed(() => draftState.value.submitting || settingsState.value.busy || settingsState.value.asking === true);
const releaseState = useStore(props.releases.state);
/** The subjects marked in the Descriptions, and the FASTA files asked in the Descriptions, the Alignments and the Candidates tab: kept while another tab is shown. */
const marks = shallowRef<SubjectMarks>(NO_MARKS);
const files = fastaFiles(props.sequenceFiles, useStore(props.sequenceFiles.state), state, attentionState);
/**
 * What of LOSAT could not be loaded or stopped, else a part of the page whose code could not be loaded, and the remedy,
 * once for the page (line WQA's sweep, D1 and D2): a reload also loses the results and candidates of this
 * session, which the page then says.
 */
const unavailable = computed(() => {
  const { problem, missingPart } = availabilityState.value;
  const message = problem ?? missingPart;
  return message === undefined ? undefined : withRemedy(message, attentionState.value);
});
type TopTab = 'search' | 'results' | 'candidates' | 'tools';
type ToolTab = Exclude<MainTab, TopTab>;
function isToolTab(value: MainTab): value is ToolTab {
  return value !== 'search' && value !== 'results' && value !== 'candidates';
}
/** The tab shown. Choosing one goes through the page's history, so Back on the results returns to the form (tab-history.ts). */
const shown = ref<MainTab>('search');
/** The tool sub-tab shown when the top Tools tab is chosen. */
const lastTool = ref<ToolTab>('windowmasker');
const navigation = tabNavigation(window.history);
/** How far each form tab was scrolled, and what had the focus, when it was left: Back returns there, as between pages. */
const forms = {
  candidates: { scroll: 0, focus: null as Element | null },
  search: { scroll: 0, focus: null as Element | null },
  windowmasker: { scroll: 0, focus: null as Element | null },
  masking: { scroll: 0, focus: null as Element | null },
  makeblastdb: { scroll: 0, focus: null as Element | null },
  blast_formatter: { scroll: 0, focus: null as Element | null },
};
function leave(): void {
  if (shown.value === 'results') return;
  forms[shown.value].scroll = window.scrollY;
  forms[shown.value].focus = document.activeElement;
}
const tab = computed<MainTab>({
  get: () => shown.value,
  set: (value) => {
    if (value !== shown.value) leave();
    shown.value = value;
    if (isToolTab(value)) lastTool.value = value;
    navigation.choose(value);
  },
});
const topTab = computed<TopTab>({
  get: () => (isToolTab(shown.value) ? 'tools' : shown.value),
  set: (value) => {
    tab.value = value === 'tools' ? lastTool.value : value;
  },
});
const toolTab = computed<ToolTab>({
  get: () => lastTool.value,
  set: (value) => {
    lastTool.value = value;
    tab.value = value;
  },
});
const storageNoticeVisible = computed(() => hasStorageNotice(state.value.storage));
/**
 * Whether the four tool panels are in the page: from the first visit of a tool tab or, at the latest, once the page
 * has painted (warmUp). As before their code loaded apart, they are then all in the page, hidden but for the one shown,
 * and say their messages as they change.
 */
const toolPanelsMounted = ref(false);
/** Whether the Candidates' panel is in the page: from its first visit, with its choices for the files then kept. */
const candidatesMounted = ref(false);
// Load tool `-xmlhelp` descriptions (and saved counts) lazily on the first visit to each tool tab
// so startup on Search does not issue extra worker calls.
watchEffect(() => {
  if (isToolTab(shown.value)) toolPanelsMounted.value = true;
  if (shown.value === 'candidates') candidatesMounted.value = true;
  if (shown.value === 'windowmasker') {
    props.toolDraft.ensureLoaded();
    props.counts.refreshList();
  } else if (shown.value === 'masking') {
    props.maskingDraft.ensureLoaded();
  } else if (shown.value === 'makeblastdb') {
    props.makeblastdbDraft.ensureLoaded();
  } else if (shown.value === 'blast_formatter') {
    props.blastFormatterDraft.ensureLoaded();
  }
});
const searchPanel = ref<InstanceType<typeof SearchPanel>>();
const makeblastdbPanel = ref<InstanceType<typeof MakeblastdbPanelComponent>>();
const resultsPanel = ref<InstanceType<typeof ResultsPanelComponent>>();
const pendingRefStops = new Set<() => void>();
let unmounted = false;

const hasShowHeading = <T extends { showHeading: () => void }>(instance: T | undefined): instance is T =>
  typeof (instance as { showHeading?: unknown } | undefined)?.showHeading === 'function';

const hasShowMessagesAtTop = (
  instance: InstanceType<typeof MakeblastdbPanelComponent> | undefined,
): instance is InstanceType<typeof MakeblastdbPanelComponent> =>
  typeof (instance as { showMessagesAtTop?: unknown } | undefined)?.showMessagesAtTop === 'function';

/**
 * Waits until an async panel's inner component has mounted and exposed its methods (before its
 * chunk resolves, Vue's template ref points to AsyncComponentWrapper's empty proxy).
 */
async function whenRefReady<T>(
  target: Ref<T | undefined>,
  isReady: (instance: T | undefined) => instance is T,
  stillValid: () => boolean,
  failed: Ref<boolean>,
): Promise<T | undefined> {
  await nextTick();
  if (unmounted || !stillValid() || failed.value) return undefined;
  if (isReady(target.value)) return target.value;
  return new Promise<T | undefined>((resolve) => {
    let stop: (() => void) | undefined;
    let settled = false;
    const finish = (value: T | undefined) => {
      if (settled) return;
      settled = true;
      pendingRefStops.delete(cancel);
      stop?.();
      resolve(value);
    };
    const cancel = () => finish(undefined);
    pendingRefStops.add(cancel);
    stop = watch(
      [target, stillValid, failed],
      ([instance, valid, isFailed]) => {
        if (unmounted || !valid || isFailed) finish(undefined);
        else if (isReady(instance)) finish(instance);
      },
      { flush: 'post', immediate: true },
    );
    if (settled) stop();
  });
}
/**
 * A panel that a button outside the tabs opens and closes. Its heading takes the focus as it opens, unless the user has gone
 * on meanwhile, and the button takes it as it closes; closed, it stays in the page, hidden, with what it shows.
 */
function foldOut(name: string, loader: () => Promise<{ default: Component }>) {
  const { component, failed } = lazyPanel(name, loader, true);
  const [open, opened] = [ref(false), ref(false)];
  const panel = ref<{ showHeading: () => void }>();
  const button = ref<HTMLElement>();
  async function toggle(): Promise<void> {
    open.value = !open.value;
    if (!open.value) return button.value?.focus();
    opened.value = true;
    const shownPanel = await whenRefReady(panel, hasShowHeading, () => open.value, failed);
    // A press gives a button the focus, but not in Safari.
    if (document.activeElement === button.value || document.activeElement === document.body) shownPanel?.showHeading();
  }
  return { id: useId(), component, open, opened, panel, button, toggle };
}
const { id: startId, component: GettingStarted, open: startOpen, opened: startOpened, panel: startPanel, button: startButton, toggle: toggleStart } = foldOut(
  'Getting started',
  () => import('./GettingStarted.vue'),
);
const { id: selfTestId, component: SelfTestPanel, open: selfTestOpen, opened: selfTestOpened, panel: selfTestPanel, button: selfTestButton, toggle: toggleSelfTest } = foldOut(
  'The self-test',
  () => import('./SelfTestPanel.vue'),
);
// The self-test has the engine to itself: it does not go on unseen.
watch(selfTestOpen, (open) => {
  if (!open) props.selfTest.cancel();
});
const mainTabs = ref<{ focus: (options?: FocusOptions) => void }>();
const toolTabs = ref<{ focus: (options?: FocusOptions) => void }>();
useRunAnnouncements(state, useStore(props.results.state));
/** The results tab's view, kept while the search tab is shown and when another run opens. */
const resultsView = ref<ResultsView>('hits');

/**
 * Opens a run's results: "Run LOSAT" goes straight to the results page of the run it started, as
 * NCBI BLAST's "BLAST" button does (Owner, 2026-11-02); the page shows the run's status until it
 * completes, then its results. The results panel comes into view with the focus on its heading.
 */
async function openResults(runId: string): Promise<void> {
  tab.value = 'results';
  void props.results.open(runId);
  const panel = await whenRefReady(resultsPanel, hasShowHeading, () => shown.value === 'results', resultsLazy.failed);
  panel?.showHeading();
}

/** "Show in results" of a candidate: its run's results, with its Range in view. */
async function showCandidate(id: HspId): Promise<void> {
  tab.value = 'results';
  const { runId, phase } = props.results.state.get();
  if (runId !== id.runId || phase !== 'ready') await props.results.open(id.runId);
  const panel = await whenRefReady(resultsPanel, hasShowHeading, () => shown.value === 'results', resultsLazy.failed);
  const now = props.results.state.get();
  if (now.runId !== id.runId) return;
  // Results that cannot be read say why under the heading.
  if (now.phase === 'ready') await panel?.showHsp(id);
  else panel?.showHeading();
}

/** "Run a search" of the empty Results tab leaves with the tab: the focus goes to the Search tab (WA2-AX-04). */
async function showSearch(): Promise<void> {
  tab.value = 'search';
  await nextTick();
  mainTabs.value?.focus();
}

/** "Edit Search" on a run: the form with the run's search in it, once the user has answered what it asks (`ReplaceDialog`). */
function editSearch(run: RunSnapshot): void {
  if (!editBusy.value) void props.searchSettings.edit(run, showFormFromTop);
}

/**
 * The form is shown at once, and not once the run's inputs are read; the focus goes to the Search tab, as the button that was
 * pressed is hidden now.
 */
async function showFormFromTop(): Promise<void> {
  tab.value = 'search';
  await nextTick();
  window.scrollTo(0, 0);
  mainTabs.value?.focus({ preventScroll: true });
}

async function cancelEdit(): Promise<void> {
  props.searchSettings.answer(false);
  await nextTick();
  resultsPanel.value?.focusEditSearch();
}

/**
 * A jump to a tool from another tab shows the tool's form from its top, with the focus on its tab in the Tools row:
 * the button that was pressed is hidden now, and Tab goes on from the tool's tab into its form.
 */
async function toolFromTop(): Promise<void> {
  await nextTick();
  window.scrollTo(0, 0);
  toolTabs.value?.focus({ preventScroll: true });
}

/** "Make counts…" in BLASTN's repeats row: switches to WindowMasker on Make counts. */
async function showMakeCounts(): Promise<void> {
  props.toolDraft.setStage('mk_counts');
  tab.value = 'windowmasker';
  await toolFromTop();
}

/** "Use in BLASTN" on a counts output: selects the file in BLASTN's repeats row and focuses it (DESIGN §3). */
async function useCountsInBlastn(file: File): Promise<void> {
  props.draft.useCounts(file);
  tab.value = 'search';
  await nextTick();
  await searchPanel.value?.focusRepeats();
}

/** "Use in BLASTN" after saving counts for a taxonomy ID: selects `-window_masker_taxid N` in BLASTN (DESIGN §3). */
async function useTaxidInBlastn(taxid: number): Promise<void> {
  props.draft.useTaxid(taxid);
  tab.value = 'search';
  await nextTick();
  await searchPanel.value?.focusRepeats();
}

/** "Mask with these counts" on a counts output: switches to WindowMasker Mask with -ustat preselected (DESIGN §3). */
async function maskWithCounts(entry: SessionCountsEntry): Promise<void> {
  props.toolDraft.useCountsForMask(entry.runId, entry.runNumber, entry.key, entry.name, entry.size);
  tab.value = 'windowmasker';
  await toolFromTop();
}

/** "Format archive…" on a completed `-outfmt 11` search output: opens it in Format Archive. */
async function formatArchiveFromRun(entry: SessionArchiveEntry): Promise<void> {
  props.blastFormatterDraft.useSessionArchive(entry);
  tab.value = 'blast_formatter';
  await toolFromTop();
}

/**
 * "Use as Database (-db)" on a makeblastdb run's database: Search with the run's files as the database folder, the
 * database selected, in the program chosen when it searches a database of that kind, else in BLASTN for a nucleotide
 * database and BLASTP for a protein one (line WW, WW4b2; SearchDraft.useMadeDatabase).
 */
async function useAsDatabase(made: MadeDatabase): Promise<void> {
  tab.value = 'search';
  await props.draft.useMadeDatabase(made);
  await nextTick();
  searchPanel.value?.focusDatabase();
}

/** "Use as Repeats database (-filtering_db)" on a makeblastdb run's nucleotide database: BLASTN's repeats database. */
async function useAsRepeatsDatabase(made: MadeDatabase): Promise<void> {
  props.draft.setProgram('blastn');
  tab.value = 'search';
  await props.draft.setFilteringDbFiles(made.files, made.names, { madeBy: made.runNumber });
  await nextTick();
  await searchPanel.value?.focusFilteringDb();
}

/** "Use as -mask_data in makeblastdb" on a masking run's mask data: the file joins makeblastdb's `-mask_data`. */
async function useAsMaskData(data: MaskDataHandover): Promise<void> {
  props.makeblastdbDraft.addMaskData(data.file, data.name, data.origin);
  // A panel not in the page yet (its code is still loading) is told once it is.
  const mounted = hasShowMessagesAtTop(makeblastdbPanel.value) ? makeblastdbPanel.value : undefined;
  mounted?.showMessagesAtTop();
  tab.value = 'makeblastdb';
  await toolFromTop();
  if (mounted !== undefined) return;
  const panel = await whenRefReady(makeblastdbPanel, hasShowMessagesAtTop, () => shown.value === 'makeblastdb', makeblastdbLazy.failed);
  panel?.showMessagesAtTop();
}

/**
 * Back or Forward moved between the tabs' history entries (tab-history.ts). The form comes back where
 * it was scrolled, with the focus where it was (it stays mounted, so "Run LOSAT" has it again after
 * Back; a place that held it, as an input's card, holds it again); a focus that is not there to give
 * back, or that its place no longer takes, goes to the form's tab, without scrolling, when it was on
 * the other tab or went with the results. The results come back from their heading, as
 * "Run LOSAT" shows them: their panel mounts again and its views read their content afterwards
 * (outputs, alignments), so a position further down could not be met (review of 6fff89265).
 */
async function arrived(): Promise<void> {
  const next = navigation.arrived();
  if (next === shown.value) return;
  leave();
  shown.value = next;
  if (isToolTab(next)) lastTool.value = next;
  await nextTick();
  if (next === 'results') {
    const panel = await whenRefReady(resultsPanel, hasShowHeading, () => shown.value === 'results', resultsLazy.failed);
    panel?.showHeading();
    return;
  }
  const saved = forms[next];
  window.scrollTo(0, saved.scroll);
  const panelId = isToolTab(next)
    ? TOOL_TABS.find((tool) => tool.value === next)!.panel
    : MAIN_TABS.find((main) => main.value === next)!.panel;
  const panel = document.getElementById(panelId);
  const active = document.activeElement;
  const onTab = MAIN_TABS.some((main) => main.id === active?.id) || TOOL_TABS.some((tool) => tool.id === active?.id);
  const place = saved.focus;
  if (place instanceof HTMLElement && place.isConnected && panel?.contains(place)) {
    place.focus({ preventScroll: true });
    // A place that is no control (an input's card, a notice) took the focus only while it held it (holdFocus), and the
    // other tab's focus ended that: it holds it again.
    if (document.activeElement !== place) holdFocus(place);
    if (document.activeElement === place) return;
  }
  if (active === null || active === document.body || !active.isConnected || onTab) {
    if (isToolTab(next)) toolTabs.value?.focus({ preventScroll: true });
    else mainTabs.value?.focus({ preventScroll: true });
  }
}
const onPopState = () => void arrived();

/**
 * From a press until its click, the main area keeps its height, and what the page says above the tabs stays as it was,
 * so the page does not move under the press (press-hold.ts).
 */
const mainArea = ref<HTMLElement>();
const pressing = ref(false);
let stopHold: () => void = () => undefined;
/** `source` as it was when a press started, until its click; as it is between presses. */
function steady<T>(source: () => T): Readonly<Ref<T>> {
  const shown = shallowRef(source());
  watchEffect(() => {
    const now = source();
    if (!pressing.value) shown.value = now;
  });
  return shown;
}
const unavailableShown = steady(() => unavailable.value);
const resumeShown = steady(() => attentionState.value.resume);
const updateShown = steady(() => releaseState.value.update);
/**
 * A button of the System notices that goes with its notice (Dismiss, the update's Later) or with no button after it
 * (the update's Reload): the focus goes to the tab shown, the next control (WA2-AX-04), and not to the page's body, from
 * where Tab would start again at the top. A step of the update that has a next button gives it the focus (UpdateNotice).
 */
const notices = ref<HTMLElement>();
useKeepFocus(notices, () => mainTabs.value?.focus());

// A file dropped outside an input's drop zone would make the browser open it in place of
// the application (and end the searches of this tab).
const keep = (event: DragEvent) => {
  if (event.dataTransfer?.types.includes('Files')) event.preventDefault();
};
/**
 * After the page's first paint, the code of the Results and Candidates tabs and of the tool panels loads, and the tool
 * panels go into the page: the first code is smaller, and the first visit of a tab shows it at once, also when the site
 * was updated since.
 */
function warmUp(): void {
  if (unmounted) return;
  toolPanelsMounted.value = true;
  resultsLazy.load().catch(() => undefined);
  candidatesLazy.load().catch(() => undefined);
}
onMounted(() => {
  requestAnimationFrame(() => setTimeout(warmUp, 0));
  window.addEventListener('dragover', keep);
  window.addEventListener('drop', keep);
  window.addEventListener('popstate', onPopState);
  stopHold = holdWhilePressed(
    () => mainArea.value,
    (now) => {
      pressing.value = now;
    },
  );
});
onUnmounted(() => {
  unmounted = true;
  for (const cancel of [...pendingRefStops]) cancel();
  window.removeEventListener('dragover', keep);
  window.removeEventListener('drop', keep);
  window.removeEventListener('popstate', onPopState);
  stopHold();
});
</script>

<template>
  <header class="app-header">
    <h1><LosatLogo /><span class="visually-hidden">LOSAT</span></h1>
    <span class="tagline">A miniaturized reimplementation of NCBI BLAST algorithm</span>
    <button ref="startButton" type="button" class="link" :aria-expanded="startOpen" :aria-controls="startOpened ? startId : undefined" data-testid="getting-started" @click="toggleStart">
      Getting started
    </button>
  </header>
  <GettingStarted v-if="startOpened" v-show="startOpen" :id="startId" ref="startPanel" @close="toggleStart" />
  <div v-if="usesFakeEngine || unavailableShown || resumeShown || updateShown.kind !== 'none'" ref="notices" role="region" aria-label="System notices">
    <p v-if="usesFakeEngine" class="banner" data-testid="fake-engine-banner">
      Development build: a fake engine is in use. Outputs are not search results.
    </p>
    <p v-if="unavailableShown" class="error unavailable" role="alert" data-testid="losat-unavailable">{{ unavailableShown }}</p>
    <ResumeNotice v-if="resumeShown" :report="resumeShown" :held="attentionState" @dismiss="attention.dismissResume()" />
    <UpdateNotice
      v-if="updateShown.kind !== 'none'"
      :update="updateShown"
      :work="attentionState"
      @update="releases.update()"
      @cancel="releases.cancel()"
      @reload="releases.reload()"
      @later="releases.later()"
    />
  </div>
  <!-- The tabs stay in the page's navigation landmark, which they were before they were tabs (WA2-AX-12). -->
  <nav aria-label="Main">
    <TabList ref="mainTabs" v-model="topTab" class="main-tabs" label="Main" :tabs="mainTabItems" />
  </nav>
  <!-- data-losat: whether LOSAT works now, also while a press keeps the alert above as it was (the E2E tests wait for it). -->
  <main ref="mainArea" class="layout" :data-losat="unavailable === undefined ? 'available' : 'unavailable'">
    <section class="primary">
      <!-- The search form stays mounted, so the next search keeps its edits while results are viewed. -->
      <SearchPanel
        v-show="tab === 'search'"
        ref="searchPanel"
        :id="MAIN_TABS[0].panel"
        role="tabpanel"
        :aria-labelledby="MAIN_TABS[0].id"
        :draft="draft"
        :settings="searchSettings"
        :examples="examples"
        :counts="counts"
        :subject-database="subjectDatabase"
        :engine-downloads="engineDownloads"
        :attention="attention"
        :attention-state="attentionState"
        :shown="tab === 'search'"
        @submitted="openResults"
        @make-counts="showMakeCounts"
      />
      <ResultsPanel
        v-if="tab === 'results'"
        :id="MAIN_TABS[1].panel"
        role="tabpanel"
        :aria-labelledby="MAIN_TABS[1].id"
        ref="resultsPanel"
        v-model:view="resultsView"
        v-model:marks="marks"
        :coordinator="coordinator"
        :results="results"
        :candidates="candidates"
        :files="files"
        :runs="state.runs"
        :counts="counts"
        :edit-busy="editBusy"
        @search="showSearch"
        @edit-search="editSearch"
        @use-in-blastn="useCountsInBlastn"
        @use-taxid-in-blastn="useTaxidInBlastn"
        @mask-with-counts="maskWithCounts"
        @format-archive="formatArchiveFromRun"
        @use-as-database="useAsDatabase"
        @use-as-repeats-database="useAsRepeatsDatabase"
        @use-as-mask-data="useAsMaskData"
      />
      <CandidatesPanel
        v-if="candidatesMounted"
        v-show="tab === 'candidates'"
        :id="MAIN_TABS[2].panel"
        role="tabpanel"
        :aria-labelledby="MAIN_TABS[2].id"
        :candidates="candidates"
        :state="candidatesState"
        :files="files"
        :runs="state.runs"
        :shown="tab === 'candidates'"
        @reveal="showCandidate"
      />
      <div
        v-show="topTab === 'tools'"
        :id="MAIN_TABS[3].panel"
        role="tabpanel"
        :aria-labelledby="MAIN_TABS[3].id"
        class="tools-panel"
        data-testid="tools-panel"
      >
        <TabList ref="toolTabs" v-model="toolTab" class="tool-tabs" label="Tools" :tabs="TOOL_TABS" />
        <WindowMaskerPanel
          v-if="toolPanelsMounted"
          v-show="tab === 'windowmasker'"
          :id="TOOL_TABS[0].panel"
          role="tabpanel"
          :aria-labelledby="TOOL_TABS[0].id"
          :draft="toolDraft"
          :coordinator="coordinator"
          :counts="counts"
          :shown="tab === 'windowmasker'"
          :engine-downloads="engineDownloads"
          @submitted="openResults"
        />
        <MaskingPanel
          v-if="toolPanelsMounted"
          v-show="tab === 'masking'"
          :id="TOOL_TABS[1].panel"
          role="tabpanel"
          :aria-labelledby="TOOL_TABS[1].id"
          :draft="maskingDraft"
          :shown="tab === 'masking'"
          :engine-downloads="engineDownloads"
          @submitted="openResults"
        />
        <MakeblastdbPanel
          v-if="toolPanelsMounted"
          v-show="tab === 'makeblastdb'"
          :id="TOOL_TABS[2].panel"
          ref="makeblastdbPanel"
          role="tabpanel"
          :aria-labelledby="TOOL_TABS[2].id"
          :draft="makeblastdbDraft"
          :coordinator="coordinator"
          :shown="tab === 'makeblastdb'"
          :engine-downloads="engineDownloads"
          @submitted="openResults"
        />
        <FormatArchivePanel
          v-if="toolPanelsMounted"
          v-show="tab === 'blast_formatter'"
          :id="TOOL_TABS[3].panel"
          role="tabpanel"
          :aria-labelledby="TOOL_TABS[3].id"
          :draft="blastFormatterDraft"
          :coordinator="coordinator"
          :shown="tab === 'blast_formatter'"
          :engine-downloads="engineDownloads"
          @submitted="openResults"
        />
      </div>
    </section>
    <!-- Under the page: the storage's warnings, when there are any (design §3.4). -->
    <aside v-if="storageNoticeVisible" class="notes" aria-label="Storage notices">
      <StorageStatus :storage="state.storage" />
    </aside>
    <div v-else hidden>
      <StorageStatus :storage="state.storage" />
    </div>
  </main>
  <SelfTestPanel
    v-if="selfTestOpened"
    v-show="selfTestOpen"
    :id="selfTestId"
    ref="selfTestPanel"
    :self-test="selfTest"
    :version="version"
    :release="releaseState.own"
    :held="attentionState"
    @close="toggleSelfTest"
  />
  <PageFooter :version="version" :release="releaseState.own" :offline="releaseState.offline" :counts-visits="countsVisits" @try-again="releases.tryAgain()">
    <button ref="selfTestButton" type="button" class="link" :aria-expanded="selfTestOpen" :aria-controls="selfTestOpened ? selfTestId : undefined" data-testid="self-test" @click="toggleSelfTest">
      Test this browser
    </button>
  </PageFooter>
  <ReplaceDialog
    name="replace-input"
    :open="settingsState.question !== undefined"
    :title="settingsState.question?.title ?? ''"
    :question="settingsState.question?.text ?? ''"
    @confirm="searchSettings.answer(true)"
    @cancel="cancelEdit"
  />
  <LiveAnnouncer />
</template>
