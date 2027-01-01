// Composition root: the only module that chooses implementations for the ports.
import { ENGINE_ASSETS } from 'virtual:losat-engine';
import { createFakeEngine } from 'virtual:losat-fake-engine';
import { AUTO_MANY_THREADS_FROM_BYTES, chooseThreads, engineBuildName, sha256Hex, WasmEngine, type RenewalLimits, type RuntimeEnd } from 'losat';
import type { EngineGateway, ToolEngine } from 'losat/ports';
import { ArgvAnswers } from './application/argv-answer';
import { Attention } from './application/attention';
import { Availability } from './application/availability';
import { BlastFormatterDraft } from './application/blast-formatter-draft';
import { Coordinator } from './application/coordinator';
import { SearchDraft } from './application/draft';
import { CountsLoader } from './application/counts';
import type { EngineDownloads } from './application/engine-downloads';
import { ExampleLoader } from './application/examples';
import { MakeblastdbDraft } from './application/makeblastdb-draft';
import { MaskingDraft } from './application/masking-draft';
import { ReleaseUpdates } from './application/release';
import { ResultsBrowser } from './application/results';
import { SearchSettingsFiles } from './application/search-settings';
import { SelfTest } from './application/self-test';
import { isToolRun } from './application/run-kept';
import { SequenceFiles } from './application/sequence-files';
import { SessionFile } from './application/session-file';
import { SessionFiles } from './application/session-files';
import { Store } from './application/store';
import { SubjectDatabase } from './application/subject-database';
import { ToolDraft } from './application/tool-draft';
import { threadLimit } from './domain/settings-file';
import type { Downloader } from './ports/download';
import { BrowserAccessionFetcher } from './infra/browser/accession-fetcher';
import { browserCountsChanges } from './infra/browser/counts-changes';
import { browserCompression } from './infra/browser/compression';
import { browserCountsLocks } from './infra/browser/counts-locks';
import { BrowserCountsDownloader } from './infra/browser/counts-downloader';
import { browserDatabaseMemory } from './infra/browser/db-memory';
import { browserExampleDeletions } from './infra/browser/example-deletions';
import { BrowserFileDownloader } from './infra/browser/example-downloader';
import { browserPage } from './infra/browser/page';
import { browserDownloader, browserFileSaver } from './infra/browser/platform';
import { browserReleases } from './infra/browser/release-store';
import { startDataWorker } from './infra/data-worker/gateway';

export interface App {
  readonly coordinator: Coordinator;
  /** The job being edited on the search screen. */
  readonly draft: SearchDraft;
  /** "Save settings", "Load settings…" and "Edit Search": the draft's search conditions as a file, and those of a file or a run (S15B). */
  readonly searchSettings: SearchSettingsFiles;
  /** "Save session" and "Open session…" (S15E). */
  readonly sessionFile: SessionFile;
  /** The WindowMasker job being edited on the WindowMasker tab. */
  readonly toolDraft: ToolDraft;
  /** The dustmasker, segmasker or convert2blastmask job being edited on the Masking tab (WW4c). */
  readonly maskingDraft: MaskingDraft;
  /** The Format Archive (`blast_formatter`) job being edited on the Format Archive tab. */
  readonly blastFormatterDraft: BlastFormatterDraft;
  /** The makeblastdb job being edited on the makeblastdb tab (line WW, WW4b2). */
  readonly makeblastdbDraft: MakeblastdbDraft;
  /** The Example sets that load into the draft (line WF-2). */
  readonly examples: ExampleLoader;
  /** The WindowMasker counts of the taxonomy IDs, downloaded when the user asks (line WW2). */
  readonly counts: CountsLoader;
  /** `Make database` on the Subject FASTA: a makeblastdb run whose database goes into the Database field (line WUX, WUX-1b). */
  readonly subjectDatabase: SubjectDatabase;
  /** How much came of the engine file that the forms wait for, by the worker that downloads it. */
  readonly engineDownloads: Store<EngineDownloads>;
  /** What the results screen shows (application/results.ts). */
  readonly results: ResultsBrowser;
  /** The FASTA files of the letters of hits: "Download" in the Descriptions and the Alignments (application/sequence-files.ts). */
  readonly sequenceFiles: SequenceFiles;
  /** Wake lock, the warning before leaving, and the check after the page was hidden. */
  readonly attention: Attention;
  /** Whether LOSAT itself works: a part that could not be loaded, or that stopped (line WQA's sweep, D1 and D2). */
  readonly availability: Availability;
  /** The small examples run by this browser's engine and compared with NCBI BLAST+, when the user asks (REQ-19). */
  readonly selfTest: SelfTest;
  /** Use without a network, and the update to a new version of LOSAT (application/release.ts). */
  readonly releases: ReleaseUpdates;
  /** True while the engine is the FakeEngine; the UI shows a warning banner. */
  readonly usesFakeEngine: boolean;
}

export interface AppOptions {
  /** Where exports go; the browser's download by default. */
  readonly downloader?: Downloader;
  /** When the engine runtime is renewed (the package's src/infra/engine-worker/policy.ts); tests lower it. */
  readonly renewal?: Partial<RenewalLimits>;
  /** Told how each engine runtime ended (the package's src/infra/engine-worker/gateway.ts); tests record it. */
  readonly onRuntimeEnd?: (end: RuntimeEnd) => void;
}

/**
 * Builds the application. A build with the engine modules (build/reactors.ts) runs the
 * Wasm engine; a build without them is a development build with the FakeEngine.
 */
export function createApp(options: AppOptions = {}): App {
  let dataWorkerEnd: (error: Error) => void = () => undefined;
  const dataWorkerEnded = new Promise<Error>((resolve) => (dataWorkerEnd = resolve));
  const engineDownloads = new Store<EngineDownloads>({});
  const downloads = (change: EngineDownloads) => engineDownloads.set({ ...engineDownloads.get(), ...change });
  const data = startDataWorker(
    (error) => {
      downloads({ data: undefined });
      dataWorkerEnd(error);
    },
    (progress) => downloads({ data: progress }),
  );
  // createFakeEngine is null exactly when ENGINE_ASSETS is not (build/reactors.ts).
  const engine: EngineGateway & ToolEngine =
    ENGINE_ASSETS === null
      ? createFakeEngine!({ phaseDelayMs: 50 })
      : new WasmEngine({
          assets: ENGINE_ASSETS,
          control: data,
          // The threaded module comes ahead of any search (loadAhead): no form waits for it.
          onDownload: (module, progress) => {
            if (module === 'serial') downloads({ engine: progress });
          },
          ...(options.renewal === undefined ? {} : { renewal: options.renewal }),
          ...(options.onRuntimeEnd === undefined ? {} : { onRuntimeEnd: options.onRuntimeEnd }),
        });
  const sessionFiles = new SessionFiles((token) => void data.dropSessionFile(token).catch(() => undefined));
  const countsLocks = browserCountsLocks();
  const toolRuntime =
    ENGINE_ASSETS === null
      ? { path: 'fake' as const, engineBuild: 'fake-engine' }
      : { path: 'serial' as const, engineBuild: engineBuildName('serial', ENGINE_ASSETS.serial) };
  const downloader = options.downloader ?? browserDownloader;
  const coordinator = new Coordinator({
    engine,
    data,
    downloader,
    now: () => Date.now(),
    newRunId: () => crypto.randomUUID(),
    digest: sha256Hex,
    dataWorkerEnded,
    toolRuntime,
    sessionFiles,
    ...(countsLocks === undefined ? {} : { countsLocks }),
  });
  // The engine's answers of the start of an argv, asked once for every form of the page.
  const answers = new ArgvAnswers(engine);
  const draft = new SearchDraft({
    engine,
    answers,
    data,
    enqueueAll: (requests, signal) => coordinator.enqueueAll(requests, signal),
    runInput: (revisionIds) => coordinator.runInput(revisionIds),
    digest: sha256Hex,
    fetcher: new BrowserAccessionFetcher(),
    databaseMemory: browserDatabaseMemory(),
    now: () => performance.now(),
  });
  const counts = new CountsLoader({
    downloader: new BrowserCountsDownloader({ store: data }),
    store: data,
    draft,
    changes: browserCountsChanges(),
  });
  const searchSettings = new SearchSettingsFiles({
    draft,
    runs: () => coordinator.state.get().runs.flatMap((run) => (isToolRun(run) ? [] : [run])),
    downloader,
    maxThreads: () => threadLimit(navigator.hardwareConcurrency),
    counts,
  });
  const subjectDatabase = new SubjectDatabase({
    draft,
    runs: coordinator.state,
    describeTool: (tool) => engine.describeTool(tool),
    enqueueTool: (request, onQueued) => coordinator.enqueueTool(request, onQueued),
    cancel: (runId) => coordinator.cancel(runId),
    madeDatabase: (runId) => coordinator.madeDatabase(runId),
    readToolOutputPreview: (runId, key, maxBytes) => coordinator.readToolOutputPreview(runId, key, maxBytes),
  });
  const toolDraft = new ToolDraft({
    engine,
    answers,
    data,
    enqueueToolAll: (requests, signal) => coordinator.enqueueToolAll(requests, undefined, signal),
    isBusy: () => coordinator.isBusy(),
    hasStarted: () => coordinator.hasStarted(),
    readSavedCounts: async (taxid) => (await counts.readSavedFile(taxid))?.file,
    sessionFiles,
  });
  const maskingDraft = new MaskingDraft({
    engine,
    answers,
    data,
    enqueueToolAll: (requests, signal) => coordinator.enqueueToolAll(requests, undefined, signal),
    isBusy: () => coordinator.isBusy(),
    hasStarted: () => coordinator.hasStarted(),
    sessionFiles,
  });
  const blastFormatterDraft = new BlastFormatterDraft({
    engine,
    answers,
    enqueueToolAll: (requests, signal) => coordinator.enqueueToolAll(requests, undefined, signal),
    getSessionArchiveFile: (runId, fileName) => coordinator.getArchiveFile(runId, fileName),
    getSessionArchiveReads: (runId) => coordinator.archiveReadsOf(runId),
    isBusy: () => coordinator.isBusy(),
    hasStarted: () => coordinator.hasStarted(),
  });
  const makeblastdbDraft = new MakeblastdbDraft({
    engine,
    answers,
    enqueueToolAll: (requests, signal) => coordinator.enqueueToolAll(requests, undefined, signal),
    isBusy: () => coordinator.isBusy(),
    hasStarted: () => coordinator.hasStarted(),
  });
  const tools = [toolDraft, maskingDraft, blastFormatterDraft, makeblastdbDraft];
  const availability = new Availability({ draft, tools, runs: coordinator.state, dataWorkerEnded });
  const examples = new ExampleLoader({
    // The small examples load apart from the page's first code; the Example line says when they could not.
    bundled: () => import('./domain/small-examples').then((module) => module.SMALL_EXAMPLES),
    downloader: new BrowserFileDownloader({ inflater: data }),
    store: data,
    draft,
    availability,
    deletions: browserExampleDeletions(),
    saver: browserFileSaver,
  });
  const results = new ResultsBrowser({
    data,
    // The outfmt 0 text of every subject, made from the run's archive in the queue of the runs
    // (line WPUB's DECISIONS 66, Owner 2026-12-22).
    alignments: (runId, alignments) => coordinator.alignments(runId, alignments),
    describe: (program) => engine.describe(program),
    describeTool: (tool) => engine.describeTool(tool),
    runs: coordinator.state,
  });
  const sequenceFiles = new SequenceFiles({
    runs: coordinator.state,
    residues: {
      run: (runId) => {
        const run = coordinator.state.get().runs.find((each) => each.snapshot.runId === runId);
        return run === undefined || isToolRun(run) ? undefined : run;
      },
      lettersTurn: (runId, until) => coordinator.lettersTurn(runId, until),
      data,
    },
    downloader,
  });
  const sessionFile = new SessionFile(async () => {
    const { sessionFileWork } = await import('./application/session-file-work');
    return sessionFileWork({
      coordinator,
      data,
      compression: browserCompression,
      downloader,
      app: { version: __LOSAT_VERSION__, build: toolRuntime.engineBuild },
      now: () => Date.now(),
      newId: () => crypto.randomUUID(),
      show: (runId) => void results.open(runId),
    });
  });
  const attention = new Attention({
    page: browserPage,
    runs: coordinator.state,
    draft: draft.state,
    tools,
    probe: () => data.storageInfo(),
    checkStored: () => data.checkStoredResults(),
    now: () => Date.now(),
  });
  // What the self-test runs loads when the user starts it, with the records and the table of the expected outputs.
  const selfTest = new SelfTest(async () => {
    const { FAKE_ENGINE, selfTestRun } = await import('./application/self-test-run');
    return selfTestRun({
      coordinator,
      engine,
      data,
      // The threads that Auto gives a large search here (the examples are so small that Auto itself takes one), and one.
      threads: [...new Set([chooseThreads('auto', AUTO_MANY_THREADS_FROM_BYTES, navigator.hardwareConcurrency), 1])],
      digest: sha256Hex,
      newRunId: () => crypto.randomUUID(),
      now: () => performance.now(),
      ...(ENGINE_ASSETS === null ? { unavailable: FAKE_ENGINE } : {}),
    });
  });
  const releases = new ReleaseUpdates({
    releases: browserReleases(),
    // The first answer of the page's forms: the serial module has loaded by then. The gateway loads the threaded one ahead.
    engineLoaded: () => engine.describe('blastn'),
    runs: coordinator.state,
    page: browserPage,
    attention,
    onStored: () => void coordinator.refreshStorage(),
    now: () => Date.now(),
  });
  return {
    coordinator,
    draft,
    searchSettings,
    sessionFile,
    toolDraft,
    maskingDraft,
    blastFormatterDraft,
    makeblastdbDraft,
    examples,
    counts,
    subjectDatabase,
    engineDownloads,
    results,
    sequenceFiles,
    attention,
    availability,
    selfTest,
    releases,
    usesFakeEngine: ENGINE_ASSETS === null,
  };
}
