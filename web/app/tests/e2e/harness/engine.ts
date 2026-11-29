// The harness of the real engine (S09): searches through the application (V-BR: the
// Coordinator, the Data worker, the Wasm EngineGateway and its Engine worker), the S10
// contract suites against the real implementations, and the runtime checks (cancel,
// renewal, the serial fallback).
import { ENGINE_ASSETS } from 'virtual:losat-engine';
import { sha256Hex, WasmEngine, type RenewalLimits, type RuntimeEnd } from 'losat';
import type { InputRole, OutputFormat, ProgramId } from 'losat/domain';
import type { EngineGateway, EngineInput, OutputStream, RuntimeInfo } from 'losat/ports';
import { isToolRun, type RunView } from '../../../src/application/coordinator';
import { createApp, type App } from '../../../src/composition';
import { buildArgv } from '../../../src/domain/argv';
import { fastaParser, programById } from '../../../src/domain/programs';
import { isTerminal, type RunRecord, type RunStatus } from '../../../src/domain/run';
import { startDataWorker } from '../../../src/infra/data-worker/gateway';
import {
  HOLD_USE_CHANNEL,
  STOP_AT_OUTPUT_CHANNEL,
  type EngineEvent,
  type WorkerTestCommand,
} from '../../../../packages/losat/src/infra/engine-worker/protocol';
import { runCases, type CaseResult } from '../../contract/contract';
import { ENGINE_INPUT_CASES } from '../../contract/engine-input.contract';
import { RUN_OUTPUT_CASES, type RemoteWriter } from '../../contract/run-output.contract';
import { answerLink } from '../../../../packages/losat/src/infra/engine-worker/link';
import type { HighMemoryEvent, HighMemoryRequest, HighMemoryResult, HighMemorySearch, StrategySearch, StrategySearchEvent, StrategySearchResult } from './protocol';
import { describeWorkers } from './workers';

export interface SearchInput {
  /** Where the harness fetches the bytes (the test serves them). */
  readonly url: string;
  /** The -query / -subject name, as the File name (plan §5.3). */
  readonly name: string;
}

export interface SearchCase {
  readonly id: string;
  readonly program: ProgramId;
  /** The options after `-query <name> -subject <name>`, as CLI words. */
  readonly options: readonly string[];
  readonly query: SearchInput;
  readonly subject: SearchInput;
  readonly threads: number | 'auto';
}

export interface SearchResult {
  readonly id: string;
  readonly status: RunStatus;
  readonly record: RunRecord;
  readonly argv?: readonly string[];
  /** SHA-256 and length of each stored output format. */
  readonly sha256: Partial<Record<OutputFormat, string>>;
  readonly lengths: Partial<Record<OutputFormat, number>>;
  readonly diagnosticsSha256?: string;
  readonly hits?: number;
  /**
   * The HSP records are the outfmt 6 rows, in order: as many records as rows, and each
   * record's `out6` range is the row at its index; their `out0` and `out0_subject` ranges
   * lie inside the outfmt 0 text.
   */
  readonly hitsMatchRows?: boolean;
  /** Milliseconds from Add to queue to the end of the run. */
  readonly elapsedMs: number;
}

export interface SessionOptions {
  readonly renewal?: Partial<RenewalLimits>;
  readonly onRuntimeEnd?: (end: RuntimeEnd) => void;
}

const FORMATS: readonly OutputFormat[] = [0, 6, 7];
const encoder = new TextEncoder();

/** Splits CLI option words into the (flag, value) parameters of a search request. */
export function parameters(options: readonly string[]): Array<readonly [string, string | true]> {
  const result: Array<readonly [string, string | true]> = [];
  for (let i = 0; i < options.length; i++) {
    const flag = options[i]!;
    const next = options[i + 1];
    if (next !== undefined && (!next.startsWith('-') || /^-\d/.test(next))) {
      result.push([flag, next]);
      i++;
    } else {
      result.push([flag, true]);
    }
  }
  return result;
}

async function fetchFile(input: SearchInput): Promise<File> {
  const response = await fetch(input.url);
  if (!response.ok) throw new Error(`${input.url}: HTTP ${response.status}`);
  return new File([await response.arrayBuffer()], input.name);
}

/**
 * Where the search that a session runs now has got to (`progress`): how long it has taken, and the steps of its run that
 * the application recorded, in milliseconds from the run's start (the coordinator's clock, Date.now). It tells a search
 * that waits for its turn or its stored inputs (queued, preparing with no `engine`), one whose Engine worker took it but
 * has not started the engine's search (`engine`, no `search`), one inside the engine's search (`search`), one whose
 * outputs the data layer commits (`commit`), and one whose stored outputs the harness reads (`read`). Before the run is
 * queued, `fetchedMs` tells a search whose input files the harness was still fetching from one that the application was
 * checking and storing (the Data worker: start, validate, import, SHA-256); `workers` (workers.ts) tells which worker
 * had a message with no answer.
 */
export interface SearchProgress {
  readonly id: string;
  /** How many searches of the list have ended before this one (of the session in SearchSession.progress, of the `searches` call in `progress`). */
  readonly index: number;
  readonly elapsedMs: number;
  /** The run's status in the application; undefined until the run is queued. */
  readonly status?: RunStatus | 'read';
  readonly steps: { readonly engine?: number; readonly search?: number; readonly commit?: number; readonly ended?: number };
  /** Milliseconds since the run's start, by the same clock. */
  readonly sinceStartMs?: number;
  /** When the harness had fetched the input files, in milliseconds from the search's start; undefined until then. */
  readonly fetchedMs?: number;
  /** The page's workers, and the last messages between the page and each (workers.ts). */
  readonly workers: readonly string[];
}

/** One application instance whose exports the harness captures. */
export class SearchSession {
  readonly app: App;
  private readonly exported = new Map<string, Uint8Array>();
  /** The search that `search` runs now (`progress`). */
  private running: { readonly id: string; readonly started: number; fetched?: number; runId?: string; read?: boolean } | undefined;
  /** How many searches of this session have ended. */
  private ended = 0;

  /** How many searches of this session have ended. */
  get endedSearches(): number {
    return this.ended;
  }

  constructor(options: SessionOptions = {}) {
    if (ENGINE_ASSETS === null) throw new Error('the harness was built without the engine (LOSAT_WEB_REACTORS)');
    this.app = createApp({
      downloader: { save: (fileName, bytes) => this.exported.set(fileName, bytes) },
      ...(options.renewal === undefined ? {} : { renewal: options.renewal }),
      ...(options.onRuntimeEnd === undefined ? {} : { onRuntimeEnd: options.onRuntimeEnd }),
    });
  }

  /** Queues a search and returns its run ID (or throws the validation message); `fetched` is told when its files are fetched. */
  async enqueue(search: SearchCase, fetched?: () => void): Promise<string> {
    const [query, subject] = await Promise.all([fetchFile(search.query), fetchFile(search.subject)]);
    fetched?.();
    const result = await this.app.coordinator.enqueue({
      program: search.program,
      query: { file: query },
      subject: { file: subject },
      parameters: parameters(search.options),
      requestedThreads: search.threads,
    });
    if (!result.ok) throw new Error(result.message);
    return result.runId!;
  }

  view(runId: string): RunView {
    const view = this.app.coordinator.state.get().runs.find((run) => run.snapshot.runId === runId);
    if (view === undefined || isToolRun(view)) throw new Error(`no run ${runId}`);
    return view;
  }

  /** Resolves when the run reaches `status` (or any terminal status). */
  until(runId: string, statuses: readonly RunStatus[]): Promise<RunView> {
    return new Promise((resolve) => {
      const check = () => {
        const view = this.view(runId);
        if (statuses.includes(view.status) || isTerminal(view.status)) {
          unsubscribe();
          resolve(view);
        }
      };
      const unsubscribe = this.app.coordinator.state.subscribe(check);
      check();
    });
  }

  /** Runs one search to its end and describes what the application stored. */
  async search(search: SearchCase): Promise<SearchResult> {
    const started = performance.now();
    const running: NonNullable<SearchSession['running']> = { id: search.id, started };
    this.running = running;
    try {
      let runId: string;
      try {
        runId = await this.enqueue(search, () => (running.fetched = performance.now()));
      } catch (error) {
        return { id: search.id, status: 'failed', record: { error: String(error) }, sha256: {}, lengths: {}, elapsedMs: 0 };
      }
      running.runId = runId;
      const view = await this.until(runId, []);
      const elapsedMs = performance.now() - started;
      running.read = true;
      return await this.describe(search.id, view, elapsedMs);
    } finally {
      if (this.running === running) this.running = undefined;
      this.ended++;
    }
  }

  /** Where the search that runs now has got to, or undefined between searches. */
  progress(): SearchProgress | undefined {
    const running = this.running;
    if (running === undefined) return undefined;
    const base = {
      id: running.id,
      index: this.ended,
      elapsedMs: performance.now() - running.started,
      ...(running.fetched === undefined ? {} : { fetchedMs: running.fetched - running.started }),
      workers: describeWorkers(running.started),
    };
    if (running.runId === undefined) return { ...base, steps: {} };
    const view = this.view(running.runId);
    const { startedAt, phaseTimes, endedAt } = view.record;
    const steps: { engine?: number; search?: number; commit?: number; ended?: number } = {};
    const times = { engine: phaseTimes?.preparing, search: phaseTimes?.running, commit: phaseTimes?.finalizing, ended: endedAt };
    for (const [step, at] of Object.entries(times) as Array<[keyof typeof times, number | undefined]>) {
      if (at !== undefined && startedAt !== undefined) steps[step] = at - startedAt;
    }
    return {
      ...base,
      status: running.read === true ? 'read' : view.status,
      steps,
      ...(startedAt === undefined ? {} : { sinceStartMs: Date.now() - startedAt }),
    };
  }

  async describe(id: string, view: RunView, elapsedMs: number): Promise<SearchResult> {
    const base = { id, status: view.status, record: view.record, argv: view.snapshot.argv, elapsedMs };
    if (view.status !== 'completed') return { ...base, sha256: {}, lengths: {} };
    const runId = view.snapshot.runId;
    const sha256: Partial<Record<OutputFormat, string>> = {};
    const lengths: Partial<Record<OutputFormat, number>> = {};
    const outputs: Partial<Record<OutputFormat, Uint8Array>> = {};
    for (const format of FORMATS) {
      await this.app.coordinator.exportOutput(runId, format);
      const bytes = [...this.exported.values()].pop()!;
      this.exported.clear();
      outputs[format] = bytes;
      sha256[format] = await sha256Hex(bytes);
      lengths[format] = bytes.length;
    }
    const diagnostics = await this.app.coordinator.readDiagnostics(runId);
    const hits = await this.app.coordinator.readHits(runId);
    const out6 = outputs[6]!;
    const out0Length = outputs[0]!.length;
    const rows = new TextDecoder().decode(out6).split('\n').filter((line) => line !== '');
    const inOut0 = (range: readonly [number, number] | null) => range === null || (0 <= range[0] && range[0] < range[1] && range[1] <= out0Length);
    const hitsMatchRows =
      hits.length === rows.length &&
      hits.every((hit, i) => {
        if (hit.out6 === null) return false;
        const row = new TextDecoder().decode(out6.subarray(hit.out6[0], hit.out6[1])).replace(/\n$/, '');
        return hit.index === i && row === rows[i] && inOut0(hit.out0) && inOut0(hit.out0_subject);
      });
    return {
      ...base,
      sha256,
      lengths,
      diagnosticsSha256: await sha256Hex(encoder.encode(diagnostics)),
      hits: hits.length,
      hitsMatchRows,
    };
  }
}

let shared: SearchSession | undefined;
/** The session of the `searches` call in progress, and how many of its searches had ended before the call (`progress`). */
let searching: { readonly session: SearchSession; readonly before: number } | undefined;

/** Searches in order in one application (the subject is retained between them, R1). */
export async function searches(list: readonly SearchCase[], options: SessionOptions = {}): Promise<SearchResult[]> {
  const session = options.renewal === undefined ? (shared ??= new SearchSession()) : new SearchSession(options);
  searching = { session, before: session.endedSearches };
  const results: SearchResult[] = [];
  for (const search of list) {
    const result = await session.search(search);
    console.log(`${result.status} ${search.id} n=${String(search.threads)} ${Math.round(result.elapsedMs)} ms`);
    results.push(result);
  }
  return results;
}

/** Where the search of the `searches` call in progress has got to (support/harness-searches.ts reads it while it waits). */
export function progress(): SearchProgress | undefined {
  if (searching === undefined) return undefined;
  const progress = searching.session.progress();
  return progress === undefined ? undefined : { ...progress, index: progress.index - searching.before };
}

/**
 * Runs `search` as the first search of a new application, `afterMs` after the engine was
 * told to prepare for it (EngineGateway.prepare, as the search form does): at 0 the search
 * meets the preparation still in progress.
 */
export async function preparedSearch(search: SearchCase, afterMs: number): Promise<SearchResult> {
  const session = new SearchSession();
  // The gateway that the draft holds; the application exposes no engine of its own.
  const { engine } = (session.app.draft as unknown as { readonly deps: { readonly engine: EngineGateway } }).deps;
  const [query, subject] = await Promise.all([fetchFile(search.query), fetchFile(search.subject)]);
  engine.prepare?.({ requestedThreads: search.threads, inputBytes: query.size + subject.size });
  await new Promise((resolve) => setTimeout(resolve, afterMs));
  return session.search(search);
}

export interface CancelResult {
  readonly cancelled: SearchResult;
  readonly next: SearchResult;
  /** Milliseconds from the cancel to the cancelled state. */
  readonly cancelMs: number;
  /** Milliseconds of the next search from its start to its search phase (worker, instance, inputs). */
  readonly nextPrepareMs: number;
  /** How the runtimes ended until the next search completed and the cancelled one ended (gateway.ts, RuntimeEnd). */
  readonly runtimeEnds: readonly RuntimeEnd[];
}

/** Cancels `long` once it runs, then runs `next` in the same application. */
export async function cancelThenSearch(long: SearchCase, next: SearchCase, afterMs = 300): Promise<CancelResult> {
  const runtimeEnds: RuntimeEnd[] = [];
  let firstEnded: () => void = () => undefined;
  const firstEnd = new Promise<void>((resolve) => (firstEnded = resolve));
  const session = new SearchSession({
    onRuntimeEnd: (end) => {
      runtimeEnds.push(end);
      firstEnded();
    },
  });
  const runId = await session.enqueue(long);
  await session.until(runId, ['running']);
  await new Promise((resolve) => setTimeout(resolve, afterMs));
  const cancelAt = performance.now();
  session.app.coordinator.cancel(runId);
  const cancelledView = await session.until(runId, ['cancelled']);
  const cancelMs = performance.now() - cancelAt;
  const cancelled = await session.describe(long.id, cancelledView, 0);
  const result = await session.search(next);
  // The cancelled runtime ends once its keeper grew the memory, which may come after the next
  // search; the test's timeout bounds the wait.
  await firstEnd;
  const phase = result.record.phaseTimes;
  const nextPrepareMs = (phase?.running ?? 0) - (result.record.startedAt ?? 0);
  return { cancelled, next: result, cancelMs, nextPrepareMs, runtimeEnds: [...runtimeEnds] };
}

export interface StopResult {
  /** The search whose instance the armed Engine worker stopped at its first output. */
  readonly stopped: SearchResult;
  /** How the runtimes ended until the stopped one ended (gateway.ts, RuntimeEnd). */
  readonly runtimeEnds: readonly RuntimeEnd[];
}

/**
 * Runs `search`, then arms its Engine worker to stop the instance at the first output of the
 * next search, as a trap in the engine would (engine-worker.ts, test builds), and runs
 * `search` again in the same runtime.
 */
export async function stopDuringSearch(search: SearchCase): Promise<StopResult> {
  const runtimeEnds: RuntimeEnd[] = [];
  let firstEnded: () => void = () => undefined;
  const firstEnd = new Promise<void>((resolve) => (firstEnded = resolve));
  const session = new SearchSession({
    onRuntimeEnd: (end) => {
      runtimeEnds.push(end);
      firstEnded();
    },
  });
  const first = await session.search(search);
  if (first.status !== 'completed') throw new Error(`the first search did not complete: ${first.record.error}`);
  const arming = new BroadcastChannel(STOP_AT_OUTPUT_CHANNEL);
  try {
    const armed = new Promise<void>((resolve) => {
      arming.onmessage = (event: MessageEvent<{ type?: string }>) => {
        if (event.data?.type === 'armed') resolve();
      };
    });
    arming.postMessage({ type: 'arm' });
    await armed;
  } finally {
    arming.close();
  }
  const stopped = await session.search(search);
  // The test's timeout bounds the wait.
  await firstEnd;
  return { stopped, runtimeEnds: [...runtimeEnds] };
}

export interface WarmUpCancelResult {
  /** The status of the search that was cancelled while the warm-up before it used the threaded instance. */
  readonly cancelled: RunStatus;
  /** The same search afterwards, in the same application. */
  readonly next: SearchResult;
  /** How the runtimes ended until the next search completed (gateway.ts, RuntimeEnd). */
  readonly runtimeEnds: readonly RuntimeEnd[];
}

/**
 * Has the engine prepare the threaded runtime of `search` with its argv, so that the Engine
 * worker warms the threaded instance up (runtime.ts, warmUp), with that warm-up armed to hold
 * at its start until the Gateway ends the runtime (engine-worker.ts, test builds); then queues
 * `search` behind it, cancels it once the Gateway has posted it, and runs `search` again.
 */
export async function cancelDuringWarmUp(search: SearchCase): Promise<WarmUpCancelResult> {
  const runtimeEnds: RuntimeEnd[] = [];
  let firstEnded: () => void = () => undefined;
  const firstEnd = new Promise<void>((resolve) => (firstEnded = resolve));
  const session = new SearchSession({
    onRuntimeEnd: (end) => {
      runtimeEnds.push(end);
      firstEnded();
    },
  });
  // The gateway that the draft holds; the application exposes no engine of its own.
  const { engine } = (session.app.draft as unknown as { readonly deps: { readonly engine: EngineGateway } }).deps;
  const [query, subject] = await Promise.all([fetchFile(search.query), fetchFile(search.subject)]);
  const hint = { requestedThreads: search.threads, inputBytes: query.size + subject.size };
  const channel = new BroadcastChannel(HOLD_USE_CHANNEL);
  const heard = (type: string) =>
    new Promise<void>((resolve) => channel.addEventListener('message', (event: MessageEvent<{ type?: string }>) => event.data?.type === type && resolve()));
  const armed = heard('armed');
  const holding = new Promise<void>((resolve, reject) =>
    channel.addEventListener('message', (event: MessageEvent<{ type?: string; reason?: string }>) => {
      if (event.data?.type === 'holding') resolve();
      if (event.data?.type === 'not-held') reject(new Error(`the warm-up did not hold the threaded instance: ${event.data.reason ?? ''}`));
    }),
  );
  const gateway = engine as { run: EngineGateway['run'] };
  try {
    // The Engine worker and its threaded instance start; the worker listens once its script runs.
    // A hint whose modules did not load starts nothing (Chromium can fail the fetch of an engine
    // module that the Data worker fetches at the same time, net::ERR_CACHE_WRITE_FAILURE;
    // support/harness-server.ts): the next hint loads them again, as the form's next one would.
    let answered = false;
    void armed.then(() => (answered = true));
    while (!answered) {
      engine.prepare?.(hint);
      channel.postMessage({ type: 'arm' });
      await new Promise((resolve) => setTimeout(resolve, 20));
    }
    const argv = buildArgv({ program: search.program, queryName: search.query.name, subjectName: search.subject.name, parameters: parameters(search.options) });
    engine.prepare?.({ ...hint, argv });
    await holding;
    const run = gateway.run.bind(engine);
    let posted: () => void = () => undefined;
    const runPosted = new Promise<void>((resolve) => (posted = resolve));
    gateway.run = (request, output, onPhase) => {
      const result = run(request, output, onPhase);
      posted();
      return result;
    };
    const runId = await session.enqueue(search);
    await runPosted;
    // The Gateway posts the search after the compiled modules' promise, which has settled.
    await new Promise((resolve) => setTimeout(resolve, 0));
    session.app.coordinator.cancel(runId);
    const cancelled = (await session.until(runId, ['cancelled'])).status;
    // The test's timeout bounds the wait.
    await firstEnd;
    delete (gateway as { run?: unknown }).run;
    const next = await session.search(search);
    return { cancelled, next, runtimeEnds: [...runtimeEnds] };
  } finally {
    channel.close();
  }
}

export interface RetentionResult {
  readonly id: string;
  readonly argv: readonly string[];
  readonly runtime?: RuntimeInfo;
  readonly error?: string;
  readonly sha256: Partial<Record<OutputFormat, string>>;
  readonly diagnosticsSha256?: string;
}

/**
 * Plan §4.6 (R1): searches in order through one EngineGateway, each input indexed once, so
 * that searches with the same subject dataset revision reuse the subject that the engine
 * holds. The queries and options change between the searches.
 */
export async function retention(
  list: readonly SearchCase[],
  options: { readonly renewal?: Partial<RenewalLimits> } = {},
): Promise<RetentionResult[]> {
  if (ENGINE_ASSETS === null) throw new Error('the harness was built without the engine (LOSAT_WEB_REACTORS)');
  const data = startDataWorker();
  const engine = new WasmEngine({
    assets: ENGINE_ASSETS,
    control: data,
    ...(options.renewal === undefined ? {} : { renewal: options.renewal }),
  });
  const inputs = new Map<string, Promise<EngineInput>>();
  const input = (search: SearchCase, role: InputRole) => {
    const which = search[role];
    const parser = fastaParser(programById(search.program), role);
    const parseDeflines = search.options.includes('-parse_deflines');
    const key = JSON.stringify([which.url, which.name, parser, parseDeflines]);
    let cached = inputs.get(key);
    if (cached === undefined) {
      cached = (async () => {
        const source = await data.addSource(await fetchFile(which));
        const revision = await data.indexSource(source.sourceId, { program: search.program, role, dataLoaders: true, parseDeflines });
        const run = await data.buildRunInput([revision.revisionId]);
        return { bytes: run.bytes, sha256: run.sha256, revisionIds: [revision.revisionId], records: run.records };
      })();
      inputs.set(key, cached);
    }
    return cached;
  };
  const results: RetentionResult[] = [];
  for (const [i, search] of list.entries()) {
    const runId = `retention-${i}`;
    const argv = buildArgv({
      program: search.program,
      queryName: search.query.name,
      subjectName: search.subject.name,
      parameters: parameters(search.options),
    });
    const output = await data.openRun(runId);
    try {
      const runtime = await engine.run(
        { runId, argv, query: await input(search, 'query'), subject: await input(search, 'subject'), requestedThreads: search.threads },
        output,
        () => undefined,
      );
      await data.commitRun(runId);
      const sha256: Partial<Record<OutputFormat, string>> = {};
      for (const format of FORMATS) sha256[format] = await sha256Hex(await data.readOutput(runId, format));
      const diagnosticsSha256 = await sha256Hex(encoder.encode(await data.readDiagnostics(runId)));
      console.log(`${search.id}: subject ${runtime.subjectRetained ? 'retained' : 'registered'}`);
      results.push({ id: search.id, argv, runtime, sha256, diagnosticsSha256 });
    } catch (error) {
      await data.discardRun(runId);
      results.push({ id: search.id, argv, error: String(error), sha256: {} });
    }
  }
  return results;
}

export interface TimedRun {
  readonly id: string;
  readonly threads: number | 'auto';
  readonly error?: string;
  readonly runtime?: RuntimeInfo;
  /** From the request to the engine's search phase: worker and instance start, registration. */
  readonly prepareMs?: number;
  /** The engine's search phase (losat_web2_run) until its outputs are sent. */
  readonly runMs?: number;
  /** Until the outputs are committed in the data layer. */
  readonly totalMs: number;
  /** Bytes of the committed outfmt 0, 6 and 7. */
  readonly outputBytes?: Partial<Record<OutputFormat, number>>;
  /** From the cancel to the rejection of the search. */
  readonly cancelMs?: number;
}

export interface TimedOptions {
  readonly renewal?: Partial<RenewalLimits>;
  /** Cancels the search at this index once its search phase has run this long. */
  readonly cancel?: { readonly index: number; readonly afterMs: number };
  /**
   * Indexes the inputs again for every search, as the application does today (each queued
   * search makes new dataset revisions), so that no subject is retained.
   */
  readonly reindex?: boolean;
}

/**
 * Measurements (S09): searches in order through one EngineGateway and Data worker, each
 * input indexed once (so a search of the same subject reuses it, R1), with the time of each
 * phase. Committed runs are deleted after their sizes are read.
 */
export async function timed(list: readonly SearchCase[], options: TimedOptions = {}): Promise<TimedRun[]> {
  if (ENGINE_ASSETS === null) throw new Error('the harness was built without the engine (LOSAT_WEB_REACTORS)');
  const data = startDataWorker();
  const engine = new WasmEngine({
    assets: ENGINE_ASSETS,
    control: data,
    ...(options.renewal === undefined ? {} : { renewal: options.renewal }),
  });
  const inputs = new Map<string, Promise<EngineInput>>();
  const input = (search: SearchCase, role: InputRole) => {
    const which = search[role];
    const parser = fastaParser(programById(search.program), role);
    const parseDeflines = search.options.includes('-parse_deflines');
    const key = JSON.stringify([which.url, which.name, parser, parseDeflines]);
    let cached = options.reindex === true ? undefined : inputs.get(key);
    if (cached === undefined) {
      cached = (async () => {
        const source = await data.addSource(await fetchFile(which));
        const revision = await data.indexSource(source.sourceId, { program: search.program, role, dataLoaders: true, parseDeflines });
        const run = await data.buildRunInput([revision.revisionId]);
        return { bytes: run.bytes, sha256: run.sha256, revisionIds: [revision.revisionId], records: run.records };
      })();
      inputs.set(key, cached);
    }
    return cached;
  };
  const results: TimedRun[] = [];
  for (const [i, search] of list.entries()) {
    const runId = `timed-${i}`;
    const argv = buildArgv({ program: search.program, queryName: search.query.name, subjectName: search.subject.name, parameters: parameters(search.options) });
    const query = await input(search, 'query');
    const subject = await input(search, 'subject');
    const output = await data.openRun(runId);
    const phases: Partial<Record<string, number>> = {};
    let timer: ReturnType<typeof setTimeout> | undefined;
    let cancelledAt: number | undefined;
    const started = performance.now();
    try {
      const runtime = await engine.run({ runId, argv, query, subject, requestedThreads: search.threads }, output, (phase) => {
        phases[phase] = performance.now();
        if (phase === 'running' && options.cancel?.index === i) {
          timer = setTimeout(() => {
            cancelledAt = performance.now();
            engine.cancel(runId);
          }, options.cancel.afterMs);
        }
      });
      const ran = performance.now();
      await data.commitRun(runId);
      const outputBytes: Partial<Record<OutputFormat, number>> = {};
      for (const format of FORMATS) outputBytes[format] = (await data.readOutput(runId, format)).length;
      await data.deleteRun(runId);
      results.push({
        id: search.id,
        threads: search.threads,
        runtime,
        prepareMs: (phases['running'] ?? ran) - started,
        runMs: ran - (phases['running'] ?? started),
        totalMs: performance.now() - started,
        outputBytes,
      });
    } catch (error) {
      clearTimeout(timer);
      const stopped = performance.now();
      await data.discardRun(runId);
      results.push({
        id: search.id,
        threads: search.threads,
        error: String(error),
        totalMs: stopped - started,
        ...(cancelledAt === undefined ? {} : { cancelMs: stopped - cancelledAt }),
      });
    }
    const last = results[results.length - 1]!;
    console.log(`${last.error === undefined ? 'done' : 'stopped'} ${search.id} n=${String(search.threads)}: prepare ${Math.round(last.prepareMs ?? 0)} ms, run ${Math.round(last.runMs ?? 0)} ms`);
  }
  return results;
}

/** A search of `-db` (line WQA D12a): the argv as on the command line run from LOSAT/, without -num_threads. */
export interface DatabaseSearch {
  readonly id: string;
  readonly program: ProgramId;
  readonly argv: readonly string[];
  /** The query file, by its path under LOSAT/ (the argv's -query). */
  readonly query: string;
  /** The files of the run's directory, by their paths under LOSAT/: those of a pick of the database's folder. */
  readonly files: readonly string[];
  readonly threads: number;
}

export interface DatabaseResult {
  readonly id: string;
  readonly threads: number;
  readonly runtime?: RuntimeInfo;
  readonly error?: string;
  /** SHA-256 of the stored outfmt 6. */
  readonly sha256?: string;
  /** Milliseconds of the engine's run (from its phase 'running' to its end), and of the whole search. */
  readonly runMs?: number;
  readonly totalMs: number;
}

/**
 * Searches of `-db` through one EngineGateway and Data worker, in order (line WQA D12a, 2026-11-20): the query
 * indexed by the Data worker as the application indexes it, the database's files given to the run as Files
 * (`EngineRunRequest.files`), which the engine reads in place on every thread. The outfmt 6 that the run stored.
 * With `picked`, the selector of an `<input type=file>` whose files the test set (Playwright's `setInputFiles`), the
 * run's files are the user's picked Files, read from the disk (each by its name, the last part of its path), as a
 * pick in the application gives them; otherwise Files made from the server's bytes.
 */
export async function databaseSearches(list: readonly DatabaseSearch[], picked?: string): Promise<DatabaseResult[]> {
  if (ENGINE_ASSETS === null) throw new Error('the harness was built without the engine (LOSAT_WEB_REACTORS)');
  const data = startDataWorker();
  const engine = new WasmEngine({ assets: ENGINE_ASSETS, control: data });
  const files = new Map<string, Promise<File>>();
  const pick = picked === undefined ? undefined : [...(document.querySelector<HTMLInputElement>(picked)?.files ?? [])];
  const file = (path: string) => {
    const name = path.slice(path.lastIndexOf('/') + 1);
    const chosen = pick?.find((candidate) => candidate.name === name);
    if (chosen !== undefined) return Promise.resolve(chosen);
    let cached = files.get(path);
    if (cached === undefined) {
      cached = fetchFile({ url: `/__files/LOSAT/${path}`, name: path.slice(path.lastIndexOf('/') + 1) });
      files.set(path, cached);
    }
    return cached;
  };
  const results: DatabaseResult[] = [];
  for (const [i, search] of list.entries()) {
    const runId = `database-${i}`;
    const started = performance.now();
    let running: number | undefined;
    try {
      const source = await data.addSource(await file(search.query));
      // The rows have no registry file: the query is read with the data loaders on, as the CLI reads it (ABI v2 §9).
      const revision = await data.indexSource(source.sourceId, { program: search.program, role: 'query', dataLoaders: true, parseDeflines: search.argv.includes('-parse_deflines') });
      const run = await data.buildRunInput([revision.revisionId]);
      const query: EngineInput = { bytes: run.bytes, sha256: run.sha256, revisionIds: [revision.revisionId], records: run.records };
      const directory = await Promise.all(search.files.map(async (name) => ({ name, file: await file(name) })));
      const output = await data.openRun(runId);
      const runtime = await engine.run({ runId, argv: search.argv, query, files: directory, requestedThreads: search.threads }, output, (phase) => {
        if (phase === 'running') running = performance.now();
      });
      const ran = performance.now();
      await data.commitRun(runId);
      const sha256 = await sha256Hex(await data.readOutput(runId, 6));
      await data.deleteRun(runId);
      results.push({ id: search.id, threads: search.threads, runtime, sha256, runMs: ran - (running ?? started), totalMs: performance.now() - started });
    } catch (error) {
      await data.discardRun(runId).catch(() => undefined);
      results.push({ id: search.id, threads: search.threads, error: String(error), totalMs: performance.now() - started });
    }
    const last = results[results.length - 1]!;
    console.log(`${last.error === undefined ? 'done' : `failed (${last.error})`} ${search.id} n=${search.threads}: run ${Math.round(last.runMs ?? 0)} ms`);
  }
  return results;
}

/** A run of makeblastdb through the package (line NP WW4b1, 2026-11-27), then a search of the database it made. */
export interface MakeblastdbCase {
  readonly id: string;
  /** `makeblastdb` and the command line's words. */
  readonly argv: readonly string[];
  /** The run directory's files: each its name in the run's directory and its path under LOSAT/ (the server's bytes). */
  readonly files: ReadonlyArray<readonly [string, string]>;
  /** The run's input from the files of this `<input type=file>` (their names in the run's directory), read from the disk. */
  readonly picked?: string;
  /** Without the files' bytes in the result: their sizes and SHA-256 only (a measurement of a large database). */
  readonly digestsOnly?: boolean;
  /** A search of the database that the run made (the run's files as `EngineRunRequest.files`), on one thread. */
  readonly search?: { readonly program: ProgramId; readonly argv: readonly string[]; readonly query: string };
}

export interface MakeblastdbFile {
  readonly name: string;
  readonly size: number;
  readonly sha256: string;
  /** The bytes, base64. */
  readonly base64?: string;
  /** Without the bytes (`digestsOnly`): the SHA-256 of each MiB, to find where two files differ. */
  readonly mibSha256?: readonly string[];
}

export interface MakeblastdbResult {
  readonly id: string;
  /** The time zone of the page's `Intl` (Playwright's `timezoneId`). */
  readonly zone: string;
  readonly status?: number;
  /** The standard output and error, base64. */
  readonly stdout?: string;
  readonly stderr?: string;
  /** The files of the run, as `runTool` gave them (by name). */
  readonly files?: readonly MakeblastdbFile[];
  /** Milliseconds of `runTool`. */
  readonly toolMs?: number;
  /** The search of the made database: its stored outfmt 0 and 6 (base64), and the engine's memory before it (the tool run's high-water mark). */
  readonly search?: { readonly out0?: string; readonly out6?: string; readonly error?: string; readonly runtime?: RuntimeInfo };
  readonly error?: string;
}

function base64Of(bytes: Uint8Array): string {
  let binary = '';
  for (let at = 0; at < bytes.length; at += 0x8000) binary += String.fromCharCode(...bytes.subarray(at, at + 0x8000));
  return btoa(binary);
}

/**
 * Runs makeblastdb on the package's WasmEngine (`runTool`) with the case's files as the run's directory, collects what the run
 * wrote (its standard output, standard error and the files it left, as Blobs), and searches the database that it made through
 * the package's `-db` path (the made files as `EngineRunRequest.files`, the query indexed by the Data worker as in
 * `databaseSearches`). In order, through one EngineGateway.
 */
export async function makeblastdbRuns(list: readonly MakeblastdbCase[]): Promise<MakeblastdbResult[]> {
  if (ENGINE_ASSETS === null) throw new Error('the harness was built without the engine (LOSAT_WEB_REACTORS)');
  const data = startDataWorker();
  const engine = new WasmEngine({ assets: ENGINE_ASSETS, control: data });
  const zone = Intl.DateTimeFormat().resolvedOptions().timeZone;
  const results: MakeblastdbResult[] = [];
  for (const [i, run] of list.entries()) {
    try {
      const picked = run.picked === undefined ? [] : [...(document.querySelector<HTMLInputElement>(run.picked)?.files ?? [])];
      const directory = await Promise.all(
        run.files.map(async ([name, path]) => ({
          name,
          file: picked.find((file) => file.name === name.slice(name.lastIndexOf('/') + 1)) ?? (await fetchFile({ url: `/__files/LOSAT/${path}`, name })),
        })),
      );
      const started = performance.now();
      const done = await engine.runTool(run.argv, { directory });
      const toolMs = performance.now() - started;
      const files: MakeblastdbFile[] = [];
      for (const { name, file } of done.files) {
        const bytes = new Uint8Array(await file.arrayBuffer());
        const mib: string[] = [];
        if (run.digestsOnly === true) for (let at = 0; at < bytes.length; at += 1 << 20) mib.push(await sha256Hex(bytes.subarray(at, at + (1 << 20))));
        files.push({ name, size: bytes.length, sha256: await sha256Hex(bytes), ...(run.digestsOnly === true ? { mibSha256: mib } : { base64: base64Of(bytes) }) });
      }
      let search: MakeblastdbResult['search'];
      if (run.search !== undefined) {
        const runId = `makeblastdb-${i}`;
        try {
          const query = await fetchFile({ url: `/__files/LOSAT/${run.search.query}`, name: run.search.query });
          const source = await data.addSource(query);
          const revision = await data.indexSource(source.sourceId, { program: run.search.program, role: 'query', dataLoaders: true, parseDeflines: false });
          const input = await data.buildRunInput([revision.revisionId]);
          const engineInput: EngineInput = { bytes: input.bytes, sha256: input.sha256, revisionIds: [revision.revisionId], records: input.records };
          const output = await data.openRun(runId);
          const runtime = await engine.run({ runId, argv: run.search.argv, query: engineInput, files: done.files, requestedThreads: 1 }, output, () => undefined);
          await data.commitRun(runId);
          search = { out0: base64Of(await data.readOutput(runId, 0)), out6: base64Of(await data.readOutput(runId, 6)), runtime };
          await data.deleteRun(runId);
        } catch (error) {
          await data.discardRun(runId).catch(() => undefined);
          search = { error: String(error) };
        }
      }
      results.push({
        id: run.id,
        zone,
        status: done.status,
        stdout: base64Of(new Uint8Array(await done.stdout.arrayBuffer())),
        stderr: base64Of(new Uint8Array(await done.stderr.arrayBuffer())),
        files,
        toolMs,
        ...(search === undefined ? {} : { search }),
      });
    } catch (error) {
      results.push({ id: run.id, zone, error: String(error) });
    }
    const last = results[results.length - 1]!;
    console.log(`${last.error === undefined ? 'done' : `failed (${last.error})`} makeblastdb ${run.id}: ${Math.round(last.toolMs ?? 0)} ms, ${last.files?.length ?? 0} files`);
  }
  return results;
}

/** The engine-input contract against the real EngineGateway and Engine worker. */
export async function engineInput(env: {
  readonly argv: readonly string[];
  readonly query: string;
  readonly subject: string;
  readonly queryRecords: ReadonlyArray<{ readonly id: string; readonly length: number }>;
  readonly subjectRecords: ReadonlyArray<{ readonly id: string; readonly length: number }>;
  readonly threads: number;
}): Promise<CaseResult[]> {
  if (ENGINE_ASSETS === null) throw new Error('the harness was built without the engine (LOSAT_WEB_REACTORS)');
  const engine = new WasmEngine({ assets: ENGINE_ASSETS, control: startDataWorker() });
  return runCases(
    ENGINE_INPUT_CASES,
    () => ({
      engine,
      argv: env.argv,
      query: encoder.encode(env.query),
      subject: encoder.encode(env.subject),
      queryRecords: env.queryRecords,
      subjectRecords: env.subjectRecords,
      threads: env.threads,
    }),
    { timeoutMs: 120_000, onResult: (result) => console.log(`${result.ok ? 'pass' : 'FAIL'} [engine input] ${result.name}${result.error ? `: ${result.error}` : ''}`) },
  );
}

/** The run output contract with the writer in the real Engine worker (test hooks). */
export async function runOutputEngine(): Promise<{ backend: string; results: CaseResult[] }> {
  const data = startDataWorker();
  const worker = new Worker(new URL('../../../../packages/losat/src/infra/engine-worker/engine-worker.ts', import.meta.url), {
    type: 'module',
    name: 'losat-engine',
  });
  let nextId = 0;
  const pending = new Map<number, { resolve(value: number | undefined): void; reject(error: Error): void }>();
  worker.onmessage = (event: MessageEvent<EngineEvent>) => {
    const reply = event.data;
    if (reply.type !== 'test-reply') return;
    const call = pending.get(reply.id);
    pending.delete(reply.id);
    if (reply.ok) {
      call?.resolve(reply.value);
    } else {
      const error = new Error(reply.error?.message);
      error.name = reply.error?.name ?? 'Error';
      call?.reject(error);
    }
  };
  type Command = WorkerTestCommand extends infer T ? (T extends unknown ? Omit<T, 'id'> : never) : never;
  const call = (command: Command, transfer: Transferable[] = []) =>
    new Promise<number | undefined>((resolve, reject) => {
      const id = ++nextId;
      pending.set(id, { resolve, reject });
      worker.postMessage({ ...command, id }, transfer);
    });
  const writer = async (port: MessagePort): Promise<RemoteWriter> => {
    const handle = (await call({ type: 'test-open', port }, [port]))!;
    return {
      write: async (stream: OutputStream, bytes: Uint8Array) => void (await call({ type: 'test-write', writer: handle, stream, bytes })),
      end: async () => void (await call({ type: 'test-end', writer: handle })),
      post: async (message: unknown) => void (await call({ type: 'test-post', writer: handle, message })),
    };
  };
  const quota = (bytes: number | null) => window.setStorageQuota!(bytes);
  try {
    const backend = (await data.storageInfo()).backend;
    const results = await runCases(
      RUN_OUTPUT_CASES,
      () => ({
        data,
        writer,
        usage: async () => (await data.storageInfo()).sessionBytes,
        exhaust: () => quota(0),
        restore: () => quota(null),
      }),
      { onResult: (result) => console.log(`${result.ok ? 'pass' : 'FAIL'} [run output, Engine worker] ${result.name}${result.error ? `: ${result.error}` : ''}`) },
    );
    return { backend, results };
  } finally {
    worker.terminate();
  }
}

/** The record scanner contract against the serial reactor, in a dedicated worker. */
export function recordScanner(): Promise<CaseResult[]> {
  const worker = new Worker(new URL('./scanner-worker.ts', import.meta.url), { type: 'module' });
  return new Promise((resolve, reject) => {
    worker.onerror = (event) => reject(new Error(`the scanner worker failed: ${event.message}`));
    worker.onmessage = (event: MessageEvent<{ type: string; result?: CaseResult; results?: CaseResult[] }>) => {
      if (event.data.type === 'progress') {
        const result = event.data.result!;
        console.log(`${result.ok ? 'pass' : 'FAIL'} [record scanner] ${result.name}${result.error ? `: ${result.error}` : ''}`);
        return;
      }
      worker.terminate();
      resolve(event.data.results!);
    };
    worker.postMessage('start');
  });
}

/** A search strategy file (kind 3) run by the serial reactor in a worker of its own (strategy-worker.ts). */
export function strategySearch(search: StrategySearch): Promise<StrategySearchResult> {
  const worker = new Worker(new URL('./strategy-worker.ts', import.meta.url), { type: 'module' });
  return new Promise((resolve, reject) => {
    worker.onerror = (event) => reject(new Error(`the strategy worker failed: ${event.message}`));
    worker.onmessage = (event: MessageEvent<StrategySearchEvent>) => {
      worker.terminate();
      if (event.data.type === 'result') resolve(event.data.result);
      else reject(new Error(event.data.message));
    };
    worker.postMessage(search);
  });
}

/**
 * The threaded reactor on the shared memory as the Engine worker creates it and on one
 * that starts above 2 GiB (high-memory-worker.ts): the test compares the two.
 */
export async function highMemory(
  cases: ReadonlyArray<{ readonly program: string; readonly argv: readonly string[]; readonly query: SearchInput; readonly subject: SearchInput }>,
  threads: number,
): Promise<HighMemoryResult> {
  const bytesOf = async (input: SearchInput) => new Uint8Array(await (await fetchFile(input)).arrayBuffer());
  const searches: HighMemorySearch[] = [];
  for (const c of cases) searches.push({ program: c.program, argv: c.argv, query: await bytesOf(c.query), subject: await bytesOf(c.subject) });
  const request: HighMemoryRequest = { threads, cases: searches };
  const worker = new Worker(new URL('./high-memory-worker.ts', import.meta.url), { type: 'module' });
  // A thread that stops leaves the worker inside the engine: the page hears of it on the thread worker's link.
  const links: MessagePort[] = [];
  try {
    return await new Promise<HighMemoryResult>((resolve, reject) => {
      worker.onerror = (event) => reject(new Error(`the high-memory worker failed: ${event.message}`));
      worker.onmessage = (event: MessageEvent<HighMemoryEvent>) => {
        const message = event.data;
        if (message.type === 'link') {
          links.push(message.port);
          answerLink(message.port, (linked) => {
            if (linked?.type === 'fault') reject(new Error(linked.message));
          });
        } else if (message.type === 'result') resolve(message.result);
        else reject(new Error(message.message));
      };
      worker.postMessage(request);
    });
  } finally {
    for (const port of links) port.close();
    worker.terminate();
  }
}

/**
 * Starts `rounds` workers one after another (wait-worker.ts), each with a shared memory of
 * `maximumPages` of its own, the application's keeper of it, and an instance of the module at
 * `url`, whose export `park` waits on that memory without a timeout. Once a worker waits, it is
 * ended as the Gateway ends a runtime whose threaded instance is in use (gateway.ts, retire):
 * the keeper is asked to grow the memory, and the worker ends on its answer. Returns what each
 * worker said: `waiting`, or that it could not have its memory (and the rounds stop there).
 */
export async function endWaitingWorkers(url: string, rounds: number, maximumPages: number): Promise<string[]> {
  const module = await WebAssembly.compile(await (await fetch(url)).arrayBuffer());
  const answers: string[] = [];
  for (let round = 0; round < rounds; round++) {
    const worker = new Worker(new URL('./wait-worker.ts', import.meta.url), { type: 'module' });
    // The keeper's link (link.ts), which the worker posts before it gives the keeper the other end.
    let keeper: MessagePort | undefined;
    let grown: () => void = () => undefined;
    try {
      const answer = await new Promise<string>((resolve) => {
        worker.onmessage = (event: MessageEvent<string | { readonly type: 'link'; readonly port: MessagePort }>) => {
          if (typeof event.data === 'string') {
            resolve(event.data);
            return;
          }
          keeper = event.data.port;
          answerLink(keeper, (message) => {
            if (message?.type === 'grown') grown();
          });
        };
        worker.onerror = (event) => resolve(`the worker failed: ${event.message}`);
        worker.postMessage({ module, maximumPages });
      });
      answers.push(answer);
      if (answer !== 'waiting') break;
      // The thread is in its wait a moment after it said so.
      await new Promise((resolve) => setTimeout(resolve, 50));
      await new Promise<void>((resolve) => {
        grown = resolve;
        keeper!.postMessage({ type: 'grow' });
      });
    } finally {
      keeper?.close();
      worker.terminate();
    }
  }
  return answers;
}

/** What the browser offers for the threaded module. */
export function capabilities(): Record<string, unknown> {
  return {
    crossOriginIsolated: globalThis.crossOriginIsolated,
    sharedArrayBuffer: typeof SharedArrayBuffer,
    hardwareConcurrency: navigator.hardwareConcurrency,
    userAgent: navigator.userAgent,
    engine: ENGINE_ASSETS,
  };
}
