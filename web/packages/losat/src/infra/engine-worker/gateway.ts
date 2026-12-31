// The Wasm EngineGateway (plan §3.1, §4.6, §4.7, §5.5): the main-thread side of the Engine
// worker. It chooses the threads of a search, starts an Engine worker (a runtime
// generation) when there is none, posts the search, gives the messages of its output to the
// run's sink (the Data worker's, ports/run-output.ts) and relays the phases. A cancel ends the Engine worker with its thread workers; the next
// search starts a new generation, whose instance registers the subject again from the run
// snapshot's bytes (R1). Messages of an older generation are dropped. A worker that ends by
// itself fails its search: with an error event, or by the release of the Web Lock that it holds
// for as long as it lives, when it ends without one (worker-life.ts; line WQA's sweep, D2; where the browser refuses
// that lock, nothing tells it). A runtime is also
// renewed before a search when its instance ran too many searches or its memory grew too
// much (policy.ts). A preparation hint (prepare) starts the generation, its instance and its
// thread workers, or that renewal, before the search that would start them. `describe`, `start`
// and `validate` go to the Data worker's serial reactor, which can answer while a search runs
// (src/infra/reactor/control.ts). A tool run (`runTool`, ABI v2 version 13) is posted to the same worker, and the chunks and file
// frames that the worker posts as the tool writes them go to a ToolOutputRouter (tool-output.ts), which gives them to the
// caller's sinks or collects them as Blobs: the Gateway holds no output whole (D-WW3-6), and where the page can share memory
// with the worker the worker waits while the sinks are behind (tool-credit.ts, D-WW3-11). `validateTool` runs on the Engine
// worker too, with the run's directory (D-WW3-10): the Gateway keeps the checks that are pending and posts them again to
// the next worker when the one they went to ends; a check that its caller ends and that is not answered then ends its worker,
// and a run behind it goes to the next one too (leaveCheck). A generation starts on the serial module alone, which is all that a check,
// a tool run and a search of one thread need; where the page can share memory with its workers, the threaded module is
// loaded in the background once the first worker has started (or for the first search or preparation of more than one
// thread, if that comes first), and given to a generation before its first such command (modulesFor, loadAhead,
// giveThreads; line NP WW4k).
import type { CountsFile } from '../../domain/counts.js';
import { toError } from '../../domain/failure.js';
import { isUnread } from '../../domain/unread.js';
import type { DirectoryFile, RegistryFile, StrategyFile } from '../../domain/run-files.js';
import { parseToolDescription, type ToolDescription } from '../../domain/tool-description.js';
import {
  InputMismatchError,
  RunCancelledError,
  UnavailableError,
  withRunFiles,
  withRunOutputFailed,
  type EngineGateway,
  type EngineInput,
  type EnginePhase,
  type EngineDownloadProgress,
  type EnginePrepareHint,
  type EngineRunRequest,
  type ProgramDescription,
  type RuntimeInfo,
  type StartResult,
  type StrategyInputsResult,
  type ToolEngine,
  type ToolInputShare,
  type ToolRunOptions,
  type ToolRunResult,
  type ToolValidateOptions,
  type ToolValidation,
  type ValidationResult,
} from '../../ports/engine.js';
import type { RunOutputSink } from '../../ports/run-output.js';
import { engineBuildName, type EngineAssets } from '../reactor/assets.js';
import type { EngineControl, ToolControl } from '../reactor/control.js';
import { watchLife, webLocks, type LifeLocks } from '../worker-life.js';
import { limitStart } from '../worker-start.js';
import { inputPieces } from './input-pieces.js';
import { InstanceUse } from './instance-use.js';
import { loadInWorker } from './module-loader.js';
import { chooseThreads, DEFAULT_RENEWAL, limitsHolding, renewalReason, type RenewalLimits } from './policy.js';
import type {
  EngineCommand,
  EngineEvent,
  EngineInit,
  ModuleSource,
  WorkerError,
  WorkerCounts,
  WorkerInput,
  WorkerRun,
  WorkerTool,
  WorkerThreads,
  WorkerToolValidate,
} from './protocol.js';
import { EngineSignals } from './signals.js';
import { createToolCredit, ToolCreditPage } from './tool-credit.js';
import { ToolOutputRouter } from './tool-output.js';

/**
 * How a runtime ended (retire): at once (its threaded instance was not in use, or its worker had
 * ended), or once the keeper grew the shared memory.
 */
export type RuntimeEnd = 'at-once' | 'grown';

/** An engine module: the serial reactor or the threaded one (`WasmEngineOptions.loadModule`). */
export type EngineModule = 'serial' | 'threads';

export interface WasmEngineOptions {
  readonly assets: EngineAssets;
  /** describe/start/validate/strategyInputs (and optional describeTool): the Data worker's serial reactor (`reactorControl`). `validateTool` is not here: it runs on the Engine worker. */
  readonly control: EngineControl & Partial<ToolControl>;
  readonly hardwareConcurrency?: number;
  readonly renewal?: Partial<RenewalLimits>;
  /** Starts an Engine worker (tests may start a test build). */
  readonly createWorker?: () => Worker;
  /**
   * Loads one module; by default it is fetched, checked and compiled in a worker of its own (module-loader.ts; tests replace
   * it). Each is loaded once: the serial module for the first command, the threaded one ahead once the first worker has
   * started (loadAhead) or for the first command that needs it (modulesFor).
   */
  readonly loadModule?: (module: EngineModule, onProgress: (progress: EngineDownloadProgress) => void) => Promise<ModuleSource>;
  /**
   * Told how much came of `module` while it downloads, whatever waits for it, and `undefined` once it is loaded or could not
   * be; nothing of a file that the browser holds. A run is told of what it waits for itself (`onDownload` of `run`).
   */
  readonly onDownload?: (module: EngineModule, progress: EngineDownloadProgress | undefined) => void;
  /** Told how each runtime ended (tests record it). */
  readonly onRuntimeEnd?: (end: RuntimeEnd) => void;
  /** The Web Locks with which the Gateway learns that a worker ended (worker-life.ts); the browser's by default (tests replace them). */
  readonly locks?: LifeLocks;
}

/** Why a search fails whose Engine worker could not start: its script or its first message (line WQA's sweep, D1). */
export const ENGINE_NOT_STARTED = 'LOSAT could not start the part that runs searches';
/**
 * Why a search fails whose Engine worker ended without an error event (line WQA's sweep, D2). The next search starts
 * another worker, which the sentence says: it said only what stopped (the second review of D1 and D2, L2, 2026-11-19).
 */
export const ENGINE_ENDED = 'The part of LOSAT that runs searches stopped. Run the search again.';

interface Generation {
  readonly id: number;
  readonly worker: Worker;
  /** Set after a search whose instance must be renewed before the next one. */
  renew: string | undefined;
  /** The threads and argv of the last preparation posted since the last search (prepare). */
  prepared: string | undefined;
  /**
   * The words on `use`'s buffer on which the thread workers tell of a thread that stopped, and the Gateway asks the keeper
   * of the threaded instance's shared memory to grow it (signals.ts); undefined with `use`. The main thread holds no shared
   * memory: a reference here would keep the memory until this thread collects it (memory-keeper.ts).
   */
  readonly signals: EngineSignals | undefined;
  /**
   * Whether the threaded instance is in use, read and marked synchronously (instance-use.ts,
   * retire). Undefined where the page cannot share memory: no threaded instance starts then.
   */
  readonly use: InstanceUse | undefined;
  /**
   * Whether the worker has the threaded module (giveThreads): `init` gives it the serial module only, and the first search or
   * preparation of more than one thread gives it the threaded one.
   */
  threads: boolean;
  /** The Web Lock that the worker holds for as long as it lives (EngineInit.lifeLock). */
  readonly lifeLock: string;
  /** Ends the wait for that lock when the Gateway ends the worker itself (end). */
  readonly life: AbortController;
  /** Whether the generation has ended (end): its worker, its thread workers and the keeper are gone. */
  ended: boolean;
  /**
   * Whether the worker said that it started (`started`, the answer to `init`): an error before it is a worker that could
   * not start, and one after it a worker that stopped, also during its first search, whose error read as "could not
   * start" while the worker said so only once it held its lock (line WQA's sweep, D2; its review, M1, 2026-11-19).
   */
  started: boolean;
  /** Ends the limit of the worker's start (limitStart): called when the worker started or the generation ends. */
  readonly inTime: () => void;
  /** The check that the worker is at (`tool-validating`), until it answers: what was posted after it has not begun. */
  checking: string | undefined;
}

interface ActiveRun {
  readonly runId: string;
  readonly onPhase: (phase: EnginePhase) => void;
  /** Told of the download that the run waits for (`runModules`). */
  readonly onDownload?: ((progress: EngineDownloadProgress | undefined) => void) | undefined;
  /** Takes the run's `RuntimeInfo`, or a tool run's `ToolRunResult` (`tool` is set). */
  readonly resolve: (value: RuntimeInfo | ToolRunResult) => void;
  readonly reject: (error: Error) => void;
  /** Posts the run to the worker, started if there is none; again to the next one when it had not begun (`leaveCheck`). */
  readonly launch: () => Promise<void>;
  /** A search: where the messages of its output go (Engine.run's `output`). */
  readonly output?: RunOutputSink;
  /** A tool run: where the worker's chunks and frames go. */
  readonly tool?: ToolOutputRouter;
  /** A tool run where the page can share memory with the worker: the counter of the bytes that the page has not taken. */
  readonly credit?: { readonly page: ToolCreditPage; readonly buffer: SharedArrayBuffer };
  /** A tool run whose input's share is asked: the files, and who is told (`ToolRunOptions.input`). */
  readonly input?: ToolInputShare;
  generation: Generation | undefined;
  settled: boolean;
  /** A tool run whose status arrived: it waits for its sinks only, and the end of its worker no longer takes its result. */
  finishing?: boolean;
}

/** A check of a tool's words that waits for its answer (`WasmEngine.validateTool`). */
interface PendingValidation {
  readonly id: string;
  readonly argv: readonly string[];
  readonly files: readonly DirectoryFile[] | undefined;
  readonly resolve: (verdict: ToolValidation) => void;
  readonly reject: (error: Error) => void;
  /** The generation that it was posted to; undefined before the post, and after that generation ended (it is posted again). */
  generation: number | undefined;
  /**
   * How many workers that held it ended through no run's doing (a stop of the instance, a crash with no run on the worker):
   * cancels, renewals and the ends that a run caused are not counted.
   */
  ends: number;
}

/** How many such ends a check survives: a worker that ends each time it is asked would otherwise be started again for good. */
const VALIDATION_ENDS = 3;

/**
 * How long a check that nobody waits for any more (`ToolValidateOptions.signal`) may keep its worker, in milliseconds. One whose
 * files answer takes a few, and its worker keeps the subject, the counts file and the threads; the read of a file on a disk
 * that does not answer ends only with the worker.
 */
export const ENDED_CHECK_MS = 1000;

/**
 * Whether the page can share memory with its workers: one that cannot has no SharedArrayBuffer, or cannot post one (not
 * cross-origin isolated). Its Engine worker gets no InstanceUse and runs every search on the serial module (runtime.ts).
 */
function pageSharesMemory(): boolean {
  // The thread workers and the keeper of a threaded instance signal the page on shared memory, on which it waits without
  // blocking (signals.ts): Atomics.waitAsync, in Chromium, Firefox and WebKit of 2026.
  return typeof SharedArrayBuffer === 'function' && globalThis.crossOriginIsolated !== false && typeof Atomics.waitAsync === 'function';
}

export class WasmEngine implements EngineGateway, ToolEngine {
  private current: Generation | undefined;
  private active: ActiveRun | undefined;
  private generations = 0;
  private readonly loads = new Map<EngineModule, Promise<ModuleSource>>();
  /** How much came of each module whose download took long enough to tell (`loaded`), also once it is loaded. */
  private readonly downloads = new Map<EngineModule, EngineDownloadProgress>();
  /** The modules that are being loaded. */
  private readonly loading = new Set<EngineModule>();
  /** Tells the active run that more of a module came, while it waits for modules (`runModules`). */
  private tellDownload: ((module: EngineModule) => void) | undefined;
  /** Counts the preparations and searches asked for: a preparation that waited for its modules is posted only if it is still the last (prepare). */
  private asks = 0;
  /** Whether the threaded module was loaded ahead (loadAhead): once for the page; after a failure, the commands that need it load it again. */
  private aheadAsked = false;
  private readonly renewal: RenewalLimits;
  private readonly locks: LifeLocks | undefined;
  private readonly validations = new Map<string, PendingValidation>();

  constructor(private readonly options: WasmEngineOptions) {
    this.renewal = { ...DEFAULT_RENEWAL, ...options.renewal };
    this.locks = options.locks ?? webLocks();
  }

  describe(program: ProgramDescription['program']): Promise<ProgramDescription> {
    return this.options.control.describe(program);
  }

  async describeTool(tool: string): Promise<ToolDescription> {
    if (this.options.control.describeTool !== undefined) return this.options.control.describeTool(tool);
    const { status, stdout, stderr } = await this.runTool([tool, '-xmlhelp']);
    if (status !== 0) throw new Error((await stderr.text()).trim() || `${tool} -xmlhelp exited with status ${status}`);
    return parseToolDescription(await stdout.text());
  }

  start(argv: readonly string[]): Promise<StartResult> {
    return this.options.control.start(argv);
  }

  validate(argv: readonly string[], registry?: RegistryFile, strategy?: StrategyFile): Promise<ValidationResult> {
    return this.options.control.validate(argv, registry, strategy);
  }

  strategyInputs(argv: readonly string[], strategy: StrategyFile): Promise<StrategyInputsResult> {
    return this.options.control.strategyInputs(argv, strategy);
  }

  run(
    request: EngineRunRequest,
    output: RunOutputSink,
    onPhase: (phase: EnginePhase) => void,
    onDownload?: (progress: EngineDownloadProgress | undefined) => void,
  ): Promise<RuntimeInfo> {
    if (this.active !== undefined) return Promise.reject(new Error('the engine runs one search at a time'));
    // A preparation that still waits for its modules is older than this search (prepare).
    this.asks += 1;
    return new Promise<RuntimeInfo>((resolve, reject) => {
      const active: ActiveRun = {
        runId: request.runId,
        onPhase,
        onDownload,
        output,
        resolve: (info) => resolve(info as RuntimeInfo),
        reject,
        launch: () => this.launch(active, request),
        generation: undefined,
        settled: false,
      };
      this.active = active;
      void this.begin(active);
    });
  }

  /**
   * Checks the words of a tool (`windowmasker`) as the command line does, up to where the tool reads an input past its start (`ToolEngine.validateTool`),
   * on the Engine worker's loaded instance (the serial one when none is: it disturbs no runtime that the searches use), with
   * `options.directory` opened there as for `runTool` (the check reads the run's registry files). It takes its turn in the
   * worker like a run: behind the run in progress, if there is one. It makes the engine no busier: a run may start while it is
   * pending, and it may be asked during a run. When the worker that it went to ends (a cancel, a renewal, a stop), it is posted
   * again to the next one; a stop of its own instance ends the worker as a run's does (`validated`). `options.signal` ends the
   * check, and with it a worker that does not come to answer it (`leaveCheck`).
   */
  validateTool(argv: readonly string[], options: ToolValidateOptions = {}): Promise<ToolValidation> {
    const { signal } = options;
    if (signal?.aborted === true) return Promise.reject(signal.reason as Error);
    const id = `validate:${crypto.randomUUID()}`;
    const stop = () => this.endValidation(id, signal!.reason as Error);
    return new Promise<ToolValidation>((resolve, reject) => {
      this.validations.set(id, { id, argv, files: options.directory, resolve, reject, generation: undefined, ends: 0 });
      signal?.addEventListener('abort', stop, { once: true });
      this.postValidations();
    }).finally(() => signal?.removeEventListener('abort', stop));
  }

  /**
   * Runs a tool (`windowmasker`) on the Engine worker's serial module, in the run's working directory that
   * `options.directory` makes (`ToolEngine.runTool`). The worker posts the tool's standard output, standard error and files
   * as it writes them; each goes to `options.sinks` or is collected as a Blob (tool-output.ts). A search and a tool run take
   * turns: one at a time. `options.signal` cancels the run as `cancel` does a search.
   */
  runTool(argv: readonly string[], options: ToolRunOptions = {}): Promise<ToolRunResult> {
    if (this.active !== undefined) return Promise.reject(new Error('the engine runs one search at a time'));
    const runId = `tool:${crypto.randomUUID()}`;
    const { signal } = options;
    if (signal?.aborted === true) return Promise.reject(new RunCancelledError(runId));
    return new Promise<ToolRunResult>((resolve, reject) => {
      const stop = () => this.cancel(runId);
      const finish = () => signal?.removeEventListener('abort', stop);
      // Where the page can share memory with the worker, the worker waits while the sinks are behind (tool-credit.ts).
      const buffer = createToolCredit();
      const page = buffer === undefined ? undefined : new ToolCreditPage(buffer);
      // A sink or the frames that fail end the run with their error, as a cancel ends a search.
      const router: ToolOutputRouter = new ToolOutputRouter(options.sinks, (error) => this.stopTool(active, error), page);
      const active: ActiveRun = {
        runId,
        onPhase: (phase) => {
          if (phase === 'running') options.onStart?.();
        },
        onDownload: options.onDownload,
        resolve: (result) => {
          finish();
          resolve(result as ToolRunResult);
        },
        reject: (error) => {
          finish();
          reject(error);
        },
        launch: () => this.launchTool(active, argv, options.directory, options.blastdb),
        generation: undefined,
        settled: false,
        tool: router,
        ...(buffer === undefined || page === undefined ? {} : { credit: { page, buffer } }),
        ...(options.input === undefined ? {} : { input: options.input }),
      };
      this.active = active;
      signal?.addEventListener('abort', stop, { once: true });
      void this.begin(active);
    });
  }

  /**
   * Starts the runtime of a search like `hint` before it comes (EngineGateway.prepare): the
   * modules that it needs (modulesFor), the Engine worker, the instance and the thread workers that the search would
   * start, a renewal that the next search would make, and with the hint's argv the warm-up
   * of that search (warm-up.ts). Nothing happens while a search runs. The hints are taken in the order asked: a preparation
   * that waited for its modules (the threaded one) is dropped when a later preparation or a search was asked meanwhile, so a
   * newer hint of one thread is not followed by the older one of more.
   */
  prepare(hint: EnginePrepareHint): void {
    if (this.active !== undefined) return;
    const threads = chooseThreads(
      hint.requestedThreads,
      hint.inputBytes,
      this.options.hardwareConcurrency ?? navigator.hardwareConcurrency,
    );
    const asked = ++this.asks;
    this.modulesFor(threads)
      .then((modules) => {
        // A later hint, or a search asked meanwhile (which prepares for itself), replaces this one.
        if (asked !== this.asks || this.active !== undefined) return;
        if (this.current?.renew !== undefined) this.retire();
        const generation = this.current ?? this.startGeneration(modules.serial);
        const prepared = [threads, ...(hint.argv ?? [])].join('\0');
        if (generation.prepared === prepared) return;
        generation.prepared = prepared;
        if (modules.threads !== undefined) this.giveThreads(generation, modules.threads);
        this.post(generation.worker, {
          type: 'prepare',
          generation: generation.id,
          threads,
          ...(hint.argv === undefined ? {} : { argv: hint.argv }),
        });
      })
      // The next search loads the module (or starts the worker) again and reports the failure.
      .catch(() => undefined);
  }

  cancel(runId: string): void {
    const active = this.active;
    if (active === undefined || active.runId !== runId || active.settled) return;
    // Ending the worker ends its thread workers too; nothing of this generation is used again.
    if (active.generation !== undefined && active.generation === this.current) this.retire();
    this.settle(active, new RunCancelledError(runId));
  }

  /** Posts the run to the worker (`ActiveRun.launch`), or fails it with what kept it from there. */
  private begin(active: ActiveRun): Promise<void> {
    return active.launch().catch((error: unknown) => this.settle(active, toError(error)));
  }

  private async launchTool(active: ActiveRun, argv: readonly string[], files: ToolRunOptions['directory'], blastdb: ToolRunOptions['blastdb']): Promise<void> {
    const { serial } = await this.runModules(active, 1);
    if (active.settled) return;
    if (this.current?.renew !== undefined) this.retire();
    const generation = this.current ?? this.startGeneration(serial);
    active.generation = generation;
    generation.prepared = undefined;
    const command: WorkerTool = {
      type: 'tool',
      generation: generation.id,
      runId: active.runId,
      argv,
      ...(files === undefined ? {} : { files }),
      ...(blastdb === undefined ? {} : { blastdb }),
      ...(active.credit === undefined ? {} : { credit: active.credit.buffer }),
      ...(active.input === undefined ? {} : { input: active.input.names }),
    };
    this.post(generation.worker, command);
  }

  /** Posts the checks that wait for a worker (`validateTool`; those whose worker ended) to the current generation, starting one if needed. */
  private postValidations(): void {
    this.modulesFor(1).then(
      ({ serial }) => {
        const waiting = [...this.validations.values()].filter((validation) => validation.generation === undefined);
        if (waiting.length === 0) return;
        let generation: Generation;
        try {
          generation = this.current ?? this.startGeneration(serial);
        } catch (error) {
          // A worker that cannot be started (a refused `new Worker`, a throwing `createWorker`): every check that waits for one
          // fails with the reason, as a run does (`launchTool`); a later call asks again.
          for (const validation of waiting) this.dropValidation(validation, toError(error));
          return;
        }
        for (const validation of waiting) {
          validation.generation = generation.id;
          const command: WorkerToolValidate = {
            type: 'tool-validate',
            generation: generation.id,
            id: validation.id,
            argv: validation.argv,
            ...(validation.files === undefined ? {} : { files: validation.files }),
          };
          try {
            this.post(generation.worker, command);
          } catch (error) {
            this.dropValidation(validation, toError(error));
          }
        }
      },
      (error: unknown) => {
        // The serial module did not load: the checks that wait fail with the reason (a later call loads it again).
        for (const validation of [...this.validations.values()].filter((entry) => entry.generation === undefined)) {
          this.dropValidation(validation, toError(error));
        }
      },
    );
  }

  private dropValidation(validation: PendingValidation, error: Error): void {
    this.validations.delete(validation.id);
    validation.reject(error);
  }

  /** A check whose caller waits no more (`ToolValidateOptions.signal`). */
  private endValidation(id: string, reason: Error): void {
    const validation = this.validations.get(id);
    if (validation === undefined) return;
    this.dropValidation(validation, reason);
    if (this.current?.checking === id) this.leaveCheck(this.current, id);
  }

  /**
   * Ends the worker unless it answers within ENDED_CHECK_MS the check that it is at and that nobody waits for: it may be reading
   * a file on a disk that does not answer, for good, with every other check and run behind it. Called once both hold, so that a
   * check behind a run or another check has its time when its turn comes. The run that waits behind the check has not begun: it
   * goes to the next worker, before the checks, so that none of them keeps it waiting again.
   */
  private leaveCheck(generation: Generation, id: string): void {
    setTimeout(() => {
      if (generation !== this.current || generation.checking !== id) return;
      const { active } = this;
      this.retire(false, active?.generation === generation && active.finishing !== true ? active : undefined);
    }, ENDED_CHECK_MS);
  }

  /**
   * The answer of the worker to a check: its verdict, or its error. A stopped instance ends the worker as it does after a run
   * (`done` with `stopped`, `fail`): the instance of a threaded runtime keeps its thread workers and keeper until the Gateway
   * ends the worker (retire), so a check and a run are handled alike. The run that waits behind the check on that worker
   * fails with ENGINE_ENDED (it never ran), and the other checks go to the next worker.
   */
  private validated(generation: Generation, event: Extract<EngineEvent, { type: 'tool-validated' | 'tool-validate-failed' }>): void {
    generation.checking = undefined;
    // None when its caller waits no more.
    const validation = this.validations.get(event.id);
    this.validations.delete(event.id);
    if (event.type === 'tool-validated') {
      validation?.resolve(event.verdict);
      return;
    }
    if (event.error.stopped === true) this.fail(generation, new Error(ENGINE_ENDED), true);
    validation?.reject(errorOfWorker(event.error));
  }

  /** A tool run whose sink failed: its worker ends (the tool may still be running), and the run rejects with the sink's error. */
  private stopTool(active: ActiveRun, error: unknown): void {
    if (active.settled) return;
    if (active.generation !== undefined && active.generation === this.current) this.retire();
    this.settle(active, toError(error));
  }

  private async launch(active: ActiveRun, request: EngineRunRequest): Promise<void> {
    // A run searches its subject and the files of its directory (the database of -db, the repeat database of
    // BLASTN's -filtering_db), by their size.
    const searched = (request.subject?.bytes.length ?? 0) + (request.files ?? []).reduce((total, { file }) => total + file.size, 0);
    const threads = chooseThreads(
      request.requestedThreads,
      (request.query?.bytes.length ?? 0) + searched,
      this.options.hardwareConcurrency ?? navigator.hardwareConcurrency,
    );
    const modules = await this.runModules(active, threads);
    if (active.settled) return;
    if (this.current?.renew !== undefined) this.retire();
    const generation = this.current ?? this.startGeneration(modules.serial);
    active.generation = generation;
    generation.prepared = undefined;
    if (modules.threads !== undefined) this.giveThreads(generation, modules.threads);
    const program = request.argv[0] ?? '';
    const command: WorkerRun = {
      type: 'run',
      generation: generation.id,
      runId: request.runId,
      program,
      argv: request.argv,
      threads,
      ...(request.query === undefined ? {} : { query: workerInput(program, request.query) }),
      ...(request.subject === undefined ? {} : { subject: workerInput(program, request.subject) }),
      ...(request.files === undefined ? {} : { files: request.files }),
      ...(request.blastdb === undefined ? {} : { blastdb: request.blastdb }),
      ...(request.windowMasker === undefined ? {} : { windowMasker: workerCounts(request.windowMasker) }),
      ...(request.conffile === undefined ? {} : { conffile: request.conffile }),
      ...(request.strategy === undefined ? {} : { strategy: request.strategy }),
    };
    const moved = [command.query, command.subject].flatMap((input) => (input?.pieces ?? []).map((piece) => piece.buffer as ArrayBuffer));
    generation.worker.postMessage(command, moved);
  }

  /**
   * What a command of `threads` threads needs before it is posted: the serial module, on which every generation starts and
   * which is all that a check, a tool run and a search of one thread need, and for more than one thread also the threaded
   * module, which the worker then starts (runtime.ts, `load`). A page that cannot share memory with its workers
   * (pageSharesMemory) needs the serial module alone: its worker runs such a search on the serial module, with the reason
   * (runtime.ts, `threadedSupport`). Each is fetched, checked and compiled once, off the page's main thread
   * (module-loader.ts): the serial module for the first command, the threaded one once the first worker has started
   * (loadAhead) or for the first command that needs it, whichever comes first; a failed load is tried again by the next one
   * (`loaded`). Loaded alone, the serial module is ready about twice as soon as beside the threaded one (line
   * NP WW4j, 2026-11-29: 0.09 s against 0.18 s in Chromium, 0.72 s against 1.61 s in WebKit), so the threaded load waits
   * for the worker's start. A command that needs both before either has loaded loads them together, which made both ready
   * no later than one after the other.
   */
  private async modulesFor(threads: number): Promise<{ readonly serial: ModuleSource; readonly threads?: ModuleSource }> {
    if (threads <= 1 || !pageSharesMemory()) return { serial: await this.loaded('serial') };
    const [serial, threaded] = await Promise.all([this.loaded('serial'), this.loaded('threads')]);
    return { serial, threads: threaded };
  }

  /**
   * `modulesFor` a run, which is told meanwhile how much came of the files that it needs (`ActiveRun.onDownload`): of both
   * together for a run on more than one thread, also of a download that began before the run (loadAhead, prepare). Their
   * total is told only once that of each file which still loads is known, so that no number goes back or away when the
   * second file begins to come.
   */
  private async runModules(active: ActiveRun, threads: number): ReturnType<WasmEngine['modulesFor']> {
    const needed: readonly EngineModule[] = threads <= 1 || !pageSharesMemory() ? ['serial'] : ['serial', 'threads'];
    let told = false;
    const tell = (coming: EngineModule) => {
      if (active.settled || !needed.includes(coming)) return;
      // A file that loads and of which nothing is told yet counts without a total; one that came at once does not count.
      const parts = needed.flatMap((module) => this.downloads.get(module) ?? (this.loading.has(module) ? { bytes: 0 } : []));
      told = true;
      const total = parts.every((part) => part.total !== undefined) ? { total: parts.reduce((sum, part) => sum + part.total!, 0) } : {};
      const askedAgain = parts.some((part) => part.askedAgain) ? ({ askedAgain: true } as const) : {};
      active.onDownload?.({ bytes: parts.reduce((sum, part) => sum + part.bytes, 0), ...total, ...askedAgain });
    };
    this.tellDownload = tell;
    try {
      const modules = this.modulesFor(threads);
      const coming = needed.find((module) => this.loading.has(module) && this.downloads.has(module));
      if (coming !== undefined) tell(coming);
      return await modules;
    } finally {
      if (this.tellDownload === tell) this.tellDownload = undefined;
      if (told && !active.settled) active.onDownload?.(undefined);
    }
  }

  /**
   * Once the first worker has started on the serial module, loads the threaded one in the background, so that a search
   * or preparation of more than one thread finds it loaded (modulesFor). Loaded only at the preparation of such a search
   * (the form asking for more than one thread), it came after the search was asked in Firefox, 0.26-0.43 s after the
   * preparation, and a check then a 4-thread search ended later than with both loaded at the check (line NP WW4k run 3,
   * 2026-11-29: 2.73 s against 2.31 s). The load runs off the page's main thread (module-loader.ts). A page that cannot
   * share memory (pageSharesMemory) starts no threaded instance, so it does not load that module. Loaded ahead once for the
   * page: a failed load is tried again by the next command that needs it, not by each new generation.
   */
  private loadAhead(): void {
    if (this.aheadAsked || !pageSharesMemory()) return;
    this.aheadAsked = true;
    this.loaded('threads').catch(() => undefined);
  }

  /** `module`, loaded once (modulesFor); a failed load is tried again by the next call. */
  private loaded(module: EngineModule): Promise<ModuleSource> {
    const held = this.loads.get(module);
    if (held !== undefined) return held;
    const loading = this.load(module);
    this.loads.set(module, loading);
    this.loading.add(module);
    const ended = (came: boolean) => {
      const last = this.downloads.get(module);
      this.loading.delete(module);
      if (!came) {
        this.downloads.delete(module);
        this.loads.delete(module);
      } else if (last !== undefined) {
        // The last bytes came after the last call of `onProgress`.
        this.downloads.set(module, last.total === undefined ? { bytes: last.bytes } : { bytes: last.total, total: last.total });
      }
      if (last !== undefined) this.options.onDownload?.(module, undefined);
    };
    loading.then(
      () => ended(true),
      () => ended(false),
    );
    return loading;
  }

  private load(module: EngineModule): Promise<ModuleSource> {
    const onProgress = (progress: EngineDownloadProgress) => {
      this.downloads.set(module, progress);
      this.options.onDownload?.(module, progress);
      this.tellDownload?.(module);
    };
    return this.options.loadModule?.(module, onProgress) ?? loadInWorker(this.options.assets[module], ENGINE_NOT_STARTED, onProgress);
  }

  /**
   * Gives the worker of `generation` the threaded module, once, before the first search or preparation of more than one
   * thread that is posted to it: `init` gives it the serial module only.
   */
  private giveThreads(generation: Generation, module: ModuleSource): void {
    if (generation.threads) return;
    generation.threads = true;
    const command: WorkerThreads = { type: 'threads', generation: generation.id, module };
    try {
      this.post(generation.worker, command);
    } catch {
      // As for `init`: a browser that cannot post a compiled module; the worker fetches and compiles.
      this.post(generation.worker, { ...command, module: { asset: this.options.assets.threads } });
    }
  }

  private startGeneration(serial: ModuleSource): Generation {
    const id = ++this.generations;
    const worker =
      this.options.createWorker?.() ??
      new Worker(new URL('./engine-worker.js', import.meta.url), { type: 'module', name: 'losat-engine' });
    const use = pageSharesMemory() ? InstanceUse.create() : undefined;
    const generation: Generation = {
      id,
      worker,
      signals: use === undefined ? undefined : new EngineSignals(use.buffer),
      renew: undefined,
      prepared: undefined,
      use,
      threads: false,
      lifeLock: `losat-web:engine-life:${crypto.randomUUID()}`,
      life: new AbortController(),
      ended: false,
      started: false,
      // A request for the script that gets no answer gives no error event.
      inTime: limitStart(() => this.fail(generation, new UnavailableError(ENGINE_NOT_STARTED))),
      checking: undefined,
    };
    const unread = () => this.fail(generation, new Error('The browser could not pass a message from the part of LOSAT that runs searches, which can happen when memory runs out'));
    worker.onmessage = (event: MessageEvent<EngineEvent | null>) => (isUnread(event.data) ? unread() : this.receive(generation, event.data));
    worker.onerror = (event) => {
      event.preventDefault();
      // A script that could not be loaded gives an error event without a message in Chromium, Firefox and WebKit, and the
      // search failed with "The engine worker stopped: an error without a message" (line WQA's sweep, D1).
      this.fail(
        generation,
        generation.started
          ? new Error(`The engine worker stopped: ${event.message || 'an error without a message'}`)
          : new UnavailableError(ENGINE_NOT_STARTED),
      );
    };
    worker.onmessageerror = unread;
    // A thread that stopped or did not start fails the search (signals.ts); the wait ends with the generation (end).
    void generation.signals?.nextFault().then((fault) => {
      if (fault !== undefined) this.fail(generation, new Error(fault.message));
    });
    const { assets } = this.options;
    const init: EngineInit = {
      type: 'init',
      generation: id,
      serial,
      builds: { serial: engineBuildName('serial', assets.serial), threads: engineBuildName('threads', assets.threads) },
      lifeLock: generation.lifeLock,
      ...(use === undefined ? {} : { use: use.buffer }),
    };
    try {
      this.post(worker, init);
    } catch {
      // A browser that cannot post a compiled module: the worker fetches and compiles.
      this.post(worker, { ...init, serial: { asset: assets.serial } });
    }
    this.current = generation;
    return generation;
  }

  private post(worker: Worker, command: EngineCommand): void {
    worker.postMessage(command);
  }

  private receive(generation: Generation, event: EngineEvent): void {
    if (event.type === 'unread') {
      this.fail(generation, new Error('The browser could not pass a message to the part of LOSAT that runs searches, which can happen when memory runs out'));
      return;
    }
    if (!('generation' in event) || event.generation !== generation.id) return;
    if (event.type === 'life') {
      // The worker holds its lock now, and no preparation or search of it has started: the page may wait for the lock,
      // also when the generation is already ending (a search cancelled before this message came).
      if (event.held && this.locks !== undefined && !generation.ended) {
        watchLife(this.locks, generation.lifeLock, generation.life.signal, () => this.lifeEnded(generation));
      }
      return;
    }
    if (generation !== this.current) return;
    if (event.type === 'started') {
      generation.started = true;
      generation.inTime();
      this.loadAhead();
      return;
    }
    if (event.type === 'tool-validating') {
      generation.checking = event.id;
      if (!this.validations.has(event.id)) this.leaveCheck(generation, event.id);
      return;
    }
    if (event.type === 'tool-validated' || event.type === 'tool-validate-failed') {
      this.validated(generation, event);
      return;
    }
    const active = this.active;
    if (active === undefined || active.settled || active.generation !== generation || active.runId !== event.runId) return;
    if (event.type === 'phase') {
      active.onPhase(event.phase);
      return;
    }
    if (event.type === 'output') {
      // On to the Data worker, with a chunk's bytes moved again (ports/run-output.ts).
      const { message } = event;
      active.output?.postMessage(message, message.type === 'chunk' ? [message.bytes.buffer] : []);
      return;
    }
    if (event.type === 'tool-chunk') {
      if (event.stream === 'stdout') active.tool?.stdout(event.bytes);
      else active.tool?.stderr(event.bytes);
      return;
    }
    if (event.type === 'tool-file') {
      active.tool?.frame(event.frame);
      return;
    }
    if (event.type === 'tool-directory-file') {
      active.tool?.directoryFrame(event.frame);
      return;
    }
    if (event.type === 'tool-input-read') {
      active.input?.onRead(event.percent);
      return;
    }
    if (event.type === 'tool-done') {
      const router = active.tool;
      if (router === undefined) return;
      active.finishing = true;
      const { status, memory, countsBytes } = event.result;
      generation.renew = renewalReason(memory, limitsHolding(this.renewal, countsBytes));
      // The result comes once the router has handed every chunk and frame that the worker posted before it to the sinks.
      router.finish().then(
        (collected) => this.settle(active, undefined, { status, ...collected }),
        (error: unknown) => this.settle(active, toError(error)),
      );
      return;
    }
    if (event.type !== 'done') return;
    if (!event.ok) {
      if (event.error.stopped === true) this.retire();
      this.settle(active, errorOfWorker(event.error));
      return;
    }
    const { result } = event;
    generation.renew = renewalReason(result.memory, limitsHolding(this.renewal, result.countsBytes));
    this.settle(active, undefined, {
      path: result.path,
      threads: result.threads,
      engineBuild: result.engineBuild,
      ...(result.fallbackReason === undefined ? {} : { fallbackReason: result.fallbackReason }),
      runtimeGeneration: generation.id,
      memory: result.memory,
      subjectRetained: result.subjectRetained,
      messages: result.messages,
      ...(result.shownIds === undefined ? {} : { shownIds: result.shownIds }),
      ...(result.windowMasker === undefined ? {} : { windowMasker: result.windowMasker }),
      ...(result.runFiles === undefined ? {} : { runFiles: result.runFiles }),
      ...(result.printed === undefined ? {} : { printed: result.printed }),
      ...(result.readRecords === undefined ? {} : { readRecords: result.readRecords }),
      ...(result.databaseListApplied === undefined ? {} : { databaseListApplied: result.databaseListApplied }),
    });
  }

  /**
   * The runtime stopped (a trap in a thread, the worker itself, or the instance of a check); its search fails. The end counts
   * against the checks that the worker held unless a run is on it (the run is the likelier cause) or `byCheck` says that a
   * check stopped it (VALIDATION_ENDS).
   */
  private fail(generation: Generation, error: Error, byCheck = false): void {
    if (generation !== this.current) return;
    // A worker that never started cannot answer a check: it fails with the reason, rather than asking the next worker for good.
    if (!generation.started) {
      for (const validation of [...this.validations.values()]) if (validation.generation === generation.id) this.dropValidation(validation, error);
    }
    const active = this.active;
    const run = active !== undefined && active.generation === generation ? active : undefined;
    this.retire(byCheck || run === undefined);
    if (run !== undefined && !run.finishing) this.settle(run, error);
  }

  /**
   * The worker ended (the release of its lock), and its thread workers and its keeper with it: no thread can grow the
   * memory, and no keeper answers, so the generation ends at once, whether it was current (its search fails) or
   * already ending, waiting for the keeper after a cancel, a renewal, a thread fault, a stopped instance or an error of
   * the worker. Only a current generation was told before: one already ending waited for the keeper for good, with its
   * two channels open (the second and third reviews of line WQA's D1 and D2, L1 and L2, 2026-11-19).
   */
  private lifeEnded(generation: Generation): void {
    this.end(generation, 'at-once');
    this.fail(generation, new Error(ENGINE_ENDED));
  }

  /**
   * Ends the current generation: its worker and, with it, its thread workers and the keeper.
   * While the threaded instance is in use (a call of the Engine worker into it, a search or a
   * warm-up; a thread of its search pool that runs; the grow with which the Engine worker ends
   * thread workers whose threads run), a thread may be growing the shared memory, and WebKit
   * crashes the page when workers with instances on a shared memory end while a thread grows it
   * (growToMaximum). The Gateway marks the generation retiring and reads whether the instance is
   * in use in one atomic operation (instance-use.ts): if it is not, the worker ends at once, and
   * no call or thread can start before it has ended. If it is, the generation ends once the
   * keeper has grown the memory to its maximum, where no thread can grow it. The keeper is itself
   * a thread that grows the memory, so the worker does not end before its answer, however long
   * the grow takes: on a busy machine it took up to 2 s, longer than the 1 s that the Gateway
   * once waited before it ended the worker without the grow. Once the generation is retiring, the
   * Engine worker ends none of its thread workers and not the keeper, also after the instance
   * stopped (ThreadHost.terminate, runtime.ts dispose), and the keeper answers also when the grow
   * fails (memory-keeper.ts). Until then the ended search may still run and post its output, which the
   * Gateway drops (the run has settled), as the coordinator discards what reached the Data worker. The page waits for the worker's lock until
   * the generation has ended: a worker that ends meanwhile ends it at once (lifeEnded).
   * `waiting`: the run that this worker has not begun and that goes to the next one (leaveCheck).
   */
  private retire(endsChecks = false, waiting?: ActiveRun): void {
    const generation = this.current;
    if (generation === undefined) return;
    this.current = undefined;
    // The checks of tools that went to this worker are posted again to the next (validateTool); `endsChecks`: the end counts
    // against them (it is the checks' doing, or no run's: a cancel or a renewal of a run does not).
    for (const validation of [...this.validations.values()]) {
      if (validation.generation !== generation.id) continue;
      validation.generation = undefined;
      if (endsChecks) validation.ends++;
      if (validation.ends >= VALIDATION_ENDS) this.dropValidation(validation, new Error(ENGINE_ENDED));
    }
    const begun = waiting === undefined ? undefined : this.begin(waiting);
    if (this.validations.size > 0) void (begun === undefined ? this.postValidations() : begun.then(() => this.postValidations()));
    // A worker that ended took its threads and its keeper with it (lifeEnded).
    if (generation.ended) return;
    generation.worker.onerror = null;
    generation.worker.onmessageerror = null;
    const { signals } = generation;
    if (generation.use?.retire() !== true || signals === undefined) {
      this.end(generation, 'at-once');
      return;
    }
    // A use starts only once the keeper of the instance's memory waits for this request (thread-host.ts, prepare); the
    // answer ends the generation, and a generation that ends first (lifeEnded) answers false.
    void signals.grow().then((grown) => {
      if (grown) this.end(generation, 'grown');
    });
  }

  /** Ends a generation once: its worker, with its thread workers and the keeper, and the waits on its signals. */
  private end(generation: Generation, how: RuntimeEnd): void {
    if (generation.ended) return;
    generation.ended = true;
    generation.inTime();
    // The Gateway ends this worker itself: the release of its lock is no news.
    generation.life.abort();
    generation.worker.onmessage = null;
    generation.worker.onerror = null;
    generation.worker.onmessageerror = null;
    generation.worker.terminate();
    generation.signals?.close();
    try {
      this.options.onRuntimeEnd?.(how);
    } catch {
      // An observer does not change how the runtime ends.
    }
  }

  private settle(active: ActiveRun, error: Error | undefined, info?: RuntimeInfo | ToolRunResult): void {
    if (active.settled) return;
    active.settled = true;
    // A worker that waits for the page to take bytes goes on (tool-credit.ts): the run is over.
    active.credit?.page.close();
    if (this.active === active) this.active = undefined;
    if (error !== undefined) {
      // A tool run that ends without its status: the sinks of its open files are told.
      void active.tool?.abort(error);
      active.reject(error);
    } else active.resolve(info!);
  }
}

/** The retained-subject key: the program, the SHA-256 and the dataset revisions (plan §4.6). */
export function inputKey(program: string, input: EngineInput): string {
  return JSON.stringify([program, input.sha256, input.revisionIds]);
}

/** The key of a counts file: its name, size and last-modified time (the SHA-256 is known only after the engine read it). */
export function countsKey(counts: CountsFile): string {
  return JSON.stringify([counts.name, counts.size, counts.lastModified]);
}

function workerCounts(counts: CountsFile): WorkerCounts {
  return { name: counts.name, blob: counts.file, key: countsKey(counts) };
}

/** An input as the Engine worker takes it: its bytes in pieces, with its records and its key. */
export function workerInput(program: string, input: EngineInput): WorkerInput {
  return {
    pieces: inputPieces(input.bytes),
    records: input.records,
    key: inputKey(program, input),
    ...(input.assembled === true ? { assembled: true } : {}),
  };
}

/**
 * Rebuilds an error of the worker with its name and message (as web/app/src/infra/data-worker/rpc.ts),
 * the files of a failed run (`runFilesOf`), and whether it ended the run's output with `fail`
 * (`runOutputFailedOf`).
 */
function errorOfWorker(error: WorkerError): Error {
  if (error.name === 'InputMismatchError' && error.role !== undefined && error.detail !== undefined) {
    return new InputMismatchError(error.role, error.detail);
  }
  const rebuilt = new Error(error.message);
  rebuilt.name = error.name;
  const failed = error.outputFailed === true ? withRunOutputFailed(rebuilt) : rebuilt;
  return error.runFiles === undefined ? failed : withRunFiles(failed, error.runFiles);
}
