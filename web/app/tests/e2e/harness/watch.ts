// What the engine harness runs now, for the watch of the tests (support/harness-watch.ts, line WQA's D38). A harness call
// runs in one page.evaluate, so a search or a wait that never ended failed its test only at the test's timeout, saying
// no more than "page.evaluate: Test timeout of 900000ms exceeded". Now each search that the harness runs marks itself
// here with where its run has got to (`beginSearch`: SearchSession through the application, the searches straight
// through the package's WasmEngine, the searches in a worker of the harness's own), and so does each wait of its own
// (`waitFor`). The watch reads `progress` every few seconds and fails the test once the same one has run for its limit.
import type { EnginePhase } from 'losat/ports';
import type { RunStatus } from '../../../src/domain/run';
import { describeWorkers } from './workers';

/** The stages of a search straight through the package's WasmEngine (`EngineSteps`). */
export type EngineStage = 'tool' | 'inputs' | 'outputs' | 'engine' | 'commit' | 'read';

/** Where the run of a search had got to, by the way the harness runs it. */
export type RunProgress =
  | {
      /**
       * Through the application (SearchSession): the run's status, and the steps that the application recorded, in
       * milliseconds from the run's start (the coordinator's clock, Date.now): `engine` when the Engine worker took
       * it (the phase `preparing`), `search` when the engine's search began (`running`), `commit` when it ended
       * (`finalizing`, sent before the worker ends the run's outputs), `ended` when the run ended. Before the run is
       * queued, `fetchedMs` (from the search's start) tells a search whose input files the harness was still fetching
       * from one that the application was checking and storing.
       */
      readonly via: 'application';
      readonly status?: RunStatus | 'read';
      readonly steps: { readonly engine?: number; readonly search?: number; readonly commit?: number; readonly ended?: number };
      /** Milliseconds since the run's start, by the same clock. */
      readonly sinceStartMs?: number;
      readonly fetchedMs?: number;
    }
  | {
      /**
       * Straight through the package's WasmEngine (retention, databaseSearches, makeblastdbRuns): the harness's stage
       * and how long it has lasted, and the Engine worker's phases in milliseconds from the run's post to the
       * EngineGateway.
       */
      readonly via: 'engine';
      readonly stage: EngineStage;
      readonly stageMs: number;
      readonly phases: Partial<Record<EnginePhase, number>>;
    }
  | {
      /** Inside a worker of the harness's own that runs the whole search (strategy-worker.ts, high-memory-worker.ts). */
      readonly via: 'worker';
      readonly worker: string;
    };

/** What the page's harness runs now (`progress`). */
export interface HarnessProgress {
  /** How many searches the page's harness has begun (the watch counts those of its call from its first read). */
  readonly searches: number;
  /** How many times what runs has changed (each begin and end); the watch's limit counts from the last change. */
  readonly changes: number;
  readonly sinceChangeMs: number;
  /** The search or the wait that runs now; undefined between two. */
  readonly running?: {
    /** The search's ID, or what the harness waits for. */
    readonly id: string;
    readonly search: boolean;
    readonly elapsedMs: number;
    readonly run?: RunProgress;
  };
  /** The page's workers, and the last messages between the page and each (workers.ts). */
  readonly workers: readonly string[];
}

interface Running {
  readonly id: string;
  readonly search: boolean;
  readonly started: number;
  readonly run?: () => RunProgress;
}

let running: Running | undefined;
let searches = 0;
let changes = 0;
let changed = performance.now();

function begin(next: Running): () => void {
  if (next.search) searches++;
  running = next;
  changes++;
  changed = next.started;
  return () => {
    if (running !== next) return;
    running = undefined;
    changes++;
    changed = performance.now();
  };
}

/** Marks the search `id` that the harness runs now, with where its run has got to; the function it returns marks its end. */
export function beginSearch(id: string, run: () => RunProgress): () => void {
  return begin({ id, search: true, started: performance.now(), run });
}

/** Marks a wait of the harness's own for `what` (as the watch says it: "Waited 120.0 s for <what>"); the function it returns marks its end. */
export function beginWait(what: string): () => void {
  return begin({ id: what, search: false, started: performance.now() });
}

/** Waits for `promise`, marked as a wait of the harness's own for `what` (`beginWait`). */
export async function waitFor<T>(what: string, promise: Promise<T>): Promise<T> {
  const end = beginWait(what);
  try {
    return await promise;
  } finally {
    end();
  }
}

/** What the page's harness runs now (support/harness-watch.ts reads it while a harness call runs). */
export function progress(): HarnessProgress {
  const now = performance.now();
  const current = running;
  return {
    searches,
    changes,
    sinceChangeMs: now - changed,
    ...(current === undefined
      ? {}
      : { running: { id: current.id, search: current.search, elapsedMs: now - current.started, ...(current.run === undefined ? {} : { run: current.run() }) } }),
    workers: describeWorkers(current?.started ?? changed),
  };
}

/** The stages of one search straight through the package's WasmEngine, for `beginSearch`. */
export class EngineSteps {
  private stage: EngineStage;
  private at = performance.now();
  private posted: number | undefined;
  private readonly phases: Partial<Record<EnginePhase, number>> = {};

  constructor(stage: EngineStage = 'inputs') {
    this.stage = stage;
  }

  to(stage: EngineStage): void {
    this.stage = stage;
    this.at = performance.now();
    if (stage === 'engine') this.posted = this.at;
  }

  /** As the `onPhase` of EngineGateway.run. */
  readonly phase = (phase: EnginePhase): void => {
    this.phases[phase] = Math.round(performance.now() - (this.posted ?? this.at));
  };

  progress(): RunProgress {
    return { via: 'engine', stage: this.stage, stageMs: Math.round(performance.now() - this.at), phases: { ...this.phases } };
  }
}
