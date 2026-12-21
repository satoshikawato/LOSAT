// The self-test of the browser (REQ-19): when the user asks, this browser's engine runs the small examples, and the SHA-256
// of their outputs is compared with those of NCBI BLAST+ (domain/small-example-digests.ts). It sends nothing. This module is
// its part in the page's first code: when it may start, its state for the screen, and Cancel. What it runs loads when it
// starts (application/self-test-run.ts, src/self-test-parts.ts).
import type { OutputFormat, ProgramId } from 'losat/domain';
import type { RuntimeInfo } from 'losat/ports';
import type { Coordinator } from './coordinator';
import { Store } from './store';

/** How a search of the self-test ended: with NCBI BLAST+'s outputs, with others (`formats`), or without outputs, and why. */
export type SelfTestOutcome =
  | { readonly kind: 'same' }
  | { readonly kind: 'different'; readonly formats: ReadonlyArray<{ readonly format: OutputFormat; readonly expected: string; readonly got: string }> }
  | { readonly kind: 'failed'; readonly message: string };

/** One search of the self-test: the small example of a mode on a number of threads. */
export interface SelfTestCase {
  readonly program: ProgramId;
  /** The threads asked for. */
  readonly threads: number;
  readonly state: 'waiting' | 'running' | 'done' | 'cancelled';
  /** How it ended, once it is done. */
  readonly outcome?: SelfTestOutcome;
  /** What ran it: the module, its threads and build, and why it ran on one thread where more were asked for. */
  readonly runtime?: Pick<RuntimeInfo, 'path' | 'threads' | 'engineBuild' | 'fallbackReason'>;
  /** How long it took, in milliseconds. */
  readonly ms?: number;
}

export interface SelfTestState {
  readonly status: 'idle' | 'running' | 'finished';
  /** In the order they run; none before the self-test has loaded. */
  readonly cases: readonly SelfTestCase[];
  /** Once it is finished: how it ended, in words. */
  readonly summary?: string;
  /** Why the latest press did not run it (application/self-test-words.ts); the cases of the time before stay. */
  readonly problem?: SelfTestProblem;
}

/** A search or a tool has the engine or waits for it, or the self-test's own part could not be loaded. */
export type SelfTestProblem = 'in-use' | 'not-loaded';

/** Runs the cases to their end, or until `stop`, with their states in `state`; it ends with a summary, and never rejects. */
export type SelfTestRun = (state: Store<SelfTestState>, stop: AbortSignal) => Promise<void>;

export interface SelfTestDeps {
  readonly coordinator: Pick<Coordinator, 'withEngine'>;
  readonly load: () => Promise<SelfTestRun>;
}

export class SelfTest {
  readonly state = new Store<SelfTestState>({ status: 'idle', cases: [] });
  private stop: AbortController | undefined;

  constructor(private readonly deps: SelfTestDeps) {}

  /** Runs the self-test, unless a search or a tool has the engine or waits for it. */
  async start(): Promise<void> {
    const { state } = this;
    if (state.get().status === 'running') return;
    const stop = (this.stop = new AbortController());
    const ran = await this.deps.coordinator.withEngine(stop, async () => {
      state.set({ status: 'running', cases: [] });
      // A stop does not wait for the load.
      const stopped = new Promise<never>((_, reject) => stop.signal.addEventListener('abort', reject));
      const run = await Promise.race([this.deps.load(), stopped]).catch(() => undefined);
      if (run !== undefined) await run(state, stop.signal);
      else state.set({ status: 'idle', cases: [], ...(stop.signal.aborted ? {} : { problem: 'not-loaded' }) });
    });
    if (!ran) state.set({ ...state.get(), problem: 'in-use' });
  }

  /** Ends the self-test; the searches done keep their outcomes. */
  cancel(): void {
    this.stop?.abort();
  }
}
