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
  /** Why the latest press did not start it. */
  readonly refusal?: string;
}

/** Runs the cases to their end, or until `stop`, with their states in `state`; it ends with a summary, and never rejects. */
export type SelfTestRun = (state: Store<SelfTestState>, stop: AbortSignal) => Promise<void>;

export interface SelfTestDeps {
  readonly coordinator: Pick<Coordinator, 'withEngine'>;
  readonly load: () => Promise<SelfTestRun>;
}

export const ENGINE_IN_USE = 'The self-test did not start, because a search or a tool is running or waiting. Start it when they have ended.';
export const NOT_LOADED = 'The self-test could not be loaded. Reload the page.';

export class SelfTest {
  readonly state = new Store<SelfTestState>({ status: 'idle', cases: [] });
  private stop: AbortController | undefined;

  constructor(private readonly deps: SelfTestDeps) {}

  /** Runs the self-test, unless a search or a tool has the engine or waits for it (`refusal`). */
  async start(): Promise<void> {
    if (this.state.get().status === 'running') return;
    const stop = (this.stop = new AbortController());
    const started = await this.deps.coordinator.withEngine(stop, async () => {
      this.state.set({ status: 'running', cases: [] });
      let run: SelfTestRun | undefined;
      // A stop does not wait for the load.
      await Promise.race([
        this.deps.load().then((loaded) => (run = loaded)),
        new Promise((resolve) => stop.signal.addEventListener('abort', resolve)),
      ]).catch(() => undefined);
      if (run !== undefined) await run(this.state, stop.signal);
      else this.state.set({ status: stop.signal.aborted ? 'idle' : 'finished', cases: [], ...(stop.signal.aborted ? {} : { summary: NOT_LOADED }) });
    });
    if (!started) this.state.set({ ...this.state.get(), refusal: ENGINE_IN_USE });
  }

  /** Ends the self-test; the searches done keep their outcomes. */
  cancel(): void {
    this.stop?.abort();
  }
}
