// The self-test of the browser (REQ-19): when the user asks, this browser's engine runs the small examples, and the SHA-256
// of their outputs is compared with those of NCBI BLAST+ (domain/small-example-digests.ts). It sends nothing. This module is
// its part in the page's first code: its state for the screen, its start and Cancel. The rest loads when it starts
// (application/self-test-run.ts, src/self-test-parts.ts).
import type { OutputFormat, ProgramId } from 'losat/domain';
import type { RuntimeInfo } from 'losat/ports';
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
  /** `loading`: its own part of LOSAT loads, and it has not taken the engine; Cancel then ends it at once. */
  readonly status: 'idle' | 'loading' | 'running' | 'finished';
  /** In the order they run; none before the first time. */
  readonly cases: readonly SelfTestCase[];
  /** Once it is finished: how it ended, in words. */
  readonly summary?: string;
  /** Why the latest press did not run it (application/self-test-words.ts); the outcomes of the time before stay. */
  readonly problem?: SelfTestProblem;
}

/** A search or a tool has the engine or waits for it, or the self-test's own part could not be loaded. */
export type SelfTestProblem = 'in-use' | 'not-loaded';

/**
 * Runs the cases to their end, or until `stop`, with their states in `state`, which it leaves finished, with a summary; or
 * answers why it did not start, with `state` as it was.
 */
export type SelfTestRun = (state: Store<SelfTestState>, stop: AbortController) => Promise<SelfTestProblem | undefined>;

export class SelfTest {
  readonly state = new Store<SelfTestState>({ status: 'idle', cases: [] });
  private stop: AbortController | undefined;

  constructor(private readonly load: () => Promise<SelfTestRun>) {}

  /** Runs the self-test, unless a search or a tool has the engine or waits for it (`problem`). */
  async start(): Promise<void> {
    if (this.stop !== undefined) return;
    const { state } = this;
    const before = state.get();
    const stop = (this.stop = new AbortController());
    state.set({ ...before, status: 'loading' });
    // Cancel does not wait for a part that does not come; one that comes later runs nothing.
    const cancelled = new Promise<undefined>((resolve) => stop.signal.addEventListener('abort', () => resolve(undefined)));
    const run = await Promise.race([cancelled, this.load().catch(() => 'not-loaded' as const)]);
    const problem = typeof run === 'function' ? await run(state, stop) : run;
    this.stop = undefined;
    if (run === undefined) state.set({ status: 'finished', cases: [], summary: 'The self-test was cancelled before its first search.' });
    else if (problem !== undefined) state.set({ ...before, problem });
  }

  /** Ends the self-test; the searches done keep their outcomes. */
  cancel(): void {
    this.stop?.abort();
  }
}
