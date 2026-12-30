// The coordinator's runs (`Coordinator.state`, `hasStarted`) as far as the forms and Availability read them, for the tests of
// forms without a coordinator.
import type { AnyRunView, AppState } from '../../../src/application/coordinator';
import { Store } from '../../../src/application/store';
import type { RunStatus } from '../../../src/domain/run';

export function newRuns() {
  const state = new Store<AppState>({ runs: [] });
  const last = () => state.get().runs.at(-1);
  /** The last run that the queue took is now `status`. */
  const becomes = (status: RunStatus): void => {
    const { runs } = state.get();
    state.set({ runs: [...runs.slice(0, -1), { ...runs.at(-1)!, status } as AnyRunView] });
  };
  /** The queue takes the next run and prepares it: the engine has not started it, and its file may still not download. */
  const take = (): void => {
    const { runs } = state.get();
    state.set({ runs: [...runs, { snapshot: { number: runs.length + 1 }, status: 'queued', record: {} } as unknown as AnyRunView] });
    becomes('preparing');
  };
  return {
    state,
    becomes,
    take,
    /** The queue takes the next run, and the engine starts it. */
    run(): void {
      take();
      becomes('running');
    },
    /** The self-test takes the engine, which starts a search of it. */
    selfTest(): void {
      for (const selfTest of ['preparing', 'running'] as const) state.set({ ...state.get(), selfTest });
    },
    /** The self-test ends. */
    selfTestEnds: (): void => state.set({ ...state.get(), selfTest: undefined }),
    /** Whether the engine has started the last run, which has not ended (`Coordinator.hasStarted`). */
    hasStarted: (): boolean => ['running', 'finalizing'].includes(last()?.status ?? 'queued'),
  };
}
