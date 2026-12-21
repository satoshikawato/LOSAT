// The coordinator's runs (`Coordinator.state`) as far as Availability reads them, for the tests of forms without a coordinator.
import type { AnyRunView, AppState } from '../../../src/application/coordinator';
import { Store } from '../../../src/application/store';

export function newRuns() {
  const state = new Store<AppState>({ runs: [] });
  return {
    state,
    /** The queue takes the next run; the coordinator starts it only after this (`setRuns`, then `pump`). */
    take(): void {
      const { runs } = state.get();
      state.set({ runs: [...runs, { snapshot: { number: runs.length + 1 }, status: 'queued', record: {} } as unknown as AnyRunView] });
    },
  };
}
