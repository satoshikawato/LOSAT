// What a screen reader is told of runs that end (ui/run-announcements.ts), and of those that a session file brings.
import { describe, expect, it } from 'vitest';
import { effectScope, nextTick, shallowRef } from 'vue';
import type { AppState } from '../../src/application/coordinator';
import type { ResultsState } from '../../src/application/results';
import { told } from '../../src/ui/announcer';
import { useRunAnnouncements } from '../../src/ui/run-announcements';

describe('useRunAnnouncements', () => {
  it('tells of a search that completes, and not of the runs of a session file, which its own message tells', async () => {
    const run = (number: number, more: object = {}) => ({ snapshot: { runId: `${number}`, number }, status: 'completed', record: {}, ...more });
    const app = shallowRef({ runs: [] } as unknown as AppState);
    const scope = effectScope();
    scope.run(() => useRunAnnouncements(app, shallowRef({ phase: 'none' } as unknown as ResultsState)));
    const add = async (one: object): Promise<string> => {
      app.value = { runs: [...app.value.runs, one] } as unknown as AppState;
      await nextTick();
      return told.status.value.text;
    };
    expect(await add(run(1))).toBe('Run 1 completed.');
    expect(await add(run(2, { opened: { name: 'a.gz', savedAt: 0 } }))).toBe('Run 1 completed.');
    scope.stop();
  });
});
