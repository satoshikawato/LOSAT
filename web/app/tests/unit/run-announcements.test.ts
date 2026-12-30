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

  it('tells with the end of a run which of its files could not be checked for changes, as the results show it', async () => {
    const run = (number: number, status: string, record: object = {}) => ({ snapshot: { runId: `${number}`, number }, status, record });
    const app = shallowRef({ runs: [] } as unknown as AppState);
    const results = shallowRef({ runId: '2', phase: 'loading' } as unknown as ResultsState);
    const scope = effectScope();
    scope.run(() => useRunAnnouncements(app, results));
    const end = async (...runs: object[]) => {
      app.value = { runs } as unknown as AppState;
      await nextTick();
    };
    const record = { uncheckedFiles: ['s.fa'] };
    const words = 'The file s.fa could not be checked for changes.';
    await end(run(1, 'completed', record));
    expect(told.status.value.text).toBe(`Run 1 completed. ${words}`);
    // The run that the page shows is told once its results are read.
    await end(run(1, 'completed', record), run(2, 'completed', record));
    expect(told.status.value.text).toBe(`Run 1 completed. ${words}`);
    results.value = { runId: '2', phase: 'ready', loaded: { index: { table: { count: 2, sIdx: [1, 1] } } } } as unknown as ResultsState;
    await nextTick();
    expect(told.status.value.text).toBe(`Run 2 completed: 2 HSPs on 1 subject. ${words}`);
    await end(run(3, 'cancelled', record));
    expect(told.status.value.text).toContain(words);
    await end(run(4, 'failed', record));
    expect(told.alert.value.text).toContain(words);
    scope.stop();
  });
});
