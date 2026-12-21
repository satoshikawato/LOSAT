import { describe, expect, it } from 'vitest';
import type { AnyRunView } from '../../src/application/coordinator';
import type { RunStatus } from '../../src/domain/run';
import { inputReadWords, phaseLabel, tabWarning, waitingFor } from '../../src/ui/run-phase';

// Line WQA's D20 round 3, F1 (2026-11-23): a run that prints the command line's help or version searches nothing, so its status
// block and the phase told to a screen reader do not say "Searching", and its tab warning does not say "the search".
describe('run phase words', () => {
  const STATUSES: readonly RunStatus[] = ['queued', 'preparing', 'running', 'finalizing', 'completed', 'cancelled', 'failed'];
  it('say Searching only for a run that searches', () => {
    expect(phaseLabel('running', false)).toBe('Searching');
    expect(phaseLabel('running', true)).toBe('Printing');
    expect(tabWarning(false)).toBe('Closing or reloading this tab ends the search');
    expect(tabWarning(true)).toBe('Closing or reloading this tab ends the run');
  });
  it('are the same for the other phases', () => {
    for (const status of STATUSES.filter((s) => s !== 'running')) expect(phaseLabel(status, true), status).toBe(phaseLabel(status, false));
    expect(STATUSES.map((s) => phaseLabel(s, true))).not.toContain('Searching');
  });
});

describe('inputReadWords', () => {
  it('gives the share read, and says the whole input read rather than 100% of a run that still works', () => {
    expect([0, 27, 99, 100].map(inputReadWords)).toEqual(['0% of the input read', '27% of the input read', '99% of the input read', 'all of the input read']);
  });
});

// WUX-3 design §5.4: runs and the outputs made from runs' archives take the engine one at a time; what waits says which has it.
describe('waitingFor', () => {
  const run = (number: number, status: RunStatus) => ({ snapshot: { number }, status }) as unknown as AnyRunView;
  it('names the output being made, else the run that has the engine', () => {
    const runs = [run(1, 'completed'), run(2, 'running'), run(3, 'queued')];
    expect(waitingFor(runs, undefined, undefined)).toBe('Waiting for run 2');
    expect(waitingFor(runs, [{ runId: 'r1', runNumber: 1, value: '5' }], undefined)).toBe('Waiting for run 2');
    const making = [{ runId: 'r1', runNumber: 1, value: '6 qseqid', startedAt: 10 }, { runId: 'r1', runNumber: 1, value: '5' }];
    expect(waitingFor([run(1, 'completed'), run(3, 'queued')], making, [{ runId: 'r1', runNumber: 1, startedAt: 5 }])).toBe('Waiting for outfmt 6 qseqid of run 1');
  });
  it('is undefined while nothing has the engine', () => {
    expect(waitingFor([run(1, 'completed'), run(2, 'queued')], [{ runId: 'r1', runNumber: 1, value: '5' }], undefined)).toBeUndefined();
    expect(waitingFor([], [], [])).toBeUndefined();
    // The letters read from a run's database have the engine too; a reading that waits for it does not.
    expect(waitingFor([run(1, 'completed'), run(2, 'queued')], undefined, [{ runId: 'r1', runNumber: 1, startedAt: 5 }])).toBe('Waiting for the sequences of run 1');
    expect(waitingFor([run(1, 'completed'), run(2, 'running')], undefined, [{ runId: 'r1', runNumber: 1 }])).toBe('Waiting for run 2');
  });
});
