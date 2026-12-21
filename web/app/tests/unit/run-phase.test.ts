import { describe, expect, it } from 'vitest';
import type { AnyRunView } from '../../src/application/coordinator';
import type { RunStatus } from '../../src/domain/run';
import { inputReadWords, makeDatabaseWaiting, phaseLabel, tabWarning, waitingFor } from '../../src/ui/run-phase';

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
    expect(waitingFor(runs, undefined)).toBe('Waiting for run 2');
    expect(waitingFor(runs, [{ runId: 'r1', runNumber: 1, value: '5' }])).toBe('Waiting for run 2');
    const making = [{ runId: 'r1', runNumber: 1, value: '6 qseqid', startedAt: 10 }, { runId: 'r1', runNumber: 1, value: '5' }];
    expect(waitingFor([run(1, 'completed'), run(3, 'queued')], making)).toBe('Waiting for outfmt 6 qseqid of run 1');
  });
  it('names the self-test, which is no run', () => {
    expect(waitingFor([run(1, 'completed'), run(2, 'queued')], undefined, 'preparing')).toBe('Waiting for the self-test');
  });
  it('is undefined while nothing has the engine', () => {
    expect(waitingFor([run(1, 'completed'), run(2, 'queued')], [{ runId: 'r1', runNumber: 1, value: '5' }])).toBeUndefined();
    expect(waitingFor([], [])).toBeUndefined();
  });
});

// Make database (MakeDatabase.vue) says what it waits for from the press: a run asked for while anything has the engine is queued.
describe('makeDatabaseWaiting', () => {
  const run = (number: number, status: RunStatus) => ({ snapshot: { number }, status }) as unknown as AnyRunView;
  const held = { runs: [run(1, 'running')], formats: undefined, selfTest: undefined };
  const idle = { runs: [run(1, 'completed')], formats: undefined, selfTest: undefined };
  it('says what has the engine before the job has a run, and while its run is queued', () => {
    expect(makeDatabaseWaiting({}, held)).toBe('Waiting for run 1');
    expect(makeDatabaseWaiting({}, { ...idle, selfTest: 'preparing' })).toBe('Waiting for the self-test');
    expect(makeDatabaseWaiting({ runId: 'r2', queued: true }, { ...held, runs: [...held.runs, run(2, 'queued')] })).toBe('Waiting for run 1');
  });
  it('says nothing (Making the database) when nothing has the engine before the job has a run, or when its run has it', () => {
    expect(makeDatabaseWaiting({}, idle)).toBeUndefined();
    expect(makeDatabaseWaiting({ runId: 'r2' }, { ...idle, runs: [...idle.runs, run(2, 'running')] })).toBeUndefined();
  });
  it('says only Waiting for a queued run while nothing is said to have the engine', () => {
    expect(makeDatabaseWaiting({ runId: 'r2', queued: true }, { ...idle, runs: [...idle.runs, run(2, 'queued')] })).toBe('Waiting');
  });
});
