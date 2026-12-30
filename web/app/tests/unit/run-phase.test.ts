import { describe, expect, it } from 'vitest';
import type { AnyRunView } from '../../src/application/coordinator';
import type { RunStatus } from '../../src/domain/run';
import { alignmentsWaiting, engineDownloadWords, inputReadWords, makeDatabaseWaiting, phaseLabel, tabWarning, waitingFor } from '../../src/ui/run-phase';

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

describe('engineDownloadWords', () => {
  it('gives how much came of how much, and only how much came where the server does not say the whole', () => {
    expect(engineDownloadWords({ bytes: 4_200_000, total: 9_800_000 })).toBe('Downloading the engine: 4.2\u00A0MB of 9.8\u00A0MB');
    expect(engineDownloadWords({ bytes: 4_200_000 })).toBe('Downloading the engine: 4.2\u00A0MB');
  });
  it('says that nothing came yet, and that the file was asked again', () => {
    expect(engineDownloadWords({ bytes: 0 })).toBe('Downloading the engine: no data yet');
    expect(engineDownloadWords({ bytes: 0, askedAgain: true })).toBe('Downloading the engine: no data yet, asked again');
    expect(engineDownloadWords({ bytes: 4_200_000, total: 9_800_000, askedAgain: true })).toBe('Downloading the engine: 4.2\u00A0MB of 9.8\u00A0MB, asked again');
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
  // Line WPUB-SEQDL item SEQDL-DB: the Download of a database's subjects reads them with the engine, between the runs.
  it("names the run whose database's sequences are being read", () => {
    const runs = [run(1, 'completed'), run(2, 'queued')];
    expect(waitingFor(runs, undefined, [{ runId: 'r1', runNumber: 1, startedAt: 5 }])).toBe('Waiting for the sequences of run 1');
    expect(waitingFor(runs, [{ runId: 'r1', runNumber: 1, value: '5' }], [{ runId: 'r1', runNumber: 1, startedAt: 5 }])).toBe('Waiting for the sequences of run 1');
  });
  it('names the self-test, which is no run', () => {
    expect(waitingFor([run(1, 'completed'), run(2, 'queued')], undefined, undefined, 'preparing')).toBe('Waiting for the self-test');
  });
  // Line WPUB's DECISIONS 66 (Owner 2026-12-22): the outfmt 0 text that the results screen reads
  // (`Coordinator.alignments`) is no output of the run.
  it('names the alignments being made for the results screen as such', () => {
    const making = [{ runId: 'r1', runNumber: 1, value: '0', alignments: true as const, startedAt: 10 }];
    expect(waitingFor([run(1, 'completed'), run(3, 'queued')], making, undefined)).toBe('Waiting for the alignments of run 1');
  });
  it('is undefined while nothing has the engine', () => {
    expect(waitingFor([run(1, 'completed'), run(2, 'queued')], [{ runId: 'r1', runNumber: 1, value: '5' }], [{ runId: 'r1', runNumber: 1 }])).toBeUndefined();
    expect(waitingFor([], [], [])).toBeUndefined();
    // A reading that waits for the engine does not have it.
    expect(waitingFor([run(1, 'completed'), run(2, 'running')], undefined, [{ runId: 'r1', runNumber: 1 }])).toBe('Waiting for run 2');
  });
});

// Make database (MakeDatabase.vue) says what it waits for from the press: a run asked for while anything has the engine is queued.
describe('makeDatabaseWaiting', () => {
  const run = (number: number, status: RunStatus) => ({ snapshot: { number }, status }) as unknown as AnyRunView;
  const held = { runs: [run(1, 'running')] };
  const idle = { runs: [run(1, 'completed')] };
  it('says what has the engine before the job has a run, and while its run is queued', () => {
    expect(makeDatabaseWaiting({}, held)).toBe('Waiting for run 1');
    expect(makeDatabaseWaiting({}, { ...idle, selfTest: 'preparing' as const })).toBe('Waiting for the self-test');
    expect(makeDatabaseWaiting({}, { ...idle, letters: [{ runId: 'r1', runNumber: 1, startedAt: 5 }] })).toBe('Waiting for the sequences of run 1');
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

// Review MAIN N1 (2026-12-22): the results screen says that the alignments of a run past its stored outfmt 0 wait in the
// queue, and for what, only while their job waits; while it has the engine, or when it is not asked, it says nothing of it.
describe('alignmentsWaiting', () => {
  const run = (number: number, status: RunStatus) => ({ snapshot: { number }, status }) as unknown as AnyRunView;
  const queued = { runId: 'r1', runNumber: 1, value: '0', alignments: true as const };
  it('says what the queued alignments of the run wait for', () => {
    expect(alignmentsWaiting('r1', { runs: [run(1, 'completed'), run(2, 'running')], formats: [queued] })).toBe('Waiting for run 2');
    const other = { runId: 'r3', runNumber: 3, value: '5', startedAt: 10 };
    expect(alignmentsWaiting('r1', { runs: [run(1, 'completed'), run(3, 'completed')], formats: [other, queued] })).toBe('Waiting for outfmt 5 of run 3');
    // Line WPUB-SEQDL item SEQDL-DB: the letters of a -db run's database read for a Download have the engine.
    expect(
      alignmentsWaiting('r1', { runs: [run(1, 'completed'), run(3, 'completed')], formats: [queued], letters: [{ runId: 'r3', runNumber: 3, startedAt: 10 }] }),
    ).toBe('Waiting for the sequences of run 3');
  });
  it('is undefined while they have the engine, for another run, and when they are not asked', () => {
    expect(alignmentsWaiting('r1', { runs: [run(1, 'completed'), run(2, 'queued')], formats: [{ ...queued, startedAt: 10 }] })).toBeUndefined();
    expect(alignmentsWaiting('r2', { runs: [run(1, 'completed'), run(2, 'running')], formats: [queued] })).toBeUndefined();
    expect(alignmentsWaiting('r1', { runs: [run(1, 'completed'), run(2, 'running')], formats: [{ runId: 'r1', runNumber: 1, value: '0' }] })).toBeUndefined();
    expect(alignmentsWaiting('r1', { runs: [run(1, 'completed')] })).toBeUndefined();
  });
  it('says Waiting while nothing has the engine yet', () => {
    expect(alignmentsWaiting('r1', { runs: [run(1, 'completed')], formats: [queued] })).toBe('Waiting');
  });
  // The self-test also takes the engine (`waitingFor`): queued alignments wait for it as a queued run does.
  it('names the self-test while it has the engine', () => {
    expect(alignmentsWaiting('r1', { runs: [run(1, 'completed')], formats: [queued], selfTest: 'preparing' as const })).toBe('Waiting for the self-test');
  });
});
