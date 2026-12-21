import type { ProgramId } from 'losat/domain';
import { describe, expect, it } from 'vitest';
import type { AnyRunView, RunView } from '../../src/application/coordinator';
import { programOfReport } from '../../src/domain/programs';
import { searchedProgram, type RunStatus } from '../../src/domain/run';
import { inputReadWords, phaseLabel, runProgramText, tabWarning, waitingFor } from '../../src/ui/run-phase';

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
  it('is undefined while nothing has the engine', () => {
    expect(waitingFor([run(1, 'completed'), run(2, 'queued')], [{ runId: 'r1', runNumber: 1, value: '5' }])).toBeUndefined();
    expect(waitingFor([], [])).toBeUndefined();
  });
});

// The program of -import_search_strategy's file searches, which can be another one than the command's: the run's report names it.
describe('the program that searched', () => {
  it('is the one that the report names at its start', () => {
    expect(programOfReport('# TBLASTX (LOSAT 0.2.0)\n# Query: q1 BLASTN \n')).toBe('tblastx');
    expect(programOfReport('BLASTN (LOSAT 0.2.0)\n\n\nReference: Zheng Zhang')).toBe('blastn');
    // -outfmt 0 -html: the line is in the page's body.
    expect(programOfReport('<HTML>\n<HEAD><TITLE>BLAST Search Results</TITLE></HEAD>\n<PRE>\n\n<b>BLASTX (LOSAT 0.2.0)</b>\n')).toBe('blastx');
    for (const none of ['', 'q1\ts1\t100.000\n', '# Query: q1\n', 'BLASTNX (LOSAT 0.2.0)\n', ' BLASTN (LOSAT 0.2.0)\n']) expect(programOfReport(none), none).toBeUndefined();
  });

  const run = (options: { strategy?: boolean; prints?: 'help'; program?: ProgramId }) =>
    ({
      snapshot: { program: 'blastx', ...(options.strategy === true ? { strategy: { name: 's.asn', fileName: 'my.ss' } } : {}), ...(options.prints === undefined ? {} : { prints: options.prints }) },
      record: options.program === undefined ? {} : { program: options.program },
    }) as unknown as RunView;

  it("is the command's, or with a search strategy file the report's, and none until the report is read", () => {
    expect(searchedProgram(run({}))).toBe('blastx');
    expect(runProgramText(run({}))).toBe('BLASTX');
    expect(searchedProgram(run({ strategy: true, program: 'tblastx' }))).toBe('tblastx');
    expect(runProgramText(run({ strategy: true, program: 'tblastx' }))).toBe('TBLASTX (search strategy my.ss)');
    expect(searchedProgram(run({ strategy: true }))).toBeUndefined();
    expect(runProgramText(run({ strategy: true }))).toBe('The program of the search strategy my.ss');
    // The command line's help is the command's program's; no search reads the file.
    expect(searchedProgram(run({ strategy: true, prints: 'help' }))).toBe('blastx');
    expect(runProgramText(run({ strategy: true, prints: 'help' }))).toBe('BLASTX');
  });
});
