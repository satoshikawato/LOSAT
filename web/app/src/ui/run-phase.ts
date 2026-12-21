// The words of a run that has not finished (RunStatus.vue). A run that prints the command line's help or version in place of a
// search (`RunSnapshot.prints`, line WQA's D14) runs no search, so its status says "Printing" and its warning "the run" (line
// WQA's D20 round 3, 2026-11-23).
import type { AnyRunView, FormatJobView, RunView } from '../application/coordinator';
import { programById } from '../domain/programs';
import { isTerminal, searchedProgram, type RunStatus } from '../domain/run';

const LABELS: Readonly<Record<RunStatus, string>> = {
  queued: 'Waiting',
  preparing: 'Preparing',
  running: 'Searching',
  finalizing: 'Organizing results',
  completed: 'Completed',
  cancelled: 'Cancelled',
  failed: 'Failed',
};

/** The phase of a run in the status block and for the screen reader; `printed`: the run prints help or version; `tool`: a non-search tool run. */
export function phaseLabel(status: RunStatus, printed: boolean, tool = false): string {
  if (printed && status === 'running') return 'Printing';
  if (tool && status === 'running') return 'Running';
  return LABELS[status];
}

/**
 * The program of a run as the results name it: the one that searched (`searchedProgram`), with the search strategy file that
 * gave it, if one did. While the run has not named it, only the file is said.
 */
export function runProgramText(run: Pick<RunView, 'snapshot' | 'record'>): string {
  const { strategy, prints } = run.snapshot;
  const program = searchedProgram(run);
  const label = program === undefined ? undefined : programById(program).label;
  const file = strategy === undefined || prints !== undefined ? undefined : `search strategy ${strategy.fileName}`;
  if (file === undefined) return label ?? '';
  return label === undefined ? `The program of the ${file}` : `${label} (${file})`;
}

/**
 * How much of its input a tool run has read (`ToolRunView.inputRead`), beside its time. Once it has read every byte it still
 * works (makeblastdb ends its last volume and its files are kept), so the whole input is said to be read, not the run to be at 100%.
 */
export function inputReadWords(percent: number): string {
  return percent < 100 ? `${percent}% of the input read` : 'all of the input read';
}

/** What closing or reloading the tab ends while the run has not finished. */
export function tabWarning(printed: boolean, tool = false): string {
  return `Closing or reloading this tab ends the ${printed || tool ? 'run' : 'search'}`;
}

/**
 * What waits for the engine waits for (runs and the outputs made from runs' archives take it one at a time): the output
 * being made (`Waiting for outfmt 5 of run 3`), else the run that has it (`Waiting for run 3`); undefined when none has it.
 */
export function waitingFor(runs: readonly AnyRunView[], formats: readonly FormatJobView[] | undefined): string | undefined {
  const making = formats?.find((job) => job.startedAt !== undefined);
  if (making !== undefined) return `Waiting for outfmt ${making.value} of run ${making.runNumber}`;
  const run = runs.find((other) => !isTerminal(other.status) && other.status !== 'queued');
  return run === undefined ? undefined : `Waiting for run ${run.snapshot.number}`;
}
