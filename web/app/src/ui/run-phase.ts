// The words of a run that has not finished (RunStatus.vue). A run that prints the command line's help or version in place of a
// search (`RunSnapshot.prints`, line WQA's D14) runs no search, so its status says "Printing" and its warning "the run" (line
// WQA's D20 round 3, 2026-11-23).
import type { AnyRunView, FormatJobView, LettersJobView } from '../application/coordinator';
import { isTerminal, type RunStatus } from '../domain/run';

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

/** What closing or reloading the tab ends while the run has not finished. */
export function tabWarning(printed: boolean, tool = false): string {
  return `Closing or reloading this tab ends the ${printed || tool ? 'run' : 'search'}`;
}

/**
 * What waits for the engine waits for (runs, the outputs made from runs' archives and the letters read from runs'
 * databases take it one at a time): the output being made (`Waiting for outfmt 5 of run 3`), or the alignments that the
 * results screen shows of a run past its stored outfmt 0 (`Waiting for the alignments of run 3`,
 * `FormatJobView.alignments`), the letters being read (`Waiting for the sequences of run 3`), else the run that has it
 * (`Waiting for run 3`); undefined when none has it.
 */
export function waitingFor(
  runs: readonly AnyRunView[],
  formats: readonly FormatJobView[] | undefined,
  letters: readonly LettersJobView[] | undefined,
): string | undefined {
  const making = formats?.find((job) => job.startedAt !== undefined);
  if (making?.alignments === true) return `Waiting for the alignments of run ${making.runNumber}`;
  if (making !== undefined) return `Waiting for outfmt ${making.value} of run ${making.runNumber}`;
  const reading = letters?.find((job) => job.startedAt !== undefined);
  if (reading !== undefined) return `Waiting for the sequences of run ${reading.runNumber}`;
  const run = runs.find((other) => !isTerminal(other.status) && other.status !== 'queued');
  return run === undefined ? undefined : `Waiting for run ${run.snapshot.number}`;
}

/**
 * What the alignments that the results screen makes of run `runId` past its stored outfmt 0 (`FormatJobView.alignments`)
 * wait for while their job is in the queue (`waitingFor`; `Waiting` while nothing has the engine yet); undefined while
 * the job has the engine, and when it is not asked.
 */
export function alignmentsWaiting(
  runId: string,
  runs: readonly AnyRunView[],
  formats: readonly FormatJobView[] | undefined,
  letters: readonly LettersJobView[] | undefined,
): string | undefined {
  const job = formats?.find((each) => each.alignments === true && each.runId === runId);
  if (job === undefined || job.startedAt !== undefined) return undefined;
  return waitingFor(runs, formats, letters) ?? 'Waiting';
}
