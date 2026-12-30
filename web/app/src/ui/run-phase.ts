// The words of a run that has not finished (RunStatus.vue). A run that prints the command line's help or version in place of a
// search (`RunSnapshot.prints`, line WQA's D14) runs no search, so its status says "Printing" and its warning "the run" (line
// WQA's D20 round 3, 2026-11-23).
import type { AnyRunView, AppState, FormatJobView, LettersJobView, RunView } from '../application/coordinator';
import type { EngineDownloadProgress } from 'losat/ports';
import { programById } from '../domain/programs';
import { isTerminal, searchedProgram, type RunStatus } from '../domain/run';
import { formatBytes } from './format';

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

/** What a run waits for whose engine has ended before its files were read again (`RunRecord.fileWait`), else undefined. */
export function filesWaiting(run: AnyRunView): string | undefined {
  const { fileWait } = run.record;
  return fileWait !== undefined && fileWait.to === undefined && !isTerminal(run.status) ? 'Checking the files for changes' : undefined;
}

/**
 * How much of its input a tool run has read (`ToolRunView.inputRead`), beside its time. Once it has read every byte it still
 * works (makeblastdb ends its last volume and its files are kept), so the whole input is said to be read, not the run to be at 100%.
 */
export function inputReadWords(percent: number): string {
  return percent < 100 ? `${percent}% of the input read` : 'all of the input read';
}

/** What a screen reader is told once of a download of the engine; the words on the screen go on with how much came. */
export const DOWNLOADING_ENGINE = 'Downloading the engine';

/**
 * How much came of the engine's files (compressed, as they download), and of how much where the server says it; and that
 * the rest was asked again, while nothing comes of it.
 */
export function engineDownloadWords({ bytes, total, askedAgain }: EngineDownloadProgress): string {
  const came = bytes === 0 ? 'no data yet' : `${formatBytes(bytes)}${total === undefined ? '' : ` of ${formatBytes(total)}`}`;
  return `${DOWNLOADING_ENGINE}: ${came}${askedAgain ? ', asked again' : ''}`;
}

/** What closing or reloading the tab ends while the run has not finished. */
export function tabWarning(printed: boolean, tool = false): string {
  return `Closing or reloading this tab ends the ${printed || tool ? 'run' : 'search'}`;
}

/**
 * What waits for the engine waits for (runs, the outputs made from runs' archives, the letters read from runs' databases
 * and the self-test take it one at a time): the self-test, the output being made (`Waiting for outfmt 5 of run 3`), or the
 * alignments that the results screen shows of a run past its stored outfmt 0 (`Waiting for the alignments of run 3`,
 * `FormatJobView.alignments`), the letters being read (`Waiting for the sequences of run 3`), else the run that has it
 * (`Waiting for run 3`); undefined when none has it.
 */
export function waitingFor(
  runs: readonly AnyRunView[],
  formats: readonly FormatJobView[] | undefined,
  letters: readonly LettersJobView[] | undefined,
  selfTest?: AppState['selfTest'],
): string | undefined {
  if (selfTest !== undefined) return 'Waiting for the self-test';
  const making = formats?.find((job) => job.startedAt !== undefined);
  if (making?.alignments === true) return `Waiting for the alignments of run ${making.runNumber}`;
  if (making !== undefined) return `Waiting for outfmt ${making.value} of run ${making.runNumber}`;
  const reading = letters?.find((job) => job.startedAt !== undefined);
  if (reading !== undefined) return `Waiting for the sequences of run ${reading.runNumber}`;
  const run = runs.find((other) => !isTerminal(other.status) && other.status !== 'queued');
  return run === undefined ? undefined : `Waiting for run ${run.snapshot.number}`;
}

/**
 * What `Make database` waits for (MakeDatabase.vue), else undefined ("Making the database…"): what has the engine
 * (`waitingFor`) while the job's run is queued, and also from the press, before the job has a run, since a run asked for while
 * anything has the engine is queued (`Coordinator.enqueueTool`). The job has its run from the step that queues it (`onQueued`),
 * so what has the engine before is never its own run. Once its run has the engine, it waits for nothing.
 */
export function makeDatabaseWaiting(
  job: { readonly runId?: string; readonly queued?: true },
  app: Pick<AppState, 'runs' | 'formats' | 'letters' | 'selfTest'>,
): string | undefined {
  if (job.queued !== true && job.runId !== undefined) return undefined;
  const words = waitingFor(app.runs, app.formats, app.letters, app.selfTest);
  return job.queued === true ? (words ?? 'Waiting') : words;
}

/**
 * What the alignments that the results screen makes of run `runId` past its stored outfmt 0 (`FormatJobView.alignments`)
 * wait for while their job is in the queue (`waitingFor`; `Waiting` while nothing has the engine yet); undefined while
 * the job has the engine, and when it is not asked.
 */
export function alignmentsWaiting(runId: string, app: Pick<AppState, 'runs' | 'formats' | 'letters' | 'selfTest'>): string | undefined {
  const job = app.formats?.find((each) => each.alignments === true && each.runId === runId);
  if (job === undefined || job.startedAt !== undefined) return undefined;
  return waitingFor(app.runs, app.formats, app.letters, app.selfTest) ?? 'Waiting';
}
