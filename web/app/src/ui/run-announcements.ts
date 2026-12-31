// How each run of the working session ends, told to a screen reader (WA2-AX-03; announcer.ts):
// a failed run with its reason as an alert, a cancelled run, and a completed run with its HSPs
// and subjects. The words are those of the results page ("Run 2 failed: … The run keeps the outputs written
// before the error."). A run whose results the page reads as it completes is told once they are read; the
// status of a run in progress is told by RunStatus, which shows it. Files that could not be checked for changes are told
// with the end of their run, as the results name them.
import { watch, type Ref } from 'vue';
import type { AppState } from '../application/coordinator';
import { noHspReason, unavailableMessage, type ResultsState } from '../application/results';
import { uncheckedFilesMessage } from '../domain/chosen-file';
import { isTerminal, type RunStatus } from '../domain/run';
import { announce } from './announcer';
import { formatCounted } from './format';
import { NO_HSP_TEXT } from './no-hsp-text';

/** "Run 1 completed: 11 HSPs on 8 subjects." from the results read; the page's sentence when there is no HSP. */
function completedText(number: number, results: ResultsState): string {
  const table = results.loaded?.index.table;
  if (table === undefined) return `Run ${number} completed.`;
  if (table.count === 0) {
    const reason = noHspReason(results);
    return `Run ${number} completed: ${reason === undefined ? NO_HSP_TEXT['no-hits'] : NO_HSP_TEXT[reason]}`;
  }
  const subjects = new Set(table.sIdx).size;
  return `Run ${number} completed: ${formatCounted(table.count, 'HSP')} on ${formatCounted(subjects, 'subject')}.`;
}

/** What is told of the end of a run: `text`, and the files of it that could not be checked for changes. */
function endText(text: string, uncheckedFiles: readonly string[] | undefined): string {
  return uncheckedFiles === undefined ? text : `${text} ${uncheckedFilesMessage(uncheckedFiles)}`;
}

export function useRunAnnouncements(app: Readonly<Ref<AppState>>, results: Readonly<Ref<ResultsState>>): void {
  const seen = new Map<string, RunStatus>();
  /** The runs of the page's start are not new: a run first seen later has just been added. */
  let started = false;
  /** The run that completed while the page shows it: told when its results are read. */
  let reading: { readonly runId: string; readonly number: number; readonly uncheckedFiles: readonly string[] | undefined } | undefined;

  function settle(): void {
    if (reading === undefined) return;
    const state = results.value;
    const { runId, number, uncheckedFiles } = reading;
    if (state.runId !== runId) {
      announce(endText(`Run ${number} completed.`, uncheckedFiles));
    } else if (state.phase === 'ready') {
      announce(endText(completedText(number, state), uncheckedFiles));
    } else if (state.phase === 'failed') {
      announce(endText(`Run ${number} completed.`, uncheckedFiles));
      announce(state.message ?? '', 'alert');
    } else {
      return;
    }
    reading = undefined;
  }

  watch(
    () => app.value.runs,
    (runs) => {
      const now = new Set(runs.map((run) => run.snapshot.runId));
      for (const runId of seen.keys()) if (!now.has(runId)) seen.delete(runId);
      for (const run of runs) {
        const { runId, number } = run.snapshot;
        // Those of a session file ended before they came: the message of the file tells them.
        const before = seen.get(runId) ?? (started && !('opened' in run) ? 'queued' : run.status);
        seen.set(runId, run.status);
        if (before === run.status || isTerminal(before) || !isTerminal(run.status)) continue;
        const { uncheckedFiles } = run.record;
        if (run.status === 'failed') announce(endText(unavailableMessage(run), uncheckedFiles), 'alert');
        else if (run.status === 'cancelled') announce(endText(unavailableMessage(run), uncheckedFiles));
        else if (results.value.runId === runId) {
          settle();
          reading = { runId, number, uncheckedFiles };
          settle();
        } else announce(endText(`Run ${number} completed.`, uncheckedFiles));
      }
      started = true;
    },
    { immediate: true },
  );
  watch([() => results.value.runId, () => results.value.phase], settle);
}
