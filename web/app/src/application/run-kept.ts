// What a run keeps (WUX-3 design §5.3): whether it is a tool run, the outputs that it kept, the output of a value served as
// written, and its archive, from which the other formats are made. A leaf of the application: the coordinator and the
// results both read these and import only types of each other here, so that neither module needs the other loaded first
// (PR-2 review round 1, L4: before, coordinator.ts and results.ts imported values of each other).
import { ARCHIVE_STREAM, CUSTOM_OUTPUT, type OutputPlace, type RunOutput } from 'losat/domain';
import { archiveOutput, runOutputs, storedOutputOf, type ArchiveOutput, type OutfmtFields } from '../domain/output-format';
import { isToolSnapshot } from '../domain/run';
import type { ArchiveLoss } from '../ports/data';
import type { AnyRunView, ToolRunView } from './coordinator';

export function isToolRun(run: AnyRunView): run is ToolRunView {
  return isToolSnapshot(run.snapshot);
}

/**
 * Where the error of the output `output` of a run is when the run could not write it, as the engine said
 * (`ResultSetRef.failed`); undefined where the run wrote it, or has no result.
 */
export function failedOutput(run: AnyRunView, output: RunOutput): OutputPlace | undefined {
  if (isToolRun(run)) return undefined;
  return run.result?.failed.find((failed) => failed.output === output)?.error;
}

/** A run's archive (`archiveOf`): the output that holds it, or why the run has it no longer. */
export type RunArchive = { readonly output: ArchiveOutput } | { readonly lost: ArchiveLoss };

/**
 * The archive of a run, the BLAST archive from which the other formats are made: the output that holds it
 * (`archiveOutput`: the output of an own -outfmt 11, else stream 13), or why it is not stored (`lost`: the storage was
 * full, or the engine could not write it, with where its error is); undefined for a run that is not a completed search
 * with a result, and for one whose archive has no bytes: an engine that writes no archive (stream 13 before line WUX's
 * WUX-3 W1), and a run that searched nothing (-help, -version, -dryrun), have none, and nothing is made from it or said
 * of it (line WUX's D-33-1, 2026-12-09). The one rule of whether a run's archive can be read (WUX-3 design §5.3): the
 * formats offered (`formatChoices`), the session's archives (`sessionArchiveOf`) and the read of one
 * (`Coordinator.getArchiveFile`) ask it, and a lost archive is not read.
 */
export function archiveOf(run: AnyRunView): RunArchive | undefined {
  if (isToolRun(run) || run.status !== 'completed' || run.result === undefined) return undefined;
  const output = archiveOutput(run.snapshot.argv);
  if (output === CUSTOM_OUTPUT) {
    // The output of an own -outfmt 11 that the run could not write is reported as the run's outputs are (`failed`).
    const error = failedOutput(run, CUSTOM_OUTPUT);
    if (error !== undefined) return { lost: { reason: 'failed', error } };
    return (run.result.byteLengths[CUSTOM_OUTPUT] ?? 0) > 0 ? { output } : undefined;
  }
  if (run.result.archiveLost !== undefined) return { lost: run.result.archiveLost };
  return (run.result.archiveByteLength ?? 0) > 0 ? { output } : undefined;
}

/**
 * The outputs that a run kept: for a completed run those that its argv writes and the engine wrote, for a failed run
 * the output that the CLI's run of the argv leaves before its error, from which the engine dropped the others (place
 * `run`, ABI v2 §5). None for a run that kept none (`RunView.result`).
 */
export function keptOutputs(run: AnyRunView): readonly RunOutput[] {
  if (isToolRun(run)) return [];
  return run.result === undefined ? [] : runOutputs(run.snapshot.argv).filter((output) => failedOutput(run, output) !== 'run');
}

/**
 * The kept output (`keptOutputs`) that is -outfmt `value` of a run (`storedOutputOf`: 0, 6 and 7 without words, the run's
 * own -outfmt value), served without its archive; undefined for 11 and for a value made from the archive (`archiveOf`),
 * and for an output that a failed run did not keep. The one rule of what is served as stored: `Coordinator.format`, the
 * Outputs and "Download All" ask it, with the columns that the engine knows (`fields`, its *describe* of the run's program,
 * `AppState.outfmts`) where it is read.
 */
export function keptOutputOf(run: AnyRunView, value: string, fields?: OutfmtFields): RunOutput | undefined {
  if (isToolRun(run)) return undefined;
  const stored = storedOutputOf(run.snapshot.argv, value, fields);
  return stored !== undefined && stored !== ARCHIVE_STREAM && keptOutputs(run).includes(stored) ? stored : undefined;
}

/** Whether a kept output of the run has bytes: an empty file is nothing that the run wrote before its error. */
export function keptOutputsWritten(run: AnyRunView): boolean {
  if (isToolRun(run)) return false;
  return keptOutputs(run).some((output) => (run.result?.byteLengths[output] ?? 0) > 0);
}
