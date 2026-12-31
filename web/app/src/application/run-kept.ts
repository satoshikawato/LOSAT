// What a run keeps (WUX-3 design §5.3): whether it is a tool run, the outputs that it kept, the output of a value served as
// written, and its archive, from which the other formats are made. A leaf of the application: the coordinator and the
// results both read these and import only types of each other here, so that neither module needs the other loaded first
// (PR-2 review round 1, L4: before, coordinator.ts and results.ts imported values of each other).
import { ARCHIVE_STREAM, CUSTOM_OUTPUT, type OutputPlace, type RunOutput } from 'losat/domain';
import { archiveOutput, runOutputs, storedOutputOf, type ArchiveOutput, type OutfmtFields } from '../domain/output-format';
import { flagGiven } from '../domain/result-index';
import { isToolSnapshot, notInSessionFile } from '../domain/run';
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

/** Where a run's -outfmt 11 is (`archiveFileOf`): the output that holds it, or why the run has it no longer. */
type ArchiveFile = { readonly output: ArchiveOutput } | { readonly lost: ArchiveLoss };

/**
 * A run's archive as blast_formatter's input (`archiveOf`): its file, or why blast_formatter cannot read that file, which
 * can be lost too (`lost`).
 */
export type RunArchive = ArchiveFile | { readonly unreadable: string; /** How to get another format all the same. */ readonly remedy: string; readonly lost?: ArchiveLoss };

/** Why nothing is made from a run's archive: it is lost, or blast_formatter cannot read it. */
export type ArchiveProblem = Exclude<RunArchive, { readonly output: unknown }>;

/**
 * Why blast_formatter reads no archive of a PHI-BLAST search (psiblast's `-phi_pattern`): its -outfmt 11 writes
 * PHI-BLAST's round as its outfmt 0 report, and only the rounds after it as archives (NCBI's `PrintPhiResult`, whose list
 * of structured formats, blast_format.cpp:2024-2037, leaves the archive out), so that blast_formatter, NCBI's too, refuses
 * the file ("Invalid input format for BLAST Archive").
 */
const PHI_NO_ARCHIVE = {
  unreadable: "blast_formatter cannot read a PHI-BLAST search's -outfmt 11, which holds the first round as a report and not as an archive",
  remedy: 'run the search again with that -outfmt in Additional options (psiblast writes no 8, 9 or 12 for a PHI-BLAST search)',
};
/** An archive of `-db` names its subjects only: blast_formatter reads their sequences from the database. */
const noDatabase = (number: number, name: string) => ({
  unreadable: `blast_formatter needs the files of the database, and ${notInSessionFile(number, `those of ${name}`)}`,
  remedy: 'run the search again (Edit Search asks for the database)',
});

/**
 * The -outfmt 11 of a run, as written: the output that holds it
 * (`archiveOutput`: the output of an own -outfmt 11, else stream 13), or why it is not stored (`lost`: the storage was
 * full, or the engine could not write it, with where its error is); undefined for a run that is not a completed search
 * with a result, and for one whose archive has no bytes: an engine that writes no archive (stream 13 before line WUX's
 * WUX-3 W1), and a run that searched nothing (-help, -version, -dryrun), have none, and nothing is made from it or said
 * of it (line WUX's D-33-1, 2026-12-09).
 */
function archiveFileOf(run: AnyRunView): ArchiveFile | undefined {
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
 * The archive of a run from which the other formats are made (`archiveFileOf`), or why blast_formatter cannot read it, lost
 * or not: a PHI-BLAST search's (`PHI_NO_ARCHIVE`), or one of a database that a session file only names. The one rule of whether a run's archive can be read (WUX-3 design §5.3):
 * the formats offered (`formatChoices`), the session's archives (`sessionArchiveOf`), the read of one
 * (`Coordinator.getArchiveFile`) and the results screen's text of the subjects past the stored outfmt 0 ask it.
 *
 * The argv tells a PHI-BLAST search: a strategy file (-import_search_strategy) starts none, as psiblast does not take the
 * option and the programs that do refuse a strategy of phiblastp (`import.rs`: `imports_strategies`, `unported_program`).
 */
export function archiveOf(run: AnyRunView): RunArchive | undefined {
  const file = archiveFileOf(run);
  if (file === undefined || isToolRun(run)) return undefined;
  const { argv, number, database } = run.snapshot;
  const unreadable = flagGiven(argv, '-phi_pattern') ? PHI_NO_ARCHIVE : database?.notHeld ? noDatabase(number, database.name) : undefined;
  return unreadable === undefined ? file : { ...unreadable, ...('lost' in file ? file : {}) };
}

/**
 * What -outfmt `value` of a run is had from where it is no kept output (`keptOutputOf`): 11 is the run's file as written,
 * which needs no blast_formatter (`archiveFileOf`), and every other value is made from the archive (`archiveOf`), which
 * also says why a lost file cannot be had. The one rule of `Coordinator.format`, the Outputs and "Download All"
 * (`formatProblem`).
 */
export function formatSourceOf(run: AnyRunView, value: string, fields?: OutfmtFields): RunArchive | undefined {
  const file = storedOutputOf(run.snapshot.argv, value, fields) === ARCHIVE_STREAM ? archiveFileOf(run) : undefined;
  return file !== undefined && 'output' in file ? file : archiveOf(run);
}

/** Why -outfmt `value` of a run cannot be had; undefined where it is kept, or can be made, and for a run with no archive. */
export function formatProblem(run: AnyRunView, value: string, fields?: OutfmtFields): ArchiveProblem | undefined {
  if (keptOutputOf(run, value, fields) !== undefined) return undefined;
  return archiveProblem(formatSourceOf(run, value, fields));
}

/** What keeps `archive` from being read, if anything does. */
export function archiveProblem(archive: RunArchive | undefined): ArchiveProblem | undefined {
  return archive === undefined || 'output' in archive ? undefined : archive;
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
