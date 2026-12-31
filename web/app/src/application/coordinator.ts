// Application coordinator (plan §5.5): one active run, a FIFO queue, and the run state
// machine  queued -> preparing -> running -> finalizing -> completed | cancelled | failed.
//
// Ordering rule for cancel versus commit: a run can be cancelled until it ends. A cancel while it
// is `finalizing` ends the wait for its results, which are deleted if they come later: a Data
// worker that stopped answering kept such a run "Organizing results" for good, with no Cancel
// (line WQA's sweep, D2, 2026-11-19). When the Data worker ends, the active run ends at once,
// with its search: it could not keep its results (the review of D2, L2). A cancel (or that end) while the run's outputs
// are staged ends it at once too, before the Data worker answers; outputs staged later are dropped (D30, 2026-11-27).
//
// Inputs go through the data layer (plan §5.4): each input becomes a source, the source
// gets a record table (a dataset revision), and the run snapshot holds the bytes of the
// included records with their IDs and lengths, which the engine checks at `register`.
import {
  ARCHIVE_STREAM,
  countsEnds,
  failureText,
  recordKeys,
  WINDOW_MASKER_FLAG,
  WINDOW_MASKER_TAXID_FLAG,
  type CountsFile,
  type DirectoryFile,
  type FastaReader,
  type FileBlocks,
  type InputRole,
  type PrintedKind,
  type ProgramId,
  runFileOption,
  toError,
  type RunFile,
  type RunOutput,
  type SequenceKind,
  type StoredOutput,
  type ToolDescription,
} from 'losat/domain';
import {
  isUnavailable,
  RunCancelledError,
  runFilesOf,
  runOutputFailedOf,
  RunFileChangedError,
  type EngineDownloadProgress,
  type EngineGateway,
  type EngineInput,
  type EnginePhase,
  type HspRecord,
  type ProgramDescription,
  type StartResult,
  type ToolEngine,
  type ToolInputShare,
  type ToolRunOptions,
  type ToolValidation,
  type ValidationResult,
} from 'losat/ports';
import { buildArgv, commandWords, madeCommandWords, optionValue, runTask, type CommandEnv, type CommandInputs } from '../domain/argv';
import { ChangedFileError, changedFileMessage } from '../domain/chosen-file';
import { countsName, parseTaxid, type CountsOrigin } from '../domain/counts';
import {
  archiveFileName,
  archiveMediaType,
  formatFileName,
  formatMediaType,
  inputFileName,
  outputFileName,
  outputMediaType,
  printedFileName,
  printedFileType,
  runFileName,
  runStreams,
  storedOutputOf,
  type ProgramOutfmts,
} from '../domain/output-format';
import {
  isTerminal,
  noSequences,
  notInSessionFile,
  type CountsSnapshot,
  type DatabaseSnapshot,
  type InputPart,
  type InputSnapshot,
  type NamedFileSnapshot,
  type OptionFileSnapshot,
  type QueryFileSnapshot,
  type RunRecord,
  type RunSnapshot,
  type RunStatus,
  type SuppliedInputs,
  type ToolFileOrigin,
  type ToolOutputEntry,
  type ToolRunRecord,
  type ToolRunSnapshot,
  searchedProgram,
} from '../domain/run';
import { databaseFilesHaveIds, primaryBlastDb } from '../domain/blast-db';
import {
  DATABASE_INFO_BYTES,
  databaseAliasPrefix,
  databaseArgv,
  databaseFiles,
  databaseOutputLimit,
  infoArgv,
  infoVolumes,
  volumeStartArgv,
  volumeStartFiles,
  volumeStarts,
  type DatabaseRun,
  type DatabaseSequences,
  type MadeFile,
} from '../domain/database-letters';
import { programOfReport } from '../domain/programs';
import { tarArchive } from '../domain/tar';
import { negativeList } from '../domain/made-seqids';
import {
  alignmentsFormatterArgv,
  handedOverRunFiles,
  isCountsOutputFile,
  madeFormatterArgv,
  maskDataName,
  runFileNames,
  seqIdsFormatterArgv,
  toolFileOptionLabel,
  toolInputNames,
} from '../domain/tool-argv';
import { toolOutputDownloadName, toolOutputFileName, type ToolId, type ToolStage } from '../domain/tools';
import type { CountsLocks } from '../ports/counts';
import type { SavedRun } from '../domain/saved-session-runs';
import { untilAborted } from '../domain/until-aborted';
import type { DataGateway, KeptRun, ResultSetRef, RunInput, StorageInfo, StoredToolFile, ToolOutputsSummary } from '../ports/data';
import type { Downloader } from '../ports/download';
import { failureSentence } from './availability';
import { CONFFILE_FLAG, registryName, STRATEGY_FLAG, strategyName, unreadableFile } from './conffile';
import { BlastdbcmdRefusal, BlastdbcmdTooLarge, readDatabaseRuns, type DatabaseOutput } from './database-reading';
import { archiveOf, formatSourceOf, isToolRun, keptOutputOf, type ArchiveProblem, type RunArchive } from './run-kept';
import type { SessionFiles } from './session-files';
import { Store } from './store';
import { ToolStorageSink } from './tool-storage-sink';

/** Files made for a blastdbcmd (`databaseFiles`, `volumeStartFiles`), as files of its directory. */
const madeFiles = (made: readonly MadeFile[]): DirectoryFile[] => made.map(({ name, bytes }) => ({ name, file: new Blob([bytes]) }));

/**
 * One input of a search: dataset revisions of the data layer (the search form's sources,
 * already indexed, plan §5.4) with the name passed as -query / -subject, whose sources the
 * caller keeps until enqueueAll returns; or pasted text or a file, which the coordinator
 * indexes itself. A run keeps its input in its snapshot (bytes and records), not its sources.
 */
export type SequenceInput =
  | {
      readonly dataset: {
        /** The user's file name, for the user's file as given (no `from`); a made input has none: the coordinator names it. */
        readonly name?: string;
        /** The name that a compressed file has when it is decompressed (`InputSnapshot.plainName`). */
        readonly plainName?: string;
        readonly revisionIds: readonly string[];
        /** What a file that LOSAT makes (pasted text, several files, a file with records left out) is made of. */
        readonly from?: readonly InputPart[];
      };
    }
  | { readonly text: string }
  | { readonly file: File };

export interface SearchRequest {
  readonly program: ProgramId;
  /** FASTA query input (`-query`); omitted when using a PSSM/MSA file query (`queryFile`). */
  readonly query?: SequenceInput;
  /** File-based query metadata (`-in_pssm` or `-in_msa`); when present, `query` is omitted and `files` mounts the query file. */
  readonly queryFile?: QueryFileSnapshot;
  /** Metadata of the files of the program's own options (`-phi_pattern`), which `files` mounts. */
  readonly optionFiles?: readonly OptionFileSnapshot[];
  /** FASTA subject input (`-subject`); omitted when searching a local BLAST database (`database`). */
  readonly subject?: SequenceInput;
  /** Local BLAST database metadata (`-db`); when present, `subject` is omitted and `files` mounts the database folder. */
  readonly database?: DatabaseSnapshot;
  /** Local repeats database metadata for BLASTN `-filtering_db`. */
  readonly filteringDb?: DatabaseSnapshot;
  /** Read-only run directory files mounted into WASI `/work` (database volumes, taxonomy files, filter lists, repeats DB). */
  readonly files?: readonly DirectoryFile[];
  readonly parameters: ReadonlyArray<readonly [string, string | true]>;
  /** Words of other options, after the parameters ("Additional options", ArgvInput.extra). */
  readonly extra?: readonly string[];
  readonly requestedThreads: number | 'auto';
  /** The run's name (NCBI's "Job Title"); the snapshot keeps it trimmed, or not at all when empty. */
  readonly title?: string;
  /**
   * The counts file of the search (BLASTN): the file that the parameters' `-window_masker_db` names,
   * which the run reads under that name, or the file kept for the `-window_masker_taxid` (line WW2),
   * which it reads under the name that the engine looks for (domain/counts.ts).
   */
  readonly windowMasker?: File;
  /** Where the counts of a taxonomy ID came from; the run records it. */
  readonly windowMaskerOrigin?: CountsOrigin;
  /**
   * The file chosen for the argv's `-conffile` (Additional options; line RG E1w-3b): read once when
   * the runs are queued (once for the requests of a group that share it), the run reads its bytes under
   * the name that the engine's start reads of the argv. Not used by an argv without `-conffile`.
   */
  readonly conffile?: File;
  /** The file chosen for the argv's `-import_search_strategy`, read in the same way under the name that the argv gives. */
  readonly strategy?: File;
  /** The user's file that the page read `strategy` from: it is compared with it beside the run, as a FASTA file is. None for a copy without one. */
  readonly strategyOnDisk?: File;
  /** What `strategy` supplies of `query`, `subject` or `database`, and the program that searches and reads them. */
  readonly supplied?: SuppliedInputs;
}

export interface ToolDirectoryFile {
  readonly name: string;
  readonly file: Blob;
  /** What the page read of `file` (`DirectoryFile.blocks`), a file of the user's: a run that finds another file fails with a ChangedFileError. */
  readonly blocks?: FileBlocks;
  /** Set for a file of the user's that could not be read for `blocks`: the run's results say so (`RunRecord.uncheckedFiles`). */
  readonly unchecked?: true;
  /** The dataset revisions that the page made `file` of: the run fails likewise where their files are others now. */
  readonly madeOf?: readonly string[];
  readonly origin: ToolFileOrigin;
}

export interface ToolRequest {
  readonly tool: ToolId;
  readonly stage: ToolStage;
  readonly argv: readonly string[];
  readonly directory: readonly ToolDirectoryFile[];
  /**
   * The `BLASTDB` of the run's command (`ToolRunSnapshot.blastdb`): for Format Archive on the archive of a search of this
   * session, the search's (`Coordinator.archiveReadsOf`), as a format made from that archive has it.
   */
  readonly blastdb?: string;
  readonly prints?: PrintedKind;
  /** A masking run's `-outfmt` default from `-xmlhelp` (`maskOutfmtDefault`); the run keeps it for its mask data. */
  readonly outfmtDefault?: string;
  /** OPFS-backed inflated session file tokens read by this run (directly or inside combined_input.fa). */
  readonly sessionTokens?: readonly string[];
}

export interface SearchRunView {
  readonly snapshot: RunSnapshot;
  readonly status: RunStatus;
  readonly record: RunRecord;
  /** How much came of the engine's files that the run waits for; none once it has them. */
  readonly engineDownload?: EngineDownloadProgress | undefined;
  readonly result?: ResultSetRef;
  /** The session file that it was opened from. */
  readonly opened?: OpenedFrom;
}

export interface OpenedFrom {
  readonly name: string;
  /** When the file was saved. */
  readonly savedAt: number;
}

/** A run of a session file whose outputs the Data worker has taken (`Coordinator.addOpened`). */
export type OpenedRun = Pick<SavedRun, 'snapshot' | 'record' | 'conffile'> & { readonly result: ResultSetRef };

export interface ToolRunView {
  readonly snapshot: ToolRunSnapshot;
  readonly status: RunStatus;
  readonly record: ToolRunRecord;
  /** The share of the bytes of its input that the run has read, in whole percent; none for a run that has no true one (`toolInputNames`). */
  readonly inputRead?: number;
  /** As a search's (`SearchRunView.engineDownload`). */
  readonly engineDownload?: EngineDownloadProgress | undefined;
  readonly result?: undefined;
}

export type AnyRunView = SearchRunView | ToolRunView;
export type RunView = SearchRunView;

/** A counts file produced in this session by WindowMasker (`-mk_counts` or `-convert`), offered to Mask and Convert. */
export interface SessionCountsEntry {
  readonly runId: string;
  readonly runNumber: number;
  readonly key: string;
  readonly name: string;
  readonly size: number;
}

/** The BLAST database that a makeblastdb run made, for "Use as Database (-db)" and "Use as Repeats database (-filtering_db)". */
export interface MadeDatabase {
  /** The molecule type of the run's database (its alias file's, or else its volume's). */
  readonly kind: SequenceKind;
  /** Every file that the run made, as the folder of the database that a search opens. */
  readonly files: readonly File[];
  /**
   * Each file's path under the folder named for its run (`run2/db.nin`, `run2/sub/dir/db.nin`): the databases of two
   * runs, as `-db` and as `-filtering_db` of one search, never share a name in its run directory.
   */
  readonly names: readonly string[];
  /** The number of the run that made the database (`run2` -> 2): the search's Run details name it ("made by run 2"). */
  readonly runNumber: number;
}

/** The folder of a search's run directory that holds the database made by run `number` (`run2`). */
export function madeDatabaseFolder(number: number): string {
  return `run${number}`;
}

/** The mask data of a masking run, for makeblastdb's `-mask_data` ("Use as -mask_data in makeblastdb"). */
export interface MaskDataHandover {
  readonly file: File;
  /** The name of the file in makeblastdb's run directory (`maskDataName`). */
  readonly name: string;
  readonly origin: ToolFileOrigin;
}

/**
 * The BLAST archive of a completed search of this session, offered to Format Archive (`blast_formatter`): the run and the
 * archive's name (`archiveFileName`). It names no output: the read (`Coordinator.getArchiveFile`) asks `archiveOf` which
 * output holds the archive.
 */
export interface SessionArchiveEntry {
  readonly runId: string;
  readonly runNumber: number;
  /** The program that searched (`searchedProgram`); undefined where nothing tells it. */
  readonly program: ProgramId | undefined;
  readonly name: string;
}

/**
 * What the engine says of the -outfmt of the program that searched in `run` (`searchedProgram`), once it is read. While nothing
 * tells that program, or for a run that named none, the argv's program stands for it.
 */
export function outfmtsOfRun(outfmts: AppState['outfmts'], run: RunView): ProgramOutfmts | undefined {
  return outfmts?.[searchedProgram(run) ?? run.snapshot.program];
}

/** The bytes of a report in which `programOfReport` looks for the program: past the head of a page of -html. */
const REPORT_START_BYTES = 1024;

/**
 * What blast_formatter is given beside the archive of a search (WUX-3 design §5.2), under the names that the search gave
 * them: the files given to the search that it keeps for its archive (its database, filter lists, -filtering_db, a PSSM or
 * MSA query) and its registry file under its -conffile name, and the search's `BLASTDB` (`Coordinator.archiveReadsOf`).
 * The Download's blastdbcmd reads the search's database with them too (`Coordinator.lettersTurn`).
 */
export interface ArchiveReads {
  readonly files: readonly DirectoryFile[];
  readonly blastdb?: string;
  /** The name of the registry file among `files`: the search's -conffile, which a blastdbcmd on them names as the search did. */
  readonly conffile?: string;
}

/** The archive of `run` as Format Archive's archive: a completed search whose archive blast_formatter can read (`archiveOf`). */
export function sessionArchiveOf(run: AnyRunView): SessionArchiveEntry | undefined {
  if (isToolRun(run)) return undefined;
  const archive = archiveOf(run);
  // A lost archive is not offered, as a failed output is not (WUX-3 design §5.3), nor one that blast_formatter cannot read.
  if (archive === undefined || !('output' in archive)) return undefined;
  const { runId, number } = run.snapshot;
  return { runId, runNumber: number, program: searchedProgram(run), name: archiveFileName(run.snapshot) };
}

/**
 * What `Coordinator.format` serves for an -outfmt value of a search (WUX-3 design §5.3): one of the run's stored outputs
 * (0, 6, 7, its own -outfmt, or its archive for 11), or an output that blast_formatter made from the run's archive.
 */
export type FormatServed = { readonly kind: 'stored'; readonly output: StoredOutput } | MadeOutput;

/** An output made by blast_formatter from a run's archive, kept with the run (`DataGateway.openToolRun`'s `madeFrom`). */
export interface MadeOutput {
  readonly kind: 'made';
  /** The tool run that holds its outputs in the data layer (`readToolOutputRange`, `getToolOutputFile`). */
  readonly id: string;
  /** The steps of its command (`madeCommandWords`): the run's command that writes the archive, then blast_formatter's. */
  readonly command: readonly (readonly string[])[];
  /** The size of blast_formatter's standard output: the output, unless it went to files (`files`). */
  readonly stdoutSize: number;
  /** The files that blast_formatter wrote: for 13 and 14 (`-out results`), the one ZIP file of them that the engine gives, `results.zip`. */
  readonly files: readonly StoredToolFile[];
  /**
   * Of the outfmt 0 text of every subject (`Coordinator.alignments`) of a run with a negative list: blast_formatter's rows
   * of each HSP's subject Seq-ids from the same archive (`seqIdsFormatterArgv`, domain/made-seqids.ts), the tool run that
   * holds them and the size of its standard output. Absent without a list, or where blast_formatter refused them.
   */
  readonly seqIds?: { readonly id: string; readonly stdoutSize: number };
}

/** The `BLASTDB=<folders>` of a run's commands (`commandWords`, `madeCommandWords`), where its database has one. */
export function runCommandEnv(snapshot: RunSnapshot): CommandEnv | undefined {
  return snapshot.database?.blastdbEnv ? { blastdb: snapshot.database.blastdbEnv } : undefined;
}

/** A run's inputs as its commands know them (`CommandInputs`): what each holds, and a compressed one's name decompressed. */
export function runCommandInputs(snapshot: RunSnapshot): CommandInputs {
  return { query: snapshot.query, subject: snapshot.subject };
}

/**
 * The steps of the `Command:` line of an output of a run (WUX-3 design §5.4), each the words of one command; the shell
 * runs each after the one before has succeeded (` && `): the one command of a stored output (`commandWords`, with the
 * run's `BLASTDB=`), or the two of a made one (`MadeOutput.command`: the run's command that writes its archive, then
 * blast_formatter's). Run details shows the run's own command alone (`ownRunOutput`).
 */
export function formatCommand(snapshot: RunSnapshot, served: FormatServed): readonly (readonly string[])[] {
  return served.kind === 'made' ? served.command : [commandWords(snapshot.argv, served.output, runCommandEnv(snapshot), runCommandInputs(snapshot))];
}

/**
 * blast_formatter's argv that makes -outfmt `value` of a run from its archive (`madeFormatterArgv`, on the archive's name,
 * `archiveFileName`), and the steps of the command of that output (`madeCommandWords`). The one builder of both: the make
 * (`Coordinator.format`) runs this argv, and the Outputs show this command before the output is made.
 */
export function madeFormat(
  snapshot: RunSnapshot,
  value: string,
  description: ToolDescription,
): { readonly argv: readonly string[]; readonly command: readonly (readonly string[])[] } {
  const archiveName = archiveFileName(snapshot);
  const argv = madeFormatterArgv(snapshot.argv, archiveName, value, description, snapshot.conffile?.name);
  return { argv, command: madeCommandWords(snapshot.argv, archiveName, argv, runCommandEnv(snapshot), runCommandInputs(snapshot)) };
}

/**
 * blast_formatter's argv that makes the outfmt 0 text of every subject of a run from its archive, from which the results
 * screen reads the headings and alignments that the run's stored outfmt 0 does not hold (`Coordinator.alignments`,
 * `alignmentsFormatterArgv`: `-num_alignments alignments`), and the steps of its command, as `madeFormat`.
 */
export function madeAlignments(
  snapshot: RunSnapshot,
  alignments: number,
  description: ToolDescription,
): { readonly argv: readonly string[]; readonly command: readonly (readonly string[])[] } {
  const archiveName = archiveFileName(snapshot);
  const argv = alignmentsFormatterArgv(snapshot.argv, archiveName, alignments, description, snapshot.conffile?.name);
  return { argv, command: madeCommandWords(snapshot.argv, archiveName, argv, runCommandEnv(snapshot), runCommandInputs(snapshot)) };
}

/**
 * Why nothing is made from a run's archive (`Coordinator.format`, `Coordinator.alignments`): the run has no outputs, keeps
 * no archive or lost it, or blast_formatter refused (its words on standard error). It is the run's answer: asking again
 * gives it again, and runs no tool. A cancel or a failure of the page's side is none: a later request makes it again.
 */
export class NotMadeError extends Error {}

/** The stored archive of a run (`of`: `archiveOf`, or `formatSourceOf` a value), or why it cannot be read (`NotMadeError`): the one check of `getArchiveFile`, `format` and `alignments`. */
function storedArchive(
  view: SearchRunView | undefined,
  of: (run: SearchRunView) => RunArchive | undefined = archiveOf,
): Exclude<RunArchive, ArchiveProblem> | NotMadeError {
  if (view?.result === undefined) return new NotMadeError('run has no outputs');
  const archive = of(view);
  if (archive === undefined) return new NotMadeError(`run ${view.snapshot.number} keeps no archive`);
  if ('lost' in archive) return new NotMadeError(`the archive of run ${view.snapshot.number} is not stored`);
  if ('unreadable' in archive) return new NotMadeError(archive.unreadable);
  return archive;
}

/**
 * An output being made from a run's archive (`Coordinator.format`), in the queue of the runs or making: the run, the
 * -outfmt value, and when it started (`startedAt`, while it has the engine). The Outputs and "Download All" show it
 * (`Formatting outfmt 5…`, `Waiting for run N`), and a run that waits for it says so.
 */
export interface FormatJobView {
  readonly runId: string;
  readonly runNumber: number;
  readonly value: string;
  readonly startedAt?: number;
  /**
   * The outfmt 0 text from which the results screen reads the headings and alignments of the subjects that the run's
   * stored outfmt 0 does not hold (`Coordinator.alignments`): none of the run's outputs, so the Outputs and "Download
   * All" leave it out; a run that waits for it says so (`Waiting for the alignments of run N`).
   */
  readonly alignments?: true;
}

/**
 * Which job of `AppState.formats` a cancel ends (`Coordinator.cancelFormat`): an output of the run (its -outfmt value), or
 * the results screen's outfmt 0 text of the run (`alignments`), as `FormatJobView` shows it.
 */
export type FormatJobKey = Pick<FormatJobView, 'runId' | 'value' | 'alignments'>;

/**
 * A turn of the engine for the letters of runs' databases (`Coordinator.lettersTurn`), waiting for the engine or having
 * it: the run whose database is read, and when it got the engine (`startedAt`).
 */
export interface LettersJobView {
  readonly runId: string;
  readonly runNumber: number;
  readonly startedAt?: number;
}

/** The engine, kept for the letters of runs' databases (`Coordinator.lettersTurn`). */
export interface LettersTurn {
  /**
   * Reads the sequences of `runs` (domain/database-letters.ts, of one database) from the database of the completed `-db` run
   * `runId`, which may be another one each time, by blastdbcmd (application/database-reading.ts, `readDatabaseRuns`): for each
   * run in turn, the letters of its `wanted` and its sequences' titles. One reading at a time.
   */
  read(runId: string, runs: readonly DatabaseRun[]): AsyncIterable<DatabaseSequences>;
  /** Gives the engine back to the queue, once a blastdbcmd that runs is stopped. */
  end(): void;
}

/** What `Coordinator.formatted` knows of -outfmt `value` of a run without making it: served, refused, or not made yet. */
export type FormatKnown = FormatServed | { readonly kind: 'refused'; readonly error: unknown };

export interface AppState {
  readonly runs: readonly AnyRunView[];
  /** Temporary storage in use, shown without blocking any action (plan §5.6). */
  readonly storage?: StorageInfo;
  /** The outputs being made from runs' archives (`format`), in the order of the queue; none when nothing is made. */
  readonly formats?: readonly FormatJobView[];
  /** The self-test has the engine (`withEngine`), and a run waits for it meanwhile. `running` as for a run: the engine has started a search of it. */
  readonly selfTest?: Extract<RunStatus, 'preparing' | 'running'> | undefined;
  /** The turns of the engine for letters from runs' databases (`lettersTurn`), in the order they were asked; none when nothing is read. */
  readonly letters?: readonly LettersJobView[];
  /**
   * What the engine's *describe* of each program says of its -outfmt (`ProgramOutfmts`: its numbers, its columns, whether
   * it reads `delim=`), once read: recorded from the describe that queueing a run asks (`taskOfArgv`) or that the Outputs
   * ask (`programOutfmts`). The Outputs' formats and Columns read it, and the words of an -outfmt value are read with its
   * columns (`outfmtWords`), so that a word that names no column is no column, as the engine writes none (PR #2072 review
   * round 3); a program's is undefined until then.
   */
  readonly outfmts?: Readonly<Partial<Record<ProgramId, ProgramOutfmts>>>;
}

export interface CoordinatorDeps {
  readonly engine: EngineGateway & Partial<ToolEngine>;
  readonly data: DataGateway;
  readonly downloader: Pick<Downloader, 'save' | 'saveBlob'>;
  readonly now: () => number;
  readonly newRunId: () => string;
  /** The lower-case hex SHA-256 of bytes (the package's `sha256Hex`), for the registry file of a snapshot. */
  readonly digest: (bytes: Uint8Array) => Promise<string>;
  /** Settles when the Data worker could not start or ended, with the error of its calls from then on. */
  readonly dataWorkerEnded?: Promise<Error>;
  /** Runtime path and build identifier recorded on completed/failed tool runs. */
  readonly toolRuntime?: { readonly path: 'serial' | 'fake'; readonly engineBuild: string };
  /** Shared holder tracker for inflated session files used by WindowMasker and Masking tool runs. */
  readonly sessionFiles?: SessionFiles;
  /**
   * The taxonomy IDs' locks on saved counts: a run that reads a saved copy holds its ID's lock in shared mode from
   * enqueue to its end, so that Replace, Delete and a download of that ID refuse while it is queued or running.
   * Without it (a browser without Web Locks), runs hold nothing, as before.
   */
  readonly countsLocks?: CountsLocks;
}

/**
 * Whether a request was queued, or why not: `'argv'` for an invalid or unstartable request (the engine's
 * validation or start, or missing/unreadable inputs), `'counts'` for a transient saved-counts lock or
 * replaced-file refusal (`holdCounts`, not a property of the draft's argv), `'unwanted'` when the caller's `wanted`
 * (enqueueToolAll) says so, `'unavailable'` when a part of LOSAT could
 * not be loaded or stopped, so that nothing was found out about the request.
 */
type Queued =
  | { readonly ok: true }
  | { readonly ok: false; readonly reason: 'argv' | 'counts' | 'unwanted'; readonly message: string }
  /** `problem`: what is unavailable, without the remedy that `message` gives. */
  | { readonly ok: false; readonly reason: 'unavailable'; readonly message: string; readonly problem: string };
export type EnqueueResult = Queued & { readonly runId?: string };
export type EnqueueAllResult = Queued & { readonly runIds?: readonly string[] };

const PHASE_STATUS: Readonly<Record<EnginePhase, RunStatus>> = {
  preparing: 'preparing',
  running: 'running',
  finalizing: 'finalizing',
};
/** How often the storage status is read again while the start-up cleanup runs. */
const CLEANUP_POLL_MS = 250;

export class Coordinator {
  readonly state = new Store<AppState>({ runs: [] });
  private readonly queue: string[] = [];
  private readonly cancelRequested = new Set<string>();
  /**
   * Run inputs of dataset revisions, by the revisions (runInput). An entry outlives the
   * sources of its revisions and shares its bytes with the snapshots that use it; an operation
   * that removes runs must remove the entries that no run uses.
   */
  private readonly runInputs = new Map<string, Promise<RunInput>>();
  /**
   * The bytes of the registry file of each queued or running run whose argv has `-conffile` (read at
   * enqueue, shared by a group), by run: the run's input until it ends, and kept with a completed run that keeps its
   * archive for the outputs made from it (`format`; WUX-3 design §5.2), and with every completed `-db` run for the letters
   * of its subjects (`lettersTurn`, `archiveReads`), as its directory is (`runDirectories`); its snapshot keeps the
   * name, the size and the SHA-256.
   */
  private readonly conffiles = new Map<string, Blob>();
  /** The bytes of the search strategy file of each queued or running run whose argv has `-import_search_strategy`, by run. */
  private readonly strategies = new Map<string, Blob>();
  /**
   * Read-only directory files of search runs (`-db`, filter lists, `-filtering_db`): held while a run is queued or running,
   * and kept with a completed run that keeps its archive for the outputs made from it (`format`; WUX-3 design §5.2),
   * which read the database, and with every completed `-db` run for the letters of its subjects (`lettersTurn`). They
   * are references: the files of a database to the user's own, a list to the one copy of its bytes that the searches with it
   * share (`SearchDraft.fileNow`). Any other run lets them go when it ends.
   */
  private readonly runDirectories = new Map<string, readonly DirectoryFile[]>();
  /** The outputs made or being made from runs' archives (`format`), by run and -outfmt value (`madeKey`). */
  private readonly made = new Map<string, MadeJob>();
  /** The jobs of `made` in the queue or running, by their id in the queue (`queue`, `active`). */
  private readonly formatJobs = new Map<string, MadeJob>();
  /** The turns for letters from runs' databases (`lettersTurn`) in the queue or having the engine, by their id in the queue. */
  private readonly lettersJobs = new Map<string, LettersJob>();
  /** blast_formatter's description, once read (`formatterDescription`): its options' order and defaults. */
  private formatterDescribed: Promise<ToolDescription> | undefined;
  /** The engine's describes of programs being asked for their -outfmt (`programOutfmts`), by program, until each settles. */
  private readonly outfmtsAsked = new Map<ProgramId, Promise<ProgramOutfmts | undefined>>();
  /** Working directory files held for queued/running tool runs; cleared when the run finishes or is cancelled. */
  private readonly toolDirectories = new Map<string, readonly DirectoryFile[]>();
  /** The database of each completed makeblastdb run handed over (`madeDatabase`), by run: its Files, read once. */
  private readonly madeDatabases = new Map<string, Promise<MadeDatabase>>();
  /** The releases of the saved-counts locks that each queued or running run holds (holdCounts), by run. */
  private readonly countsHolds = new Map<string, () => void>();
  /** The readings of the files of each run that has not ended (`checkFiles`). */
  private readonly fileChecks = new Map<string, RunFileChecks>();
  private active: string | undefined;
  /** The job that the engine started last: the active one, once the engine is loaded for it. */
  private started: string | undefined;
  /**
   * Ends the active run's wait for the staging of its outputs, for its search or for the commit of its results with an
   * error: a cancel while it is preparing or its results are organized (cancel), or the end of the Data worker
   * (dataWorkerEnded).
   */
  private stopActive: ((error: Error) => void) | undefined;
  private toolAbort: AbortController | undefined;
  private nextNumber = 1;
  /** The enqueue before this one, which this one waits for (enqueueAll). */
  private enqueueTurn: Promise<void> = Promise.resolve();

  constructor(private readonly deps: CoordinatorDeps) {
    void this.refreshStorage();
    void deps.dataWorkerEnded?.then((error) => this.dataWorkerEnded(error));
  }

  /** Validates the request with the engine and, if valid, freezes it as a queued run. */
  async enqueue(request: SearchRequest): Promise<EnqueueResult> {
    const result = await this.enqueueAll([request]);
    return result.ok ? { ok: true, runId: result.runIds![0]! } : result;
  }

  /**
   * Validates every request and, if all are valid, freezes them as queued runs in order.
   * Two or more requests are one group of separate searches (plan §5.2): they share a
   * group ID, and `cancelGroup` cancels them together. Rejects with the reason of `signal` once that is given, and queues
   * nothing then: a file on a disk that does not answer keeps no later enqueue waiting.
   */
  async enqueueAll(requests: readonly SearchRequest[], signal?: AbortSignal): Promise<EnqueueAllResult> {
    if (requests.length === 0) return { ok: false, reason: 'argv', message: 'There is nothing to search.' };
    // One at a time: a made input is named by its run's number and time, which are known before the argv is built (`inputName`) and
    // must stay the run's own until its snapshot is made.
    const turn = this.enqueueTurn.then(() => {
      signal?.throwIfAborted();
      return untilAborted(this.enqueueInTurn(requests, signal), signal);
    });
    this.enqueueTurn = turn.then(() => undefined, () => undefined);
    return turn;
  }

  /** Validates and queues one tool run in the shared queue (`onQueued`, `wanted`: as in enqueueToolAll). */
  async enqueueTool(request: ToolRequest, onQueued?: (runId: string) => void, wanted?: () => boolean): Promise<EnqueueResult> {
    const result = await this.enqueueToolAll([request], onQueued === undefined ? undefined : (runIds) => onQueued(runIds[0]!), wanted);
    return result.ok ? { ok: true, runId: result.runIds![0]! } : result;
  }

  /**
   * Validates every tool request and queues them together in the single queue shared with searches. `onQueued` gets the runs'
   * ids in the step that puts them into the state, before the first can start, so that the caller follows its runs from their
   * first state (Make database, which must not take its own run for one that it waits for); the result comes later. `wanted` is
   * asked in that step too, after all that the enqueue waits for: no run is made where it says no.
   */
  async enqueueToolAll(requests: readonly ToolRequest[], onQueued?: (runIds: readonly string[]) => void, wanted?: () => boolean): Promise<EnqueueAllResult> {
    if (requests.length === 0) return { ok: false, reason: 'argv', message: 'There is nothing to run.' };
    const turn = this.enqueueTurn.then(() => this.enqueueToolInTurn(requests, onQueued, wanted));
    this.enqueueTurn = turn.then(() => undefined, () => undefined);
    return turn;
  }

  /** What a session file holds of a completed search (`result` is there). */
  async savedRun({ snapshot, record, result }: SearchRunView & { readonly result: ResultSetRef }): Promise<SavedRun> {
    const { runId } = snapshot;
    const conffile = this.conffiles.get(runId);
    // Not the outfmt 0 text that the results screen has made for itself (`alignments`).
    const made = [...this.made.values()].filter((job) => job.runId === runId && job.alignments === undefined && job.settled !== undefined && 'made' in job.settled);
    return {
      snapshot,
      record,
      result,
      blocks: await this.deps.data.savedStreams(runId),
      ...(conffile === undefined ? {} : { conffile: new Uint8Array(await conffile.arrayBuffer()) }),
      madeOutputs: made.length,
    };
  }

  /**
   * Adds the runs of a session file after those of the session; `make` gets the numbers that are taken. It takes its turn
   * with the enqueues, whose runs have their numbers before they are shown.
   */
  addOpened(make: (taken: ReadonlySet<number>) => readonly OpenedRun[], opened: OpenedFrom): Promise<readonly OpenedRun[]> {
    const turn = this.enqueueTurn.then(() => {
      const { runs } = this.state.get();
      const added = make(new Set(runs.map(({ snapshot }) => snapshot.number)));
      for (const { snapshot, conffile } of added) {
        this.nextNumber = Math.max(this.nextNumber, snapshot.number + 1);
        if (conffile !== undefined) this.conffiles.set(snapshot.runId, new Blob([conffile as BlobPart]));
      }
      this.setRuns([...runs, ...added.map(({ snapshot, record, result }): SearchRunView => ({ snapshot, status: 'completed', record, result, opened }))]);
      void this.refreshStorage();
      return added;
    });
    this.enqueueTurn = turn.then(() => undefined, () => undefined);
    return turn;
  }

  /** Whether a search, a tool run or the self-test (`withEngine`) has the engine. */
  isBusy(): boolean {
    return this.active !== undefined;
  }

  /** Whether the engine has started that job, which shows that LOSAT works: until then its engine file may still not download. */
  hasStarted(): boolean {
    return this.active !== undefined && this.active === this.started;
  }

  /**
   * Runs `task` with the engine to itself: the self-test (application/self-test.ts), which is no run, so that `AppState`
   * says only that it runs (`selfTest`). It has the engine as a run has it (`active`): what is asked meanwhile waits in the queue, and starts
   * when it ends. `task` calls `onStart` when the engine has started a search of it. False, and nothing runs, while anything
   * has the engine or waits for it: whatever its kind, a job waits only behind an active one (`pump`). The end of the Data
   * worker aborts `stop`, as it ends a run (`dataWorkerEnded`).
   */
  async withEngine(stop: AbortController, task: (onStart: () => void) => Promise<void>): Promise<boolean> {
    if (this.isBusy()) return false;
    const id = (this.active = this.deps.newRunId());
    const show = (selfTest: AppState['selfTest']): void => this.state.set({ ...this.state.get(), selfTest });
    this.stopActive = (error) => stop.abort(error);
    show('preparing');
    try {
      await task(() => {
        if (this.active !== id || this.started === id) return;
        this.started = id;
        show('running');
      });
    } finally {
      this.stopActive = undefined;
      this.active = undefined;
      show(undefined);
      this.pump();
    }
    return true;
  }

  private async enqueueToolInTurn(requests: readonly ToolRequest[], onQueued?: (runIds: readonly string[]) => void, wanted?: () => boolean): Promise<EnqueueAllResult> {
    if (this.deps.engine.validateTool === undefined || this.deps.engine.runTool === undefined) {
      return { ok: false, reason: 'argv', message: 'This engine does not support running tools.' };
    }
    const directories: Array<readonly DirectoryFile[]> = [];
    // `WasmEngine.validateTool` executes on the Engine worker behind any active run (`inTurn`).
    // Validate eagerly when the engine is idle; when another run is active, queue immediately so
    // the new run enters the shared queue (`Waiting for run N`) instead of blocking on the worker.
    const validateNow = this.active === undefined;
    for (const request of requests) {
      const directory: DirectoryFile[] = request.directory.map(({ name, file, blocks }) => ({ name, file, ...(blocks === undefined ? {} : { blocks }) }));
      if (validateNow) {
        let verdict: ToolValidation;
        try {
          verdict = await this.deps.engine.validateTool(request.argv, { directory });
        } catch (error) {
          if (error instanceof RunFileChangedError) return { ok: false, reason: 'argv', message: changedFile(error).message };
          return uncheckedOptions(error);
        }
        if (!verdict.ok) return { ok: false, reason: 'argv', message: verdict.message };
      }
      directories.push(directory);
    }
    const queuedAt = this.deps.now();
    const groupId = requests.length > 1 ? this.deps.newRunId() : undefined;
    const snapshots: ToolRunSnapshot[] = requests.map((request, index) =>
      Object.freeze({
        kind: 'tool' as const,
        runId: this.deps.newRunId(),
        number: this.nextNumber + index,
        tool: request.tool,
        stage: request.stage,
        argv: Object.freeze([...request.argv]),
        directory: Object.freeze(
          request.directory.map((entry) =>
            Object.freeze({ name: entry.name, size: entry.file.size, origin: entry.origin }),
          ),
        ),
        ...(request.prints === undefined ? {} : { prints: request.prints }),
        ...(request.outfmtDefault === undefined ? {} : { outfmtDefault: request.outfmtDefault }),
        ...(request.blastdb === undefined ? {} : { blastdb: request.blastdb }),
        queuedAt,
        ...(groupId === undefined ? {} : { group: Object.freeze({ groupId, position: index + 1, size: requests.length }) }),
      }),
    );
    const refused = await this.holdCounts(
      snapshots.flatMap((snapshot, index) =>
        requests[index]!.directory.flatMap((entry) =>
          entry.origin.kind === 'saved' ? [{ runId: snapshot.runId, taxid: entry.origin.taxid, file: entry.file }] : [],
        ),
      ),
    );
    if (refused !== undefined) return { ok: false, reason: 'counts', message: refused };
    if (wanted?.() === false) {
      for (const { runId } of snapshots) this.releaseCounts(runId);
      return { ok: false, reason: 'unwanted', message: 'The run is not wanted any more.' };
    }
    this.nextNumber += snapshots.length;
    this.setRuns([
      ...this.state.get().runs,
      ...snapshots.map((snapshot): ToolRunView => ({ snapshot, status: 'queued', record: {} })),
    ]);
    for (const [index, snapshot] of snapshots.entries()) {
      const tokens = requests[index]!.sessionTokens;
      if (tokens !== undefined && tokens.length > 0) this.deps.sessionFiles?.set(`run:${snapshot.runId}`, tokens);
      this.toolDirectories.set(snapshot.runId, directories[index]!);
      this.checkFiles(snapshot.runId, requests[index]!.directory.flatMap((entry) => this.madeCheck(entry)));
      this.queue.push(snapshot.runId);
    }
    const runIds = snapshots.map((snapshot) => snapshot.runId);
    // The runs are in the queue now: they start even if the caller's code throws (the enqueue then rejects).
    try {
      onQueued?.(runIds);
    } finally {
      this.pump();
    }
    return { ok: true, runIds };
  }

  private async enqueueInTurn(requests: readonly SearchRequest[], signal?: AbortSignal): Promise<EnqueueAllResult> {
    const prepared: Prepared[] = [];
    const queuedAt = this.deps.now();
    // The engine's description of a program, asked once for the requests of this press (a group has one program).
    const descriptions = new Map<ProgramId, Promise<ProgramDescription | undefined>>();
    // Each registry or search strategy file read once, with its SHA-256, for the requests of a group that share it.
    const reads = new Map<File, Promise<{ readonly file: Blob; readonly sha256: string }>>();
    for (const [index, request] of requests.entries()) {
      // The number that the run will have (numbers are given on success only, so that a request that fails leaves no gap) and its time.
      const number = this.nextNumber + index;
      let argv: readonly string[];
      let task: string | undefined;
      let queryName: string;
      let subjectName: string;
      try {
        // The task of the run's names is the argv's, whatever the names of the inputs: a made input is named after the task is known.
        // It is resolved here once, and the snapshot keeps it (`RunSnapshot.task`) for every name of the run and its Results label.
        const probe = buildArgv({
          program: request.program,
          ...(request.queryFile !== undefined
            ? { queryFile: { flag: request.queryFile.flag, name: request.queryFile.name } }
            : { queryName: 'query.fa' }),
          ...(request.database !== undefined ? { databaseName: request.database.name } : { subjectName: 'subject.fa' }),
          ...(request.supplied === undefined ? {} : { supplied: request.supplied.roles }),
          parameters: request.parameters,
          extra: request.extra ?? [],
        });
        // A search strategy file gives the search its task: the argv's does not count, and the run has none to say.
        task = strategyName(probe) === undefined ? await this.taskOfArgv(request.program, probe, descriptions) : undefined;
        const strategy = strategyName(probe);
        const run = { number, program: request.program, ...(task === undefined ? {} : { task }), ...(strategy === undefined ? {} : { strategy }), queuedAt };
        if (request.queryFile !== undefined) {
          queryName = request.queryFile.name;
        } else {
          if (request.query === undefined) throw new Error('the query is missing');
          queryName = inputName(request.query, 'query', run);
        }
        if (request.database !== undefined) {
          subjectName = request.database.name;
        } else {
          if (request.subject === undefined) throw new Error('the subject is missing');
          subjectName = inputName(request.subject, 'subject', run);
        }
        argv = buildArgv({
          program: request.program,
          ...(request.queryFile !== undefined
            ? { queryFile: { flag: request.queryFile.flag, name: request.queryFile.name } }
            : { queryName }),
          ...(request.database !== undefined ? { databaseName: request.database.name } : { subjectName }),
          ...(request.supplied === undefined ? {} : { supplied: request.supplied.roles }),
          parameters: request.parameters,
          extra: request.extra ?? [],
        });
      } catch (error) {
        return { ok: false, reason: 'argv', message: failureText(error).message };
      }
      // NCBI's application start first: the name of the registry file that the argv reads, and
      // whether the run is a dry run (line RG E1w-3b).
      let start: StartResult;
      try {
        start = await this.deps.engine.start(argv);
      } catch (error) {
        return uncheckedOptions(error);
      }
      if (!start.ok) return { ok: false, reason: 'argv', message: start.message };
      let conffile: NamedFile | undefined;
      let strategy: NamedFile | undefined;
      const { dryRun, prints } = start.start;
      // The file chosen for the argv's -conffile, under its name (`registryName`: none for `-conffile=`).
      const read = async (flag: string, name: string | undefined, chosen: File | undefined): Promise<NamedFile | undefined> => {
        if (name === undefined || chosen === undefined) return undefined;
        let bytes = reads.get(chosen);
        if (bytes === undefined) reads.set(chosen, (bytes = this.readNamedFile(chosen)));
        try {
          const { file, sha256 } = await bytes;
          return { snapshot: Object.freeze({ name, fileName: chosen.name, size: file.size, sha256 }), file };
        } catch (error) {
          throw new Error(unreadableFile(flag, name, chosen.name, error));
        }
      };
      try {
        conffile = await read(CONFFILE_FLAG, registryName(start.start), request.conffile);
        strategy = await read(STRATEGY_FLAG, strategyName(argv), request.strategy);
      } catch (error) {
        return { ok: false, reason: 'argv', message: failureText(error).message };
      }
      let validation: ValidationResult;
      try {
        validation = await this.deps.engine.validate(argv, givenFile(conffile), givenFile(strategy));
      } catch (error) {
        return uncheckedOptions(error);
      }
      if (!validation.ok) return { ok: false, reason: 'argv', message: validation.message };
      prepared.push({
        request,
        number,
        queuedAt,
        task,
        argv,
        queryName,
        subjectName,
        conffile,
        strategy,
        dryRun,
        prints,
        dataLoaders: validation.dataLoaders,
        parseDeflines: validation.parseDeflines,
      });
    }

    // The snapshots hold what the runs need: the sources made here from text and files are
    // dropped once they are read (SURVEY #15), and a request that fails caches nothing.
    const made: Made = { sources: [], runInputs: [], taken: new Map(), strategies: new Map(), checks: [] };
    let result: EnqueueAllResult | undefined;
    try {
      result = await untilAborted(this.freeze(prepared, made, signal), signal);
      return result;
    } finally {
      for (const sourceId of made.sources) void this.deps.data.dropSource(sourceId).catch(() => undefined);
      if (result?.ok !== true) for (const key of made.runInputs) this.runInputs.delete(key);
      for (const check of made.checks) if (check.runs.size === 0) check.stop.abort();
    }
  }

  private async freeze(prepared: readonly Prepared[], made: Made, signal?: AbortSignal): Promise<EnqueueAllResult> {
    const snapshots: RunSnapshot[] = [];
    const checks: InputCheck[][] = [];
    const groupId = prepared.length > 1 ? this.deps.newRunId() : undefined;
    for (const [index, { request, number, queuedAt, task, argv, queryName, subjectName, conffile, strategy, dryRun, prints, dataLoaders, parseDeflines }] of prepared.entries()) {
      let query: InputSnapshot;
      let subject: InputSnapshot;
      const ofRun: InputCheck[] = [];
      checks.push(ofRun);
      if (strategy !== undefined && prints === null) ofRun.push(...this.strategyCheck(request, made));
      // The engine's readers of the run's inputs, with its registry data loaders and `-parse_deflines` (line WQA's D16; line RG-XT item X7-5).
      const reader = (role: InputRole): FastaReader => ({
        program: request.supplied?.program ?? request.program,
        role,
        dataLoaders,
        parseDeflines,
      });
      try {
        // A run that prints the command line's help or version reads no input (line WQA's D14, 2026-11-20).
        // A PSSM/MSA query (`-in_pssm`/`-in_msa`) has no FASTA query input: its file is mounted read-only in `runDirectories`.
        // A database run (`-db`) has no FASTA subject input: its files are mounted read-only in `runDirectories`.
        query =
          prints !== null || request.queryFile !== undefined
            ? await this.noInput(queryName)
            : await this.snapshotInput('Query', request.query!, queryName, reader('query'), made, ofRun, signal);
        subject =
          prints !== null || request.database !== undefined
            ? await this.noInput(subjectName)
            : await this.snapshotInput('Subject', request.subject!, subjectName, reader('subject'), made, ofRun, signal);
      } catch (error) {
        return unavailableRefusal(error) ?? { ok: false, reason: 'argv', message: failureText(error).message };
      }
      const title = request.title?.trim();
      const windowMasker = await this.countsSnapshot(request, argv);
      if (windowMasker !== undefined && 'refused' in windowMasker) return windowMasker.refused;
      snapshots.push(
        Object.freeze({
          runId: this.deps.newRunId(),
          number,
          program: request.program,
          ...(task === undefined ? {} : { task }),
          ...(title ? { title } : {}),
          argv,
          query,
          ...(request.queryFile === undefined ? {} : { queryFile: request.queryFile }),
          ...(request.optionFiles === undefined ? {} : { optionFiles: request.optionFiles }),
          subject,
          ...(request.database === undefined ? {} : { database: request.database }),
          ...(request.filteringDb === undefined ? {} : { filteringDb: request.filteringDb }),
          requestedThreads: request.requestedThreads,
          ...(windowMasker === undefined ? {} : { windowMasker }),
          ...(conffile === undefined ? {} : { conffile: conffile.snapshot }),
          ...(strategy === undefined ? {} : { strategy: strategy.snapshot }),
          ...(request.supplied === undefined || prints !== null ? {} : { supplied: request.supplied }),
          ...(dryRun ? { dryRun: true as const } : {}),
          ...(prints === null ? {} : { prints }),
          queuedAt,
          ...(groupId === undefined ? {} : { group: Object.freeze({ groupId, position: index + 1, size: prepared.length }) }),
        }),
      );
    }
    const refused = await this.holdCounts(
      snapshots.flatMap((snapshot, index) => {
        const taxid = snapshot.windowMasker?.origin?.taxid;
        const file = prepared[index]!.request.windowMasker;
        return taxid === undefined || file === undefined ? [] : [{ runId: snapshot.runId, taxid, file }];
      }),
    );
    if (refused !== undefined) return { ok: false, reason: 'counts', message: refused };
    if (signal?.aborted === true) {
      for (const { runId } of snapshots) this.releaseCounts(runId);
      return { ok: false, reason: 'unwanted', message: 'The run is not wanted any more.' };
    }
    // The numbers that the names were made with are taken only now, so that a request that fails leaves no gap.
    this.nextNumber += snapshots.length;
    const numbered = snapshots;
    this.setRuns([
      ...this.state.get().runs,
      ...numbered.map((snapshot): RunView => ({ snapshot, status: 'queued', record: {} })),
    ]);
    for (const [index, snapshot] of numbered.entries()) {
      const { conffile, strategy } = prepared[index]!;
      if (conffile !== undefined) this.conffiles.set(snapshot.runId, conffile.file);
      if (strategy !== undefined) this.strategies.set(snapshot.runId, strategy.file);
      const directory = prepared[index]!.request.files;
      if (directory !== undefined && directory.length > 0) this.runDirectories.set(snapshot.runId, directory);
      this.checkFiles(snapshot.runId, checks[index]!);
      this.queue.push(snapshot.runId);
    }
    this.pump();
    return { ok: true, runIds: numbered.map((snapshot) => snapshot.runId) };
  }

  /** The WindowMasker counts of a run, with their ends as they are now, or why it cannot be queued: the browser reads the file no more. */
  private async countsSnapshot(
    { windowMasker: file, windowMaskerOrigin: from }: SearchRequest,
    argv: readonly string[],
  ): Promise<CountsSnapshot | { readonly refused: EnqueueAllResult } | undefined> {
    // The run reads the file under the name that its argv gives the option.
    const taxid = parseTaxid(optionValue(argv, WINDOW_MASKER_TAXID_FLAG) ?? '');
    const name = optionValue(argv, WINDOW_MASKER_FLAG) ?? (taxid === undefined ? undefined : countsName(taxid));
    if (file === undefined || name === undefined) return undefined;
    const origin = taxid === undefined || from?.taxid !== taxid ? undefined : from;
    let ends: Uint8Array;
    try {
      ends = await countsEnds(file);
    } catch {
      return {
        refused:
          origin === undefined
            ? { ok: false, reason: 'argv', message: changedFileMessage(file.name, 'field') }
            : { ok: false, reason: 'counts', message: replacedCounts(origin.taxid) },
      };
    }
    return Object.freeze({
      name,
      file,
      size: file.size,
      lastModified: file.lastModified,
      ends: await this.deps.digest(ends),
      ...(origin === undefined ? {} : { origin }),
    });
  }

  /**
   * Cancels the runs of a group: the active one and the queued ones (plan §5.2). Finished
   * runs are left alone; the operation is not atomic.
   */
  cancelGroup(groupId: string): void {
    const members = this.state.get().runs.filter((run) => run.snapshot.group?.groupId === groupId);
    // Queued runs first, so that cancelling the active run does not start the next one of the group.
    for (const run of members) if (run.status === 'queued') this.cancel(run.snapshot.runId);
    for (const run of members) this.cancel(run.snapshot.runId);
  }

  /** Cancels a queued or active run (one that is finalizing too). Finished runs are left alone. */
  cancel(runId: string): void {
    const view = this.find(runId);
    if (view === undefined || isTerminal(view.status)) return;
    if (this.endQueued(runId, view, { status: 'cancelled' })) return;
    this.cancelRequested.add(runId);
    if (this.active === runId) this.toolAbort?.abort();
    this.deps.engine.cancel(runId);
    if (this.active === runId) this.stopActive?.(new RunCancelledError(runId));
  }

  /** Ends a run that waits for the engine; false for one that does not wait. */
  private endQueued(runId: string, view: AnyRunView, { status, error }: { readonly status: 'cancelled' | 'failed'; readonly error?: string }): boolean {
    const queuedIndex = this.queue.indexOf(runId);
    if (queuedIndex < 0) return false;
    this.queue.splice(queuedIndex, 1);
    this.conffiles.delete(runId);
    this.strategies.delete(runId);
    this.runDirectories.delete(runId);
    this.toolDirectories.delete(runId);
    this.deps.sessionFiles?.release(`run:${runId}`);
    this.releaseCounts(runId);
    const ended = { endedAt: this.deps.now(), ...(error === undefined ? {} : { error }) };
    if (isToolRun(view)) this.updateTool(runId, { status, record: { ...view.record, ...ended } });
    else this.update(runId, { status, record: { ...view.record, ...ended } });
    return true;
  }

  /**
   * The Data worker ended: the active run cannot keep its results, so it fails now with the error of the Data worker's
   * calls, and its search ends. Before, the search went on, and the run failed only at its commit, when the search
   * ended, while the page already said that the Data worker had stopped (line WQA's sweep, D2; its review, L2, 2026-11-19).
   * The runs queued behind it fail when they start, as each call of the Data worker fails at once.
   */
  private dataWorkerEnded(error: Error): void {
    if (this.active !== undefined) this.failActive(this.active, error);
  }

  /** Ends the run `runId` with `error` now, and its search, if it is the active one; it keeps no outputs. */
  private failActive(runId: string, error: Error): void {
    if (this.active !== runId) return;
    // First the run's wait, so that it ends with this error rather than with the cancel of its search.
    this.stopActive?.(error);
    this.toolAbort?.abort();
    this.deps.engine.cancel(runId);
  }

  /**
   * Saves one compatibility output of a run that kept its outputs (a completed run, or a failed run: the bytes that the
   * CLI leaves before its error), byte for byte, named by outputFileName, with its format's media type.
   */
  async exportOutput(runId: string, output: RunOutput): Promise<void> {
    const view = this.findSearch(runId);
    if (view?.result === undefined) throw new Error('only runs that kept their outputs can be exported');
    const bytes = await this.deps.data.readOutput(runId, output);
    this.deps.downloader.save(outputFileName(view.snapshot, output), bytes, outputMediaType(view.snapshot.argv, output));
  }

  /**
   * Saves a file that a run made besides its outputs (RunRecord.runFiles: the file of `-logfile`, the
   * search strategy file of `-export_search_strategy`), its bytes as the engine wrote them, named by
   * runFileName. A failed run keeps its files too.
   */
  async exportRunFile(runId: string, index: number): Promise<void> {
    const view = this.findSearch(runId);
    const file: RunFile | undefined = view?.record.runFiles?.[index];
    if (view === undefined || file === undefined) throw new Error('the run has no such file');
    this.deps.downloader.save(runFileName(view.snapshot, file.name, runFileOption(file)), file.bytes, 'text/plain');
  }

  /**
   * Saves the file that a run's query or subject is, where it is not a file of the user's as given (InputSnapshot.from:
   * pasted text, several inputs together, a file with records left out): its bytes, as the run searched them, under the
   * name that the run's command gives them, so that the command runs on it (line WQA's D22, 2026-11-23).
   */
  async exportInput(runId: string, role: 'query' | 'subject'): Promise<void> {
    const view = this.findSearch(runId);
    const input = view?.snapshot[role];
    if (input?.from === undefined) throw new Error(`the run's ${role} is a file of yours as you gave it`);
    if (input.notHeld !== undefined) throw new Error(noSequences(view!.snapshot.number, role, input.notHeld));
    this.deps.downloader.save(input.name, input.bytes, 'text/plain');
  }

  /** The input of a run that reads none (one that prints the command line's help or version): no bytes, no records. */
  private async noInput(name: string): Promise<InputSnapshot> {
    const bytes = new Uint8Array(0);
    return Object.freeze({ name, bytes, sha256: await this.deps.digest(bytes), revisionIds: Object.freeze([]), records: Object.freeze(recordKeys([])) });
  }

  /**
   * Saves the text that a run printed in place of a search (RunRecord.printed: the command line's help or version; line
   * WQA's D14, 2026-11-20), its bytes as the engine wrote them, named by printedFileName.
   */
  async exportPrinted(runId: string): Promise<void> {
    const view = this.findSearch(runId);
    const bytes = view?.record.printed;
    const kind = view?.snapshot.prints;
    if (view?.status !== 'completed' || bytes === undefined || kind === undefined) throw new Error('the run printed no text');
    this.deps.downloader.save(printedFileName(view.snapshot, kind, bytes), bytes, printedFileType(bytes).type);
  }

  /** Reads up to `maxBytes` of a committed tool run's output (`'stdout'`, `'stderr'`, or `'file:N'`). */
  async readToolOutputPreview(
    runId: string,
    key: string,
    maxBytes: number,
  ): Promise<{ readonly bytes: Uint8Array; readonly totalSize: number; readonly truncated: boolean }> {
    const { size } = this.toolOutputEntry(runId, key);
    const end = Math.min(size, Math.max(0, maxBytes));
    const bytes = await this.deps.data.readToolOutputRange(runId, key, 0, end);
    return { bytes, totalSize: size, truncated: size > end };
  }

  /** Returns an OPFS/storage-backed `File` for a committed tool run's output. */
  async getToolOutputFile(runId: string, key: string, fileName?: string): Promise<File> {
    const name = fileName ?? this.toolOutputEntry(runId, key).name;
    return this.deps.data.getToolOutputFile(runId, key, name);
  }

  /** Streams a committed tool run output to a browser download without buffering the full file in page JS memory. */
  async exportToolOutput(runId: string, key: string): Promise<void> {
    const view = this.findTool(runId);
    if (view === undefined || view.record.exitStatus === undefined) throw new Error('the run has no outputs');
    const downloadName = toolOutputDownloadName(view.snapshot, this.toolOutputEntry(runId, key));
    await this.saveFile(downloadName, await this.deps.data.getToolOutputFile(runId, key, downloadName));
  }

  /**
   * "Download all" of the files that a tool run wrote (a makeblastdb run's database): one tar archive of them under their
   * paths in the run's directory, made of their stored Files (no byte of them is read into the page). Files that the
   * run made outside its directory (`-out ../db`, `-out /tmp/db`) are named by `handedOverRunFiles`: flat when free of
   * collisions, and placed under distinct `outside-N/` folders when flattened names would collide.
   */
  async exportToolFiles(runId: string): Promise<void> {
    const view = this.findTool(runId);
    const entries = view?.record.files ?? [];
    if (view === undefined || entries.length === 0) throw new Error('the run wrote no files');
    const files = await Promise.all(entries.map((entry) => this.deps.data.getToolOutputFile(runId, entry.key, baseName(entry.name))));
    const names = handedOverRunFiles(entries.map((entry) => entry.name));
    const archive = tarArchive(
      names.map((name, index) => ({ name, file: files[index]! })),
      view.record.endedAt ?? view.snapshot.queuedAt,
    );
    const stem = primaryBlastDb(names)?.name ?? 'files';
    await this.saveFile(toolOutputFileName(view.snapshot, `${stem}.tar`), archive);
  }

  /**
   * The database that a completed makeblastdb run made: every file of the run, as a search's database folder, each under
   * the name that `handedOverRunFiles` gives it (a database made outside the run's directory, `-out ../db`, is the
   * folder's `db`; colliding outside folders get distinct `outside-N/` subfolders). Its Files are read once per run
   * (`madeDatabases`), so that every hand-over of the run gives the same objects: `-db` and `-filtering_db` of one run
   * are then one file each in the search's directory, whatever stamp a store gives a read.
   */
  async madeDatabase(runId: string): Promise<MadeDatabase> {
    const view = this.findTool(runId);
    const entries = view?.record.files ?? [];
    const handed = handedOverRunFiles(entries.map((entry) => entry.name));
    const primary = primaryBlastDb(handed);
    if (view?.status !== 'completed' || primary === undefined) throw new Error('the run made no BLAST database');
    let made = this.madeDatabases.get(runId);
    if (made === undefined) {
      const folder = madeDatabaseFolder(view.snapshot.number);
      made = Promise.all(entries.map((entry) => this.deps.data.getToolOutputFile(runId, entry.key, baseName(entry.name)))).then((files) => ({
        kind: primary.kind,
        files,
        names: handed.map((name) => `${folder}/${name}`),
        runNumber: view.snapshot.number,
      }));
      this.madeDatabases.set(runId, made);
      made.catch(() => this.madeDatabases.delete(runId));
    }
    return made;
  }

  /** The mask data of an output of a completed masking run (`maskDataName`), as a file for makeblastdb's `-mask_data`. */
  async maskData(runId: string, key: string): Promise<MaskDataHandover> {
    const view = this.findTool(runId);
    const entry = this.toolOutputEntry(runId, key);
    const name = view?.status === 'completed' ? maskDataName(view.snapshot, entry) : undefined;
    if (view === undefined || name === undefined) throw new Error('the output is not mask data');
    const file = await this.deps.data.getToolOutputFile(runId, key, baseName(name));
    return { file, name, origin: { kind: 'made', runNumber: view.snapshot.number } };
  }

  private async saveFile(name: string, file: Blob): Promise<void> {
    if (this.deps.downloader.saveBlob !== undefined) {
      this.deps.downloader.saveBlob(name, file);
    } else {
      this.deps.downloader.save(name, new Uint8Array(await file.arrayBuffer()), 'application/octet-stream');
    }
  }

  /** Counts files created by completed `-mk_counts` and `-convert` runs in this session, newest first. */
  sessionMadeCounts(): readonly SessionCountsEntry[] {
    const entries: SessionCountsEntry[] = [];
    for (const run of this.state.get().runs) {
      if (!isToolRun(run) || run.status !== 'completed') continue;
      for (const file of run.record.files ?? []) {
        if (file.isCounts === true) {
          entries.push({
            runId: run.snapshot.runId,
            runNumber: run.snapshot.number,
            key: file.key,
            name: file.name,
            size: file.size,
          });
        }
      }
    }
    return entries.reverse();
  }

  /** The archives of the completed searches of this session (`sessionArchiveOf`), newest first, for Format Archive. */
  sessionArchives(): readonly SessionArchiveEntry[] {
    const entries: SessionArchiveEntry[] = [];
    for (const run of this.state.get().runs) {
      const entry = sessionArchiveOf(run);
      if (entry !== undefined) entries.push(entry);
    }
    return entries.reverse();
  }

  /**
   * Reads the archive of a completed search as a `File` named `fileName`, for `blast_formatter`: from the output that
   * `archiveOf` says holds it (stream 13, or the output of an own -outfmt 11). Rejects for a run whose archive is lost,
   * or cannot be read by blast_formatter.
   */
  async getArchiveFile(runId: string, fileName: string): Promise<File> {
    const archive = storedArchive(this.findSearch(runId));
    if (archive instanceof Error) throw archive;
    // The store's file, not a copy of the archive's bytes on the page (PR-2 review round 1, L5).
    return this.deps.data.getOutputFile(runId, archive.output, fileName, archiveMediaType());
  }

  /**
   * -outfmt `value` of a search (WUX-3 design §5.3): a stored output where the run keeps it (`storedOutputOf`: 0, 6, 7,
   * its own -outfmt; 11 is its archive), else the output that blast_formatter makes from the run's archive, through the
   * one tool path of Tools (`runStagedTool`), in the queue of the runs. A value already made, or being made, is served
   * by that one (the same value twice joins the first request); a refusal of blast_formatter rejects with its words, and
   * stays the value's answer. The archive and the made outputs are read only through `archiveOf`: a run whose archive is
   * lost, or that blast_formatter cannot read, rejects, and runs no tool. Served or made is decided once the engine's describe of the run's program is read (or
   * could not be read; `programOutfmts`, read already for a run queued in this page): the words of a value are read with
   * its columns (`servedNow`), so a value that is served once they are read is never made (PR #2072 review round 4, R4-1).
   */
  async format(runId: string, value: string): Promise<FormatServed> {
    const asked = this.findSearch(runId);
    const program = asked === undefined ? undefined : (searchedProgram(asked) ?? asked.snapshot.program);
    if (program !== undefined) await this.programOutfmts(program);
    const now = this.servedNow(runId, value);
    if (now instanceof Error) throw now;
    if (now !== undefined) return now;
    const key = madeKey(runId, value);
    let job = this.made.get(key);
    if (job === undefined) {
      job = madeJob(this.deps.newRunId(), runId, value, undefined);
      this.made.set(key, job);
      this.formatJobs.set(job.id, job);
      this.queue.push(job.id);
      this.publishFormats();
      this.pump();
    }
    return job.done;
  }

  /**
   * blast_formatter's outfmt 0 text of every subject of a completed search (`madeAlignments`: the run's formatting options,
   * `-num_descriptions 0 -num_alignments alignments`, the largest hit list of one query or round of its records), from
   * which the results screen reads the headings and alignments that the run's stored outfmt 0 does not hold
   * (line WPUB's DECISIONS 66, Owner 2026-12-22). Made once per run, as `format` makes an output: in the queue of the
   * runs, through the one tool path (`runStagedTool`), kept with the run (`openToolRun`'s `madeFrom`: deleted with it);
   * two requests join the first. It is none of the run's outputs: `format` and `formatted` do not serve it, and
   * `AppState.formats` marks it (`alignments`). Rejects with the run's answer (`NotMadeError`: no archive, a lost or unreadable one,
   * blast_formatter's refusal in its words), or with a cancel or a failure of the page's side, which a later request
   * tries again.
   */
  alignments(runId: string, alignments: number): Promise<MadeOutput> {
    const archive = storedArchive(this.findSearch(runId));
    if (archive instanceof Error) return Promise.reject(archive);
    const key = alignmentsKey(runId);
    let job = this.made.get(key);
    if (job === undefined) {
      job = madeJob(this.deps.newRunId(), runId, '0', alignments);
      this.made.set(key, job);
      this.formatJobs.set(job.id, job);
      this.queue.push(job.id);
      this.publishFormats();
      this.pump();
    }
    return job.done;
  }

  /**
   * What is known of -outfmt `value` of a run without making it (`format`): the stored output or the archive, the output
   * made, why it is not served (a lost or unreadable archive, blast_formatter's refusal), or undefined while it is not made (or being
   * made). The Outputs show the preview of what is served, and make the rest on Download.
   */
  formatted(runId: string, value: string): FormatKnown | undefined {
    const now = this.servedNow(runId, value);
    if (now instanceof Error) return { kind: 'refused', error: now };
    if (now !== undefined) return now;
    const settled = this.made.get(madeKey(runId, value))?.settled;
    if (settled === undefined) return undefined;
    return 'made' in settled ? settled.made : { kind: 'refused', error: settled.error };
  }

  /**
   * -outfmt `value` of a run where it is served without blast_formatter (`keptOutputOf`: a kept output, the words read with
   * the program's columns once its describe is read, `AppState.outfmts`; 11: the archive), an Error where it cannot be
   * served (no outputs, no archive, a lost or unreadable archive: no tool runs), or undefined for a value made from the archive. The one
   * rule of `format` and `formatted`.
   */
  private servedNow(runId: string, value: string): FormatServed | Error | undefined {
    const view = this.findSearch(runId);
    if (view?.result === undefined) return new NotMadeError('run has no outputs');
    const fields = outfmtsOfRun(this.state.get().outfmts, view)?.fields;
    const kept = keptOutputOf(view, value, fields);
    if (kept !== undefined) return { kind: 'stored', output: kept };
    const archive = storedArchive(view, (run) => formatSourceOf(run, value, fields));
    if (archive instanceof Error) return archive;
    // 11 is the archive; a value that the run stores but did not keep is made, as the others are.
    if (storedOutputOf(view.snapshot.argv, value, fields) === ARCHIVE_STREAM) return { kind: 'stored', output: archive.output };
    return undefined;
  }

  /** blast_formatter's description (its options' order and defaults), read once and again after a failure: the argv of a made output (`madeFormat`) reads it. */
  formatterDescription(): Promise<ToolDescription> {
    return (this.formatterDescribed ??= this.describeFormatter());
  }

  /**
   * What the engine's *describe* of `program` says of its -outfmt (`AppState.outfmts`): the one recorded, else the engine
   * is asked (one ask at a time per program; the answer is recorded); undefined where the engine cannot describe it, and
   * asked again later.
   */
  programOutfmts(program: ProgramId): Promise<ProgramOutfmts | undefined> {
    const known = this.state.get().outfmts?.[program];
    if (known !== undefined) return Promise.resolve(known);
    let asked = this.outfmtsAsked.get(program);
    if (asked === undefined) {
      asked = this.deps.engine.describe(program).then(
        (described) => this.recordOutfmts(program, described),
        () => undefined,
      );
      const pending = asked;
      this.outfmtsAsked.set(program, pending);
      void pending.then(() => {
        if (this.outfmtsAsked.get(program) === pending) this.outfmtsAsked.delete(program);
      });
    }
    return asked;
  }

  /** Records what the engine's *describe* of `program` says of its -outfmt in the state (`AppState.outfmts`), once. */
  private recordOutfmts(program: ProgramId, described: ProgramDescription): ProgramOutfmts {
    const state = this.state.get();
    const known = state.outfmts?.[program];
    if (known !== undefined) return known;
    const outfmts: ProgramOutfmts = Object.freeze({ outfmts: described.outfmts, fields: described.fields, delimiter: described.delimiter });
    this.state.set({ ...state, outfmts: Object.freeze({ ...state.outfmts, [program]: outfmts }) });
    return outfmts;
  }

  /**
   * Cancels a job of `AppState.formats`, queued or running: the making of an output of a run (`format`; FormatProgress's
   * Cancel), or of the results screen's outfmt 0 text of a run (`alignments`; the Cancel of the results' notice and
   * Alignments, review MAIN N2). Its request rejects (`RunCancelledError`), a later one makes it again, and the queue goes on.
   */
  cancelFormat(target: FormatJobKey): void {
    const key = keyOf(target);
    const job = this.made.get(key);
    if (job === undefined || !this.formatJobs.has(job.id)) return;
    const error = new RunCancelledError(job.id);
    const queued = this.queue.indexOf(job.id);
    if (queued >= 0) {
      this.queue.splice(queued, 1);
      this.formatJobs.delete(job.id);
      this.made.delete(key);
      job.reject(error);
      this.publishFormats();
      return;
    }
    this.cancelRequested.add(job.id);
    this.toolAbort?.abort();
    this.stopActive?.(error);
  }

  /**
   * Takes the engine for the letters of the subjects of completed `-db` runs, for the extraction of sequences
   * (application/residues.ts): resolves when it has the engine, and keeps it over any number of readings, until its `end`.
   * It stands in the queue of the runs, before the runs and formats that wait in it, since a file is being written from
   * what it reads; one turn serves the whole file, so that the file does not wait again for a run between two readings.
   * `signal`, the run's database (`runId`, which the screen shows until the first reading) and the engine are all it needs:
   * neither the run's stored results nor its archive. An abort of `signal` ends the turn, in the queue or with the engine:
   * the wait or the reading rejects with the signal's reason.
   */
  lettersTurn(runId: string, signal?: AbortSignal): Promise<LettersTurn> {
    if (signal?.aborted) return Promise.reject(signal.reason);
    const { number, database } = this.findSearch(runId)?.snapshot ?? {};
    if (database?.notHeld) return Promise.reject(new Error(notInSessionFile(number!, `the files of its database ${database.name}`)));
    const id = this.deps.newRunId();
    return new Promise((resolve, reject) => {
      let over!: () => void;
      const ended = new Promise<void>((done) => (over = done));
      let open = true;
      const end = (): void => {
        if (!open) return;
        open = false;
        signal?.removeEventListener('abort', end);
        const queued = this.queue.indexOf(id);
        if (queued >= 0) {
          this.queue.splice(queued, 1);
          this.lettersJobs.delete(id);
          this.publishLetters();
          reject(signal?.reason);
          return;
        }
        this.toolAbort?.abort();
        this.stopActive?.(new RunCancelledError(id));
        over();
      };
      const job: LettersJob = {
        id,
        runId,
        startedAt: undefined,
        reading: undefined,
        starts: new Map(),
        ended,
        start: () => {
          const checkOpen = (): void => {
            if (!open) throw signal?.aborted ? signal.reason : new Error('the turn of the engine has ended');
          };
          resolve({ read: (from, runs) => this.readLetters(job, from, runs, checkOpen, signal), end });
        },
      };
      this.lettersJobs.set(id, job);
      signal?.addEventListener('abort', end);
      const waiting = this.queue.findIndex((other) => !this.lettersJobs.has(other));
      this.queue.splice(waiting < 0 ? this.queue.length : waiting, 0, id);
      this.publishLetters();
      this.pump();
    });
  }

  /**
   * Saves -outfmt `value` of a run (`format`): a stored output as `exportOutput` saves it, the archive under its name
   * (`archiveFileName`), or a made output under its name (`formatFileName`): blast_formatter's standard output, or, for a
   * value whose output is several files (13, 14 with `-out results`), the one ZIP file of them that the engine gives
   * (`results.zip`, ABI v2 §5 row 12; line WUX's W5-b).
   */
  async exportFormat(runId: string, value: string): Promise<void> {
    const served = await this.format(runId, value);
    const view = this.findSearch(runId)!;
    if (served.kind === 'stored') {
      if (served.output !== ARCHIVE_STREAM) return this.exportOutput(runId, served.output);
      const name = archiveFileName(view.snapshot);
      // Its file as written, also where blast_formatter cannot read it (`getArchiveFile` reads blast_formatter's input).
      return this.saveFile(name, await this.deps.data.getOutputFile(runId, served.output, name, archiveMediaType()));
    }
    const name = formatFileName(view.snapshot, value);
    if (served.files.length > 1) throw new Error(`blast_formatter wrote ${served.files.length} files for outfmt ${value}, not one`);
    const file = await this.deps.data.getToolOutputFile(served.id, served.files[0]?.key ?? 'stdout', name);
    await this.saveFile(name, new File([file], name, { type: formatMediaType(value) }));
  }

  /** Reads -outfmt `value` of a run as text (`format`): a stored output's bytes (the archive's for 11), or a made output's. */
  async readFormat(runId: string, value: string): Promise<string> {
    const served = await this.format(runId, value);
    const bytes =
      served.kind === 'stored'
        ? await this.deps.data.readOutput(runId, served.output)
        : await this.deps.data.readToolOutputRange(served.id, 'stdout', 0, served.stdoutSize);
    return new TextDecoder().decode(bytes);
  }

  /**
   * Reads the file chosen for `-conffile` or `-import_search_strategy` once: its bytes as a Blob (a copy that the file's later
   * changes do not reach), the run's input, and their SHA-256.
   */
  private async readNamedFile(chosen: File): Promise<{ readonly file: Blob; readonly sha256: string }> {
    const bytes = new Uint8Array(await chosen.arrayBuffer());
    return { file: new Blob([bytes]), sha256: await this.deps.digest(bytes) };
  }

  /**
   * The task of a run that is queued, for its snapshot (`RunSnapshot.task`): the argv's, or the engine's default; none
   * without the engine's description. `descriptions` keeps what the engine said of each program, for the requests of one press;
   * what it says of the program's -outfmt is recorded (`AppState.outfmts`).
   */
  private async taskOfArgv(
    program: ProgramId,
    argv: readonly string[],
    descriptions: Map<ProgramId, Promise<ProgramDescription | undefined>>,
  ): Promise<string | undefined> {
    let asked = descriptions.get(program);
    if (asked === undefined) {
      descriptions.set(program, (asked = this.deps.engine.describe(program).catch(() => undefined)));
      // What it says of the program's -outfmt, for the Outputs of its runs (`AppState.outfmts`, `programOutfmts`).
      void asked.then((described) => {
        if (described !== undefined) this.recordOutfmts(program, described);
      });
    }
    // Without the engine's default task the name has none; the file is still saved.
    const description = await asked;
    return runTask(argv, description?.parameters ?? []);
  }

  /**
   * The program that a run with a search strategy file ran (`RunRecord.program`): the one that its report names, outfmt 7's
   * first line, else outfmt 0's, where the run wrote them. Undefined for any other run, and where neither names one (a dry run).
   */
  private async programOfRun(snapshot: RunSnapshot, result: ResultSetRef | undefined): Promise<ProgramId | undefined> {
    if (snapshot.strategy === undefined || result === undefined) return undefined;
    for (const output of [7, 0] as const) {
      const start = await this.deps.data.readOutputRange(snapshot.runId, output, 0, Math.min(REPORT_START_BYTES, result.byteLengths[output])).catch(() => undefined);
      const program = start === undefined ? undefined : programOfReport(new TextDecoder().decode(start));
      if (program !== undefined) return program;
    }
    return undefined;
  }

  /** Opens one output of a run that kept its outputs without reading it (a binary one, which is not shown): rejects as `readOutput` when it cannot be read. */
  async checkOutput(runId: string, output: RunOutput): Promise<void> {
    if (this.findSearch(runId)?.result === undefined) throw new Error('run has no outputs');
    await this.deps.data.readOutputRange(runId, output, 0, 0);
  }

  /** One output of a run that kept its outputs (a completed run, or a failed run: what the CLI leaves before its error). */
  async readOutput(runId: string, output: RunOutput): Promise<string> {
    if (this.findSearch(runId)?.result === undefined) throw new Error('run has no outputs');
    return new TextDecoder().decode(await this.deps.data.readOutput(runId, output));
  }

  /** The HSP records of a completed run (docs/web/abi_v2.md §8). */
  async readHits(runId: string): Promise<readonly HspRecord[]> {
    if (this.findSearch(runId)?.status !== 'completed') throw new Error('run is not completed');
    return this.deps.data.readHits(runId);
  }

  /** The warnings of a completed run, as the CLI writes them to standard error. */
  async readDiagnostics(runId: string): Promise<string> {
    if (this.findSearch(runId)?.status !== 'completed') throw new Error('run is not completed');
    return this.deps.data.readDiagnostics(runId);
  }

  /** Reads the storage status again; it keeps polling while the start-up cleanup runs. */
  async refreshStorage(): Promise<void> {
    let storage: StorageInfo;
    try {
      storage = await this.deps.data.storageInfo();
    } catch {
      return; // The status is informative; a failure to read it must not affect runs.
    }
    this.state.set({ ...this.state.get(), storage });
    if (storage.cleanup.state === 'pending') setTimeout(() => void this.refreshStorage(), CLEANUP_POLL_MS);
  }

  /** The run input that a search of these dataset revisions takes: the one that a run of the session took already, else one built from them. */
  runInput(revisionIds: readonly string[]): Promise<RunInput> {
    return this.runInputs.get(runInputKey(revisionIds)) ?? this.deps.data.buildRunInput(revisionIds);
  }

  /**
   * The run input of these dataset revisions (`runInput`), and the reading of their files that tells whether each is still the
   * one that was read (`DataGateway.unchanged`), but for those that the building read whole. The input is a copy that no edit
   * reaches, so a run can start before that reading ends.
   */
  private takeInput(revisionIds: readonly string[]): TakenInput {
    const kept = this.runInputs.has(runInputKey(revisionIds));
    const input = this.runInput(revisionIds);
    const check = fileCheck(async (signal) => (kept || (await input).filesUnread === true ? this.deps.data.unchanged(revisionIds, signal) : []));
    return { input, check };
  }

  /**
   * The reading of the user's search strategy file that tells whether it is still the one that the page read when it was chosen
   * (`SearchRequest.strategy`): one for all requests of a press. The next choice of a file takes its place in the form.
   */
  private strategyCheck({ strategy: copy, strategyOnDisk: file }: SearchRequest, made: Made): readonly InputCheck[] {
    if (copy === undefined || file === undefined) return [];
    let check = made.strategies.get(file);
    if (check === undefined) {
      check = fileCheck((signal) =>
        this.deps.data.compareFile(file, copy, signal).catch((error: unknown) => {
          throw failureText(error).name === 'ChangedFileError' ? new ChangedFileError(file.name, 'field', { cause: error }) : error;
        }),
      );
      made.strategies.set(file, check);
      made.checks.push(check);
    }
    return [{ check }];
  }

  /** The reading of the user's files that the page made the bytes of a tool run's file of (`ToolDirectoryFile.madeOf`), of which the run has a copy. */
  private madeCheck({ name, unchecked, madeOf }: ToolDirectoryFile): readonly InputCheck[] {
    if (unchecked === true) return [{ check: fileCheck(async () => [name]) }];
    return madeOf === undefined ? [] : [{ check: fileCheck((signal) => this.deps.data.unchanged(madeOf, signal)) }];
  }

  /**
   * The reading of the user's file that a tool run reads itself, which begins once the engine starts the run: Firefox gives the
   * run a file that grew while it waited cut at its old size, and only a later reading finds the rest.
   */
  private readCheck({ file, blocks }: DirectoryFile): readonly InputCheck[] {
    return blocks === undefined ? [] : [{ check: fileCheck((signal) => this.deps.data.compareFile(file as File, blocks, signal)) }];
  }

  /**
   * Has a run wait for these readings of its files (`FileCheck`): it keeps its results only once they
   * have ended (`filesChecked`), and one that finds a changed file ends the run then, whether it waits for the engine or has it.
   * The files that could not be checked are named in its record. All readings of a run are given at once: a tool run has those of
   * `madeCheck` when it is queued or those of `readCheck` when it starts, as its files are the page's or the user's own.
   */
  private checkFiles(runId: string, uses: readonly InputCheck[]): void {
    if (uses.length === 0) return;
    for (const { check } of uses) check.runs.add(runId);
    const each = uses.map(({ role, check }) => check.ended.catch((error: unknown) => Promise.reject(role === undefined ? toError(error) : inputFailure(role, error))));
    const ended = Promise.all(each).then((unchecked) => {
      checks.done = true;
      const uncheckedFiles = Object.freeze([...new Set(unchecked.flat())]);
      if (uncheckedFiles.length > 0 && this.fileChecks.get(runId) === checks) this.updateFiles(runId, { uncheckedFiles });
      return uncheckedFiles;
    });
    const checks: RunFileChecks = { of: uses.map(({ check }) => check), ended, done: false };
    this.fileChecks.set(runId, checks);
    ended.catch((error: Error) => {
      const view = this.find(runId);
      if (view === undefined) return;
      // Neither does anything to a run that ended meanwhile, which let the reading go (`releaseFiles`).
      if (!this.endQueued(runId, view, { status: 'failed', error: failureSentence(error) })) this.failActive(runId, error);
    });
  }

  /** Resolves once the files of a run whose engine has ended were read (`checkFiles`), and rejects where one has changed. */
  private async filesChecked(runId: string): Promise<void> {
    const checks = this.fileChecks.get(runId);
    if (checks === undefined || checks.done) return;
    const from = this.deps.now();
    this.updateFiles(runId, { fileWait: { from } });
    await checks.ended;
    this.updateFiles(runId, { fileWait: { from, to: this.deps.now() } });
  }

  private updateFiles(runId: string, record: Pick<RunRecord, 'fileWait' | 'uncheckedFiles'>): void {
    if (this.findTool(runId) === undefined) this.update(runId, { record });
    else this.updateTool(runId, { record });
  }

  /** Lets go of the readings of a run's files as it ends; one that no other run waits for stops. */
  private releaseFiles(runId: string): void {
    const checks = this.fileChecks.get(runId);
    this.fileChecks.delete(runId);
    for (const { runs, stop } of checks?.of ?? []) if (runs.delete(runId) && runs.size === 0) stop.abort();
  }

  /**
   * Freezes the run input of an input. Dataset inputs use the revisions as they are; text
   * and files first become a source with a record table, which `made` lists to be dropped. The
   * run input of the same dataset revisions is built once and shared by the snapshots that
   * use it (a subject kept for many searches is held once); the revisions of text and files
   * are never used again. `checks` gets the reading of its files that the run waits for before it keeps its results.
   */
  private async snapshotInput(
    role: string,
    input: SequenceInput,
    name: string,
    reader: FastaReader,
    made: Made,
    checks: InputCheck[],
    signal: AbortSignal | undefined,
  ): Promise<InputSnapshot> {
    try {
      // A stopped enqueue has let go of what it made (`enqueueInTurn`), and makes nothing more.
      signal?.throwIfAborted();
      let taken: TakenInput;
      let revisionIds: readonly string[];
      let plainName: string | undefined;
      if ('dataset' in input) {
        plainName = input.dataset.plainName;
        revisionIds = Object.freeze([...input.dataset.revisionIds]);
        const key = runInputKey(revisionIds);
        // One reading of the files for all requests of a press.
        taken = made.taken.get(key) ?? this.takeInput(revisionIds);
        made.taken.set(key, taken);
        if (!this.runInputs.has(key)) {
          this.runInputs.set(key, taken.input);
          made.runInputs.push(key);
          taken.input.catch(() => this.runInputs.delete(key));
        }
      } else {
        const file = 'file' in input ? input.file : new File([input.text], name, { type: 'text/plain' });
        const source = await this.deps.data.addSource(file, undefined, undefined, undefined, !('file' in input));
        made.sources.push(source.sourceId);
        // The data layer decompresses a compressed file and gives the name without the suffix.
        if (source.inflatedFrom !== undefined) plainName = source.name;
        const revision = await this.deps.data.indexSource(source.sourceId, reader);
        revisionIds = Object.freeze([revision.revisionId]);
        taken = this.takeInput(revisionIds);
      }
      made.checks.push(taken.check);
      checks.push({ role, check: taken.check });
      const { bytes, sha256, records, recordStarts, recordEnds, assembled } = await taken.input;
      // Pasted text is a file that LOSAT made, named by the run (`inputName`): the page offers it with the run (line WQA's D22, DECISIONS 44).
      const from = 'dataset' in input ? input.dataset.from : 'text' in input ? [{ name: 'pasted text', records: records.count, leftOut: [], leftOutCount: 0 }] : undefined;
      return Object.freeze({
        name,
        ...(plainName === undefined ? {} : { plainName }),
        bytes,
        sha256,
        revisionIds,
        records,
        recordStarts,
        recordEnds,
        reader,
        ...(assembled === true ? { assembled: true as const } : {}),
        ...(from === undefined ? {} : { from: Object.freeze(from) }),
      });
    } catch (error) {
      throw inputFailure(role, error);
    }
  }

  /**
   * Takes, for runs about to be queued, the shared lock of each taxonomy ID whose saved counts they read, and checks
   * that each such file can still be read (a copy replaced or removed after it was chosen cannot). From then until a
   * run ends, Replace, Delete and a download of that ID refuse (the counts store takes the lock exclusive with
   * `ifAvailable`), in this tab and the others. Returns why the runs cannot be queued, having let go what it took, or
   * undefined when each run holds its locks. Without `countsLocks`, runs hold nothing.
   */
  private async holdCounts(uses: ReadonlyArray<{ readonly runId: string; readonly taxid: number; readonly file: Blob }>): Promise<string | undefined> {
    const locks = this.deps.countsLocks;
    if (locks === undefined || uses.length === 0) return undefined;
    const taken: Array<{ readonly runId: string; readonly release: () => void }> = [];
    const refuse = (message: string): string => {
      for (const { release } of taken) release();
      return message;
    };
    for (const { runId, taxid, file } of uses) {
      const release = await locks.holdShared(taxid);
      if (release === undefined) return refuse(`The saved counts for ${taxid} are being written or removed. Run again when that ends.`);
      taken.push({ runId, release });
      if (!(await readable(file))) return refuse(replacedCounts(taxid));
    }
    for (const { runId, release } of taken) {
      const before = this.countsHolds.get(runId);
      this.countsHolds.set(
        runId,
        before === undefined
          ? release
          : () => {
              before();
              release();
            },
      );
    }
    return undefined;
  }

  /** Lets go the saved-counts locks of a run that ended or left the queue. */
  private releaseCounts(runId: string): void {
    const release = this.countsHolds.get(runId);
    this.countsHolds.delete(runId);
    release?.();
  }

  private pump(): void {
    if (this.active !== undefined) return;
    const next = this.queue.shift();
    if (next === undefined) return;
    this.active = next;
    void this.execute(next);
  }

  private async execute(runId: string): Promise<void> {
    const job = this.formatJobs.get(runId);
    if (job !== undefined) {
      await this.executeFormat(job);
      return;
    }
    const letters = this.lettersJobs.get(runId);
    if (letters !== undefined) {
      await this.executeLetters(letters);
      return;
    }
    const view = this.find(runId);
    if (view === undefined) throw new Error(`missing run ${runId}`);
    if (isToolRun(view)) {
      await this.executeTool(runId, view);
      return;
    }
    const { snapshot } = view;
    const conffile = this.conffiles.get(runId);
    const strategy = this.strategies.get(runId);
    const files = this.runDirectories.get(runId);
    let staged = false;
    const startedAt = this.deps.now();
    // The files that the run made besides its outputs, which a completed and a failed run keep, and
    // whether the engine ended the output of a failed run with `fail`, after which the data layer has
    // the warnings that it wrote before its error (a completed run's are in its results).
    let runFiles: readonly RunFile[] | undefined;
    let outputFailed = false;
    // Why the run was stopped (stopActive), if it was.
    let stop: Error | undefined;
    const stopped = new Promise<never>((_, reject) => {
      this.stopActive = (error) => {
        stop ??= error;
        reject(error);
      };
    });
    stopped.catch(() => undefined);
    try {
      this.update(runId, { status: 'preparing', record: { startedAt } });
      // The run's outputs and its archive (runStreams).
      const output = await stageOutputs(this.deps.data.openRun(runId, runStreams(snapshot.argv)), stopped, () => this.deps.data.discardRun(runId));
      staged = true;
      // A stop that came with the sink found no search to end: the engine has not started it, and does not.
      if (stop !== undefined) throw stop;
      const search = this.deps.engine.run(
        {
          runId,
          argv: snapshot.argv,
          ...(snapshot.queryFile === undefined ? { query: engineInput(snapshot.query) } : {}),
          ...(snapshot.database === undefined ? { subject: engineInput(snapshot.subject) } : {}),
          ...(files === undefined || files.length === 0 ? {} : { files }),
          // The BLASTDB of the run's command (`BLASTDB=<folders> losat …`, argv.ts `commandWords`): the engine has it too.
          ...(snapshot.database?.blastdbEnv === undefined ? {} : { blastdb: snapshot.database.blastdbEnv }),
          requestedThreads: snapshot.requestedThreads,
          ...(snapshot.windowMasker === undefined ? {} : { windowMasker: engineCounts(snapshot.windowMasker) }),
          ...(snapshot.conffile === undefined || conffile === undefined ? {} : { conffile: { name: snapshot.conffile.name, file: conffile } }),
          ...(snapshot.strategy === undefined || strategy === undefined ? {} : { strategy: { name: snapshot.strategy.name, file: strategy } }),
        },
        output,
        (phase) => this.onPhase(runId, phase),
        (progress) => this.update(runId, { engineDownload: progress }),
      ).then(
        async (ended) => {
          await this.filesChecked(runId);
          return ended;
        },
        async (error: unknown) => {
          // Nor does a failed run keep anything that was made of a file that changed.
          await this.filesChecked(runId);
          runFiles = runFilesOf(error);
          outputFailed = runOutputFailedOf(error);
          throw error;
        },
      );
      const runtime = await Promise.race([search, stopped]);
      runFiles = runtime.runFiles;
      if (stop !== undefined) throw stop;
      this.update(runId, { status: 'finalizing' });
      const commit = this.deps.data.commitRun(runId).then(async (result) => ({ result, program: await this.programOfRun(snapshot, result) }));
      const { result, program } = await Promise.race([commit, stopped]).catch((error: unknown) => {
        // Results that the commit makes after the run ended are deleted, also where its answer was lost on the way.
        const drop = () => this.deps.data.deleteRun(runId);
        void commit.then(drop, drop).catch(() => undefined);
        throw error;
      });
      this.update(runId, {
        status: 'completed',
        result,
        record: {
          endedAt: this.deps.now(),
          runtimePath: runtime.path,
          threads: runtime.threads,
          ...(program === undefined ? {} : { program }),
          engineBuild: runtime.engineBuild,
          ...(runtime.fallbackReason === undefined ? {} : { fallbackReason: runtime.fallbackReason }),
          ...(runtime.runtimeGeneration === undefined ? {} : { runtimeGeneration: runtime.runtimeGeneration }),
          ...(runtime.memory === undefined ? {} : { memory: runtime.memory }),
          ...(runtime.subjectRetained === undefined ? {} : { subjectRetained: runtime.subjectRetained }),
          messages: runtime.messages,
          ...(runtime.shownIds === undefined ? {} : { shownIds: runtime.shownIds }),
          ...(runtime.windowMasker === undefined
            ? {}
            : { windowMasker: { ...runtime.windowMasker, ...(snapshot.windowMasker?.origin === undefined ? {} : { origin: snapshot.windowMasker.origin }) } }),
          ...(runFiles === undefined ? {} : { runFiles }),
          ...(runtime.printed === undefined ? {} : { printed: runtime.printed }),
          ...(runtime.readRecords === undefined ? {} : { readRecords: runtime.readRecords }),
          ...(runtime.databaseListApplied === undefined ? {} : { databaseListApplied: runtime.databaseListApplied }),
        },
      });
    } catch (error) {
      const cancelled = error instanceof RunCancelledError || this.cancelRequested.has(runId);
      // A failed run keeps the outputs that the CLI leaves before its error, and the warnings that it wrote before it
      // (stream 3), which the data layer commits as it commits a completed run's (docs/web/abi_v2.md §5; line WQA's
      // sweep, D3, 2026-11-19, and D15, 2026-11-20). A stop (Cancel, the end of the Data worker) ends that wait, and the
      // other discards are not waited for: a Data worker that does not answer must not keep the run from ending (line
      // WQA's sweep, D2). What was kept after the wait ended is deleted.
      let kept: KeptRun | undefined;
      if (staged && outputFailed && !cancelled && stop === undefined) {
        const keeping = this.deps.data.keepFailedRun(runId);
        kept = await Promise.race([keeping, stopped]).catch(() => {
          const drop = () => this.deps.data.deleteRun(runId);
          void keeping.then((late) => (late === undefined ? undefined : drop()), drop).catch(() => undefined);
          return undefined;
        });
      } else if (staged) void this.deps.data.discardRun(runId).catch(() => undefined);
      this.update(runId, {
        status: cancelled ? 'cancelled' : 'failed',
        ...(kept?.result === undefined ? {} : { result: kept.result }),
        record: {
          endedAt: this.deps.now(),
          ...(cancelled ? {} : { error: failureSentence(error) }),
          ...(cancelled || runFiles === undefined ? {} : { runFiles }),
          ...(cancelled || !kept?.diagnostics ? {} : { diagnostics: kept.diagnostics }),
        },
      });
    } finally {
      this.stopActive = undefined;
      // A completed run that keeps its archive keeps its registry file and its directory for the outputs made from the
      // archive (`format`; WUX-3 design §5.2), whose blast_formatter reads the registry as the search did; any other run
      // lets them go: one that does not complete, and one from which nothing is made (`archiveOf`: no archive, as a dry
      // run, a lost one, or one that blast_formatter cannot read). The snapshot keeps the registry's name, size and SHA-256.
      // A completed search of a database keeps both whatever its archive, for the letters of its subjects (`lettersTurn`),
      // which blastdbcmd reads with them (`archiveReads`).
      this.strategies.delete(runId);
      const ended = this.findSearch(runId);
      const archive = ended === undefined ? undefined : archiveOf(ended);
      if ((archive === undefined || !('output' in archive)) && (ended?.status !== 'completed' || ended.snapshot.database === undefined)) {
        this.conffiles.delete(runId);
        this.runDirectories.delete(runId);
      }
      this.releaseCounts(runId);
      this.cancelRequested.delete(runId);
      this.active = undefined;
      void this.refreshStorage();
      this.pump();
    }
  }

  private async executeTool(runId: string, view: ToolRunView): Promise<void> {
    const { snapshot } = view;
    const directory = this.toolDirectories.get(runId) ?? [];
    const startedAt = this.deps.now();
    try {
      this.updateTool(runId, { status: 'preparing', record: { startedAt, phaseTimes: { preparing: startedAt } } });
      let runningAt = startedAt;
      const input: ToolInputShare = {
        names: toolInputNames(snapshot.argv, runFileNames(directory)),
        onRead: (percent) => this.updateTool(runId, { inputRead: percent }),
      };
      const onPhase = (phase: 'running' | 'finalizing') => {
        const at = this.deps.now();
        if (phase === 'running') {
          runningAt = at;
          this.checkFiles(runId, directory.flatMap((entry) => this.readCheck(entry)));
          this.updateTool(runId, { status: 'running', record: { phaseTimes: { preparing: startedAt, running: at } } });
        } else {
          this.updateTool(runId, {
            status: 'finalizing',
            record: { phaseTimes: { preparing: startedAt, running: runningAt, finalizing: at } },
          });
        }
      };
      const { status, summary } = await this.runStagedTool(runId, runId, snapshot.argv, directory, undefined, onPhase, {
        input,
        onDownload: (progress) => this.updateTool(runId, { engineDownload: progress }),
        ...(snapshot.blastdb === undefined ? {} : { blastdb: snapshot.blastdb }),
      });
      const stdout: ToolOutputEntry = Object.freeze({
        key: 'stdout',
        name: 'stdout',
        size: summary.stdoutSize,
      });
      const stderr: ToolOutputEntry = Object.freeze({ key: 'stderr', name: 'stderr', size: summary.stderrSize });
      const files: ToolOutputEntry[] = summary.files.map((file) => {
        const option = toolFileOptionLabel(snapshot.argv, file.name);
        const counts = isCountsOutputFile(snapshot.stage, snapshot.argv, file.name, snapshot.tool);
        return Object.freeze({
          key: file.key,
          name: file.name,
          size: file.size,
          ...(option === undefined ? {} : { option }),
          ...(counts ? { isCounts: true as const } : {}),
        });
      });
      this.updateTool(runId, {
        status: status === 0 ? 'completed' : 'failed',
        record: {
          endedAt: this.deps.now(),
          exitStatus: status,
          stdout,
          stderr,
          files: Object.freeze(files),
          ...(this.deps.toolRuntime === undefined
            ? {}
            : { runtimePath: this.deps.toolRuntime.path, engineBuild: this.deps.toolRuntime.engineBuild }),
          ...(status === 0 ? {} : { error: `Exit status ${status}` }),
        },
      });
    } catch (error) {
      const cancelled = error instanceof RunCancelledError || this.cancelRequested.has(runId);
      this.updateTool(runId, {
        status: cancelled ? 'cancelled' : 'failed',
        record: {
          endedAt: this.deps.now(),
          ...(cancelled ? {} : { error: failureSentence(error) }),
        },
      });
    } finally {
      this.toolDirectories.delete(runId);
      this.deps.sessionFiles?.release(`run:${runId}`);
      this.releaseCounts(runId);
      this.cancelRequested.delete(runId);
      this.active = undefined;
      void this.refreshStorage();
      this.pump();
    }
  }

  /**
   * Makes -outfmt `job.value` of a run from its archive (`format`): blast_formatter on the run's archive, under its name
   * (`archiveFileName`, read through `archiveOf` at the run: `getArchiveFile`), beside the run's kept files (its database),
   * through the tool path of Tools (`runStagedTool`), its outputs kept with the run (`openToolRun`'s `madeFrom`).
   */
  private async executeFormat(job: MadeJob): Promise<void> {
    const key = keyOf(job);
    try {
      const view = this.findSearch(job.runId);
      if (view === undefined) throw new Error('run has no outputs');
      job.startedAt = this.deps.now();
      this.publishFormats();
      const archiveName = archiveFileName(view.snapshot);
      const archive = await this.getArchiveFile(job.runId, archiveName);
      // blast_formatter's options and their defaults: without them the run's formatting options could not be given.
      const description = await this.formatterDescription();
      const { argv, command } =
        job.alignments === undefined ? madeFormat(view.snapshot, job.value, description) : madeAlignments(view.snapshot, job.alignments, description);
      if (this.cancelRequested.has(job.id)) throw new RunCancelledError(job.id);
      // The archive, beside the files and the BLASTDB that it is formatted with (`archiveReads`: the Command: line's BLASTDB,
      // line WUX's W5-c; the registry file under its -conffile name, which `madeFormat` passes).
      const own: DirectoryFile[] = [{ name: archiveName, file: archive }];
      const { files, blastdb } = this.archiveReads(view);
      const directory = [...notNamedIn(files, own), ...own];
      const { status, summary } = await this.runStagedTool(job.id, job.id, argv, directory, job.runId, () => undefined, blastdb === undefined ? {} : { blastdb });
      if (status !== 0) {
        // blast_formatter's refusal, in its words (standard error), is the value's answer: it is not asked again.
        const words = new TextDecoder().decode(await this.deps.data.readToolOutputRange(job.id, 'stderr', 0, summary.stderrSize)).trim();
        job.reject(new NotMadeError(words === '' ? `Exit status ${status}` : words));
        return;
      }
      const seqIds = job.alignments === undefined ? undefined : await this.madeSeqIds(job, view.snapshot, archiveName, description, directory, blastdb);
      job.resolve({ kind: 'made', id: job.id, command, stdoutSize: summary.stdoutSize, files: summary.files, ...(seqIds === undefined ? {} : { seqIds }) });
    } catch (error) {
      // A cancel or a failure of the page's side leaves no answer: a later request makes the value again. A cancel
      // rejects as one (`RunCancelledError`), whatever the tool's run threw as it stopped: its save says nothing.
      if (this.made.get(key) === job) this.made.delete(key);
      job.reject(this.cancelRequested.has(job.id) && !(error instanceof RunCancelledError) ? new RunCancelledError(job.id) : error);
    } finally {
      this.formatJobs.delete(job.id);
      this.cancelRequested.delete(job.id);
      this.active = undefined;
      this.publishFormats();
      void this.refreshStorage();
      this.pump();
    }
  }

  /** The reading of a turn (`LettersTurn.read`): each step's blastdbcmds are the turn's `reading` while they run. */
  private async *readLetters(
    job: LettersJob,
    from: string,
    runs: readonly DatabaseRun[],
    checkOpen: () => void,
    signal: AbortSignal | undefined,
  ): AsyncGenerator<DatabaseSequences, void, void> {
    checkOpen();
    const search = this.findSearch(from);
    // A run saved before the engine said whether its list applied reads as one without a list.
    const listed = search?.record.databaseListApplied === true;
    const database = search?.snapshot.database;
    const ownIds = search !== undefined && database !== undefined && databaseFilesHaveIds(this.archiveReads(search).files.map(({ name }) => name), database.kind);
    const reading = readDatabaseRuns(runs, this.databaseOutput(job, from), checkOpen, listed, ownIds);
    try {
      for (;;) {
        const step = reading.next();
        job.reading = step;
        const { done, value } = await step.catch((error: unknown) => {
          throw signal?.aborted ? signal.reason : error;
        });
        signal?.throwIfAborted();
        if (done === true) return;
        yield value;
      }
    } finally {
      void reading.return(undefined).catch(() => undefined);
    }
  }

  /** Gives a turn (`lettersTurn`) the engine, until it ends and its last blastdbcmd has stopped. */
  private async executeLetters(job: LettersJob): Promise<void> {
    job.startedAt = this.deps.now();
    this.publishLetters();
    job.start();
    await job.ended;
    // Its stop is this turn's (`stopActive`), not that of the run that comes next.
    await job.reading?.catch(() => undefined);
    this.lettersJobs.delete(job.id);
    this.active = undefined;
    this.publishLetters();
    void this.refreshStorage();
    this.pump();
  }

  /**
   * Runs the blastdbcmds of a turn on what blast_formatter reads the run's database with (`archiveReads`: the files given to
   * the search, its registry file, its BLASTDB) and the alias files of the sequences asked for, or the file of their IDs, as
   * `form` needs them (`databaseFiles`): each gives what `form` says of them (`databaseArgv`). The first OIDs of the database's
   * volumes, which the alias files need, are asked for once a turn (`databaseStarts`, `LettersJob.starts`), and again after a
   * failure.
   */
  private databaseOutput(job: LettersJob, runId: string): DatabaseOutput {
    return async (run, form) => {
      const view = this.findSearch(runId);
      const database = view?.snapshot.database;
      if (view === undefined || database === undefined || !this.runDirectories.has(runId)) throw new Error('the files of the database that the run searched are not kept');
      if (job.runId !== runId) {
        job.runId = runId;
        this.publishLetters();
      }
      const reads = this.archiveReads(view);
      const prefix = databaseAliasPrefix(reads.files);
      let volumes: readonly number[] = [0];
      if (form !== 'titlesByIds') {
        let starts = job.starts.get(runId);
        if (starts === undefined) {
          starts = this.databaseStarts(job.id, database, reads, prefix);
          job.starts.set(runId, starts);
          void starts.catch(() => job.starts.delete(runId));
        }
        volumes = await starts;
      }
      const made = madeFiles(databaseFiles(database, run, prefix, form, volumes));
      return this.blastdbcmdOutput(job.id, databaseArgv(database, run, prefix, form, volumes), reads, made, databaseOutputLimit(run, form));
    };
  }

  /**
   * The first OID of each volume of a run's database: the volumes that blastdbcmd names (-info), of the database and of the
   * alias files that it names below it, each once, and where there are several, the first OID of each, from an alias file over
   * them (`volumeStartFiles`).
   */
  private async databaseStarts(job: string, database: DatabaseSnapshot, reads: ArchiveReads, prefix: string): Promise<readonly number[]> {
    const volumes = new Set<string>();
    const asked = new Set<string>();
    for (let names: readonly string[] = [database.name]; names.length > 0; ) {
      const listed = infoVolumes(await this.blastdbcmdOutput(job, infoArgv(database, names), reads, [], DATABASE_INFO_BYTES), database);
      for (const volume of listed.volumes) volumes.add(volume);
      names = listed.aliases.filter((alias) => !asked.has(alias));
      for (const alias of names) asked.add(alias);
    }
    if (volumes.size === 1) return [0];
    const made = madeFiles(volumeStartFiles(database, [...volumes], prefix));
    return volumeStarts(await this.blastdbcmdOutput(job, volumeStartArgv(database, prefix), reads, made, volumes.size * 24), volumes.size);
  }

  /**
   * The standard output of a blastdbcmd, run through the tool path of Tools (`runStagedTool`) on what blast_formatter reads
   * the search's database with (`reads`, `archiveReads`), its registry file named by -conffile as the search named it, and
   * the files `made` for it, as part of the turn `job`; more than `most` bytes are refused. Its outputs are a tool run of their own, not among the search
   * run's, whose results may be gone: they are read once and deleted.
   */
  private async blastdbcmdOutput(job: string, argv: readonly string[], reads: ArchiveReads, made: readonly DirectoryFile[], most: number): Promise<Uint8Array> {
    const id = this.deps.newRunId();
    const registry = reads.conffile === undefined ? [] : ['-conffile', reads.conffile];
    const { status, summary } = await this.runStagedTool(job, id, [...argv, ...registry], [...reads.files, ...made], undefined, () => undefined, reads.blastdb === undefined ? {} : { blastdb: reads.blastdb });
    try {
      if (status !== 0) {
        const words = new TextDecoder().decode(await this.deps.data.readToolOutputRange(id, 'stderr', 0, summary.stderrSize)).trim();
        throw new BlastdbcmdRefusal(words === '' ? `blastdbcmd ended with exit status ${status}` : words);
      }
      if (summary.stdoutSize > most) throw new BlastdbcmdTooLarge(`blastdbcmd gave ${summary.stdoutSize} bytes for these sequences, more than the ${most} that are read at once: choose fewer sequences`);
      return await this.deps.data.readToolOutputRange(id, 'stdout', 0, summary.stdoutSize);
    } finally {
      void this.deps.data.deleteRun(id).catch(() => undefined);
    }
  }

  /** Shows the turns of `lettersTurn` (`AppState.letters`): those of `lettersJobs`, the one that has the engine with its start. */
  private publishLetters(): void {
    const letters = [...this.lettersJobs.values()].map((job): LettersJobView => ({
      runId: job.runId,
      runNumber: this.findSearch(job.runId)?.snapshot.number ?? 0,
      ...(job.startedAt === undefined ? {} : { startedAt: job.startedAt }),
    }));
    this.state.set({ ...this.state.get(), letters: Object.freeze(letters) });
  }

  /**
   * Each HSP's subject Seq-ids (`MadeOutput.seqIds`), which the alignments job of a run with a negative list asks after
   * its outfmt 0 text (`executeFormat`): blast_formatter on the same archive and directory (`seqIdsFormatterArgv`),
   * through the same tool path, kept with the run. None without a list (`negativeList`), and none where blast_formatter
   * refuses: the results then withhold every made heading of several definition lines. A cancel or a failure of the page's
   * side deletes the text made before them, which nobody holds yet, and rejects the job as for the text.
   */
  private async madeSeqIds(
    job: MadeJob,
    snapshot: RunSnapshot,
    archiveName: string,
    description: ToolDescription,
    directory: readonly DirectoryFile[],
    blastdb: string | undefined,
  ): Promise<MadeOutput['seqIds']> {
    if (negativeList(snapshot.argv) === undefined) return undefined;
    const id = this.deps.newRunId();
    try {
      if (this.cancelRequested.has(job.id)) throw new RunCancelledError(job.id);
      const argv = seqIdsFormatterArgv(archiveName, description, snapshot.conffile?.name);
      const { status, summary } = await this.runStagedTool(job.id, id, argv, directory, job.runId, () => undefined, blastdb === undefined ? {} : { blastdb });
      if (status === 0) return { id, stdoutSize: summary.stdoutSize };
      void this.deps.data.deleteRun(id).catch(() => undefined);
      return undefined;
    } catch (error) {
      void this.deps.data.deleteRun(job.id).catch(() => undefined);
      throw error;
    }
  }

  /**
   * What blast_formatter is given beside the archive of search `runId` (`ArchiveReads`), or undefined for a run that is
   * not a search of this session: Format Archive's form builds its run directory with these files (`BlastFormatterDraft`).
   */
  archiveReadsOf(runId: string): ArchiveReads | undefined {
    const view = this.findSearch(runId);
    return view === undefined ? undefined : this.archiveReads(view);
  }

  /**
   * What blast_formatter is given beside the archive of search `view` (`ArchiveReads`): the files given to the search that
   * the run keeps for its archive (`runDirectories`) and its registry file under its -conffile name (`conffiles`), and the
   * search's BLASTDB (`runCommandEnv`). The one source of what a tool run on a search's files gets: every blast_formatter run
   * on a run's archive, a format made from it and the alignments job's text and Seq-ids (`executeFormat`, `madeSeqIds`) and
   * Format Archive's archive of this session (`archiveReadsOf`), and the blastdbcmds of the Download of a database's subjects
   * (`databaseOutput`), which name the registry with -conffile (`ArchiveReads.conffile`).
   */
  private archiveReads(view: SearchRunView): ArchiveReads {
    const { snapshot } = view;
    const conffile = snapshot.conffile === undefined ? undefined : this.conffiles.get(snapshot.runId);
    const registry: DirectoryFile[] = conffile === undefined ? [] : [{ name: snapshot.conffile!.name, file: conffile }];
    const files = [...notNamedIn(this.runDirectories.get(snapshot.runId) ?? [], registry), ...registry];
    const blastdb = runCommandEnv(snapshot)?.blastdb;
    return { files, ...(blastdb === undefined ? {} : { blastdb }), ...(conffile === undefined ? {} : { conffile: snapshot.conffile!.name }) };
  }

  /** Asks the engine for blast_formatter's description (`formatterDescription`); a failure is forgotten, so that it is asked again. */
  private describeFormatter(): Promise<ToolDescription> {
    const describeTool = this.deps.engine.describeTool;
    if (describeTool === undefined) return Promise.reject(new Error('This engine does not support running tools.'));
    const asked = describeTool.call(this.deps.engine, 'blast_formatter');
    asked.catch(() => {
      if (this.formatterDescribed === asked) this.formatterDescribed = undefined;
    });
    return asked;
  }

  /** Shows the outputs being made (`AppState.formats`): those of `formatJobs`, in the order they were asked, the one making with its start. */
  private publishFormats(): void {
    const formats = [...this.formatJobs.values()].map((job): FormatJobView => ({
      runId: job.runId,
      runNumber: this.findSearch(job.runId)?.snapshot.number ?? 0,
      value: job.value,
      ...(job.startedAt === undefined ? {} : { startedAt: job.startedAt }),
      ...(job.alignments === undefined ? {} : { alignments: true as const }),
    }));
    this.state.set({ ...this.state.get(), formats: Object.freeze(formats) });
  }

  /**
   * Runs a tool on the engine with its outputs staged in the data layer as tool run `id` (`openToolRun`, among the outputs
   * of a search run with `madeFrom`): the one path of the runs of Tools and of the outputs made from a run's archive
   * (`format`). Stage, run, commit; a stop (Cancel, the end of the Data worker) ends each wait at once, and what was staged
   * is deleted. `job` is the job that has the engine (`active`), which the tool's start shows as started (`hasStarted`):
   * `id` itself, but for the Seq-ids that an alignments job asks after its text (`madeSeqIds`). `phase` says when the tool
   * starts and when its outputs are sealed; `options` are the engine's: the `BLASTDB` of the tool's command (that of the
   * search whose archive a made output reads), and who is told of its input read.
   */
  private async runStagedTool(
    job: string,
    id: string,
    argv: readonly string[],
    directory: readonly DirectoryFile[],
    madeFrom: string | undefined,
    phase: (phase: 'running' | 'finalizing') => void,
    options: Pick<ToolRunOptions, 'blastdb' | 'input' | 'onDownload'> = {},
  ): Promise<{ readonly status: number; readonly summary: ToolOutputsSummary }> {
    let stop: Error | undefined;
    const stopped = new Promise<never>((_, reject) => {
      this.stopActive = (error) => {
        stop ??= error;
        reject(error);
      };
    });
    stopped.catch(() => undefined);
    const controller = new AbortController();
    this.toolAbort = controller;
    let staged = false;
    let committing = false;
    let sink: ToolStorageSink | undefined;
    try {
      // As a search's outputs: a stop ends the wait at once, and a run staged later is deleted.
      await stageOutputs(this.deps.data.openToolRun(id, madeFrom), stopped, () => this.deps.data.deleteRun(id));
      staged = true;
      if (stop !== undefined) throw stop;
      sink = new ToolStorageSink((command) => this.deps.data.toolOutput(id, command));
      const runTool = this.deps.engine.runTool;
      if (runTool === undefined) throw new Error('This engine does not support running tools.');
      const runPromise = runTool.call(this.deps.engine, argv, {
        directory,
        ...options,
        onStart: () => {
          this.started = job;
          phase('running');
        },
        sinks: sink.sinks,
        signal: controller.signal,
      });
      const checked = runPromise.then(async (ended) => {
        await this.filesChecked(job);
        return ended;
      });
      const result = await Promise.race([checked, stopped]);
      if (stop !== undefined) throw stop;
      phase('finalizing');
      committing = true;
      const commit = sink.commit();
      const summary = await Promise.race([commit, stopped]).catch((error: unknown) => {
        // Outputs sealed after the run ended are deleted (same order as search's commitRun).
        const drop = () => this.deps.data.deleteRun(id);
        void commit.then(drop, drop).catch(() => undefined);
        throw error;
      });
      return { status: result.status, summary };
    } catch (error) {
      if (!committing) sink?.fail(error);
      // When committing is in progress, leave the port open so commit settles and its `drop` removes the run.
      if (staged && !committing) void this.deps.data.deleteRun(id).catch(() => undefined);
      throw error instanceof RunFileChangedError ? changedFile(error) : error;
    } finally {
      this.stopActive = undefined;
      this.toolAbort = undefined;
    }
  }

  /** Phase events are accepted only for the active, non-cancelled run. */
  private onPhase(runId: string, phase: EnginePhase): void {
    if (this.active !== runId || this.cancelRequested.has(runId)) return;
    const view = this.find(runId);
    if (view === undefined || isTerminal(view.status) || view.status === 'finalizing') return;
    if (phase === 'running') this.started = runId;
    const phaseTimes = { ...view.record.phaseTimes, [phase]: this.deps.now() };
    this.update(runId, { status: PHASE_STATUS[phase], record: { phaseTimes } });
  }

  private find(runId: string): AnyRunView | undefined {
    return this.state.get().runs.find((run) => run.snapshot.runId === runId);
  }

  private findSearch(runId: string): SearchRunView | undefined {
    const view = this.find(runId);
    return view !== undefined && !isToolRun(view) ? view : undefined;
  }

  private findTool(runId: string): ToolRunView | undefined {
    const view = this.find(runId);
    return view !== undefined && isToolRun(view) ? view : undefined;
  }

  private toolOutputEntry(runId: string, key: string): ToolOutputEntry {
    const view = this.findTool(runId);
    if (view === undefined || view.record.exitStatus === undefined) throw new Error('the run has no outputs');
    if (key === 'stdout' && view.record.stdout !== undefined) return view.record.stdout;
    if (key === 'stderr' && view.record.stderr !== undefined) return view.record.stderr;
    const file = view.record.files?.find((entry) => entry.key === key);
    if (file === undefined) throw new Error(`the run has no output ${key}`);
    return file;
  }

  private update(runId: string, change: Partial<Omit<SearchRunView, 'snapshot'>>): void {
    // A run that ends lets go of the saved counts before it is shown as ended, so that a Replace pressed then is not refused.
    if (change.status !== undefined && isTerminal(change.status)) {
      this.releaseCounts(runId);
      this.releaseFiles(runId);
    }
    this.setRuns(
      this.state.get().runs.map((run) =>
        run.snapshot.runId === runId && !isToolRun(run)
          ? { ...run, ...change, record: { ...run.record, ...change.record } }
          : run,
      ),
    );
  }

  private updateTool(runId: string, change: Partial<Omit<ToolRunView, 'snapshot'>>): void {
    if (change.status !== undefined && isTerminal(change.status)) {
      this.releaseCounts(runId);
      this.releaseFiles(runId);
    }
    this.setRuns(
      this.state.get().runs.map((run) =>
        run.snapshot.runId === runId && isToolRun(run)
          ? { ...run, ...change, record: { ...run.record, ...change.record } }
          : run,
      ),
    );
  }

  private setRuns(runs: readonly AnyRunView[]): void {
    this.state.set({ ...this.state.get(), runs: Object.freeze([...runs]) });
  }
}

/** A turn of the engine for letters of runs' databases (`Coordinator.lettersTurn`). */
interface LettersJob {
  /** Its id in the queue. */
  readonly id: string;
  /** The run whose database is read; until the first reading, the run that the turn was asked for. */
  runId: string;
  /** Gives the turn to the file that waits for it. */
  readonly start: () => void;
  /** Settles when the file, or its signal, has ended the turn. */
  readonly ended: Promise<void>;
  /** The turn's last blastdbcmd, which runs or has ended. */
  reading: Promise<unknown> | undefined;
  /** When it got the engine; undefined while it is queued. */
  startedAt: number | undefined;
  /** The first OIDs of the volumes of the database of each run that the turn reads (`databaseStarts`), by run, asked for once. */
  readonly starts: Map<string, Promise<readonly number[]>>;
}

/** An output being made, or made, from a run's archive (`Coordinator.format`): its request, which later ones join. */
interface MadeJob {
  /** Its id in the queue and in the data layer (the tool run of its outputs). */
  readonly id: string;
  readonly runId: string;
  readonly value: string;
  /** The -num_alignments of the results screen's outfmt 0 text (`Coordinator.alignments`); undefined for an output (`format`). */
  readonly alignments: number | undefined;
  readonly done: Promise<MadeOutput>;
  readonly resolve: (made: MadeOutput) => void;
  readonly reject: (error: unknown) => void;
  /** How it ended, once it has (`Coordinator.formatted`). */
  readonly settled: { readonly made: MadeOutput } | { readonly error: unknown } | undefined;
  /** When it got the engine; undefined while it is queued. */
  startedAt: number | undefined;
}

function madeJob(id: string, runId: string, value: string, alignments: number | undefined): MadeJob {
  let ok!: (made: MadeOutput) => void;
  let fail!: (error: unknown) => void;
  const done = new Promise<MadeOutput>((resolve, reject) => {
    ok = resolve;
    fail = reject;
  });
  // A request that nobody waits for any more does not end as an unhandled rejection.
  done.catch(() => undefined);
  let settled: MadeJob['settled'];
  return {
    id,
    runId,
    value,
    alignments,
    done,
    resolve: (made) => {
      settled ??= { made };
      ok(made);
    },
    reject: (error) => {
      settled ??= { error };
      fail(error);
    },
    get settled() {
      return settled;
    },
    startedAt: undefined,
  };
}

/** The key of an output made from a run's archive: the run and the -outfmt value as given. */
function madeKey(runId: string, value: string): string {
  return `${runId}\n${value}`;
}

/** A file that an option of the argv names, read from the file chosen for it: what the snapshot keeps of it, and its bytes. */
interface NamedFile {
  readonly snapshot: NamedFileSnapshot;
  readonly file: Blob;
}

/** The file as the engine takes it, under the argv's name. */
function givenFile(named: NamedFile | undefined): { readonly name: string; readonly file: Blob } | undefined {
  return named === undefined ? undefined : { name: named.snapshot.name, file: named.file };
}

/** The key of the results screen's outfmt 0 text of a run (`Coordinator.alignments`): its id, which has no line break, as every `madeKey` has. */
function alignmentsKey(runId: string): string {
  return runId;
}

/** The key in `Coordinator.made` of a job (`MadeJob`), or of the job that a view of it names (`FormatJobKey`). */
function keyOf(job: { readonly runId: string; readonly value: string; readonly alignments?: number | true | undefined }): string {
  return job.alignments === undefined ? madeKey(job.runId, job.value) : alignmentsKey(job.runId);
}

/** A request that the engine validated, with its argv, the names of its inputs, and what the engine's start read of it. */
interface Prepared {
  readonly request: SearchRequest;
  /** The run's number and the time of its "Run LOSAT" (the names of its made inputs have them). */
  readonly number: number;
  readonly queuedAt: number;
  /** The run's task (`RunSnapshot.task`), resolved once for the names of its files; undefined for none. */
  readonly task: string | undefined;
  readonly argv: readonly string[];
  readonly queryName: string;
  readonly subjectName: string;
  /** The registry file of the argv's `-conffile`. */
  readonly conffile: NamedFile | undefined;
  /** The search strategy file of the argv's `-import_search_strategy`, in the same way. */
  readonly strategy: NamedFile | undefined;
  readonly dryRun: boolean;
  /** What the run prints in place of a search, as the engine's start says; null for a search. */
  readonly prints: PrintedKind | null;
  /** Whether the run reads its inputs with NCBI's data loaders on (the validation's verdict: `[BLAST] DATA_LOADERS` of its registry). */
  readonly dataLoaders: boolean;
  /** Whether the run parses Seq-ids from deflines (the validation's verdict: `-parse_deflines`). */
  readonly parseDeflines: boolean;
}

/** The key of a run input that is kept (`Coordinator.runInputs`): its dataset revisions, in order. */
function runInputKey(revisionIds: readonly string[]): string {
  return JSON.stringify(revisionIds);
}

/** What one enqueueAll made: sources of text and files, and the cached run inputs of dataset revisions. */
interface Made {
  readonly sources: string[];
  readonly runInputs: string[];
  /** The run inputs of dataset revisions that its requests took, by their key. */
  readonly taken: Map<string, TakenInput>;
  /** The readings of the search strategy files of its requests (`strategyCheck`), by the user's file. */
  readonly strategies: Map<File, FileCheck>;
  /** The readings that its requests began: one that no run came to wait for is stopped. */
  readonly checks: FileCheck[];
}

/** The reading that tells whether the user's files of a run input are still the ones that were read, beside the runs that take it. */
interface FileCheck {
  /** The names of the files that could not be checked; rejects with a ChangedFileError where one is not the file that was read. */
  readonly ended: Promise<readonly string[]>;
  readonly stop: AbortController;
  /** The runs that wait for it and have not ended. */
  readonly runs: Set<string>;
}

/** Begins `read`, which ends with its signal. */
function fileCheck(read: (signal: AbortSignal) => Promise<readonly string[]>): FileCheck {
  const stop = new AbortController();
  const ended = read(stop.signal);
  ended.catch(() => undefined);
  return { ended, stop, runs: new Set() };
}

/** The reading of the files of one input of a run, whose role its error names; a tool run's has none. */
interface InputCheck {
  readonly role?: string;
  readonly check: FileCheck;
}

/** The readings of the files of a run (`Coordinator.checkFiles`). */
interface RunFileChecks {
  readonly of: readonly FileCheck[];
  /** The names of the files that could not be checked, once all have ended well; rejects with the first that did not, as the run says it. */
  readonly ended: Promise<readonly string[]>;
  done: boolean;
}

interface TakenInput {
  readonly input: Promise<RunInput>;
  readonly check: FileCheck;
}

/**
 * The name of an input in the run's argv (line WQA's D22, DECISIONS 44): the user's file name for the user's file as given
 * (D21), and for every file that the page makes (pasted text, several files together, a file with records left out) the run's
 * own prefix and the role (`inputFileName`), which the page saves the file under too.
 */
function inputName(input: SequenceInput, role: 'query' | 'subject', run: Parameters<typeof inputFileName>[0]): string {
  if ('file' in input) return input.file.name;
  if ('dataset' in input && input.dataset.from === undefined) {
    if (input.dataset.name === undefined) throw new Error(`the ${role} is neither a file of the user's nor made of parts`);
    return input.dataset.name;
  }
  return inputFileName(run, role);
}

export function engineInput(input: InputSnapshot): EngineInput {
  if (input.notHeld !== undefined) throw new Error(`the sequences of ${input.name} are not in this session`);
  return {
    bytes: input.bytes,
    sha256: input.sha256,
    revisionIds: input.revisionIds,
    records: input.records,
    ...(input.assembled === true ? { assembled: true } : {}),
  };
}

/** The counts file of a run as the engine reads it; a run of a session file only names it, and never starts. */
export function engineCounts({ file, ...counts }: CountsSnapshot): CountsFile {
  if (file === undefined) throw new Error(`the counts file ${counts.name} is not in this session`);
  return { ...counts, file };
}

/**
 * The sink of a run's staged outputs (`openRun`, `openToolRun`), unless the run is stopped first (`stopped`: a Cancel, the
 * end of the Data worker). A stop ends the wait at once: the Data worker may answer seconds later, behind the index scan
 * of an input, or never, and the run stayed "Preparing" until then with a Cancel that did nothing (line WQA's D30,
 * 2026-11-27). A run staged after the stop is dropped (`drop`), which the Data worker can do only once it has staged it; so
 * is one whose answer was lost on the way. A refusal that comes after the stop is ignored: there is then nothing to drop.
 */
function stageOutputs<T>(open: Promise<T>, stopped: Promise<never>, drop: () => Promise<void>): Promise<T> {
  return Promise.race([open, stopped]).catch((error: unknown) => {
    void open.then(drop, drop).catch(() => undefined);
    throw error;
  });
}

type Refusal = Extract<Queued, { readonly ok: false }>;

/** Why the engine could not check the options of a request. */
function uncheckedOptions(error: unknown): Refusal {
  return unavailableRefusal(error) ?? { ok: false, reason: 'argv', message: `The options could not be checked: ${failureText(error).message}` };
}

/** Why the input of a role cannot be searched. */
function inputFailure(role: string, error: unknown): Error {
  // A part of LOSAT that could not be loaded or stopped is no fault of the input (line WQA's sweep, D1).
  return isUnavailable(error) ? toError(error) : new Error(`${role} FASTA: ${failureText(error).message}`, { cause: error });
}

/** The engine's refusal of a file that is no longer what the page read (`DirectoryFile.blocks`), said as the page says it. */
function changedFile(error: RunFileChangedError): ChangedFileError {
  return new ChangedFileError(error.fileName, 'card', { cause: error });
}

/** The refusal of a request for a part of LOSAT that is unavailable, said as the page says it; undefined for another failure. */
function unavailableRefusal(error: unknown): Refusal | undefined {
  if (!isUnavailable(error)) return undefined;
  return { ok: false, reason: 'unavailable', message: failureSentence(error), problem: failureText(error).message };
}

/** Why a run cannot read the saved counts that it was given for a taxonomy ID. */
function replacedCounts(taxid: number): string {
  return `The saved counts for ${taxid} were replaced or removed after they were chosen. Run again.`;
}

/**
 * Whether a file chosen earlier can still be read: its last byte is read. A file of the browser's storage that was
 * written or removed since it was opened refuses to be read (or, where the browser reads the current file, comes
 * shorter).
 */
async function readable(file: Blob): Promise<boolean> {
  if (file.size === 0) return true;
  try {
    return (await file.slice(file.size - 1, file.size).arrayBuffer()).byteLength === 1;
  } catch {
    return false;
  }
}

/** The last part of a path (`db.nin` of `sub/dir/db.nin`), a File's name. */
function baseName(path: string): string {
  return path.slice(path.lastIndexOf('/') + 1);
}

/** The files of `files` that no file of `own` has the name of: a run's own file of a name is the one that its directory holds. */
function notNamedIn<T extends { readonly name: string }>(files: readonly T[], own: readonly { readonly name: string }[]): T[] {
  return files.filter((file) => !own.some((mine) => mine.name === file.name));
}
