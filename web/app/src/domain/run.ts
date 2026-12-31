// Run records (plan §5.2). A RunSnapshot is fixed when a job is queued and never
// changes; what actually happened is appended to the RunRecord.
import { recordKeyAt, type CountsFile, type CountsUse, type FastaReader, type InputRole, type MessagePlace, type PrintedKind, type ProgramId, type RecordKey, type RecordKeys, type RunFile, type SequenceKind, type ShownIds } from 'losat/domain';
import type { CountsOrigin } from './counts';
import type { DatabaseFileMark, FileMark } from './run-file';
import type { ToolId, ToolStage } from './tools';

export type RunStatus =
  | 'queued'
  | 'preparing'
  | 'running'
  | 'finalizing'
  | 'completed'
  | 'cancelled'
  | 'failed';

export const TERMINAL_STATUSES: ReadonlySet<RunStatus> = new Set(['completed', 'cancelled', 'failed']);

/**
 * What a file of the user's gave to an input that is not that file as given (line WQA's D22, 2026-11-23): its name (`pasted text`
 * for pasted text), the records of it that the input holds, and the first IDs of those it leaves out with their number.
 */
export interface InputPart {
  readonly name: string;
  /** The records of the part that the input holds. */
  readonly records: number;
  /** The IDs of the first records that the input leaves out, in the order of the file (at most MOST_LEFT_OUT_IDS). */
  readonly leftOut: readonly string[];
  /** The number of records that the input leaves out. */
  readonly leftOutCount: number;
}

export interface InputSnapshot {
  /**
   * Name passed as -query / -subject (plan §5.3): the user's own file name where the input is that file as given, else the
   * name of a file that the page offers with the run (`from`), whose bytes are exactly `bytes`.
   */
  readonly name: string;
  /** The name that a compressed file of the user's has when it is decompressed (`q.fa` of `q.fa.gz`); absent for every other input. */
  readonly plainName?: string;
  /**
   * What the input is made of when it is not one file of the user's as given: pasted text, several inputs searched together,
   * or a file with records left out. Absent where `name` is the user's file, whose bytes `bytes` are (line WQA's D22).
   */
  readonly from?: readonly InputPart[];
  /** Exact FASTA bytes given to the engine. */
  readonly bytes: Uint8Array;
  /** Lower-case hex SHA-256 of `bytes`. */
  readonly sha256: string;
  /**
   * Of a run of a session file that gives it no sequences: `bytes` is empty, and this input of `sha256` had so many. `why`: the
   * file has them, but this LOSAT Web reads other records in them than the run searched.
   */
  readonly notHeld?: { readonly size: number; readonly why?: string };
  /**
   * Dataset revisions whose included records made up `bytes`, in order: ids only (the engine's
   * retained-subject key). The data layer may have dropped them since (SURVEY #15); `bytes` and
   * `records` are the run's input.
   */
  readonly revisionIds: readonly string[];
  /** ID and length of each record from the per-file record tables, as columns; the engine checks them at `register`. */
  readonly records: RecordKeys;
  /**
   * Where each of `records` starts and ends in `bytes` (`header_offset` and `end_offset` of the index scan, in `bytes`),
   * to read its letters after the run (domain/extraction.ts). Absent for an input without FASTA records.
   */
  readonly recordStarts?: Float64Array;
  readonly recordEnds?: Float64Array;
  /**
   * The engine's reader of the input for the command's program. Those letters are read with it, for the program that searched
   * (`searchedProgram`; application/residues.ts). Absent as they are.
   */
  readonly reader?: FastaReader;
  /**
   * Whether `bytes` was assembled from parts (several sources joined, or a source with records
   * left out; line WQA's D17). Absent for a single unmodified source.
   */
  readonly assembled?: boolean;
}

/**
 * The WindowMasker unit counts file of a run (`-window_masker_db`, or `-window_masker_taxid`): the file
 * that the run's engine reads under its name. It lives in the working session only, as the
 * run does (the file of a taxonomy ID is kept by the browser, and the run reads it from there).
 */
export interface CountsSnapshot extends Omit<CountsFile, 'file'> {
  /** Absent in a run of a session file, which only names it. */
  readonly file?: Blob;
  /**
   * Lower-case hex SHA-256 of the ends of the file (`countsEnds`) at "Run LOSAT". Until the run has completed only this tells the
   * file from one that changed on the disk: Firefox keeps the old size and time of such a file.
   */
  readonly ends: string;
  /** For `-window_masker_taxid`: where the file was downloaded from. */
  readonly origin?: CountsOrigin;
}

/** What a run did with its counts file (RunRecord.windowMasker). */
export interface CountsRecord extends CountsUse {
  /** For `-window_masker_taxid`: the taxonomy ID, the URL and the Last-Modified of the file that was read. */
  readonly origin?: CountsOrigin;
}

/**
 * The registry file of `-conffile` (line RG E1w-3b) or the search strategy file of `-import_search_strategy` (Additional
 * options), read when the run was submitted: the run registers its bytes under the name that the argv gives, whatever the
 * chosen file is called. The coordinator holds the bytes until the run ends; the snapshot keeps what tells
 * the file: its names, its size and its SHA-256.
 */
export interface NamedFileSnapshot {
  /** The name that the argv's option gives. */
  readonly name: string;
  /** The name of the file that the user chose. */
  readonly fileName: string;
  /** Bytes of the file that the run read. */
  readonly size: number;
  /** Lower-case hex SHA-256 of the bytes that the run read. */
  readonly sha256: string;
}

/**
 * Metadata of the file of one option that a run read from its directory: a database filter list (`-seqidlist`, `-taxidlist`,
 * etc.) or a file of the program's own (PSIBLAST's `-phi_pattern`).
 */
export interface OptionFileSnapshot extends FileMark {
  readonly flag: string;
}

/** Metadata of a local BLAST database (`-db` or BLASTN `-filtering_db`) fixed when a run is queued. */
export interface DatabaseSnapshot {
  /**
   * The database's relative path as it is called (e.g. `mydb/nt_small`, `my dbs/nt`): the argv names it as the command line
   * reads it (`seqdbNameList`: `"my dbs/nt"`), and a reader takes the name from here, not from the argv.
   */
  readonly name: string;
  readonly folder?: string;
  readonly kind: SequenceKind;
  readonly fileCount: number;
  readonly totalBytes: number;
  /** What tells the files that the user chose for it from those of another database (`isRunDatabase`). */
  readonly files: readonly DatabaseFileMark[];
  readonly taxdb: boolean;
  readonly sqlite: boolean;
  /**
   * The relative folders of the database where its search finds its taxonomy or GI mask files along NCBI's search path,
   * `:` between them: the `BLASTDB` of the command line (`BLASTDB=<folders>`) and of the run's engine
   * (EngineRunRequest.blastdb; `AssembledSearchDirectory.blastdbEnv`).
   */
  readonly blastdbEnv?: string;
  readonly filterFiles?: readonly OptionFileSnapshot[];
  /** The number of the makeblastdb run that made the database, when it came from one ("Use as Database (-db)", `Make database`). */
  readonly madeBy?: number;
  /** In a run of a session file, which only names the database: its files are not in this session. */
  readonly notHeld?: true;
}

/** Metadata of a file-based query (`-in_pssm` or `-in_msa`) fixed when a run is queued. */
export interface QueryFileSnapshot extends FileMark {
  readonly flag: '-in_pssm' | '-in_msa';
}

/**
 * What the search strategy file of a search supplies (`EngineGateway.strategyInputs`): its program, which searches and reads the
 * inputs in place of the run's (a BLASTX file in a TBLASTX form), and the inputs of `query`, `subject` or `database` that the argv
 * does not name.
 */
export interface SuppliedInputs {
  /** None where the form gave both. */
  readonly roles: readonly InputRole[];
  readonly program: ProgramId;
  /** The letters of each query that are searched, where the file stores a range and supplies the query. */
  readonly queryRange?: { readonly from: number; readonly to: number | undefined };
}

/** Whether the search strategy file of a run supplied its input of `role`. */
export function isSupplied({ supplied }: Pick<RunSnapshot, 'supplied'>, role: InputRole): boolean {
  return supplied?.roles.includes(role) === true;
}

export interface RunSnapshot {
  readonly kind?: 'search';
  readonly runId: string;
  /** 1-based position in this working session, used for display and file names. */
  readonly number: number;
  readonly program: ProgramId;
  /**
   * The run's task: the argv's -task, else the engine's default; absent for a program without tasks, and where the engine
   * could not describe the program when the run was queued. Resolved once, when the run is queued, and read by every name
   * of the run's files (`exportPrefix`) and by the Results label, so that they all carry the same task (WUX-3).
   */
  readonly task?: string;
  /**
   * The run's name (NCBI's "Job Title"), without the white space around it; absent when
   * none was given. It is never part of the argv.
   */
  readonly title?: string;
  readonly argv: readonly string[];
  readonly query: InputSnapshot;
  /** Present when the run used a PSSM (`-in_pssm`) or MSA (`-in_msa`) file query instead of FASTA `-query`. */
  readonly queryFile?: QueryFileSnapshot;
  /** The files of the program's own options (`-phi_pattern`); absent without one. The counts are `windowMasker`. */
  readonly optionFiles?: readonly OptionFileSnapshot[];
  readonly subject: InputSnapshot;
  /** Present when the run searched a local BLAST database (`-db`); absent for `-subject` FASTA runs. */
  readonly database?: DatabaseSnapshot;
  /** Present when a BLASTN run used a local repeats database (`-filtering_db`). */
  readonly filteringDb?: DatabaseSnapshot;
  readonly requestedThreads: number | 'auto';
  /** The counts file of `-window_masker_db`; absent without the option (BLASTN only). */
  readonly windowMasker?: CountsSnapshot;
  /** The registry file of the argv's `-conffile`, when one was chosen. */
  readonly conffile?: NamedFileSnapshot;
  /** The search strategy file of the argv's `-import_search_strategy`, when one was chosen: the search's options, and its task, are the file's. */
  readonly strategy?: NamedFileSnapshot;
  /** What this file supplied; absent in a run whose file the page had not read (of a session file of an earlier version). */
  readonly supplied?: SuppliedInputs;
  /** The argv has `-dryrun` (the engine's start says so): the run reads the arguments and the settings and searches nothing. */
  readonly dryRun?: true;
  /**
   * The run prints the command line's help or version in place of a search (the engine's start says so; line WQA's D14,
   * 2026-11-20): it reads no input (its query and subject are empty) and its text is `RunRecord.printed`.
   */
  readonly prints?: PrintedKind;
  readonly queuedAt: number;
  /**
   * The group of runs queued together as separate searches (plan §5.2, Separate): one
   * run for each file. Undefined for a run queued alone.
   */
  readonly group?: RunGroup;
}

export interface RunGroup {
  readonly groupId: string;
  /** 1-based position of the run in its group, and the group's size. */
  readonly position: number;
  readonly size: number;
}

export interface RunRecord {
  readonly runtimePath?: 'threaded' | 'serial' | 'fake';
  readonly threads?: number;
  readonly fallbackReason?: string;
  readonly engineBuild?: string;
  /**
   * The program that searched, as the run's own report names it (`programOfReport`), of a run whose options a search strategy
   * file gave (`RunSnapshot.strategy`): it is the file's, which can be another one than the argv's. Read when the run ends;
   * `searchedProgram` is what asks for it.
   */
  readonly program?: ProgramId;
  /** The engine runtime (Engine worker) that ran the search; it changes after a cancel. */
  readonly runtimeGeneration?: number;
  /** Linear memory of the engine instance around the search (plan §5.5). */
  readonly memory?: {
    readonly linearBytesBefore: number;
    readonly linearBytesAfter: number;
    readonly instanceRuns: number;
  };
  /** The engine searched the subject that it held from an earlier search (R1). */
  readonly subjectRetained?: boolean;
  /**
   * Where the run's messages went, as the engine said (`RuntimeInfo.messages`): its Warnings (stream 3), or, for TBLASTX
   * with -logfile, the file of -logfile or nowhere (line WQA's sweep, D7, 2026-11-20). Set when the run completes.
   */
  readonly messages?: MessagePlace;
  /**
   * The IDs that the run's outputs show for its records, where the engine read them from the
   * deflines (-parse_deflines; line WQA's sweep, D7, 2026-11-19): the names of the records in the results; and the
   * letters that the outputs show for a subject that the run found as a query, its length in the results (`subjectLength`,
   * decision D-53-2).
   */
  readonly shownIds?: ShownIds;
  /** What the run did with its WindowMasker counts file. */
  readonly windowMasker?: CountsRecord;
  /**
   * The files that the run made besides its outputs (the file of `-logfile`), as the engine wrote
   * them: kept for a completed run and for a failed one (TBLASTX's file then holds NCBI's error).
   */
  readonly runFiles?: readonly RunFile[];
  /** The text that the run printed in place of a search (`RunSnapshot.prints`), as the engine wrote it. */
  readonly printed?: Uint8Array;
  readonly startedAt?: number;
  /** When each engine phase started. */
  readonly phaseTimes?: { readonly preparing?: number; readonly running?: number; readonly finalizing?: number };
  readonly endedAt?: number;
  /**
   * When the run, its engine ended, began to wait for the reading that tells whether its files changed, and when that ended
   * (`Coordinator.checkFiles`): no part of the run's time (`runTime`). Absent for a run that did not wait.
   */
  readonly fileWait?: { readonly from: number; readonly to?: number };
  /** The names of the user's files that could not be read again for that (`uncheckedFilesMessage`); absent when each was. */
  readonly uncheckedFiles?: readonly string[];
  readonly error?: string;
  /**
   * What a failed run wrote to the command line's standard error before its error (engine stream 3:
   * its warnings, as NCBI's `Subject sequence contains no data` before `The average subject length is
   * too short`), as the engine wrote it; a completed run's are in its results (line WQA's sweep, D3,
   * 2026-11-19).
   */
  readonly diagnostics?: string;
  /**
   * The records that the engine actually read at `register` for an assembled input
   * (`InputSnapshot.assembled`) when reading the assembled bytes as one file differs from the
   * per-file record tables (`InputSnapshot.records`; line WQA's D17). Absent when they agree.
   */
  readonly readRecords?: {
    readonly query?: RecordKeys;
    readonly subject?: RecordKeys;
  };
  /**
   * A run of `-db`: whether the argv's list (`-seqidlist`, `-taxids`, ...) restricted the database, as the engine that
   * applied it said (ABI v2 §9 *database*; `RuntimeInfo.databaseListApplied`). It decides which definition line of a
   * database sequence gives the title that the run's outputs show, and so the title that the files written from the run
   * give it. Absent for a run of `-subject` and for a run saved before the engine said it.
   */
  readonly databaseListApplied?: boolean;
}

/**
 * The program that searches in a run: the argv's, or, of a run with a search strategy file, the one that its report names
 * (`RunRecord.program`), and undefined until that is read. What the results show of the run (its name, the kinds and units
 * of its sequences, the formats that can be made of it) is this program's; the command, and what the form had, are the argv's.
 */
export function searchedProgram(run: { readonly snapshot: RunSnapshot; readonly record: RunRecord }): ProgramId | undefined {
  return run.snapshot.strategy === undefined || run.snapshot.prints !== undefined ? run.snapshot.program : run.record.program;
}

/** The bytes of an input that a run read, also where a session file only names it. */
export const inputSize = ({ bytes, notHeld }: Pick<InputSnapshot, 'bytes' | 'notHeld'>): number => notHeld?.size ?? bytes.length;

/** What a run of a session file is without, as the end of a sentence that says what cannot be had for it. */
export const notInSessionFile = (number: number, what: string): string => `run ${number} was opened from a session file, which does not have ${what}`;
/** Why run `number` has no sequences of an input (`notHeld`). */
export const noSequences = (number: number, role: 'query' | 'subject', { why }: NonNullable<InputSnapshot['notHeld']>): string =>
  why === undefined
    ? notInSessionFile(number, `the sequences of its ${role}`)
    : `run ${number} was opened from a session file, and this LOSAT Web does not read the sequences of its ${role} as the run did: ${why}`;

/**
 * The records that a run actually searched for `role`: the engine's own reading when an assembled
 * input, or an input that the program of a search strategy file read, was read differently (`RunRecord.readRecords`), otherwise the snapshot's record table.
 */
export function runInputRecords(
  run: { readonly snapshot: RunSnapshot; readonly record: RunRecord },
  role: 'query' | 'subject',
): RecordKeys {
  return run.record.readRecords?.[role] ?? run.snapshot[role].records;
}

/** Record `index` of what a run searched for `role` (`runInputRecords`), if the run has it: made when it is read. */
export function runInputRecord(
  run: { readonly snapshot: RunSnapshot; readonly record: RunRecord },
  role: 'query' | 'subject',
  index: number,
): RecordKey | undefined {
  const records = runInputRecords(run, role);
  return Number.isInteger(index) && index >= 0 && index < records.count ? recordKeyAt(records, index) : undefined;
}

export function isTerminal(status: RunStatus): boolean {
  return TERMINAL_STATUSES.has(status);
}

// --- Tool runs (windowmasker, WW3b DESIGN §3-§4) -------------------------------------------

export type ToolFileOrigin =
  | { readonly kind: 'picked' }
  | { readonly kind: 'pasted' }
  | { readonly kind: 'inflated'; readonly from: string }
  | { readonly kind: 'combined'; readonly parts: readonly string[] }
  | { readonly kind: 'made'; readonly runNumber: number }
  | { readonly kind: 'archive'; readonly runNumber: number }
  /**
   * A file given to search run `runNumber` that the run keeps with its archive (its database, filter lists, -filtering_db,
   * registry file), under the name that the search gave it: Format Archive's run on that run's archive is given it, as a
   * format made from the archive is. Whether the formatter opens it is not known: Run details says where it comes from.
   */
  | { readonly kind: 'given'; readonly runNumber: number }
  | { readonly kind: 'saved'; readonly taxid: number };

/** Metadata of one file placed in a tool run's working directory (for Run details). */
export interface ToolDirectoryEntry {
  readonly name: string;
  readonly size: number;
  readonly origin: ToolFileOrigin;
}

/** One output stream or file kept in session storage for a tool run. */
export interface ToolOutputEntry {
  /** Key under which the Data worker keeps this block (`'stdout'`, `'stderr'`, or `'file:0'`, ...). */
  readonly key: string;
  /** Name as written in the argv (for example `wmasker.ascii`, `run.log`), or `'stdout'` / `'stderr'`. */
  readonly name: string;
  readonly size: number;
  /** Option(s) that named the file (`'-out'`, `'-logfile'`, `'-out, -logfile'`), if applicable. */
  readonly option?: string;
  /** True for the `-out` file of `-mk_counts` and `-convert` (offered to BLASTN and Mask). */
  readonly isCounts?: true;
}

export interface ToolRunSnapshot {
  readonly kind: 'tool';
  readonly runId: string;
  /** 1-based position in this working session, shared with search runs. */
  readonly number: number;
  readonly tool: ToolId;
  readonly stage: ToolStage;
  readonly argv: readonly string[];
  readonly directory: readonly ToolDirectoryEntry[];
  readonly prints?: PrintedKind;
  /** A masking run's `-outfmt` default from `-xmlhelp`, kept for the run's mask data (`domain/tool-argv.ts` `maskDataName`). */
  readonly outfmtDefault?: string;
  /**
   * The `BLASTDB` of the run's command (`BLASTDB=<folders> losat blast_formatter …`): that of the search of this session
   * whose archive Format Archive reads (`DatabaseSnapshot.blastdbEnv`), which the run's engine has too (ToolRunOptions.blastdb).
   */
  readonly blastdb?: string;
  readonly queuedAt: number;
  readonly group?: RunGroup;
}

export interface ToolRunRecord {
  readonly exitStatus?: number;
  readonly stdout?: ToolOutputEntry;
  readonly stderr?: ToolOutputEntry;
  readonly files?: readonly ToolOutputEntry[];
  readonly runtimePath?: 'serial' | 'fake';
  readonly engineBuild?: string;
  readonly memory?: {
    readonly linearBytesBefore: number;
    readonly linearBytesAfter: number;
    readonly instanceRuns: number;
  };
  readonly startedAt?: number;
  readonly phaseTimes?: { readonly preparing?: number; readonly running?: number; readonly finalizing?: number };
  readonly endedAt?: number;
  /**
   * When the run, its engine ended, began to wait for the reading that tells whether its files changed, and when that ended
   * (`Coordinator.checkFiles`): no part of the run's time (`runTime`). Absent for a run that did not wait.
   */
  readonly fileWait?: { readonly from: number; readonly to?: number };
  /** The names of the user's files that could not be read again for that (`uncheckedFilesMessage`); absent when each was. */
  readonly uncheckedFiles?: readonly string[];
  readonly error?: string;
}

/** How long a run took, or has taken at `now`, in ms, without its `fileWait`; undefined for one that has not started, or without `now`, not ended. */
export function runTime({ startedAt, endedAt, fileWait }: AnyRunRecord, now?: number): number | undefined {
  const end = endedAt ?? now;
  if (startedAt === undefined || end === undefined) return undefined;
  return end - startedAt - (fileWait === undefined ? 0 : (fileWait.to ?? end) - fileWait.from);
}

export type AnyRunSnapshot = RunSnapshot | ToolRunSnapshot;
export type AnyRunRecord = RunRecord | ToolRunRecord;

export function isToolSnapshot(snapshot: AnyRunSnapshot): snapshot is ToolRunSnapshot {
  return snapshot.kind === 'tool';
}
