// The search draft (design §3.1, §3.2; plan §5.2-§5.4): the job being edited on the search
// screen. It is independent of the runs, so the next job can be edited while a search
// runs, and "Run LOSAT" freezes the draft's inputs and conditions into run snapshots
// (Coordinator.enqueueAll; runs search one at a time); the draft itself stays, so a subject
// can be kept while the query changes.
//
// Inputs: every pasted text and every file becomes a source of the data layer and is
// indexed when it is added (DatasetStore). The record table of a source is its
// `base` revision; the records that the user leaves out make other revisions, created on
// demand and reused for the same selection, so that a subject whose selection does not
// change is the same revision from search to search (the engine then keeps it, R1).
// Whether the engine reads a source is the engine's verdict (`checkInput`, the program's
// `register`), shown with its message. Several sources of a role are one combined search
// input, or separate searches (one run per source, started as a group). A box of accessions
// only is fetched when the user asks (fetchAccessions, line WF-1) and becomes a pasted text;
// with "Fastest" (line WF-3), the first fetch of a kind races the sources (source-race.ts); a
// box that no one source serves is fetched by groups, one source a press (fetchGroup, WF-5).
// An Example (useExample, line WF-2) replaces both roles: its query becomes the query box's
// text and its subject set the only subject source.
import {
  failureText,
  recordId,
  REGION_FLAG,
  WINDOW_MASKER_FLAG,
  WINDOW_MASKER_TAXID_FLAG,
  type CountsUse,
  type DirectoryFile,
  type FastaParserKind,
  type FastaReader,
  type FileBlocks,
  type InputRole,
  type PrintedKind,
  type ProgramId,
  type RegistryFile,
  type SequenceKind,
} from 'losat/domain';
import { isFileReadError, isUnavailable, UnavailableError, type EngineGateway, type ProgramDescription, type StartInfo } from 'losat/ports';
import { ArgvAnswers } from './argv-answer';
import {
  accessionLines,
  accessionsOnALine,
  FETCH_ACCESSION_LIMIT,
  FETCH_BYTE_LIMIT,
  FETCH_SOURCES,
  fetchGroups,
  servingSources,
  sourceLabel,
  sourceList,
  unserved,
  type FetchChoice,
  type FetchGroup,
  type FetchSourceId,
} from '../domain/accession';
import { hasRow, recordsWithin } from '../domain/held-records';
import { MOST_LEFT_OUT_IDS, partText } from '../domain/input-parts';
import {
  ALL_DB_FILTER_FIELDS,
  ALL_DB_FILTER_FLAGS,
  DB_FILE_FILTER_FIELDS,
  DB_FLAG,
  DB_HARD_MASK_FLAG,
  DB_SOFT_MASK_FLAG,
  FILTERING_DB_FLAG,
  assembleSearchDirectory,
  chooseAgainMessage,
  databasePickKind,
  databaseTaxonomy,
  dbMaskMissingMessage,
  dbMaskState,
  defaultDatabase,
  discoverBlastDatabases,
  isWindowMaskerTaxidActive,
  matchingDatabases,
  noMatchingDatabaseMessage,
  normalizeRunPath,
  readingDatabaseMessage,
  rememberedPickKind,
  windowMaskerTaxidBlockers,
  windowMaskerTaxidConflictMessage,
  type AssembledSearchDirectory,
  type BlastDbDiscovery,
  type DatabasePickKind,
  type DbMaskMode,
} from '../domain/blast-db';
import { inputSize, isSupplied, type DatabaseSnapshot, type InputPart, type InputSnapshot, type NamedFileSnapshot, type OptionFileSnapshot, type QueryFileSnapshot, type RunSnapshot, type SuppliedInputs, type ToolFileOrigin } from '../domain/run';
import { cutText, type SearchSettings } from '../domain/settings-file';
import { buildArgv, PASTED_NAMES, splitOptions } from '../domain/argv';
import { listNameRefusal } from '../domain/list-flags';
import { currentBytes } from '../domain/chosen-file';
import { databaseMarks, isRunCounts, isRunDatabase, isRunFile, isRunName, isRunOrigin, markOf, markOfBytes, runOrigin, type FileMark } from '../domain/run-file';
import {
  endsInput,
  duplicateMarks,
  excludedIndicesFor,
  forEachIncluded,
  includedCount,
  includedIndex,
  includesLetters,
  hasLetters,
  MAKE_IN_TOOLS,
  recordExclusionKey,
  tableRecord,
  type DatasetRecord,
  type DatasetRevision,
} from '../domain/dataset';
import { countsTaxid, parseTaxid, type CountsOrigin } from '../domain/counts';
import type { ExampleId } from '../domain/examples';
import { inputLead, type InputLead } from '../domain/input-format';
import { changedFields, describedSections, formControlOf, formParameters, setFields, type FieldValue, type FormValues } from '../domain/parameters';
import { fastaParser, programById, programForDatabase, PROGRAMS, querySourcesOf, sequenceKind, type QuerySource } from '../domain/programs';
import { regionProblem, regionValue, type RegionText } from '../domain/region';
import { withUnit } from '../domain/units';
import { untilAborted } from '../domain/until-aborted';
import { INPUTS_TOO_LARGE, isInputOverLimit, isInputTooLarge, type DataGateway, type InputVerdict, type RunInput, type SourceRef } from '../ports/data';
import type { DatabaseMemory, RememberedDatabase } from '../ports/db-memory';
import { answered, formQuestions, question, withRemedy, type FormAvailability, type Question } from './availability';
import type { AccessionFetcher, FetchResult } from '../ports/fetch';
import { CONFFILE_FLAG, conffileNameOf, registryName, STRATEGY_FLAG, strategyNameOf, unreadableFile } from './conffile';
import type { EnqueueAllResult, MadeDatabase, SearchRequest } from './coordinator';
import { afterChange, unansweredPress } from './press-message';
import { planSettings, stillLeftOut, type LeftOut } from './settings-plan';
import { SourceRace, type RaceStanding } from './source-race';
import { SourceRefs } from './source-refs';
import { chooseDatabaseText, databaseOf, databasesText, firstTitles, strategyAnswer, turnToDatabaseText, type StrategySupply, type SuppliedInput } from './strategy-supply';
import { Store } from './store';

/** A form's message: what a press of Run LOSAT did, or why it could not. */
export interface FormMessage {
  readonly kind: 'info' | 'error';
  readonly text: string;
  /** The press failed for a part of LOSAT that is unavailable: the message goes once LOSAT answers the form (`afterChange`). */
  readonly unavailable?: true;
}

export type InputMode = 'combined' | 'separate';
export type SubjectSource = 'fasta' | 'database';
export type { QuerySource };

/** File-based query (`-in_pssm` or `-in_msa`) and MSA-specific options picked in the Query panel. */
export interface QueryFileDraft {
  readonly file?: File;
  readonly msaMasterIdx: string;
  readonly ignoreMsaMaster: boolean;
}

/** Local BLAST database folder/files picked in the search form (`-db` or BLASTN `-filtering_db`). */
export interface DatabasePickDraft {
  readonly discovery?: BlastDbDiscovery;
  readonly selected?: string;
  /** While a pick is read: what the user chose (the words of the status say it). */
  readonly scanning?: DatabasePickKind;
  /** Database remembered across a page reload when folder handles could not be retained. */
  readonly remembered?: RememberedDatabase;
  /**
   * The number of the makeblastdb run whose database the files are (`madeBy`), which a reload cannot open again: never
   * remembered. The search's Run details name the run ("made by run 2").
   */
  readonly madeBy?: number;
}

/**
 * How files given as a database's folder came: `madeBy` the number of the makeblastdb run whose database they are ("Use as
 * Database (-db)", `Make database`).
 */
export interface DatabaseFilesOptions {
  readonly madeBy?: number;
}

/**
 * The Subject FASTA that `Make database` makes a BLAST database of (subjectForDatabase): the subject's molecule type and, per
 * source in order, its key, its source and the records left out. A database is put into the form only for the subject it was
 * made of (hasSubject).
 */
export interface SubjectForDatabase {
  readonly kind: SequenceKind;
  readonly sources: readonly SubjectSourceForDatabase[];
}

export interface SubjectSourceForDatabase {
  readonly key: string;
  /** The source; absent for an input that could not be read whole, which has none (`DraftSource.tooLarge`). */
  readonly sourceId?: string;
  /** The records left out (`DraftSource.excludedKeys`), which stay when another program reads the source again. */
  readonly excludedKeys: ReadonlySet<string>;
}

/**
 * The file that makeblastdb's `-in` reads for `Make database`: what the search's `-subject` reads, the user's file under its own
 * name where the search passes it as given, else the bytes of the run's input as `subject.fa` (`PASTED_NAMES.subject`).
 */
export interface SubjectDatabaseInput {
  readonly name: string;
  readonly file: Blob;
  /** What the page read of the user's file (`ToolDirectoryFile.blocks`). */
  readonly blocks?: FileBlocks;
  /** The user's file could not be read for `blocks` (`ToolDirectoryFile.unchecked`). */
  readonly unchecked?: true;
  /** The revisions whose files the page made the bytes of (`ToolDirectoryFile.madeOf`). */
  readonly madeOf?: readonly string[];
  readonly origin: ToolFileOrigin;
}

/** Subject local BLAST database (`-db`) and its database-specific filter values/files. */
export interface SubjectDatabaseDraft extends DatabasePickDraft {
  readonly filterValues: Readonly<Record<string, string | boolean>>;
  readonly filterFiles: Readonly<Record<string, File>>;
  /** The filter list files that the run of "Edit Search" read and the form does not have, by option: no search starts without them. */
  readonly filterFilesAsked?: Readonly<Record<string, string>>;
  /** The database of each kind that the user selected or "Edit Search" gave the form: `selected` where the files have it (`selectionOf`). */
  readonly picked?: Readonly<Partial<Record<SequenceKind, string>>>;
}

/**
 * Who gives the next search the input of a role: the form's sequences, its PSSM or alignment, its database, or the search
 * strategy file.
 */
export type InputGiver = 'sequences' | 'query file' | 'database' | 'strategy';

/** What an applied settings file, or a run's settings, left to the user (`SearchDraft.applySettings`). */
export interface AppliedSettings {
  readonly notApplied: readonly LeftOut[];
  /** The roles whose PSSM, alignment or database (or FASTA, where a session file only names it) the run read and the form does not hold ("Edit Search"). */
  readonly missing: readonly InputRole[];
  /** The taxonomy ID whose counts were being downloaded, where the form names no counts, or others, now: that stops the download. */
  readonly stopped?: number;
}

/** An input of the form, or its search strategy file, that "Edit Search" would replace and that no run has searched (`RunInputs.unsearched`). */
export interface UnsearchedInput {
  readonly role: InputRole | 'search strategy file';
  /** What of it no run has searched, as the question about it says it: "2 pasted sequences", a file's name. */
  readonly parts: readonly string[];
  /** The names of its other files, which could not be read in time to know whether a run has searched them (`EDIT_READ_MS`). */
  readonly unread?: readonly string[];
}

/** An input of the form in whose place "Edit Search" puts the run's, of the same bytes, as its files were not read in time (`RunInputs.late`). */
export interface LateInput {
  readonly role: UnsearchedInput['role'];
  /** The names of the files. */
  readonly files: readonly string[];
}

/** What of an input goes: what is known not to be searched, and the files that were not read in time to know. */
type Gone = Pick<UnsearchedInput, 'parts' | 'unread'>;

/** What "Edit Search" of a run does with the inputs of the form: decided once, before the form is touched (`SearchDraft.inputsFor`). */
export interface RunInputs {
  /** The roles whose FASTA in the form is what the run read: it stays. The other roles that the run read FASTA of get the run's. */
  readonly kept: readonly InputRole[];
  /** What the form loses for good: the inputs that go and that no search of the session has read. */
  readonly unsearched: readonly UnsearchedInput[];
  /** The inputs whose files go only because they could not be read in time (`EDIT_READ_MS`): the page says so. */
  readonly late: readonly LateInput[];
  /** The files that the form has for the run's options (its lists too) and that are the ones that the run read. */
  readonly files: ReadonlySet<File>;
  /** The form's search strategy file is the run's, but not known to be the one on the disk: the form keeps the run's copy alone. */
  readonly strategyAlone?: true;
  /**
   * The WindowMasker counts that the run read: those that the browser keeps for its taxonomy ID, with their origin, else the
   * form's counts file or the run's own; undefined where none of them has the run's bytes any more.
   */
  readonly counts?: Pick<SavedCountsFile, 'file'> & Partial<SavedCountsFile>;
  /** Of the run's taxonomy ID: where its counts came from, with the SHA-256 that tells them (`runOrigin`). */
  readonly countsOf?: CountsOrigin;
  /** The inputs of the form that this was decided for (`inputsOf`); none for a run that read none. */
  readonly of: readonly unknown[];
}

/** `run`: the settings are those of a run ("Edit Search"), and `inputs` what `inputsFor` decided about its inputs. */
export type ApplyOptions = {
  readonly maxThreads: number;
  /** The taxonomy ID whose WindowMasker counts are being downloaded (`CountsLoader.downloading`). */
  readonly downloading: () => number | undefined;
  /** Ends the wait for the engine and for the files that the settings name, with the form as it was: the call rejects with its reason. */
  readonly signal?: AbortSignal;
  /** Called as the form begins to change: `signal` ends nothing from here on. */
  readonly filling?: () => void;
} & (
  | { readonly run?: never; readonly inputs?: never }
  | { readonly run: RunSnapshot; readonly inputs: RunInputs }
);

/** Result of pressing Run LOSAT on a draft: the queued run IDs, or the refusal message shown to the user. */
export type SubmitResult = (
  | { readonly ok: true }
  | { readonly ok: false; readonly message: string }
) & { readonly runIds?: readonly string[] };

/** The engine's verdict on a source (losat/ports: input-check.ts). */
export type SourceCheck =
  | { readonly state: 'pending' }
  /**
   * `readerError`: the reader's error that ends the query's records, the command line's text; a run
   * that reads that far fails with it, as the command line does, after the reports of the query
   * batches before its batch, so it is a warning, not a refusal (line WQA's D10, 2026-11-19).
   */
  | { readonly state: 'ok'; readonly records: number; readonly readerError?: string }
  /** `record` is the index, in the record table, of the record that the message names. */
  | { readonly state: 'refused'; readonly message: string; readonly record?: number }
  /**
   * The check could not run (not a verdict on the input); `unavailable` when a part of LOSAT was (UnavailableError,
   * line WQA's sweep, D1); `tooLarge` when the engine cannot hold the input, as `DraftSource.tooLarge` of a source whose
   * records could be read (`message` says so, and what to do): records can be left out, and makeblastdb reads it.
   */
  | { readonly state: 'error'; readonly message: string; readonly unavailable?: true; readonly tooLarge?: true };

/** A cached record table of a source under one FASTA reader kind. */
export interface SourceTable {
  readonly base: DatasetRevision;
  readonly indexMs?: number;
}

export interface DraftSource {
  /** Identifies the source within the draft. */
  readonly key: string;
  /** `strategy`: the sequences that the search strategy file supplies (`DraftState.supply`). */
  readonly origin: 'file' | 'paste' | 'strategy';
  /** The file's name; of a compressed file, the name that it has decompressed (`SourceRef.name`). */
  readonly name: string;
  readonly size: number;
  /** The name of the compressed file that the source was decompressed from (`SourceRef.inflatedFrom`), `file`'s. */
  readonly inflatedFrom?: string;
  /** The File of the source (pasted text is a File too); a source is indexed again from it. */
  readonly file: File;
  /** `file` is text that the page holds (pasted, of an Example, the input of a run), not a file on the disk: it cannot change. */
  readonly inMemory?: true;
  /** The Example set whose copy the file is (useExample). */
  readonly example?: ExampleId;
  readonly status: 'indexing' | 'ready' | 'failed';
  /**
   * While the source is read (status 'indexing'): the share of its bytes that the index scan has taken, in whole
   * percent (rounded down, at most 99 until the read ends); of a compressed file, the share of the file's own bytes. Absent
   * until the scan has taken its first range, and once the read has ended (updateSource).
   */
  readonly readPercent?: number;
  /** The FASTA reader kind of the index (running, failed or its record table), the program's for the role (TD-8). */
  readonly parser: FastaParserKind;
  /** Why the source could not be indexed (the index scan's error). */
  readonly error?: string;
  /**
   * The index failed because a part of LOSAT could not be loaded or stopped (UnavailableError), not because of the
   * input: the card does not blame the input, and the page says what failed (line WQA's sweep, D1).
   */
  readonly unavailable?: true;
  /**
   * The input holds more than MAX_FASTA_BYTES of text, or its records need more memory than there is (`error` says so, and what
   * to do unless `lead` does): no reader reads it, but makeblastdb does, from the file itself (subjectForDatabase).
   */
  readonly tooLarge?: true;
  /** `tooLarge` by its text (MAX_FASTA_BYTES): no other reader is tried. One that there was no memory for is read again as any failed input. */
  readonly overLimit?: true;
  /** The record table: the revision of the data layer that includes every record. */
  readonly base?: DatasetRevision;
  /** Indices of the records in `base` that runs leave out, ascending. */
  readonly excluded: readonly number[];
  /**
   * Exclusion keys (`recordExclusionKey`) of records left out of this source across FASTA reader
   * kinds: a mode change preserves exclusions for records present under the new reader, while
   * records newly parsed by the new reader enter as included (line WQA's D16, Owner Q2=B).
   */
  readonly excludedKeys: ReadonlySet<string>;
  /** The data layer's id of the source, once it is added (the other kind's index reads the same source). */
  readonly sourceId?: string;
  /**
   * The record tables of the other FASTA reader kind (the one that `parser` is not): a program
   * that reads the role with another kind puts the current table here, and another program that
   * reads it with this kind takes it back with the source's current `excludedKeys` applied.
   */
  readonly tables?: Readonly<Partial<Record<FastaParserKind, SourceTable>>>;
  /** The first lines of the source, as text, for its preview. */
  readonly head?: string;
  /** What the first bytes say besides FASTA: a byte order mark, or another file format (WA-IN-04, WA-IN-05). */
  readonly lead?: InputLead;
  readonly check?: SourceCheck;
  /** Milliseconds that the index (the scan and its record table) took. */
  readonly indexMs?: number;
  /** Milliseconds that the latest engine check took (the run input and `register`). */
  readonly checkMs?: number;
}

/** The fetch of the paste box's accessions (fetchAccessions). */
export type FetchState =
  /** Waiting for the race of the sources ("Fastest"): no accession was sent yet. */
  | { readonly state: 'racing' }
  /** `done` of `total` accessions have come. */
  | { readonly state: 'fetching'; readonly source: FetchSourceId; readonly done: number; readonly total: number }
  | { readonly state: 'failed'; readonly message: string };

export interface RoleDraft {
  /**
   * The text of the paste box; its source is the role's paste source. A text of accessions only
   * has no source until it is fetched.
   */
  readonly paste: string;
  readonly fetch?: FetchState;
  /**
   * The FASTA that the groups of a box that no one source serves have brought (fetchGroup), by
   * line of the box, with the source it came from; the box is written once every line has come.
   */
  readonly fetched?: Readonly<Record<number, { readonly fasta: string; readonly source: FetchSourceId }>>;
  /** The paste source first, then the files in the order they were added. */
  readonly sources: readonly DraftSource[];
  readonly mode: InputMode;
  /**
   * The regions chosen on the role's only record (DW-9), by that record (`regionIdentity`). One
   * applies only while its record is still the role's only included record; another record, or
   * another count of records, leaves it aside, and it comes back with its record (a mode that
   * reads the source with the other kind has other records, and has its own regions).
   */
  readonly regions?: Readonly<Record<string, RegionText>>;
}

export type Validation =
  | { readonly state: 'idle' | 'checking' | 'ok' }
  | { readonly state: 'invalid'; readonly message: string }
  /** The engine could not check the options: a part of LOSAT could not be loaded or stopped (line WQA's sweep, D1). */
  | { readonly state: 'unavailable'; readonly message: string };

/** The counts of a taxonomy ID that the draft can search with. */
export interface SavedCountsFile {
  readonly file: File;
  readonly origin: CountsOrigin;
}

/** What the search strategy file of a run that "Edit Search" put into the form did in the run. */
export interface EditedStrategy {
  /** The program that searched. */
  readonly program: ProgramId;
  /** The user is asked for the sequences that the run searched as its subject, and not for a database that the file names. */
  readonly asksSubject: boolean;
}

export interface DraftState extends FormAvailability {
  readonly program: ProgramId;
  readonly query: RoleDraft;
  /** Whether Query searches FASTA (`-query`), a PSSM (`-in_pssm`), or an MSA (`-in_msa`). */
  readonly querySource: QuerySource;
  /** Chosen PSSM/MSA query file and MSA options, used when `querySource !== 'fasta'`. */
  readonly queryFile: QueryFileDraft;
  readonly subject: RoleDraft;
  /** Whether Subject searches FASTA sequences (`-subject`) or a local BLAST database (`-db`). */
  readonly subjectSource: SubjectSource;
  /** Local BLAST database (`-db`) and its database filters, used when `subjectSource === 'database'`. */
  readonly database: SubjectDatabaseDraft;
  /** Local nucleotide repeats database for BLASTN `-filtering_db` (RG-D4 W2). */
  readonly filteringDb: DatabasePickDraft;
  /** The form's values of each program: what the user set, nothing else. */
  readonly values: Readonly<Record<ProgramId, FormValues>>;
  /**
   * The files chosen for the options of the kind `file` (BLASTN's WindowMasker counts), by program
   * and flag; the field's value holds the file's name. They stay in the working session, as the
   * sources do.
   */
  readonly files: Readonly<Record<ProgramId, Readonly<Record<string, File>>>>;
  /**
   * The WindowMasker counts that the browser keeps for the taxonomy IDs (line WW2), by the ID in
   * decimal: the file, and where it came from. A search with `-window_masker_taxid` reads the file
   * of its ID (CountsLoader hands them over: setCounts).
   */
  readonly counts: Readonly<Record<string, SavedCountsFile>>;
  /** The "Additional options" of each program, as typed: other options, as on a command line (`splitOptions`). */
  readonly extra: Readonly<Record<ProgramId, string>>;
  /**
   * The file chosen for the `-conffile` of each program's Additional options (line RG E1w-3b): the
   * validation and the run read its bytes under the name that the argv gives. It stays in the
   * working session, as the sources do.
   */
  readonly conffiles: Readonly<Partial<Record<ProgramId, File>>>;
  /** The search strategy file for the `-import_search_strategy` of each program's Additional options: the page's copy (`setStrategy`). */
  readonly strategies: Readonly<Partial<Record<ProgramId, File>>>;
  /**
   * What the program's search strategy file supplies, once the engine has read it. An input that the form does not give itself is
   * the file's (`SearchDraft.giver`), as on the command line.
   */
  readonly supply?: StrategySupply;
  /**
   * What the search strategy file did in the run that "Edit Search" put into the form of each program. It counts until the engine has
   * read the form's own file (`strategyProgram`), and goes when a search with that file starts.
   */
  readonly editedStrategies: Readonly<Partial<Record<ProgramId, EditedStrategy | undefined>>>;
  /** The Job Title of the next runs, as typed ('' for none); never part of the argv. */
  readonly title: string;
  readonly threads: number | 'auto';
  /** Where "Fetch" asks for accessions; the choice stays for the session. */
  readonly fetchSource: FetchChoice;
  /** What the race of the sources found for each kind (source-race.ts), kept for the tab. */
  readonly race: Readonly<Partial<Record<SequenceKind, RaceStanding>>>;
  /** The engine's `describe` of the program, once it has arrived. */
  readonly description?: ProgramDescription;
  readonly descriptionError?: string;
  /** The describe failed because a part of LOSAT could not be loaded or stopped (UnavailableError): the page says so. */
  readonly descriptionUnavailable?: true;
  /** The engine's `validate` of the argv that the draft makes now. */
  readonly validation: Validation;
  /**
   * Whether the run of the draft's argv reads its inputs with NCBI's data loaders on, as the latest
   * validation that the engine answered says (`[BLAST] DATA_LOADERS` of the argv's registry; on before
   * one): the engine's readers of the sources' index and check have them so (line WQA's D16, 2026-11-20).
   */
  readonly dataLoaders: boolean;
  /**
   * Whether the run of the draft's argv reads deflines as parsed Seq-ids (`-parse_deflines`), as the
   * latest validation that the engine answered says (off before one): the engine's index scan reads
   * with it so that the record table matches the run's reading of records whose Seq-id names the other
   * molecule (line RG-XT item X7-5, 2026-11-25).
   */
  readonly parseDeflines: boolean;
  /**
   * What the engine's start read of the argv of the latest validation (`EngineGateway.start`): the
   * name of its `-conffile`, for which the form asks for a file; undefined before it, or when the
   * engine could not start the argv.
   */
  readonly start?: StartInfo;
  readonly submitting: boolean;
  readonly message?: FormMessage;
}

export interface DraftDeps {
  readonly engine: Pick<EngineGateway, 'describe' | 'start' | 'validate' | 'strategyInputs' | 'prepare'>;
  readonly data: Pick<
    DataGateway,
    | 'addSource'
    | 'indexSource'
    | 'reviseDataset'
    | 'checkInput'
    | 'previewSource'
    | 'previewFile'
    | 'dropSource'
    | 'buildRunInput'
    | 'unchanged'
    | 'fileAsRead'
    | 'compareFile'
  >;
  /** `Coordinator.enqueueAll`; `signal` is that of `cancelSubmit`. */
  readonly enqueueAll: (requests: readonly SearchRequest[], signal: AbortSignal) => Promise<EnqueueAllResult>;
  /** The run input that a search of these dataset revisions takes (`Coordinator.runInput`); whether their files changed is not looked at. */
  readonly runInput: (revisionIds: readonly string[]) => Promise<RunInput>;
  /** The lower-case hex SHA-256 of bytes (the package's `sha256Hex`), for the files that a run's snapshot tells (`FileMark`). */
  readonly digest: (bytes: Uint8Array) => Promise<string>;
  /** The engine's answers of the start of an argv, which the page's forms share (one ask per argv); the draft's own without. */
  readonly answers?: ArgvAnswers;
  readonly fetcher: AccessionFetcher;
  readonly databaseMemory?: DatabaseMemory;
  readonly now: () => number;
  /** Milliseconds of quiet before a pasted text is indexed and the argv is validated. */
  readonly debounceMs?: number;
}

const ROLES: readonly InputRole[] = ['query', 'subject'];
/**
 * How long "Edit Search" waits for the files of the form to be read once more: this, for a disk that has to start or a share that
 * has to wake up, and the time that a slow disk (50 MB/s) needs.
 */
const EDIT_READ_MS = 15_000;
const SLOW_DISK_BYTES_PER_MS = 50_000;
const editLimit = (size: number): AbortSignal => AbortSignal.timeout(EDIT_READ_MS + Math.ceil(size / SLOW_DISK_BYTES_PER_MS));

/** The first of two signals (`AbortSignal.any`, which Safari has from 17.4 on). */
function firstOf(a: AbortSignal, b: AbortSignal): AbortSignal {
  const either = new AbortController();
  for (const signal of [a, b]) {
    if (signal.aborted) either.abort(signal.reason);
    else signal.addEventListener('abort', () => either.abort(signal.reason), { signal: either.signal });
  }
  return either.signal;
}

/**
 * Why an input is too large to be searched as FASTA (`DraftSource.tooLarge`, its check's), and what to do with it unless it does not
 * start as FASTA (`lead`), whose card says so. It goes by the form as it is now: such an input is not read again when that changes.
 */
export function tooLargeText(state: DraftState, role: InputRole, { error, check, lead }: DraftSource): string {
  const why = error ?? (check?.state === 'error' ? check.message : '');
  if (lead !== undefined) return why;
  if (role === 'query') return `${why} Split it into smaller files.`;
  if (searchesDatabases(state)) return `${why} Make a BLAST database of it to search it.`;
  return `${why} To search it, use the search strategy file with ${programById(readingProgram(state)).label} and make a BLAST database of it there.`;
}
const PASTE_KEY = 'paste';

/** Whether the FASTA of a role is at most its box, with nothing but white space in it. */
function isBlankBox({ paste, sources }: RoleDraft): boolean {
  return paste.trim() === '' && sources.every(({ key }) => key === PASTE_KEY);
}
/** More bytes than a compressed file has beyond its text where the text does not compress. */
const COMPRESSED_MORE = 65_536;
/** Bytes of a source read for its preview, and the lines shown. */
const HEAD_BYTES = 2048;
const HEAD_LINES = 6;
const HEAD_LINE_CHARS = 120;
/** "query record 3 (id) …": the record that an engine message names (1-based, among the input's records). */
const RECORD_IN_MESSAGE = /\b(?:query|subject) record (\d+)\b/;

const emptyRole = (): RoleDraft => ({ paste: '', sources: [], mode: 'combined' });
const EMPTY_EXCLUDED_KEYS: ReadonlySet<string> = new Set();

export class SearchDraft {
  readonly state: Store<DraftState>;
  private readonly descriptions = new Map<ProgramId, Promise<ProgramDescription>>();
  /** The descriptions that have arrived, so that a program's form is complete when it is chosen again. */
  private readonly described = new Map<ProgramId, ProgramDescription>();
  /** The engine's verdicts, by program, role and revision: a selection checked once is not checked again. */
  private readonly verdicts = new Map<string, Promise<InputVerdict>>();
  /** Revisions of a selection, by base revision and excluded records (revisionFor). */
  private readonly revisions = new Map<string, Promise<string>>();
  /** Each read of `subjectDatabaseInput` holds its sources under its own name. */
  private databaseInputs = 0;
  /** Who uses the data layer's sources: one that the form, an index and "Run LOSAT" no longer use is dropped. */
  private readonly refs: SourceRefs;
  /** The data layer's sources that the form shows. */
  private formSources: ReadonlySet<string> = new Set();
  /** The copy of each chosen file that the last search with it took (`fileNow`). */
  private readonly copies = new WeakMap<File, FileCopy>();
  /** The readings that give all marks of files of the form for "Make database" (`markFile`), by the key of the source. */
  private readonly markings = new Map<string, Marking>();
  /** The revisions of each of those sources, whose cached verdicts and selections go with the source. */
  private readonly sourceRevisions = new Map<string, Set<string>>();
  /** The latest request of each asynchronous task; older results are dropped. */
  private readonly generations = new Map<string, number>();
  /** What ends the data layer's reading of a source, by its index task, when another takes its place or the source goes (nextGeneration). */
  private readonly reads = new Map<string, AbortController>();
  private readonly timers = new Map<string, ReturnType<typeof setTimeout>>();
  private readonly workers = new Map<string, () => void>();
  /** The work that has not ended, and the input that it reads (`inputTasks`); none for a question to the engine. */
  private readonly pending = new Map<Promise<unknown>, string | undefined>();
  /**
   * What askAgain asked the engine again that has not answered yet. While it is on its way, the question reads as
   * asked (the options are described, the input indexing, the validation checking), so a later askAgain, which asks
   * only what failed, waits for it: an Example pressed again then asked nothing and was refused with "Reload the page"
   * also once the answers came (the fifth review of line WQA's D1 and D2, M1, 2026-11-19).
   */
  private readonly asking = new Set<Promise<unknown>>();
  /** The running fetch of each role's accessions. */
  private readonly fetches = new Map<InputRole, AbortController>();
  /** The kind of sequence that each role's last fetch asks for, whose records the box or its groups get. */
  private readonly fetchKinds = new Map<InputRole, SequenceKind>();
  /** The reader that read or checked each source last, or does now, by role and key (`readAsInForce`). */
  private readonly lastReaders = new Map<string, FastaReader>();
  private readonly race: SourceRace;
  /**
   * What the latest answer of the engine's start says of the argv's print (`prints`), and the program and Additional options'
   * words (`extraKey`) that it was made for: it is for these words and no others (`runCount`). None before the first answer.
   */
  private answered: { readonly key: string; readonly prints: PrintedKind | null } | undefined;
  /** Whether a start of the engine that `askStart` made is on its way (one at a time; the latest words are asked after it). */
  private askingStart = false;
  /** The engine's start of each argv, asked once (`ArgvAnswers`): `askStart` and the validation read one answer. */
  private readonly answers: ArgvAnswers;
  /** The argv of the latest validation that the engine accepted (the prepare hint's argv). */
  private validArgv: readonly string[] | undefined;
  /** The validation that runs, or the last one: the next waits for it (validateInTurn). */
  private validationTurn: Promise<UnavailableError | undefined> = Promise.resolve(undefined);
  /** The validations that run or wait for their turn. */
  private validationsOpen = 0;
  /** What the last validation could read the -conffile file for (`conffileNow`). */
  private conffileRead: readonly unknown[] = [];
  private nextKey = 1;
  /**
   * The copies of search strategy files that searches of this form were started with, which "Edit Search" puts back (`filesOf`):
   * each is held as long as its run is, that is until the page closes. A file that no search was started with goes with the form's.
   */
  private readonly searchedStrategies = new Set<File>();
  /** The reading of each search strategy file that the user chose into the page's copy, which takes its place in the state. */
  private readonly strategyReads = new WeakMap<File, Promise<void>>();
  /** The user's file on the disk behind each program's copy (`SearchRequest.strategyOnDisk`); none for a copy that "Edit Search" gave back. */
  private readonly strategyDisks = new Map<ProgramId, File>();
  /** The copies that the user chose, until the Subject shows what they supply (`showSubjectOf`). */
  private readonly strategiesToShow = new WeakSet<File>();
  /** The search strategy file for which, and not for the user, the Subject shows Database. */
  private databaseShown?: File | undefined;
  /** The settings that are being put into the form (applySettings): one at a time, and "Run LOSAT" waits for them. */
  private applying: Promise<unknown> = Promise.resolve();
  /** The search that "Run LOSAT" is starting (submit): settings for the form (applySettings) wait for it. */
  private submission: Promise<unknown> = Promise.resolve();
  /** Ends the start of a search (`cancelSubmit`). */
  private starting?: AbortController;

  constructor(private readonly deps: DraftDeps) {
    this.answers = deps.answers ?? new ArgvAnswers(deps.engine);
    this.refs = new SourceRefs((sourceId) => void deps.data.dropSource(sourceId).catch(() => undefined));
    this.race = new SourceRace({
      fetcher: deps.fetcher,
      now: deps.now,
      onChange: (kind, standing) => {
        const race = { ...this.state.get().race };
        if (standing === undefined) delete race[kind];
        else race[kind] = standing;
        this.set({ race });
      },
    });
    const rememberedSubject = deps.databaseMemory?.read('subject');
    const rememberedFiltering = deps.databaseMemory?.read('filtering');
    const values = Object.fromEntries(
      PROGRAMS.map((program) => [
        program.id,
        Object.freeze<FormValues>(program.id === 'blastn' && rememberedFiltering !== undefined ? { [FILTERING_DB_FLAG]: true } : {}),
      ]),
    ) as Record<ProgramId, FormValues>;
    this.state = new Store<DraftState>({
      program: 'blastn',
      query: emptyRole(),
      querySource: 'fasta',
      queryFile: Object.freeze({ msaMasterIdx: '', ignoreMsaMaster: false }),
      subject: emptyRole(),
      subjectSource: rememberedSubject !== undefined ? 'database' : 'fasta',
      database: Object.freeze({
        filterValues: Object.freeze({}),
        filterFiles: Object.freeze({}),
        ...(rememberedSubject === undefined ? {} : { remembered: rememberedSubject }),
      }),
      filteringDb: Object.freeze({
        ...(rememberedFiltering === undefined ? {} : { remembered: rememberedFiltering }),
      }),
      values,
      files: Object.fromEntries(PROGRAMS.map((program) => [program.id, Object.freeze({})])) as Record<ProgramId, Readonly<Record<string, File>>>,
      counts: Object.freeze({}),
      extra: Object.fromEntries(PROGRAMS.map((program) => [program.id, ''])) as Record<ProgramId, string>,
      conffiles: Object.freeze({}),
      strategies: Object.freeze({}),
      editedStrategies: Object.freeze({}),
      title: '',
      threads: 'auto',
      fetchSource: 'fastest',
      race: {},
      validation: { state: 'idle' },
      dataLoaders: true,
      parseDeflines: false,
      submitting: false,
    });
    void this.loadDescription('blastn');
    this.scheduleValidation();
  }

  // --- program and form -------------------------------------------------------------------

  setProgram(program: ProgramId): void {
    if (this.state.get().program === program) return;
    const next = programById(program);
    const description = this.described.get(program);
    const currentDb = this.state.get().database;
    const nextDatabase = reselectDatabaseForKind(currentDb, next.subject);
    const currentQuerySource = this.state.get().querySource;
    const nextQuerySource = querySourcesOf(program).includes(currentQuerySource) ? currentQuerySource : 'fasta';
    // The engine's start of the other program's argv is not this program's (its -conffile row goes until the validation).
    this.set({
      program,
      querySource: nextQuerySource,
      description,
      database: nextDatabase,
      descriptionError: undefined,
      descriptionUnavailable: undefined,
      message: undefined,
      start: undefined,
    });
    void this.loadDescription(program);
    this.readAsInForce();
    this.scheduleValidation();
  }

  /**
   * Reads again each source of the form that the reader in force has not read, and checks again each that it has not checked:
   * after a change of the program, of what the search strategy file supplies (whose program is `readingProgram`) or of the data
   * loaders. Each source is asked by itself, since one can come while the file is still being read.
   */
  private readAsInForce(): void {
    for (const role of ROLES) {
      // A fetch of the other kind's record would write it into the box.
      if (this.fetchKinds.has(role) && this.fetchKinds.get(role) !== this.kindOf(role)) this.cancelFetch(role);
      const parser = this.parserOf(role);
      for (const source of this.role(role).sources) {
        const last = this.lastReaders.get(`${role}:${source.key}`);
        const isRead = last !== undefined && this.isInForce(last);
        // A program that reads the role with another FASTA reader kind needs another record table (plan TD-8); a
        // refusal of the reader names its program (line WQA's D13, 2026-11-20), so a source that failed is read again.
        if (source.parser !== parser || (source.status === 'failed' && !isRead)) this.reindex(role, source.key, parser);
        else if (source.status === 'ready' && !isRead) this.scheduleCheck(role, source.key, 0);
      }
    }
  }

  setField(flag: string, value: FieldValue): void {
    this.setFields([[flag, value]]);
  }

  /** Sets several fields at once (NCBI's select of a pair: -reward and -penalty, or the gap costs). */
  setFields(entries: ReadonlyArray<readonly [string, FieldValue]>): void {
    this.setFieldsForProgram(this.state.get().program, entries);
  }

  private setFieldForProgram(target: ProgramId, flag: string, value: FieldValue): void {
    this.setFieldsForProgram(target, [[flag, value]]);
  }

  private setFieldsForProgram(target: ProgramId, entries: ReadonlyArray<readonly [string, FieldValue]>): void {
    const { program, values, description } = this.state.get();
    const described = target === program ? description : this.described.get(target);
    const next = setFields(programById(target), values[target], entries, described?.parameters);
    this.set({
      values: { ...values, [target]: next },
      ...(target === program ? { message: undefined } : {}),
    });
    if (target === program) this.scheduleValidation();
  }

  /**
   * Chooses the file of an option of the kind `file`: the option's value becomes the file's name,
   * which the argv gives the option, and the run reads the file under it. Without a file the
   * option is cleared (the box is unchecked).
   */
  setFile(flag: string, file: File | undefined): void {
    const { program, files } = this.state.get();
    const next = { ...files[program] };
    if (file === undefined) delete next[flag];
    else next[flag] = file;
    this.set({ files: { ...files, [program]: Object.freeze(next) } });
    this.setField(flag, file === undefined ? '' : file.name);
  }

  /**
   * Chooses how the row "Species-specific repeats filter for:" names the counts (BLASTN): not at
   * all (the box is unchecked), by a taxonomy ID, or by a file. The box checked waits for the ID or
   * the file (the search cannot start without it), and a chosen file is let go whichever way the
   * row changes.
   */
  setRepeats(mode: 'off' | 'taxid' | 'file'): void {
    const { program, files } = this.state.get();
    const next = { ...files[program] };
    delete next[WINDOW_MASKER_FLAG];
    this.set({ files: { ...files, [program]: Object.freeze(next) } });
    this.setFields([
      [WINDOW_MASKER_FLAG, mode === 'file' ? true : ''],
      [WINDOW_MASKER_TAXID_FLAG, mode === 'taxid' ? true : ''],
    ]);
  }

  /** Types the taxonomy ID of the row (an empty box stays checked and waits for it). */
  setTaxid(text: string): void {
    this.setField(WINDOW_MASKER_TAXID_FLAG, text.trim() === '' ? true : text);
  }

  /**
   * Hands the draft the whole counts file that the browser keeps for a taxonomy ID, or takes it
   * back (undefined: it was deleted, or is not whole). A search with that ID reads this file.
   */
  setCounts(taxid: number, saved: SavedCountsFile | undefined): void {
    const counts = { ...this.state.get().counts };
    if (saved === undefined) delete counts[taxid];
    else counts[taxid] = saved;
    this.set({ counts: Object.freeze(counts) });
  }

  /**
   * Selects a WindowMasker counts file in BLASTN's repeats row ("Use in BLASTN" on a WindowMasker
   * counts output): switches to BLASTN, chooses "Counts file", and attaches `file`.
   */
  useCounts(file: File): void {
    this.setProgram('blastn');
    this.setRepeats('file');
    this.setFile(WINDOW_MASKER_FLAG, file);
  }

  /**
   * Selects a taxonomy ID in BLASTN's repeats row ("Use in BLASTN" after saving WindowMasker
   * counts for that ID): switches to BLASTN, chooses "Taxonomy ID", and fills `taxid`.
   */
  useTaxid(taxid: number): void {
    this.setProgram('blastn');
    this.setRepeats('taxid');
    this.setTaxid(String(taxid));
  }

  /**
   * Clears the values of some fields of the program ("Restore default search parameters"):
   * the engine's defaults apply to them again, and a chosen file is let go.
   */
  resetFields(flags: readonly string[]): void {
    const { program, values, files } = this.state.get();
    const next: Record<string, FieldValue> = { ...values[program] };
    const nextFiles: Record<string, File> = { ...files[program] };
    for (const flag of flags) {
      delete next[flag];
      delete nextFiles[flag];
    }
    const resetFiltering = program === 'blastn' && flags.includes(FILTERING_DB_FLAG);
    if (resetFiltering) this.resetFilteringDbPick();
    this.set({
      values: { ...values, [program]: Object.freeze(next) },
      files: { ...files, [program]: Object.freeze(nextFiles) },
      message: undefined,
    });
    this.scheduleValidation();
  }

  /** Selects an algorithm in BLASTP's Algorithm radiogroup (`psiblast`, or a `blastp` `-task` choice). */
  selectProteinAlgorithm(choice: string): void {
    if (choice === 'psiblast') {
      this.setProgram('psiblast');
      return;
    }
    if (this.state.get().program !== 'blastp') this.setProgram('blastp');
    this.setField('-task', choice);
  }

  // --- file-based query (`-in_pssm` and `-in_msa`) ----------------------------------------

  /** Switches Query between FASTA (`-query`), MSA (`-in_msa`), and PSSM (`-in_pssm`). */
  setQuerySource(querySource: QuerySource): void {
    const { program, querySource: current } = this.state.get();
    if (!querySourcesOf(program).includes(querySource) || current === querySource) return;
    this.set({ querySource, message: undefined });
    this.scheduleValidation();
  }

  /** Chooses or clears the PSSM (`-in_pssm`) or MSA (`-in_msa`) query file. */
  setQueryFile(file: File | undefined): void {
    const { queryFile } = this.state.get();
    const { file: _prev, ...rest } = queryFile;
    void _prev;
    this.set({
      queryFile: Object.freeze(file === undefined ? rest : { ...rest, file }),
      message: undefined,
    });
    this.scheduleValidation();
  }

  /** Sets `-msa_master_idx` for PSI-BLAST `-in_msa` queries. */
  setMsaMasterIdx(msaMasterIdx: string): void {
    const { queryFile } = this.state.get();
    this.set({
      queryFile: Object.freeze({ ...queryFile, msaMasterIdx }),
      message: undefined,
    });
    this.scheduleValidation();
  }

  /** Sets `-ignore_msa_master` for PSI-BLAST `-in_msa` queries. */
  setIgnoreMsaMaster(ignoreMsaMaster: boolean): void {
    const { queryFile } = this.state.get();
    this.set({
      queryFile: Object.freeze({ ...queryFile, ignoreMsaMaster }),
      message: undefined,
    });
    this.scheduleValidation();
  }

  // --- local BLAST databases (`-db` and BLASTN `-filtering_db`) ---------------------------

  /** Switches Subject between FASTA sequences (`-subject`) and a local BLAST database (`-db`). */
  setSubjectSource(subjectSource: SubjectSource): void {
    this.databaseShown = undefined;
    if (this.state.get().subjectSource === subjectSource) return;
    const { database } = this.state.get();
    if (subjectSource === 'fasta') {
      this.forgetSubjectDb();
      const { remembered: _rem, ...rest } = database;
      void _rem;
      this.set({ subjectSource, database: Object.freeze(rest), message: undefined });
    } else {
      this.rememberDb('subject', database);
      this.set({ subjectSource, message: undefined });
    }
    this.scheduleValidation();
  }

  /**
   * The file that makeblastdb reads for `Make database` (SubjectDatabaseInput), for the subject that `subjectForDatabase` gave:
   * one rule for every input, the search's (`isFileAsGiven`): the user's file as given is passed as it is, under its own name (a
   * .gz too, which makeblastdb reads as the command line does), with the marks of what the page read of it
   * (`DataGateway.fileAsRead`); pasted text, several files and a file with records left out are the bytes that the search's
   * `-subject` reads (`runInput`), as `subject.fa`, with the revisions they are of. The run looks whether the files changed
   * (`Coordinator.checkFiles`). Refused when the subject is no longer that one, and when several files hold more together than
   * one input may (MAX_FASTA_BYTES), with where their database is made. The sources stay held while their bytes are read, also
   * when the form lets them go meanwhile. `onReading` is told when it begins to wait for the reading of the file, and when that ends.
   */
  async subjectDatabaseInput(subject: SubjectForDatabase, onReading: (reading: boolean) => void = () => undefined): Promise<SubjectDatabaseInput> {
    const now = subjectForDatabase(this.state.get());
    const same = now !== undefined && sameSubject(now, subject);
    const large = this.role('subject').sources.find((source) => source.tooLarge === true);
    if (same && large !== undefined) return this.fileForDatabase(large, onReading);
    const sources = same ? this.inputGroups('subject') : [];
    if (sources.length !== 1) throw new Error('the subject changed');
    const group = sources[0]!;
    const holder = `database-input:${++this.databaseInputs}`;
    this.refs.set(
      holder,
      group.map((source) => source.sourceId!),
    );
    try {
      if (isFileAsGiven(group)) return await this.fileForDatabase(group[0]!, onReading);
      const revisionIds = await Promise.all(group.map((source) => this.revisionFor(source)));
      const { bytes } = await this.deps.runInput(revisionIds).catch((error: unknown) => {
        throw isInputOverLimit(error) ? new Error(`${INPUTS_TOO_LARGE} ${MAKE_IN_TOOLS}`) : error;
      });
      const parts = fromOf(group) ?? [];
      const pastedAlone = group.length === 1 && group[0]!.origin === 'paste' && group[0]!.excluded.length === 0;
      return {
        name: PASTED_NAMES.subject,
        // The data layer gives the bytes in an ArrayBuffer of their own (never a shared one): no copy.
        file: new Blob([bytes as Uint8Array<ArrayBuffer>]),
        madeOf: revisionIds,
        origin: pastedAlone ? { kind: 'pasted' } : { kind: 'combined', parts: parts.map(partText) },
      };
    } finally {
      this.refs.release(holder);
    }
  }

  /**
   * A copy of the chosen `file` as it is now (`currentBytes`). Each run keeps its own for the session: a file that is still the
   * one that the search before took gives the same copy, so that searches with one list hold it once.
   */
  private async fileNow(file: File): Promise<FileCopy> {
    const bytes = await currentBytes(file);
    const mark = await markOfBytes(file.name, bytes, this.deps.digest);
    const before = this.copies.get(file);
    if (before?.mark.sha256 === mark.sha256) return before;
    const taken = { copy: new File([bytes], file.name, { type: file.type, lastModified: file.lastModified }), mark };
    this.copies.set(file, taken);
    return taken;
  }

  /** The user's file of a source for `subjectDatabaseInput`. Text that the page holds has no marks: nothing changes it. */
  private async fileForDatabase(source: DraftSource, onReading: (reading: boolean) => void): Promise<SubjectDatabaseInput> {
    const { file } = source;
    const input = { name: file.name, file, origin: { kind: 'picked' } } as const;
    if (source.inMemory === true) return input;
    const marking = this.markings.get(source.key) ?? this.markFile(source);
    // The marks of a file with a record table are there: only one without is read for them.
    if (!marking.ended && source.status === 'failed') onReading(true);
    const blocks = await marking.blocks;
    onReading(false);
    return { ...input, ...(blocks === undefined ? { unchecked: true } : { blocks }) };
  }

  /**
   * Begins what gives the marks of all blocks of a source's file (`DataGateway.fileAsRead`): a reading of the whole file where the
   * record table did not read it, which ends when the form no longer has the source (`holdFormSources`). One that ended without
   * marks (a busy disk, a lost message) is not kept: the next press reads again. That the file changed stays true.
   */
  private markFile({ key, file, sourceId }: DraftSource): Marking {
    const stop = new AbortController();
    const marking: Marking = { blocks: this.deps.data.fileAsRead(file, sourceId, stop.signal), stop, ended: false };
    const end = (keep: boolean) => {
      marking.ended = true;
      if (!keep && this.markings.get(key) === marking) this.markings.delete(key);
    };
    this.markings.set(key, marking);
    marking.blocks.then(
      (blocks) => end(blocks !== undefined),
      // By its name: the error comes from the Data worker as its name and message.
      (error: unknown) => end(failureText(error).name === 'ChangedFileError'),
    );
    return marking;
  }

  /**
   * "Use as Database (-db)" on a makeblastdb run's database: the program stays when it searches a database of that kind,
   * with its options, else Search switches to BLASTN or BLASTP (programForDatabase); the run's files become the database
   * folder, with the run's database selected.
   */
  async useMadeDatabase(made: MadeDatabase): Promise<void> {
    this.setProgram(programForDatabase(this.state.get().program, made.kind));
    await this.setSubjectDatabaseFiles(made.files, made.names, { madeBy: made.runNumber });
  }

  /**
   * Inspects picked folder/files for valid local BLAST databases (`-db`) without reading binary volumes; `relativeNames`
   * gives the files' paths where a picked file's own does not (the files of a makeblastdb run, "Use as Database (-db)").
   */
  async setSubjectDatabaseFiles(files: readonly File[], relativeNames?: readonly string[], options: DatabaseFilesOptions = {}): Promise<void> {
    if (files.length === 0) return;
    const { remembered, picked: before } = this.state.get().database;
    const { subject: kind } = programById(this.state.get().program);
    // The database that the form asks for again is the user's choice of an earlier visit, or that of "Edit Search".
    const picked = remembered === undefined ? before : { ...before, [kind]: remembered.name };
    const generation = this.nextGeneration(SUBJECT_DB_TASK);
    this.databaseShown = undefined;
    this.set({
      subjectSource: 'database',
      database: this.subjectDatabaseWith({ scanning: databasePickKind(files) }, picked),
      message: undefined,
    });
    const work = this.scanDatabaseFiles(files, relativeNames).then((outcome) => {
      if (this.generations.get(SUBJECT_DB_TASK) !== generation) return;
      if (!outcome.ok) {
        this.set({
          database: this.subjectDatabaseWith({}),
          message: { kind: 'error', text: failureText(outcome.error).message },
        });
        this.scheduleValidation();
        return;
      }
      const { discovery } = outcome;
      const { program, subjectSource } = this.state.get();
      const pick = databasePick(discovery, selectionOf(discovery, picked, programById(program).subject, databaseOf(this.supply())), options);
      if (subjectSource === 'database') this.rememberDb('subject', pick);
      this.set({ database: this.subjectDatabaseWith(pick, picked), message: undefined });
      this.scheduleValidation();
    });
    await this.trackRead(SUBJECT_DB_TASK, work);
  }

  /** Selects one discovered database name for `-db`: the choice of the user, or of the settings put into the form. */
  selectSubjectDatabase(name: string): void {
    const { database, program } = this.state.get();
    const { subject: kind } = programById(program);
    if (!matchingDatabases(database.discovery, kind).some((db) => db.name === name)) return;
    const next = Object.freeze({ ...database, selected: name, picked: Object.freeze({ ...database.picked, [kind]: name }) });
    this.rememberDb('subject', next);
    this.set({ database: next, message: undefined });
    this.scheduleValidation();
  }

  /** Clears the chosen local BLAST database folder/files and any remembered reload notice. */
  clearSubjectDatabase(): void {
    this.nextGeneration(SUBJECT_DB_TASK);
    this.forgetSubjectDb();
    this.set({
      database: this.subjectDatabaseWith({}),
      message: undefined,
    });
    this.scheduleValidation();
  }

  /**
   * Selects database masking mode (`none`, `soft` -> `-db_soft_mask`, or `hard` -> `-db_hard_mask`).
   * Enforces NCBI mutual exclusion between `-db_soft_mask` and `-db_hard_mask` and preserves any
   * entered algorithm ID/name when toggling between soft and hard masking.
   */
  setDatabaseMask(mode: DbMaskMode, algorithm?: string): void {
    const { database } = this.state.get();
    const current = dbMaskState(database.filterValues);
    const next: Record<string, string | boolean> = { ...database.filterValues };
    delete next[DB_SOFT_MASK_FLAG];
    delete next[DB_HARD_MASK_FLAG];
    if (mode !== 'none') {
      const flag = mode === 'soft' ? DB_SOFT_MASK_FLAG : DB_HARD_MASK_FLAG;
      next[flag] = algorithm !== undefined ? algorithm : current.value;
    }
    this.set({
      database: Object.freeze({ ...database, filterValues: Object.freeze(next) }),
      message: undefined,
    });
    this.scheduleValidation();
  }

  /** Edits the algorithm ID or name of the active database masking mode (keeps the mode selected while empty). */
  setDatabaseMaskAlgorithm(text: string): void {
    const current = dbMaskState(this.state.get().database.filterValues);
    if (current.mode === 'none') return;
    this.setDatabaseMask(current.mode, text);
  }

  /** Sets or clears a text or boolean database filter (`-taxids`, `-negative_taxids`, `-no_taxid_expansion`). */
  setDatabaseFilter(flag: string, value: string | boolean): void {
    const { database } = this.state.get();
    const next: Record<string, string | boolean> = { ...database.filterValues };
    if (value === false || (typeof value === 'string' && value.trim() === '')) delete next[flag];
    else next[flag] = value;
    this.set({
      database: Object.freeze({ ...database, filterValues: Object.freeze(next) }),
      message: undefined,
    });
    this.scheduleValidation();
  }

  /** Sets or clears a database filter list file (`-seqidlist`, `-negative_seqidlist`, `-taxidlist`, etc.), mounted by `file.name`. */
  setDatabaseFilterFile(flag: string, file: File | undefined): void {
    const { database } = this.state.get();
    const next: Record<string, File> = { ...database.filterFiles };
    if (file === undefined) delete next[flag];
    else next[flag] = file;
    const filterFilesAsked = { ...database.filterFilesAsked };
    delete filterFilesAsked[flag];
    this.set({
      database: Object.freeze({ ...database, filterFiles: Object.freeze(next), filterFilesAsked: Object.freeze(filterFilesAsked) }),
      message: undefined,
    });
    this.scheduleValidation();
  }

  /** Enables or disables BLASTN `-filtering_db` ("Repeats database"). */
  setFilteringDbEnabled(enabled: boolean): void {
    if (!enabled) {
      this.resetFilteringDbPick();
      this.setFieldForProgram('blastn', FILTERING_DB_FLAG, '');
      return;
    }
    this.setFilteringDbField(this.state.get().filteringDb.selected);
  }

  /** Inspects picked folder/files for a nucleotide repeats database for BLASTN `-filtering_db` (`relativeNames`: as `setSubjectDatabaseFiles`). */
  async setFilteringDbFiles(files: readonly File[], relativeNames?: readonly string[], options: DatabaseFilesOptions = {}): Promise<void> {
    if (files.length === 0) return;
    const rememberedName = this.state.get().filteringDb.remembered?.name;
    const generation = this.nextGeneration(FILTERING_DB_TASK);
    this.set({
      filteringDb: Object.freeze({ scanning: databasePickKind(files) }),
      ...(this.state.get().program === 'blastn' ? { message: undefined } : {}),
    });
    this.setFieldForProgram('blastn', FILTERING_DB_FLAG, true);
    const scan = this.scanDatabaseFiles(files, relativeNames).then((outcome) => {
      if (this.generations.get(FILTERING_DB_TASK) !== generation) return;
      const onBlastn = this.state.get().program === 'blastn';
      if (!outcome.ok) {
        this.set({
          filteringDb: Object.freeze({}),
          ...(onBlastn ? { message: { kind: 'error', text: failureText(outcome.error).message } } : {}),
        });
        this.setFilteringDbField(undefined);
        return;
      }
      const { discovery } = outcome;
      const matches = matchingDatabases(discovery, 'nucleotide');
      const selected = defaultDatabase(matches, rememberedName)?.name;
      const pick = databasePick(discovery, selected, options);
      this.rememberDb('filtering', pick);
      this.set({ filteringDb: pick, ...(onBlastn ? { message: undefined } : {}) });
      this.setFilteringDbField(selected);
    });
    await this.trackRead(FILTERING_DB_TASK, scan);
  }

  /**
   * The option's value for the repeats database chosen: its name, or `true` (on, no database) when none is chosen or its
   * name cannot be written in `-filtering_db` (`filteringDbRefusal`, which "Run LOSAT" and the picker then show).
   */
  private setFilteringDbField(selected: string | undefined): void {
    const written = selected !== undefined && filteringDbRefusal(selected) === undefined;
    this.setFieldForProgram('blastn', FILTERING_DB_FLAG, written ? selected : true);
  }

  /** Selects one discovered nucleotide database name for BLASTN `-filtering_db`. */
  selectFilteringDb(name: string): void {
    const { filteringDb } = this.state.get();
    if (filteringDb.discovery === undefined) return;
    if (!matchingDatabases(filteringDb.discovery, 'nucleotide').some((db) => db.name === name)) return;
    const next = Object.freeze({ ...filteringDb, selected: name });
    this.rememberDb('filtering', next);
    this.set({ filteringDb: next });
    this.setFilteringDbField(name);
  }

  /** Clears the chosen BLASTN `-filtering_db` folder/files while keeping the option ready to pick again. */
  clearFilteringDb(): void {
    this.resetFilteringDbPick();
    const current = this.state.get().values.blastn[FILTERING_DB_FLAG];
    if (current !== undefined && current !== '') this.setFieldForProgram('blastn', FILTERING_DB_FLAG, true);
  }

  private subjectDatabaseWith(pick: DatabasePickDraft, picked?: SubjectDatabaseDraft['picked']): SubjectDatabaseDraft {
    const { filterValues, filterFiles, filterFilesAsked } = this.state.get().database;
    return Object.freeze({ filterValues, filterFiles, ...(filterFilesAsked === undefined ? {} : { filterFilesAsked }), ...pick, ...(picked === undefined ? {} : { picked }) });
  }

  /**
   * The one rule of what a reload offers again: the selected database of a folder or files that the user picked is
   * remembered; a made database (a makeblastdb run's files, "Use as Database"), which a reload cannot open again, never
   * is, and it clears the slot's memory, so that a reload does not offer a database that the made one replaced.
   */
  private rememberDb(slot: 'subject' | 'filtering', pick: DatabasePickDraft): void {
    const memory = this.deps.databaseMemory;
    if (memory === undefined) return;
    if (pick.madeBy !== undefined) {
      memory.write(slot, undefined);
      return;
    }
    const { discovery, selected } = pick;
    if (discovery === undefined || selected === undefined) return;
    memory.write(slot, discovery.folder === undefined ? { name: selected } : { name: selected, folder: discovery.folder });
  }

  private forgetSubjectDb(): void {
    this.deps.databaseMemory?.write('subject', undefined);
  }

  private scanDatabaseFiles(
    files: readonly File[],
    relativeNames?: readonly string[],
  ): Promise<{ readonly ok: true; readonly discovery: BlastDbDiscovery } | { readonly ok: false; readonly error: unknown }> {
    return discoverBlastDatabases(files, relativeNames).then(
      (discovery) => ({ ok: true as const, discovery }),
      (error: unknown) => ({ ok: false as const, error }),
    );
  }

  private resetFilteringDbPick(): void {
    this.nextGeneration(FILTERING_DB_TASK);
    this.deps.databaseMemory?.write('filtering', undefined);
    this.set({ filteringDb: Object.freeze({}) });
  }

  /** The program's "Additional options": words of other options, after the form's in the argv. */
  setExtra(text: string): void {
    const { program, extra } = this.state.get();
    this.set({ extra: { ...extra, [program]: text }, message: undefined });
    this.scheduleValidation();
  }

  /**
   * Chooses the file of the `-conffile` that the program's Additional options give (undefined lets
   * it go): the validation and the run read it under the argv's name, whatever the file is called.
   * The page holds the File, not its bytes: a validation reads it on an instance of the engine of its
   * own, and "Run LOSAT" reads it once for the runs (Coordinator.enqueueAll).
   */
  setConffile(file: File | undefined): void {
    this.setNamedFile('conffiles', file);
  }

  /**
   * Chooses the file of the `-import_search_strategy` that the program's Additional options give. It is read once, now, into a copy
   * that takes its place: what the form says of its sequences, the run and "Edit Search" all have the bytes that it had when it
   * was chosen. Beside each search the file on the disk is compared with it (`SearchRequest.strategyOnDisk`).
   */
  setStrategy(file: File | undefined): void {
    const { program } = this.state.get();
    this.leaveShownDatabase();
    this.setNamedFile('strategies', file);
    if (file === undefined) this.strategyDisks.delete(program);
    else this.strategyDisks.set(program, file);
    const task = strategyTask(program);
    this.nextGeneration(task);
    if (file === undefined) return;
    const copied = this.copyOf(file).then((copy) => {
      if (this.state.get().strategies[program] !== file) return;
      if (this.state.get().editedStrategies[program]?.asksSubject !== true) this.strategiesToShow.add(copy);
      this.set({ strategies: Object.freeze({ ...this.state.get().strategies, [program]: copy }) });
      this.scheduleValidation();
    });
    const read = this.trackRead(task, copied);
    this.strategyReads.set(file, read);
    // A file that cannot be read stays in the form, and nothing is searched with it (`readSupply`).
    read.catch(() => undefined);
  }

  /** The page's copy of a search strategy file; one that a search has read already is that search's copy, so that each file is held once. */
  private async copyOf(file: File): Promise<File> {
    const bytes = new Uint8Array(await file.arrayBuffer());
    for (const searched of this.searchedStrategies) {
      if (searched.name === file.name && searched.size === bytes.length && isSameBytes(new Uint8Array(await searched.arrayBuffer()), bytes)) return searched;
    }
    return new File([bytes], file.name, { type: file.type, lastModified: file.lastModified });
  }

  private setNamedFile(of: 'conffiles' | 'strategies', file: File | undefined): void {
    const { program, [of]: chosen } = this.state.get();
    const next = { ...chosen };
    if (file === undefined) delete next[program];
    else next[program] = file;
    this.set({ [of]: Object.freeze(next), message: undefined });
    this.scheduleValidation();
  }

  /** The Job Title of the runs that "Run LOSAT" makes next. */
  setTitle(title: string): void {
    this.set({ title, message: undefined });
  }

  setThreads(threads: number | 'auto'): void {
    this.set({ threads, message: undefined });
    // After a pause, as for typing: stepping through the choices hints only the last one.
    this.debounce('prepare', () => this.prepareEngine());
  }

  // --- inputs -----------------------------------------------------------------------------

  /**
   * The paste box's text. Its source shows that it is being read at once, and is indexed
   * after a pause in typing.
   */
  setPaste(role: InputRole, text: string): void {
    // A newer text supersedes a fetch that is still running.
    this.cancelFetch(role);
    this.updateRole(role, (draft) => ({ ...draft, paste: text }));
    this.set({ message: undefined });
    if (text === '' || accessionLines(text) !== undefined) {
      this.dropSource(role, PASTE_KEY);
      return;
    }
    const file = new File([text], PASTED_NAMES[role], { type: 'text/plain' });
    const source: DraftSource = {
      key: PASTE_KEY,
      origin: 'paste',
      name: PASTED_NAMES[role],
      size: file.size,
      file,
      inMemory: true,
      status: 'indexing',
      parser: this.parserOf(role),
      excluded: [],
      excludedKeys: EMPTY_EXCLUDED_KEYS,
    };
    // A newer text supersedes an index of the older one that is still running.
    this.nextGeneration(`${role}:${PASTE_KEY}`);
    this.cancelTask(`check:${role}:${PASTE_KEY}`);
    this.updateRole(role, (draft) => ({
      ...draft,
      sources: draft.sources.some((s) => s.key === PASTE_KEY)
        ? draft.sources.map((s) => (s.key === PASTE_KEY ? source : s))
        : [source, ...draft.sources],
    }));
    // The program may change before the pause ends (setProgram then sets the source's kind).
    this.debounce(`paste:${role}`, () => this.track(this.index(role, PASTE_KEY, file), role));
    this.scheduleValidation();
  }

  /**
   * Puts the line `>pasted_<role>` before a pasted sequence that has no defline, so that it
   * is FASTA. The user asks for it; the text in the box changes to what is searched.
   */
  addDefline(role: InputRole): void {
    this.setPaste(role, `>pasted_${role}\n${this.role(role).paste.trimStart()}`);
  }

  /**
   * Puts ">" before the first line of a pasted text that the engine reads as a Seq-id, which NCBI BLAST+
   * would fetch, so that the line is a defline (WA2-OP-04). The user asks for it; the first line is
   * the only change, as the reason says ("start the input with a '>' defline").
   */
  markFirstLineAsDefline(role: InputRole): void {
    this.setPaste(role, `>${this.role(role).paste.trimStart()}`);
  }

  /**
   * Puts each accession of a pasted text of accessions on its own line (WA2-OP-04), where Fetch
   * takes them; the user asks for it.
   */
  splitAccessions(role: InputRole): void {
    const accessions = accessionsOnALine(this.role(role).paste);
    if (accessions !== undefined) this.setPaste(role, accessions.join('\n'));
  }

  /** Removes the byte order mark (U+FEFF) that a pasted text starts with, which NCBI's reader cannot read (WA-IN-05). */
  removeByteOrderMark(role: InputRole): void {
    const paste = this.role(role).paste;
    if (paste.startsWith('\uFEFF')) this.setPaste(role, paste.slice(1));
  }

  /** Adds files; each is indexed at once (S12 instructions). `inMemory`: the page holds their text (`DraftSource.inMemory`). */
  addFiles(role: InputRole, files: readonly File[], inMemory = false): void {
    for (const file of files) this.addFile(role, file, inMemory ? { inMemory } : {});
    this.set({ message: undefined });
    this.scheduleValidation();
  }

  private addFile(role: InputRole, file: File, { example, inMemory }: Pick<DraftSource, 'example' | 'inMemory'> = {}): void {
    const key = `file-${this.nextKey++}`;
    const parser = this.parserOf(role);
    const source: DraftSource = {
      key,
      origin: 'file',
      name: file.name,
      size: file.size,
      file,
      ...(example === undefined ? {} : { example }),
      ...(inMemory === undefined ? {} : { inMemory }),
      status: 'indexing',
      parser,
      excluded: [],
      excludedKeys: EMPTY_EXCLUDED_KEYS,
    };
    this.updateRole(role, (draft) => ({ ...draft, sources: [...draft.sources, source] }));
    this.track(this.index(role, key, file), role);
  }

  removeSource(role: InputRole, key: string): void {
    this.dropSource(role, key);
    if (key === PASTE_KEY) this.updateRole(role, (draft) => ({ ...draft, paste: '' }));
  }

  // --- Example sets (line WF-2) ------------------------------------------------------------

  /**
   * Replaces both roles with an Example (as "Use example sequence" does at EBI): `query`, its
   * FASTA, becomes the query box's text, and `subject`, the copy of its set, the only subject
   * source. The other sources and the regions go.
   */
  useExample(example: ExampleId, query: string, subject: File): void {
    this.forgetSubjectDb();
    const { remembered: _rem, ...restDb } = this.state.get().database;
    void _rem;
    this.set({ querySource: 'fasta', subjectSource: 'fasta', database: Object.freeze(restDb) });
    for (const role of ROLES) this.emptyRole(role);
    this.setPaste('query', query);
    this.addFile('subject', subject, { example, inMemory: true });
    this.scheduleValidation();
  }

  /** Lets go of everything that a role reads: its pasted text, its files and the subranges chosen on them. */
  private emptyRole(role: InputRole): void {
    for (const source of this.role(role).sources) {
      if (source.key !== PASTE_KEY) this.dropSource(role, source.key);
    }
    this.updateRole(role, (draft) => {
      const next = { ...draft };
      delete next.regions;
      return next;
    });
    this.setPaste(role, '');
  }

  /** Removes the sources made from an Example's copy, which was deleted and can no longer be read. */
  dropExample(example: ExampleId): void {
    for (const role of ROLES) {
      for (const source of this.role(role).sources) {
        if (source.example === example) this.dropSource(role, source.key);
      }
    }
  }

  // --- accessions (line WF-1) ---------------------------------------------------------------

  /** The accessions of the role's paste box, when it holds accessions only. */
  accessions(role: InputRole): readonly string[] | undefined {
    return accessionLines(this.role(role).paste);
  }

  setFetchSource(source: FetchChoice): void {
    this.set({ fetchSource: source });
    for (const role of ROLES) this.clearFetchFailure(role);
  }

  /** Drops the message of the role's failed fetch (another source is chosen for it). */
  clearFetchFailure(role: InputRole): void {
    if (this.role(role).fetch?.state === 'failed') this.updateRole(role, withoutFetch);
  }

  /**
   * Fetches the FASTA of the paste box's accessions from the chosen source, one after another,
   * and writes it into the box, which is then read as any pasted text. The user asks for it
   * ("Fetch"); only the accessions are sent. With "Fastest", they go to the source that the
   * race of the kind found first among those that serve them. An edit of the box drops the
   * fetch; a failure leaves the box as it was and says why.
   */
  fetchAccessions(role: InputRole): void {
    const accessions = this.accessions(role);
    if (accessions === undefined) return;
    const { fetchSource } = this.state.get();
    this.cancelFetch(role);
    const controller = new AbortController();
    this.fetches.set(role, controller);
    const kind = this.kindOf(role);
    this.fetchKinds.set(role, kind);
    this.track(this.fetchAll(role, accessions, fetchSource, kind, controller.signal), role);
  }

  private async fetchAll(
    role: InputRole,
    accessions: readonly string[],
    choice: FetchChoice,
    kind: SequenceKind,
    signal: AbortSignal,
  ): Promise<void> {
    const fail = (message: string) => {
      if (!signal.aborted) this.updateRole(role, (draft) => ({ ...draft, fetch: { state: 'failed', message } }));
    };
    if (accessions.length > FETCH_ACCESSION_LIMIT) {
      fail(`Fetch takes up to ${FETCH_ACCESSION_LIMIT} accessions at a time.`);
      return;
    }
    // Before any request: an accession the source cannot serve stops the fetch without sending the others.
    for (const accession of accessions) {
      const reason = choice === 'fastest' ? undefined : unserved(choice, kind, accession);
      if (reason !== undefined) {
        fail(`${reason}: fetch ${accession} from ${sourceList(servingSources(kind, [accession]))}.`);
        return;
      }
    }
    let source: FetchSourceId;
    if (choice === 'fastest') {
      const eligible = servingSources(kind, accessions);
      if (eligible.length === 0) {
        const only = accessions
          .map((accession) => ({ accession, sources: servingSources(kind, [accession]) }))
          .filter((entry) => entry.sources.length < FETCH_SOURCES.length)
          .map((entry) => `${entry.accession} only from ${sourceList(entry.sources)}`);
        fail(`No one site has all of these accessions: ${only.join(', ')}.`);
        return;
      }
      if (eligible.length === 1) {
        // One site has them: nothing to race.
        source = eligible[0]!;
      } else {
        this.updateRole(role, (draft) => ({ ...draft, fetch: { state: 'racing' } }));
        try {
          source = await this.race.fastest(kind, eligible, signal);
        } catch (error) {
          fail(`The race of the sites failed: ${failureText(error).message}`);
          return;
        }
      }
    } else {
      source = choice;
    }
    const texts: string[] = [];
    let bytes = 0;
    for (const [done, accession] of accessions.entries()) {
      this.updateRole(role, (draft) => ({ ...draft, fetch: { state: 'fetching', source, done, total: accessions.length } }));
      let result: FetchResult;
      try {
        result = await this.deps.fetcher.fetch({ source, kind, accession, maxBytes: FETCH_BYTE_LIMIT - bytes }, signal);
      } catch (error) {
        fail(`${accession} could not be fetched from ${sourceLabel(source)}: ${failureText(error).message}`);
        return;
      }
      if (signal.aborted) return;
      if (!result.ok) {
        fail(fetchProblem(result, source, kind, accession));
        return;
      }
      texts.push(result.fasta);
      bytes += new TextEncoder().encode(result.fasta).byteLength;
    }
    this.fetches.delete(role);
    this.setPaste(role, texts.join(''));
  }

  /**
   * Fetches one group of a box that no one source serves (fetchGroups, line WF-5) from `source`,
   * one of the group's: only that group's accessions are sent, only there, and no race runs. The
   * FASTA is held until every group has come, then written into the box in the box's order. A
   * failure keeps the groups that have come, so that this group can be fetched again alone.
   */
  fetchGroup(role: InputRole, group: number, source: FetchSourceId): void {
    const accessions = this.accessions(role);
    if (accessions === undefined) return;
    const kind = this.kindOf(role);
    if (servingSources(kind, accessions).length > 0) return;
    const target = fetchGroups(kind, accessions)[group];
    if (target === undefined || !target.sources.includes(source)) return;
    this.fetches.get(role)?.abort();
    const controller = new AbortController();
    this.fetches.set(role, controller);
    this.fetchKinds.set(role, kind);
    this.track(this.fetchPart(role, accessions, target, source, kind, controller.signal), role);
  }

  private async fetchPart(
    role: InputRole,
    accessions: readonly string[],
    group: FetchGroup,
    source: FetchSourceId,
    kind: SequenceKind,
    signal: AbortSignal,
  ): Promise<void> {
    const fail = (message: string) => {
      if (!signal.aborted) this.updateRole(role, (draft) => ({ ...draft, fetch: { state: 'failed', message } }));
    };
    if (accessions.length > FETCH_ACCESSION_LIMIT) {
      fail(`Fetch takes up to ${FETCH_ACCESSION_LIMIT} accessions at a time.`);
      return;
    }
    // The limit counts the whole box: the groups that have come, then this one.
    let bytes = 0;
    for (const { fasta } of Object.values(this.role(role).fetched ?? {})) bytes += new TextEncoder().encode(fasta).byteLength;
    const texts: string[] = [];
    for (const [done, accession] of group.accessions.entries()) {
      this.updateRole(role, (draft) => ({ ...draft, fetch: { state: 'fetching', source, done, total: group.accessions.length } }));
      let result: FetchResult;
      try {
        result = await this.deps.fetcher.fetch({ source, kind, accession, maxBytes: FETCH_BYTE_LIMIT - bytes }, signal);
      } catch (error) {
        fail(`${accession} could not be fetched from ${sourceLabel(source)}: ${failureText(error).message}`);
        return;
      }
      if (signal.aborted) return;
      if (!result.ok) {
        const problem = fetchProblem(result, source, kind, accession);
        fail(problem.includes(accession) ? problem : `${accession}: ${problem}`);
        return;
      }
      texts.push(result.fasta);
      bytes += new TextEncoder().encode(result.fasta).byteLength;
    }
    this.fetches.delete(role);
    const fetched = { ...this.role(role).fetched };
    for (const [index, line] of group.lines.entries()) fetched[line] = { fasta: texts[index]!, source };
    if (accessions.every((_, line) => fetched[line] !== undefined)) {
      this.setPaste(role, accessions.map((_, line) => fetched[line]!.fasta).join(''));
    } else {
      this.updateRole(role, (draft) => ({ ...withoutFetch(draft), fetched }));
    }
  }

  /** Stops the role's fetch, and drops the groups that have come (fetchGroup). */
  private cancelFetch(role: InputRole): void {
    this.fetches.get(role)?.abort();
    this.fetches.delete(role);
    this.fetchKinds.delete(role);
    const draft = this.role(role);
    if (draft.fetch !== undefined || draft.fetched !== undefined) this.updateRole(role, (next) => withoutFetch(next, true));
  }

  /** Removes a source; the paste box keeps its text. */
  private dropSource(role: InputRole, key: string): void {
    this.cancelTask(`${role}:${key}`);
    this.cancelTask(`check:${role}:${key}`);
    if (key === PASTE_KEY) this.cancelTask(`paste:${role}`);
    this.updateRole(role, (draft) => ({ ...draft, sources: draft.sources.filter((source) => source.key !== key) }));
    this.set({ message: undefined });
    this.recheckReaderErrors(role);
    this.scheduleValidation();
  }

  setMode(role: InputRole, mode: InputMode): void {
    this.updateRole(role, (draft) => ({ ...draft, mode }));
    this.set({ message: undefined });
    this.recheckReaderErrors(role);
  }

  /** Includes or leaves out records of a source (by their index in its record table). */
  setIncluded(role: InputRole, key: string, indices: readonly number[], included: boolean): void {
    this.updateSource(role, key, (source) => {
      if (source.base === undefined) return source;
      const excluded = new Set(source.excluded);
      const excludedKeys = new Set(source.excludedKeys);
      const table = source.base.records;
      for (const index of indices) {
        if (!Number.isInteger(index) || index < 0 || index >= table.count) continue;
        const recordKey = recordExclusionKey(tableRecord(table, index));
        if (included) {
          excluded.delete(index);
          excludedKeys.delete(recordKey);
        } else {
          excluded.add(index);
          excludedKeys.add(recordKey);
        }
      }
      return {
        ...source,
        excluded: [...excluded].sort((a, b) => a - b),
        excludedKeys,
        check: { state: 'pending' },
      };
    });
    this.set({ message: undefined });
    this.scheduleCheck(role, key);
    this.recheckReaderErrors(role, key);
    this.scheduleValidation();
  }

  setRegion(role: InputRole, region: RegionText | undefined): void {
    const record = this.regionIdentity(role);
    if (record === undefined) return;
    this.updateRole(role, (draft) => {
      const regions: Record<string, RegionText> = { ...draft.regions };
      if (region === undefined) delete regions[record];
      else regions[record] = region;
      const { regions: _before, ...rest } = draft;
      void _before;
      return Object.keys(regions).length === 0 ? rest : { ...rest, regions };
    });
    this.set({ message: undefined });
    this.scheduleValidation();
  }

  // --- derived views ----------------------------------------------------------------------

  /** The record that the role's region applies to: the role's only included record. */
  regionRecord(role: InputRole): DatasetRecord | undefined {
    return this.onlyRecord(role)?.record;
  }

  /** The region of the role, if it was chosen on the record that `regionRecord` gives now. */
  region(role: InputRole): RegionText | undefined {
    const record = this.regionIdentity(role);
    return record === undefined ? undefined : this.role(role).regions?.[record];
  }

  private onlyRecord(role: InputRole): { readonly source: DraftSource; readonly record: DatasetRecord } | undefined {
    let only: DraftSource | undefined;
    let count = 0;
    for (const source of this.role(role).sources) {
      if (source.status !== 'ready' || source.base === undefined) continue;
      const included = includedCountOf(source);
      count += included;
      if (count > 1) return undefined;
      if (included === 1) only = source;
    }
    const record = only === undefined ? undefined : includedRecordOf(only, 0);
    return only === undefined || record === undefined ? undefined : { source: only, record };
  }

  /**
   * The role's only record: its source's bytes, the kind of the reader, and its place there. Not the record table's
   * `revisionId`: the same record has another one each time the source is read again (`-parse_deflines` set or cleared, also by
   * another program's options), and the region would go without a word.
   */
  private regionIdentity(role: InputRole): string | undefined {
    const only = this.onlyRecord(role);
    return only === undefined ? undefined : `${regionSource(only.source)}${recordExclusionKey(only.record)}`;
  }

  /**
   * The region that comes back once the role's source is read again, on the one record that has a region and is not left out, and
   * whether that reading failed; undefined where another source gives a record already. Whether the source has more records is
   * not known until it is read.
   */
  private unreadRegion(role: InputRole): { readonly region: RegionText; readonly failed: boolean } | undefined {
    const { sources, regions } = this.role(role);
    if (sources.some((source) => source.status === 'ready' && includedCountOf(source) > 0)) return undefined;
    const kept = sources
      .filter((source) => source.status !== 'ready')
      .flatMap((source) => {
        const from = regionSource(source);
        return Object.entries(regions ?? {})
          .filter(([key]) => key.startsWith(from) && !source.excludedKeys.has(key.slice(from.length)))
          .map(([, region]) => ({ region, failed: source.status === 'failed' }));
      });
    return kept.length === 1 ? kept[0] : undefined;
  }

  /** The parameters of the argv: the form's, MSA options (in MSA mode), database filters (in Database mode), and the regions'. */
  parameters(): Array<readonly [string, string | true]> {
    const { program, values, description, querySource, queryFile, subjectSource, database } = this.state.get();
    const parameters = formParameters(programById(program), values[program], description?.parameters);
    // A file that the run reads from its directory is named by its path there (`assembleSearchDirectory`).
    const optionFiles = this.optionFiles(this.state.get());
    for (const [index, [flag]] of parameters.entries()) {
      const file = optionFiles[flag];
      if (file !== undefined) parameters[index] = [flag, normalizeRunPath(file.name) ?? file.name];
    }
    const described = description === undefined ? undefined : new Set(description.parameters.map((option) => option.flag));
    if (program === 'psiblast' && querySource === 'msa') {
      if (queryFile.ignoreMsaMaster && (described === undefined || described.has('-ignore_msa_master'))) {
        parameters.push(['-ignore_msa_master', true]);
      } else if (
        queryFile.msaMasterIdx.trim() !== '' &&
        (described === undefined || described.has('-msa_master_idx'))
      ) {
        parameters.push(['-msa_master_idx', queryFile.msaMasterIdx.trim()]);
      }
    }
    if (subjectSource === 'database') {
      for (const field of ALL_DB_FILTER_FIELDS) {
        if (described !== undefined && !described.has(field.flag)) continue;
        if (field.kind === 'file') {
          const file = database.filterFiles[field.flag];
          if (file !== undefined) parameters.push([field.flag, normalizeRunPath(file.name) ?? file.name]);
        } else if (field.kind === 'flag') {
          if (database.filterValues[field.flag] === true) parameters.push([field.flag, true]);
        } else {
          const value = database.filterValues[field.flag];
          if (typeof value === 'string' && value.trim() !== '') parameters.push([field.flag, value.trim()]);
        }
      }
    }
    for (const role of ROLES) {
      if (role === 'query' && querySource !== 'fasta') continue;
      if (role === 'subject' && subjectSource === 'database') continue;
      const region = this.region(role);
      const record = this.regionRecord(role);
      if (region === undefined || record === undefined) continue;
      if (regionProblem(region, record.length) === undefined) parameters.push([REGION_FLAG[role], regionValue(region)]);
    }
    return parameters;
  }

  /**
   * The words of the program's "Additional options". Throws on an unclosed quote, and on an
   * option that the form sets (`formControlOf`) or a role's subrange, which are set there.
   */
  extraWords(): readonly string[] {
    const { program, extra, description, querySource, subjectSource } = this.state.get();
    const described = description === undefined ? undefined : new Set(description.parameters.map((option) => option.flag));
    const words = splitOptions(extra[program]);
    for (const word of words) {
      const flag = word.split('=', 1)[0]!;
      if (
        program === 'psiblast' &&
        querySource === 'msa' &&
        (flag === '-msa_master_idx' || flag === '-ignore_msa_master') &&
        (described === undefined || described.has(flag))
      ) {
        throw new Error(`${flag} is set in the form: Query`);
      }
      if (subjectSource === 'database' && ALL_DB_FILTER_FLAGS.has(flag) && (described === undefined || described.has(flag))) {
        throw new Error(`${flag} is set in the form: Database masking and filters`);
      }
      const role = ROLES.find((r) => REGION_FLAG[r] === flag);
      const control =
        role === undefined ? formControlOf(programById(program), description?.parameters, flag) : `${role === 'query' ? 'Query' : 'Subject'} subrange`;
      if (control !== undefined) throw new Error(`${flag} is set in the form: ${control}`);
    }
    return words;
  }

  /**
   * The name of the role's input in the argv that the form validates (plan §5.3): the user's file name for the user's file as
   * given (D21); for a file that LOSAT makes (pasted text, several files, a file with records left out) a placeholder, because
   * the run names it after its number and time, which the run has only when "Run LOSAT" starts it (Coordinator.enqueueAll;
   * line WQA's D22, DECISIONS 44).
   */
  inputName(role: InputRole): string {
    const sources = this.role(role).sources.filter((source) => source.status !== 'failed');
    return isFileAsGiven(sources) ? readSources(sources)[0]!.file.name : PASTED_NAMES[role];
  }

  /**
   * The runs that "Run LOSAT" would make now: the runs that `submit` starts (one `inputGroups` for both). A draft whose argv
   * prints the command line's help or version starts the one run that prints it, whatever the inputs (line WQA's D20, S3-2,
   * 2026-11-23). It reads the engine's answer for the program and Additional options' words that the draft has now (`answered`;
   * the words that make an argv print are the user's own, the form builds the others), whatever the validation does with the
   * files. Until the engine has answered for these words (`askStart` asks at once on an edit: a round trip) whether the run
   * prints is not known, so it says 1, which the button shows as no number, and never the count of an older argv (line WQA's D33,
   * S4-8 and R1's M1, M2, 2026-11-28).
   */
  runCount(): number {
    const { querySource, subjectSource } = this.state.get();
    const queryCount = querySource !== 'fasta' ? 1 : Math.max(1, this.inputGroups('query').length);
    const subjectCount = subjectSource === 'database' ? 1 : Math.max(1, this.inputGroups('subject').length);
    const searches = queryCount * subjectCount;
    if (searches === 1) return 1;
    const key = this.extraKey();
    // Words that cannot be read are no argv: no run starts, and the label says what the inputs make.
    if (key === undefined) return searches;
    return this.answered?.key === key && this.answered.prints === null ? searches : 1;
  }

  /**
   * Asks the engine's start (a cheap answer, no files read: the validation follows after its pause) what the argv of the
   * words now prints, when it has not answered for them yet, so that the count of runs (`runCount`) waits a round trip for an
   * edit and not the form's pause. One ask at a time; when it answers, the latest words are asked if they changed meanwhile.
   */
  private askStart(): void {
    if (this.askingStart) return;
    const key = this.extraKey();
    if (key === undefined || key === this.answered?.key) return;
    let argv: readonly string[];
    try {
      argv = this.currentArgv();
    } catch {
      // Words that the argv cannot be built with (a word that the form sets, `--`) start no run and print nothing: the
      // answer for them, so that the line, the label and the press read one answer (the check says why; R3 M1).
      this.noteStart(key, null);
      return;
    }
    this.askingStart = true;
    // The words shown now: their answer stays kept for the validation of the same argv (`ArgvAnswers.show`).
    this.answers.show(this, argv).then(
      (started) => this.noteStart(key, started.ok ? started.start.prints : null),
      // A part of LOSAT that could not be loaded answers nothing: the label says what the inputs make, also for words that
      // changed meanwhile, which would ask for its download once more (the validation asks them, and so does the press).
      () => {
        const now = this.extraKey();
        if (now !== undefined) this.noteStart(now, null);
      },
    ).finally(() => {
      this.askingStart = false;
      this.askStart();
    });
  }

  /**
   * What the line under Run LOSAT says the run of the draft's words prints in place of a search (help or version), or null
   * for a search: the engine's latest answer of its start (`answered`), the answer that the count of runs (`runCount`) reads,
   * so that the line and the button's label change in one render (line WQA's D33, R2 L-c; `printsKind` waits for the
   * validation's pause). Between an edit and its answer the older answer stands, as it does for `printsKind` (D20 round 4);
   * words that cannot be read, or that the argv cannot be built with (`askStart`), print nothing (no run starts; the check
   * says why).
   */
  shownPrintsKind(): PrintedKind | null {
    return this.extraKey() === undefined ? null : (this.answered?.prints ?? null);
  }

  /** Records the engine's answer of the start for the program and words `key`, if the draft still has them. */
  private noteStart(key: string, prints: PrintedKind | null): void {
    if (key !== this.extraKey() || (this.answered?.key === key && this.answered.prints === prints)) return;
    this.answered = { key, prints };
    this.set({});
  }

  // --- settings files and "Edit Search" (application/search-settings.ts) ------------------

  /** The search conditions that the form has now. Throws where its "Additional options" cannot be read. */
  settings(): SearchSettings {
    const state = this.state.get();
    const argv = this.currentArgv([]);
    const fileQuery = state.querySource !== 'fasta' && state.queryFile.file !== undefined;
    const database = state.subjectSource === 'database' && state.database.selected !== undefined && dbRefusal(state) === undefined;
    return {
      program: state.program,
      options: [...(fileQuery ? argv.slice(1, 3) : []), ...(database ? argv.slice(3, 5) : []), ...argv.slice(5)],
      threads: state.threads,
    };
  }

  /** What the form has set and `settings` leaves out, as no search can use it yet: each option with the reason. */
  notInSettings(): readonly string[] {
    const state = this.state.get();
    const { program, values, description, querySource, queryFile, subjectSource, database } = state;
    const reason = (refusal: string | undefined, none: string) => refusal?.replace(/\.$/, '') ?? none;
    const left: string[] = [];
    if (querySource !== 'fasta' && queryFile.file === undefined) left.push(`${querySource === 'pssm' ? '-in_pssm' : '-in_msa'} (no file chosen)`);
    if (subjectSource === 'database') {
      const refusal = dbRefusal(state);
      if (database.selected === undefined || refusal !== undefined) left.push(`${DB_FLAG} (${reason(refusal, 'no database chosen')})`);
      const mask = dbMaskState(database.filterValues);
      if (mask.mode !== 'none' && mask.value.trim() === '') left.push(`${mask.flag} (no algorithm ID or name)`);
      for (const [flag, name] of this.askedFilterFiles()) left.push(`${cutText(`${flag} ${name}`)} (no file chosen)`);
    }
    for (const { kind, flag, file } of describedSections(programById(program), description?.parameters).flatMap((section) => section.fields)) {
      if (kind === 'database' && values[program][flag] === true) left.push(`${flag} (${reason(repeatsRefusal(state), 'no database chosen')})`);
      if (kind === 'file' && values[program][flag] === true) left.push(`${flag} (no file chosen)`);
      if (kind === 'file' && file?.taxid !== undefined && values[program][file.taxid.flag] === true) left.push(`${file.taxid.flag} (no taxonomy ID)`);
    }
    for (const role of ROLES) {
      if ((role === 'query' ? querySource : subjectSource) !== 'fasta') continue;
      const record = this.regionRecord(role);
      const unread = this.unreadRegion(role);
      const region = this.region(role) ?? unread?.region;
      if (region === undefined || (region.start.trim() === '' && region.stop.trim() === '')) continue;
      const problem = record === undefined ? `the ${role} ${unread?.failed === true ? 'could not be' : 'is still being'} read` : regionProblem(region, record.length);
      if (problem !== undefined) left.push(`${cutText(`${REGION_FLAG[role]} ${region.start}-${region.stop}`)} (${reason(problem, '')})`);
    }
    return left;
  }

  /**
   * Puts the search conditions of a settings file into the form in place of the program's own (`planSettings`); an option that
   * they do not have has its default, and the inputs stay as they are. With `run` they are the conditions of that run ("Edit
   * Search"), and its Job Title and inputs come too: FASTA that the form does not have (`inputs`) comes from the bytes that the
   * run keeps (`restoreInput`); of a PSSM, an alignment or a database, which a run does not keep, another one that the form has
   * goes, and the user is asked for the run's (`missing`). Rejects, with the form as it was, where the engine cannot describe
   * the program, and where the query or the subject is no longer what `inputs` was decided for.
   */
  applySettings(settings: SearchSettings, options: ApplyOptions): Promise<AppliedSettings> {
    // A search that is being started takes the form as it was at the press; one started from now on waits for these settings.
    const { submission } = this;
    const work = untilAborted(this.applying.then(() => submission), options.signal).then(() => this.apply(settings, options));
    this.applying = work.catch(() => undefined);
    return work;
  }

  private async apply(settings: SearchSettings, options: ApplyOptions): Promise<AppliedSettings> {
    const { program } = settings;
    const { run } = options;
    if (!this.described.has(program)) void this.loadDescription(program);
    const description = this.described.get(program) ?? (await untilAborted(this.descriptions.get(program)!, options.signal));
    // The settings may name a database of the folder that is being read.
    const names = (flag: string) => settings.options.some((word) => word === flag || word.startsWith(`${flag}=`));
    await this.filesRead({ program, database: names(DB_FLAG), filteringDb: names(FILTERING_DB_FLAG), strategy: names(STRATEGY_FLAG) }, options.signal);
    options.filling?.();

    // From here to the last change of the form nothing is waited for: what can fail fails before the first one.
    const before = this.state.get();
    const downloading = options.downloading();
    // The search strategy file of the run, which the form can have let go since.
    const strategy = run === undefined ? undefined : [...options.inputs.files].find((file) => file === before.strategies[program] || this.searchedStrategies.has(file));
    const strategies = strategy === undefined ? before.strategies : Object.freeze({ ...before.strategies, [program]: strategy });
    const plan = planSettings(settings, description, { ...before, program, strategies }, options);
    const restored: Array<{ readonly role: InputRole; readonly file: File }> = [];
    const emptied: InputRole[] = [];
    /** The roles whose FASTA the run only names (`InputSnapshot.notHeld`): the user is asked for it. */
    const asked: InputRole[] = [];
    let kept: readonly InputRole[] = [];
    if (options.run !== undefined && options.run.prints === undefined) {
      const { run: from, inputs } = options;
      if (!isSame(inputs.of, inputsOf(before, this.strategyDisks, from))) throw new Error('the query, the subject or the search strategy file in the form changed meanwhile');
      for (const role of ROLES) {
        const fasta = (role === 'query' ? from.queryFile : from.database) === undefined;
        if (!fasta) continue;
        if (isSupplied(from, role)) emptied.push(role);
        else if (inputs.kept.includes(role)) continue;
        else if (from[role].notHeld === undefined) restored.push({ role, file: inputFile(from[role]) });
        else asked.push(role);
      }
      kept = inputs.kept;
    }
    for (const role of [...emptied, ...restored.map((one) => one.role), ...asked]) this.emptyRole(role);
    this.setProgram(program);
    if (program === 'blastn' && plan.filteringDb === undefined && this.state.get().values.blastn[FILTERING_DB_FLAG] !== undefined) this.resetFilteringDbPick();
    if (plan.querySource !== undefined) this.setQuerySource(plan.querySource);
    if (plan.subjectSource !== undefined) this.setSubjectSource(plan.subjectSource);
    if (plan.missing.includes('query')) this.setQueryFile(undefined);
    if (run?.database !== undefined && plan.missing.includes('subject')) this.askForDatabase(run.database);
    if (plan.asksConffile) this.setConffile(undefined);
    if (plan.asksStrategy) this.setStrategy(undefined);
    else if (strategy !== undefined) {
      // A copy already, which does not change the Subject: that is the run's now (`showSubjectOf`).
      if (strategy !== before.strategies[program] || options.inputs?.strategyAlone === true) this.strategyDisks.delete(program);
      this.setNamedFile('strategies', strategy);
    }
    const { values, files, extra, queryFile, subjectSource, database, editedStrategies } = this.state.get();
    const edited = run?.supplied && Object.freeze({ program: run.supplied.program, asksSubject: asked.includes('subject') });
    this.set({
      editedStrategies: Object.freeze({ ...editedStrategies, [program]: edited }),
      values: { ...values, [program]: plan.values },
      files: { ...files, [program]: plan.files },
      extra: { ...extra, [program]: plan.extra },
      threads: plan.threads,
      ...(program === 'psiblast'
        ? { queryFile: Object.freeze({ ...queryFile, msaMasterIdx: plan.msaMasterIdx, ignoreMsaMaster: plan.ignoreMsaMaster }) }
        : {}),
      ...(subjectSource === 'database'
        ? {
            database: Object.freeze({
              ...database,
              filterValues: plan.filterValues,
              filterFiles: plan.filterFiles,
              filterFilesAsked: plan.filterFilesAsked,
            }),
          }
        : {}),
      ...(run === undefined ? {} : { title: run.title ?? '' }),
      message: undefined,
    });
    if (plan.database !== undefined) this.selectSubjectDatabase(plan.database);
    if (plan.filteringDb !== undefined) this.selectFilteringDb(plan.filteringDb);
    if (plan.asksFilteringDb !== undefined) this.askForFilteringDb(plan.asksFilteringDb);
    // The inputs are read as the run read them, from the start: no validation tells how while the search strategy file is not there.
    const reader = run?.query.reader ?? run?.subject.reader;
    this.setReaderSettings(reader?.dataLoaders, reader?.parseDeflines);
    // A run reads one input of each role: files that Separate would search one by one are combined.
    for (const role of kept) if (this.role(role).sources.length > 1) this.setMode(role, 'combined');
    for (const { role, file } of restored) {
      this.setMode(role, 'combined');
      this.addFiles(role, [file], true);
    }
    this.scheduleValidation();
    const loaded = this.state.get();
    const own = loaded.values[program];
    const stops = downloading !== undefined && countsTaxid(own[WINDOW_MASKER_FLAG], own[WINDOW_MASKER_TAXID_FLAG]) !== downloading;

    // A subrange belongs to a record as the program's reader gives it: the program or an option (`-parse_deflines`, which the
    // validation tells) may read the inputs again. These records are waited for, and what the run gave back, which the page holds.
    const isFasta = (role: InputRole) => taken(this.state.get()).fasta.includes(role);
    const readsNow = (role: InputRole) => plan.regions[role] !== undefined || restored.some((one) => one.role === role);
    const awaited = () => ROLES.filter((role) => isFasta(role) && readsNow(role));
    // The validation reads the `-conffile` file, which can lie on a share that does not answer: it is waited for as any file of the form.
    const conffile = conffileNameOf(loaded.extra[program]) === undefined ? undefined : loaded.conffiles[program];
    let limit: AbortSignal | undefined;
    const checked = () => untilAborted(this.validationSettled(), (limit = conffile && editLimit(conffile.size)));
    if (awaited().length > 0) {
      await this.sourcesRead(() => awaited().some((role) => this.role(role).sources.some(({ status }) => status === 'indexing')), checked).catch((error: unknown) => {
        if (limit?.aborted !== true) throw error;
      });
    }
    const notApplied = [...plan.notApplied];
    for (const role of ROLES) {
      const region = plan.regions[role];
      const fasta = isFasta(role);
      // What the user put in the place of the run's input while it was read is not what the run's subrange is of.
      const replaced = run !== undefined && !isSame(fastaOf(loaded[role]), fastaOf(this.role(role)));
      const record = fasta ? this.regionRecord(role) : undefined;
      let problem = region && record && regionProblem(region, record.length)?.replace(/\.$/, '');
      if (record === undefined) problem = `the ${role} is not one sequence`;
      if (limit?.aborted === true) problem = `the file ${conffile!.name} could not be read in time`;
      if (replaced) problem = `the ${role} was changed meanwhile`;
      if (region !== undefined && problem !== undefined) notApplied.push({ text: `${cutText(`${REGION_FLAG[role]} ${region.start}-${region.stop}`)} (${problem})` });
      if (fasta && !replaced) this.setRegion(role, problem === undefined ? region : undefined);
    }
    // What the user chose while the inputs were read is not asked for any more.
    const now = this.state.get();
    const given = givenOptions(loaded, now);
    return {
      notApplied: notApplied.filter((item) => stillLeftOut(item, given, now.counts)),
      missing: [...plan.missing.filter((role) => !hasInput(now, role)), ...asked.filter((role) => now[role].sources.length === 0)],
      ...(stops ? { stopped: downloading } : {}),
    };
  }

  /**
   * What `applySettings` with `run` does with the inputs of the form: which roles keep their FASTA and which options their files,
   * because they are what the run read, and what goes for good, which none of `runs`, the searches of the session, has read (a
   * run gives back what it read). An input that cannot be read (a file that changed on the disk) is neither. `counts` is what
   * the engine says of the counts that the run read (`RunRecord.windowMasker`). Rejects where a part of LOSAT fails.
   * `signal` ends the readings, and none begins after that: nobody waits for the answer then. Each file that the form has read is
   * read again for so long as a slow disk needs (`reads`).
   */
  async inputsFor(
    run: RunSnapshot,
    runs: readonly RunSnapshot[],
    signal: AbortSignal,
    counts?: CountsUse,
    reads = new TimedReads(signal, this.state, (file) => this.hasFile(file)),
  ): Promise<RunInputs> {
    // A run that printed the help or the version read no input, so the form keeps its own.
    await this.filesRead(
      { program: run.program, database: run.database !== undefined, filteringDb: run.filteringDb !== undefined, strategy: run.strategy !== undefined },
      signal,
    );
    if (run.prints !== undefined) {
      const files = await this.filesOf(run, counts, reads);
      return { kept: ROLES, unsearched: this.unsearchedStrategy(run, files.files), ...files, of: [] };
    }
    const searched = [run, ...runs].flatMap(({ query, subject }) => [query, subject]);
    // An input that a session file only names gives nothing back.
    const inputs = [...new Map(searched.filter(({ notHeld }) => notHeld === undefined).map((input) => [input.sha256, input])).values()].sort(
      (a, b) => a.bytes.length - b.bytes.length,
    );
    // A file that is still being read is waited for only where a run read as much; a compressed one can be a little longer than its text.
    const longest = searched.reduce((most, input) => Math.max(most, inputSize(input)), 0) + COMPRESSED_MORE;
    const wanted = ({ status, origin, size }: DraftSource) => status === 'indexing' && (origin === 'paste' || size <= longest);
    const isRead = () => ROLES.some((role) => this.role(role).sources.some(wanted));
    if (isRead()) await this.sourcesRead(isRead, () => untilAborted(this.validationSettled(), signal), signal);

    const state = this.state.get();
    const kept: InputRole[] = [];
    const unsearched: UnsearchedInput[] = [];
    const late: LateInput[] = [];
    for (const role of ROLES) {
      let gone: Gone;
      // An input of the run's search strategy file: the form's own goes, which would take its place.
      // So does a box of white space where the run read a file of it: with the strategy file back, the box would give way to that file.
      const given = isSupplied(run, role) || (run.strategy !== undefined && isBlankBox(state[role]));
      if (role === 'query' && run.queryFile !== undefined) gone = await this.unsearchedQueryFile(state, runs, reads);
      else if (role === 'subject' && run.database !== undefined) gone = { parts: unsearchedDatabase(state, runs) };
      else if (given) gone = await this.unsearchedSources(state[role], inputs, reads);
      else {
        const held = await this.holdsInput(state[role], run[role], fastaParser(programById(run[role].reader?.program ?? run.program), role), reads);
        // A run that only names its input has no text for the place of a file that was not read in time.
        if (held === 'held' || (held === 'late' && run[role].notHeld !== undefined)) kept.push(role);
        // What is held was searched, by this run.
        gone = held === undefined || held === 'unknown' ? await this.unsearchedSources(state[role], inputs, reads) : { parts: [] };
        // Of a file that another run searched nothing is asked: the page says that the run's text takes its place.
        const isLate = held === 'late' || (held === 'unknown' && gone.parts.length === 0 && gone.unread === undefined);
        if (isLate && run[role].notHeld === undefined) late.push({ role, files: filesOnDisk(state[role].sources).map(({ name }) => name) });
      }
      // An error of a reading that the signal ended was taken for that of a file that cannot be read.
      signal.throwIfAborted();
      if (gone.parts.length > 0 || gone.unread !== undefined) unsearched.push({ role, ...gone });
    }
    const files = await this.filesOf(run, counts, reads);
    unsearched.push(...this.unsearchedStrategy(run, files.files));
    const of = inputsOf(state, this.strategyDisks, run);
    // What came into the form meanwhile has not been looked at.
    return isSame(of, inputsOf(this.state.get(), this.strategyDisks, run)) ? { kept, unsearched, ...files, late: [...late, ...files.late], of } : this.inputsFor(run, runs, signal, counts, reads);
  }

  /** Whether the form has a file of the user's disk, for its inputs or for an option of any program. */
  private hasFile(file: File): boolean {
    const { query, subject, queryFile, files, conffiles, database } = this.state.get();
    const named = [conffiles, database.filterFiles, ...Object.values(files)].flatMap((of) => Object.values(of));
    return [...query.sources, ...subject.sources].some((source) => source.file === file) || [queryFile.file, ...named, ...this.strategyDisks.values()].includes(file);
  }

  /** The search strategy file of the run's program in the form, which the run's settings replace, if no search was started with it; `kept`: `RunInputs.files`. */
  private unsearchedStrategy({ program }: RunSnapshot, kept: ReadonlySet<File>): readonly UnsearchedInput[] {
    const file = this.strategyFile(program)?.file;
    return file === undefined || this.searchedStrategies.has(file) || kept.has(file) ? [] : [{ role: 'search strategy file', parts: [file.name] }];
  }

  /** The files that the form has for the options of a run's program and that are the ones that the run read, and its counts. */
  private async filesOf(
    run: RunSnapshot,
    read: CountsUse | undefined,
    reads: TimedReads,
  ): Promise<Pick<RunInputs, 'files' | 'counts' | 'countsOf' | 'strategyAlone' | 'late'>> {
    const { program, queryFile, optionFiles, conffile, strategy, database } = run;
    const state = this.state.get();
    const named = (of: NamedFileSnapshot | undefined) => of && { name: of.fileName, sha256: of.sha256 };
    const chosen: ReadonlyArray<readonly [File | undefined, Pick<FileMark, 'name' | 'sha256'> | undefined]> = [
      [state.queryFile.file, queryFile],
      [state.conffiles[program], named(conffile)],
      ...[...new Set([state.strategies[program], ...this.searchedStrategies])].map((file) => [file, named(strategy)] as const),
      ...(optionFiles ?? []).map((of) => [state.files[program][of.flag], of] as const),
      ...(database?.filterFiles ?? []).map((of) => [state.database.filterFiles[of.flag], of] as const),
    ];
    const own = await Promise.all(
      chosen.map(async ([file, of]) => {
        const mark = file === undefined || of === undefined ? undefined : await this.markIfReadable(file, reads);
        return mark !== undefined && mark !== 'late' && isRunFile(mark, of!) ? [file!] : [];
      }),
    );
    const counts = await this.countsOf(run, read, reads);
    const countsOf = run.windowMasker === undefined ? undefined : runOrigin(run.windowMasker, read);
    const files = new Set(own.flat());
    const copy = state.strategies[program];
    const disk = this.strategyDisks.get(program);
    const onDisk = copy === undefined || disk === undefined || !files.has(copy) ? 'same' : await this.strategyOnDisk(disk, copy, reads);
    const late: readonly LateInput[] = onDisk === 'late' ? [{ role: 'search strategy file', files: [disk!.name] }] : [];
    return { files, late, ...(onDisk === 'same' ? {} : { strategyAlone: true }), ...(counts === undefined ? {} : { counts }), ...(countsOf === undefined ? {} : { countsOf }) };
  }

  /** The WindowMasker counts of a run, where they are still to be had (`RunInputs.counts`). */
  private async countsOf({ program, windowMasker: of }: RunSnapshot, read: CountsUse | undefined, reads: TimedReads): Promise<RunInputs['counts']> {
    if (of === undefined) return undefined;
    const { counts, files } = this.state.get();
    const origin = runOrigin(of, read);
    if (origin !== undefined) {
      // Downloaded or made anew, the same counts where their bytes are (`isRunOrigin`, as `stillLeftOut`).
      const kept = counts[origin.taxid];
      return kept !== undefined && (kept.file === of.file || isRunOrigin(kept.origin, origin)) ? kept : undefined;
    }
    const isRead = async (file: File) => (await ifReadable(() => reads.read([file], () => isRunCounts(file, of, read, this.deps.digest)))) === true;
    const own = of.file === undefined || of.file instanceof File ? of.file : new File([of.file], of.name, { lastModified: of.lastModified });
    for (const file of new Set([files[program][WINDOW_MASKER_FLAG], own])) {
      if (file !== undefined && isRunName(file.name, of.name) && (await isRead(file))) return { file };
    }
    return undefined;
  }

  /** The mark of a chosen file as it is now; undefined for one that cannot be read any more, which is no run's; `late`: not read in time. */
  private markIfReadable(file: File, reads: TimedReads): Promise<FileMark | 'late' | undefined> {
    return ifReadable(() => reads.read([file], () => markOf(file, this.deps.digest)));
  }

  /** The PSSM or the alignment of the form, if no search of the session has read it. */
  private async unsearchedQueryFile({ queryFile: { file } }: DraftState, runs: readonly RunSnapshot[], reads: TimedReads): Promise<Gone> {
    if (file === undefined) return { parts: [] };
    const searched = runs.flatMap(({ queryFile }) => queryFile ?? []);
    const mark = searched.length === 0 ? undefined : await this.markIfReadable(file, reads);
    if (mark === 'late') return { parts: [], unread: [file.name] };
    return { parts: mark !== undefined && searched.some((of) => isRunFile(mark, of)) ? [] : [file.name] };
  }

  /**
   * Whether a search of all that a role of the form has takes the input of a run, whose program reads it with `parser`: the same
   * bytes. They are read from the sources and not taken from what the run keeps (`DraftDeps.runInput`): the program and the
   * options of the run can make the form read its files again, and a file that changed on the disk since cannot be read then.
   * A role that no search can start with (a file that could not be read, accessions that are not fetched) does not have it.
   * `late`: it has these bytes, but whether its files changed could not be read in time; `unknown`: nor whether it has them.
   */
  private async holdsInput(
    { paste, sources }: RoleDraft,
    input: InputSnapshot,
    parser: FastaParserKind,
    reads: TimedReads,
  ): Promise<'held' | 'late' | 'unknown' | undefined> {
    if (sources.length === 0 || accessionLines(paste) !== undefined) return undefined;
    const read = sources.flatMap((source) => readBy(source, parser, sources.length === 1) ?? []);
    if (read.length < sources.length) return undefined;
    const searched = readSources(read);
    // Nor can one start with every record left out, though they have as many bytes as an empty file.
    if (read.every(isLeftOut)) return undefined;
    // A file after one that the reader ends the input in is not read: the run did not have it.
    if (searched.length < sources.length) return undefined;
    // Sources joined have a line end between them where one has none at its end.
    const size = searched.reduce((sum, source) => sum + sizeRead(source), 0);
    if (inputSize(input) < size || inputSize(input) >= size + searched.length) return undefined;
    return ifReadable(async () => {
      const revisionIds = await Promise.all(searched.map((source) => this.revisionFor(source)));
      const files = filesOnDisk(searched);
      const late = isSame(revisionIds, input.revisionIds) ? 'late' : 'unknown';
      await reads.ask(files);
      const read = await reads.read(files, () => this.deps.data.buildRunInput(revisionIds));
      if (read === 'late') return late;
      if (read.sha256 !== input.sha256) return undefined;
      return read.filesUnread !== true || (await reads.read(files, (signal) => this.deps.data.unchanged(revisionIds, signal))) !== 'late' ? 'held' : 'late';
    });
  }

  /** What the user's search strategy file is beside the page's copy of it, by the rule of `holdsInput`. */
  private async strategyOnDisk(file: File, copy: File, reads: TimedReads): Promise<'same' | 'changed' | 'late'> {
    const read = await ifReadable(() => reads.read([file], (signal) => this.deps.data.compareFile(file, copy, signal)));
    return read === undefined ? 'changed' : read === 'late' ? 'late' : 'same';
  }

  /** What of a role's FASTA none of `inputs`, those of the searches of the session, has, as the question names it. */
  private async unsearchedSources(
    { paste, sources }: RoleDraft,
    inputs: readonly InputSnapshot[],
    reads: TimedReads,
  ): Promise<Gone> {
    const accessions = accessionLines(paste);
    const parts = accessions === undefined ? [] : [counted(accessions.length, 'accession')];
    const unread: string[] = [];
    for (const source of sources) {
      if (source.origin === 'file') {
        const searched = await this.isSearched(source, inputs, reads, filesOnDisk(sources));
        if (searched === 'late') unread.push(source.name);
        else if (!searched) parts.push(source.name);
      } else if (paste.trim() !== '') parts.push(...(await unsearchedText(source, inputs)));
    }
    return unread.length === 0 ? { parts } : { parts, unread };
  }

  /**
   * Whether one of `inputs` has a file, or what the form reads of it (the user can open the file again for the records left out):
   * a run read the file itself, under the reader of any program, or its input has the same text (a file opened again, one
   * searched together with others, or the input that "Edit Search" gave back). `late`: the file could not be read in time to know.
   * `together` are the files that are looked at like this one after another.
   */
  private async isSearched(source: DraftSource, inputs: readonly InputSnapshot[], reads: TimedReads, together: readonly File[]): Promise<boolean | 'late'> {
    const read = readings(source);
    const parts: Array<{ readonly id: string; readonly lengths: Float64Array }> = [];
    for (const reading of read) {
      const { revisionId, records } = reading.base!;
      parts.push({ id: revisionId, lengths: records.lengths });
      if (reading.excluded.length === 0 || includedCountOf(reading) === 0) continue;
      const id = await ifReadable(() => this.revisionFor(reading));
      if (id !== undefined) parts.push({ id, lengths: includedLengths(reading) });
    }
    if (inputs.some(({ revisionIds }) => parts.some(({ id }) => revisionIds.includes(id)))) return true;
    for (const { id, lengths } of parts) {
      // The file is read only where a run's input has as many records of the same lengths in a row.
      const alike = inputs.filter((input) =>
        lengths.length === 0 ? source.size <= input.bytes.length : hasRow(input.records.lengths, lengths),
      );
      if (alike.length === 0) continue;
      await reads.ask(together);
      const input = await ifReadable(async () => {
        const read = await reads.read(filesOnDisk([source]), () => this.deps.runInput([id]));
        return read !== 'late' && (await reads.read(filesOnDisk([source]), (signal) => this.deps.data.unchanged([id], signal))) === 'late' ? 'late' : read;
      });
      if (input === undefined) return false;
      if (input === 'late') return 'late';
      if (alike.some(({ bytes }) => recordsWithin(bytes, [input.bytes])[0])) return true;
    }
    return false;
  }

  /**
   * Lets the chosen database go for the one that a run searched, which its files are not here for: the form names it and asks
   * for the folder or files again, as it does after a reload (`remembered`); one that a makeblastdb run made has none to choose.
   */
  private askForDatabase({ name, folder, madeBy }: DatabaseSnapshot): void {
    this.clearSubjectDatabase();
    if (madeBy !== undefined) return;
    const remembered: RememberedDatabase = folder === undefined ? { name } : { name, folder };
    this.deps.databaseMemory?.write('subject', remembered);
    this.set({ database: this.subjectDatabaseWith({ remembered }) });
  }

  /** The same for the repeats database of a run. */
  private askForFilteringDb({ name, folder, madeBy }: DatabaseSnapshot): void {
    this.resetFilteringDbPick();
    if (madeBy !== undefined) return;
    const remembered: RememberedDatabase = folder === undefined ? { name } : { name, folder };
    this.deps.databaseMemory?.write('filtering', remembered);
    this.set({ filteringDb: Object.freeze({ remembered }) });
  }

  /**
   * Settles once the validation of the argv, which can have the inputs read again, has run (`checked`), and `reads` says that none
   * of those asked for is being read.
   */
  private async sourcesRead(reads: () => boolean, checked: () => Promise<void>, signal?: AbortSignal): Promise<void> {
    await checked();
    while (reads()) {
      this.runTimers();
      await this.until(() => !reads(), signal);
      await checked();
    }
  }

  // --- submit -----------------------------------------------------------------------------

  /**
   * What another press of the form ("Edit Search", "Load settings") that LOSAT could not answer shows: the sentence of a press of
   * Run LOSAT (`unansweredPress`). The form's check is the question when no other is left unanswered, so that the page says it
   * too and the message can go once LOSAT answers the form (`SearchDraft.state.unavailable` undefined).
   */
  unavailablePress(error: Error): string {
    const { message, validation } = unansweredPress(this.state.get(), error);
    if (validation !== undefined) this.set({ validation });
    return message.text;
  }

  /**
   * Freezes the draft into runs (one, or a group of separate searches) and starts them. No time limit ends what it waits for (an
   * engine file, a file on a disk that does not answer): `cancelSubmit` does.
   */
  async submit(): Promise<SubmitResult> {
    if (this.state.get().submitting) return { ok: false, message: 'The search is being started already.' };
    const { signal } = (this.starting = new AbortController());
    this.set({ submitting: true, message: undefined });
    try {
      let result: SubmitResult;
      try {
        const work = untilAborted(this.prepareAndEnqueue(signal), signal);
        this.submission = work.catch(() => undefined);
        result = await work;
      } catch (error) {
        if (signal.aborted) return { ok: false, message: 'The start of the search was cancelled.' };
        if (isUnavailable(error)) {
          const press = unansweredPress(this.state.get(), error);
          this.set(press);
          return { ok: false, message: press.message.text };
        }
        result = { ok: false, message: `The search could not be started: ${failureText(error).message}` };
      }
      // A started search shows itself: the page moves to the run (stop-describing-ui rule 6).
      if (!result.ok) {
        this.set({ message: { kind: 'error', text: result.message } });
        return { ok: false, message: result.message };
      }
      return result;
    } finally {
      delete this.starting;
      this.refs.release('submit');
      this.set({ submitting: false });
    }
  }

  /** Cancel at "Starting…": no run is made, and the form is as it was. What still reads a file is waited for by nobody. */
  cancelSubmit(): void {
    this.starting?.abort();
  }

  /**
   * Runs the waiting work at once and settles when no indexing, check, validation or
   * revision is in progress (submit, and tests): with `takes`, none of an input that it names. The form can change
   * meanwhile, also so that an input is taken no more whose file is on a disk that does not answer: then the wait ends.
   */
  async idle(takes?: () => readonly string[]): Promise<void> {
    for (;;) {
      this.runTimers();
      const works = this.working(takes?.());
      if (works.length === 0) return;
      const over = new AbortController();
      const now = takes?.().join(' ');
      const other = takes === undefined ? [] : [this.until(() => takes().join(' ') !== now, over.signal)];
      await Promise.race([Promise.allSettled(works), ...other]).finally(() => over.abort());
    }
  }

  /** The work that has not ended, but for the readings of inputs that are not among `taken`; all of it without `taken`. */
  private working(taken?: readonly string[]): readonly Promise<unknown>[] {
    return [...this.pending].flatMap(([work, input]) => (taken === undefined || input === undefined || taken.includes(input) ? [work] : []));
  }

  private runTimers(): void {
    while (this.timers.size > 0) {
      for (const name of [...this.timers.keys()]) {
        clearTimeout(this.timers.get(name));
        this.timers.delete(name);
        this.runTimer(name);
      }
    }
  }

  /** Settles once `holds` is true of the form; rejects with the reason of `signal` when that is given first. */
  private async until(holds: () => boolean, signal: AbortSignal | undefined): Promise<void> {
    if (holds()) return;
    let end!: () => void;
    const held = new Promise<void>((resolve) => {
      end = this.state.subscribe(() => {
        if (holds()) resolve();
      });
    });
    await untilAborted(held, signal).finally(end);
  }

  /** Resolves when the race requests have ended; idle does not wait for them, nor does Run (tests). */
  async raceIdle(): Promise<void> {
    await this.race.idle();
  }

  private async prepareAndEnqueue(signal: AbortSignal): Promise<SubmitResult> {
    // Settings that are on their way into the form, with a run's inputs, are what the user sees and searches.
    await this.applying;
    const accessions = () => ROLES.map((role) => this.accessionProblem(role)).find((problem) => problem !== undefined);
    // Without words of the user's own the run is a search (only they can ask for the help or the version), and accessions
    // that are not fetched end the press before it waits for an engine file (the review of line WPUB's DLSTALL, R1).
    const { program: shown, extra: words } = this.state.get();
    const unfetched = words[shown].trim() === '' ? accessions() : undefined;
    if (unfetched !== undefined) return { ok: false, message: unfetched };
    // What the engine could not answer while a part of LOSAT could not be loaded is asked again first: Run LOSAT was
    // refused with "Reload the page" and asked nothing, also once the engine file downloaded again (the third review of
    // line WQA's D1 and D2, M1, 2026-11-19). What is still on its way at the press is waited for and not asked twice: a
    // download asks three times itself before it fails, and the press then says so (line WPUB, 2026-12-29).
    void this.askAgain();
    // Run never fetches, nor waits for a fetch that is running (fetchAccessions). A run that prints the command line's
    // help or version reads no input (the engine's start says so, `prints`; line WQA's D14, 2026-11-20): it is read once the
    // validation of the draft's argv has answered (not `idle`, which waits for a fetch too), so that a word typed just before
    // Run, or taken out, decides as the engine's answer for the argv says (line WQA's D20 round 4, 2026-11-23).
    await this.validationSettled();
    const problem = this.printsText() ? undefined : accessions();
    if (problem !== undefined) return { ok: false, message: problem };
    // An input that comes just as the work before it ends (an Example, woken by the same answer) is waited for too: the form is
    // read in the step that finds nothing left to wait for.
    const takes = () => (this.printsText() ? [] : inputTasks(taken(this.state.get())));
    do await this.idle(takes);
    while (this.timers.size > 0 || this.working(takes()).length > 0);
    // The form may have changed since a Cancel, and another search be on its way.
    signal.throwIfAborted();
    const { program, threads, title, querySource, queryFile, subjectSource, database, filteringDb } = this.state.get();
    if (this.printsText()) return this.enqueuePrinting(signal);
    for (const role of ROLES) {
      const problem = this.problemOf(role);
      if (problem?.unavailable !== undefined) throw new UnavailableError(problem.unavailable);
      if (problem !== undefined) return { ok: false, message: problem.message };
    }
    const fileProblem = this.fileProblem();
    if (fileProblem !== undefined) return { ok: false, message: fileProblem };
    // Everything from one state, before any wait.
    const groups = {
      query: querySource !== 'fasta' ? [] : this.inputGroups('query'),
      subject: subjectSource === 'database' ? [] : this.inputGroups('subject'),
    };
    const supply = this.supply();
    const supplied = supply === undefined ? undefined : suppliedInputs(this.supplied(), readingProgram(this.state.get()), supply);
    // Their sources stay until the runs have their inputs, also when the form lets them go meanwhile.
    this.refs.set(
      'submit',
      [...groups.query, ...groups.subject].flatMap((sources) => sources.map((source) => source.sourceId!)),
    );
    const parameters = this.parameters();
    // The file of -window_masker_db, when the argv has it (a file chosen and then unchecked is not in the form).
    let windowMasker = parameters.some(([flag]) => flag === WINDOW_MASKER_FLAG) ? this.state.get().files[program][WINDOW_MASKER_FLAG] : undefined;
    // Or the file kept for the taxonomy ID of -window_masker_taxid (line WW2).
    const taxid = parseTaxid(String(parameters.find(([flag]) => flag === WINDOW_MASKER_TAXID_FLAG)?.[1] ?? ''));
    const kept = taxid === undefined ? undefined : this.state.get().counts[taxid];
    if (kept !== undefined) windowMasker = kept.file;
    let extra: readonly string[];
    try {
      extra = this.extraWords();
    } catch (error) {
      return { ok: false, message: failureText(error).message };
    }
    // The file of the argv's -conffile, which the engine's start named at the validation (idle).
    const state = this.state.get();
    const conffile = registryName(state.start) === undefined ? undefined : state.conffiles[program];
    const strategy = this.strategyFile(program)?.file;
    const strategyOnDisk = this.strategyDisks.get(program);

    // Assemble local BLAST database metadata and read-only run directory files (WQA D12b + RG-D4 W2).
    // The files of the options, the lists of its filters and the query's PSSM or alignment are read as they are on the disk
    // now (`fileNow`).
    const snapshotFiles = async (chosen: Readonly<Record<string, File>>) => {
      const files: Record<string, File> = {};
      const marks: OptionFileSnapshot[] = [];
      for (const [flag, file] of Object.entries(chosen)) {
        const { copy, mark } = await this.fileNow(file);
        files[flag] = copy;
        marks.push(Object.freeze({ flag, ...mark }));
      }
      return { files, marks };
    };
    let optionFiles: Awaited<ReturnType<typeof snapshotFiles>>;
    let filterFiles: Awaited<ReturnType<typeof snapshotFiles>>;
    let queryFileNow: File | undefined;
    let queryFileMark: FileMark | undefined;
    try {
      optionFiles = await snapshotFiles(this.optionFiles(state));
      filterFiles = await snapshotFiles(this.activeDatabaseFilterFiles(state));
      if (querySource !== 'fasta' && queryFile.file !== undefined) {
        ({ copy: queryFileNow, mark: queryFileMark } = await this.fileNow(queryFile.file));
      }
      signal.throwIfAborted();
    } catch (error) {
      return { ok: false, message: failureText(error).message };
    }
    const usesFilteringDb = program === 'blastn' && parameters.some(([flag]) => flag === FILTERING_DB_FLAG);
    let assembled: AssembledSearchDirectory;
    try {
      const current = queryFileNow === undefined ? state : { ...state, queryFile: { ...queryFile, file: queryFileNow } };
      assembled = this.assembleRunDirectory(current, optionFiles.files, filterFiles.files, usesFilteringDb);
    } catch (error) {
      return { ok: false, message: failureText(error).message };
    }
    const runFiles: readonly DirectoryFile[] = assembled.files;
    let dbSnapshot: DatabaseSnapshot | undefined;
    if (subjectSource === 'database' && database.discovery !== undefined && database.selected !== undefined) {
      const tax = databaseTaxonomy(database.discovery, database.selected);
      dbSnapshot = Object.freeze({
        name: database.selected,
        ...(database.discovery.folder === undefined ? {} : { folder: database.discovery.folder }),
        kind: programById(program).subject,
        fileCount: database.discovery.files.length,
        totalBytes: database.discovery.totalBytes,
        files: databaseMarks(database.discovery),
        taxdb: tax.taxdb,
        sqlite: tax.sqlite,
        ...(assembled.blastdbEnv === undefined ? {} : { blastdbEnv: assembled.blastdbEnv }),
        ...(filterFiles.marks.length === 0 ? {} : { filterFiles: Object.freeze(filterFiles.marks) }),
        ...(database.madeBy === undefined ? {} : { madeBy: database.madeBy }),
      });
      this.rememberDb('subject', database);
    }
    let filteringSnapshot: DatabaseSnapshot | undefined;
    if (usesFilteringDb && filteringDb.discovery !== undefined && filteringDb.selected !== undefined) {
      const fTax = databaseTaxonomy(filteringDb.discovery, filteringDb.selected);
      filteringSnapshot = Object.freeze({
        name: filteringDb.selected,
        ...(filteringDb.discovery.folder === undefined ? {} : { folder: filteringDb.discovery.folder }),
        kind: 'nucleotide' as const,
        fileCount: filteringDb.discovery.files.length,
        totalBytes: filteringDb.discovery.totalBytes,
        files: databaseMarks(filteringDb.discovery),
        taxdb: fTax.taxdb,
        sqlite: fTax.sqlite,
        ...(filteringDb.madeBy === undefined ? {} : { madeBy: filteringDb.madeBy }),
      });
      this.rememberDb('filtering', filteringDb);
    }

    let queryFileSnapshot: QueryFileSnapshot | undefined;
    if (querySource !== 'fasta' && queryFileMark !== undefined) {
      const name = normalizeRunPath(queryFileMark.name);
      if (name === undefined) return { ok: false, message: `Invalid file name: "${queryFileMark.name}".` };
      queryFileSnapshot = Object.freeze({ flag: querySource === 'pssm' ? ('-in_pssm' as const) : ('-in_msa' as const), ...queryFileMark, name });
    }

    const common = {
      program,
      ...(filteringSnapshot === undefined ? {} : { filteringDb: filteringSnapshot }),
      ...(runFiles.length === 0 ? {} : { files: runFiles }),
      ...(optionFiles.marks.length === 0 ? {} : { optionFiles: Object.freeze(optionFiles.marks) }),
      parameters,
      ...(extra.length === 0 ? {} : { extra }),
      requestedThreads: threads,
      ...(windowMasker === undefined ? {} : { windowMasker }),
      ...(kept === undefined ? {} : { windowMaskerOrigin: kept.origin }),
      ...(conffile === undefined ? {} : { conffile }),
      ...(strategy === undefined ? {} : { strategy }),
      ...(strategy === undefined || strategyOnDisk === undefined ? {} : { strategyOnDisk }),
      ...(supplied === undefined ? {} : { supplied }),
      ...(title.trim() === '' ? {} : { title }),
    };

    const requests: SearchRequest[] = [];
    if (queryFileSnapshot !== undefined) {
      if (dbSnapshot !== undefined) {
        requests.push({ ...common, queryFile: queryFileSnapshot, database: dbSnapshot });
      } else {
        const resolvedSubjects = await Promise.all(groups.subject.map((sources) => this.resolveGroup(sources)));
        for (const subject of resolvedSubjects) {
          requests.push({ ...common, queryFile: queryFileSnapshot, subject: { dataset: subject } });
        }
      }
    } else {
      const resolvedQueries = await Promise.all(groups.query.map((sources) => this.resolveGroup(sources)));
      if (dbSnapshot !== undefined) {
        for (const query of resolvedQueries) {
          requests.push({ ...common, query: { dataset: query }, database: dbSnapshot });
        }
      } else {
        const resolvedSubjects = await Promise.all(groups.subject.map((sources) => this.resolveGroup(sources)));
        for (const query of resolvedQueries) {
          for (const subject of resolvedSubjects) {
            requests.push({ ...common, query: { dataset: query }, subject: { dataset: subject } });
          }
        }
      }
    }
    const result = await this.queue(requests, signal);
    if (result.ok && strategy !== undefined) {
      this.searchedStrategies.add(strategy);
      this.set({ editedStrategies: Object.freeze({ ...this.state.get().editedStrategies, [program]: undefined }) });
      // The file can have been removed while the search was being started: then the form's own program reads from now on.
      this.readAsInForce();
    }
    return result;
  }

  /**
   * Whether the run of the draft's argv prints the command line's help or version in place of a search, as the engine's
   * start says (`StartInfo.prints`; line WQA's D14, 2026-11-20): it needs no inputs, files or fetches, as the command
   * line reads none for it.
   */
  private printsText(): boolean {
    return this.printsKind() !== null;
  }

  /**
   * What the run of the draft's argv prints in place of a search (`printsText`): help or version, or null for a search, as the
   * engine's latest answer says (`start.prints`, validation ok). Run LOSAT reads it once the validation is idle. Between an
   * edit and its answer the older answer stands (the app cannot know before the engine answers that a word makes the argv
   * print or not); it is not set aside at every edit, which would flip the line on each edit of an ordinary search (line
   * WQA's D20 round 4, 2026-11-23). The run count does not take the older answer for other words (`runCount`); the line
   * under the button reads the answer that the count reads (`shownPrintsKind`, line WQA's D33 R2 L-c).
   */
  printsKind(): PrintedKind | null {
    const { start, validation } = this.state.get();
    return validation.state === 'ok' ? (start?.prints ?? null) : null;
  }

  /** Queues the runs; a queue that could not check them for a part of LOSAT that is unavailable fails as every question does. */
  private async queue(requests: readonly SearchRequest[], signal: AbortSignal): Promise<EnqueueAllResult> {
    const result = await this.deps.enqueueAll(requests, signal);
    if (!result.ok && result.reason === 'unavailable') throw new UnavailableError(result.problem);
    return result;
  }

  /**
   * The one run of an argv that prints the command line's help or version (`printsText`): without inputs (the
   * coordinator gives it none), with the registry file of its -conffile, which the command line reads before the help.
   */
  private enqueuePrinting(signal: AbortSignal): Promise<SubmitResult> {
    const { program, threads, title } = this.state.get();
    let extra: readonly string[];
    try {
      extra = this.extraWords();
    } catch (error) {
      return Promise.resolve({ ok: false, message: failureText(error).message });
    }
    const state = this.state.get();
    const conffile = registryName(state.start) === undefined ? undefined : state.conffiles[program];
    const strategy = this.strategyFile(program)?.file;
    return this.queue([
      {
        program,
        query: { text: '' },
        subject: { text: '' },
        parameters: this.parameters(),
        ...(extra.length === 0 ? {} : { extra }),
        requestedThreads: threads,
        ...(conffile === undefined ? {} : { conffile }),
        ...(strategy === undefined ? {} : { strategy }),
        ...(title.trim() === '' ? {} : { title }),
      },
    ], signal);
  }

  /**
   * What keeps the draft from being searched now, in short, for the line above the button;
   * undefined when nothing does. "Run LOSAT" reports the full message.
   */
  readiness(): string | undefined {
    if (this.printsText()) return undefined;
    for (const role of ROLES) {
      const problem = this.problemOf(role);
      if (problem !== undefined) return problem.short;
    }
    return this.fileProblem();
  }

  /**
   * A box of an option of the kind `file` that is checked while no file is chosen (BLASTN's
   * WindowMasker counts), or while the taxonomy ID of its row is not typed or its counts are not
   * downloaded: the sentence that asks for it; undefined when there is none.
   */
  private fileProblem(): string | undefined {
    const strategy = this.strategyProblem();
    if (strategy !== undefined && strategy.unavailable === undefined) return strategy.message;
    const state = this.state.get();
    const { program, values, description, counts, filteringDb, subjectSource, database, validation } = state;
    const taxidBlockers = windowMaskerTaxidBlockers(state);
    const wmTaxidConflict = taxidBlockers.length > 0 && isWindowMaskerTaxidActive(program, values[program]);
    if (subjectSource === 'database') {
      const mask = dbMaskState(database.filterValues);
      if (mask.mode !== 'none' && mask.value.trim() === '') return dbMaskMissingMessage(mask.mode);
      const [asked] = this.askedFilterFiles();
      if (asked !== undefined) return `Choose the file ${asked[1]} again (${asked[0]}).`;
    }
    if (wmTaxidConflict && validation.state !== 'invalid') return windowMaskerTaxidConflictMessage(taxidBlockers);
    for (const section of describedSections(programById(program), description?.parameters)) {
      for (const field of section.fields) {
        if (field.kind === 'database') {
          if (values[program][field.flag] === true) {
            if (filteringDb.scanning !== undefined) return readingDatabaseMessage('repeats database', filteringDb.scanning);
            const refusal = repeatsRefusal(state);
            if (refusal !== undefined) return refusal;
            if (filteringDb.discovery !== undefined && filteringDb.selected === undefined) {
              return noMatchingDatabaseMessage(filteringDb.discovery, field.database?.kind ?? 'nucleotide', field.label);
            }
            if (filteringDb.remembered !== undefined) return chooseAgainMessage(rememberedPickKind(filteringDb.remembered));
            return field.database?.missing ?? `Choose a database for ${field.label}.`;
          }
          continue;
        }
        if (field.kind !== 'file') continue;
        if (values[program][field.flag] === true) return field.file?.missing ?? `Choose the file for ${field.label}`;
        // The taxonomy ID of the same row: typed, and its counts downloaded.
        // Skip prompting to download counts when the real engine already rejected `-window_masker_taxid`
        // as incompatible with `-no_taxid_expansion`, so submit reports the engine's exact refusal.
        if (wmTaxidConflict) continue;
        const taxid = field.file?.taxid;
        const typed = taxid === undefined ? undefined : values[program][taxid.flag];
        if (taxid === undefined || (typed !== true && (typeof typed !== 'string' || typed.trim() === ''))) continue;
        const id = typeof typed === 'string' ? parseTaxid(typed) : undefined;
        if (id === undefined) return taxid.missing;
        if (counts[id] === undefined) return `Download the counts for ${id}.`;
      }
    }
    const usesFilteringDb =
      program === 'blastn' && typeof values.blastn[FILTERING_DB_FLAG] === 'string' && values.blastn[FILTERING_DB_FLAG] !== '';
    try {
      this.assembleRunDirectory(state, this.optionFiles(state), this.activeDatabaseFilterFiles(state), usesFilteringDb);
    } catch (error) {
      return failureText(error).message;
    }
    return undefined;
  }

  /** The filter list files to choose again (`filterFilesAsked`) whose options the program has. */
  private askedFilterFiles(): ReadonlyArray<readonly [string, string]> {
    const { database, description } = this.state.get();
    const has = (flag: string) => description === undefined || description.parameters.some((option) => option.flag === flag);
    return Object.entries(database.filterFilesAsked ?? {}).filter(([flag]) => has(flag));
  }

  /**
   * The chosen files of the program's options of the kind `file` that the run reads from its directory
   * (PSIBLAST's `-phi_pattern`), by flag: those whose box is checked with a file. The WindowMasker
   * counts reach the run by their own path (the request's `windowMasker`).
   */
  private optionFiles(state: DraftState): Readonly<Record<string, File>> {
    const { program, values, files, description } = state;
    const chosen: Record<string, File> = {};
    for (const section of describedSections(programById(program), description?.parameters)) {
      for (const field of section.fields) {
        if (field.kind !== 'file' || field.flag === WINDOW_MASKER_FLAG) continue;
        const file = files[program][field.flag];
        const value = values[program][field.flag];
        if (file !== undefined && typeof value === 'string' && value !== '') chosen[field.flag] = file;
      }
    }
    return chosen;
  }

  private activeDatabaseFilterFiles(state: DraftState): Readonly<Record<string, File>> {
    if (state.subjectSource !== 'database') return {};
    const described = state.description === undefined ? undefined : new Set(state.description.parameters.map((option) => option.flag));
    const active: Record<string, File> = {};
    for (const field of DB_FILE_FILTER_FIELDS) {
      if (described !== undefined && !described.has(field.flag)) continue;
      const file = state.database.filterFiles[field.flag];
      if (file !== undefined) active[field.flag] = file;
    }
    return active;
  }

  private assembleRunDirectory(
    state: DraftState,
    optionFiles: Readonly<Record<string, File>>,
    activeFilterFiles: Readonly<Record<string, File>>,
    usesFilteringDb: boolean,
  ): AssembledSearchDirectory {
    const { querySource, queryFile, subjectSource, database, filteringDb } = state;
    return assembleSearchDirectory({
      ...(subjectSource === 'database' && database.discovery !== undefined && database.selected !== undefined
        ? {
            subjectDb: { discovery: database.discovery, selectedName: database.selected, kind: programById(state.program).subject },
            filterFiles: activeFilterFiles,
          }
        : {}),
      ...(usesFilteringDb && filteringDb.discovery !== undefined && filteringDb.selected !== undefined
        ? { filteringDb: { discovery: filteringDb.discovery, selectedName: filteringDb.selected } }
        : {}),
      optionFiles,
      ...(querySource !== 'fasta' && queryFile.file !== undefined ? { queryFile: queryFile.file } : {}),
    });
  }

  /** A box of accessions only, fetched or not yet: it is not searched. */
  private accessionProblem(role: InputRole, state: DraftState = this.state.get()): string | undefined {
    if (role === 'query' && state.querySource !== 'fasta') return undefined;
    if (role === 'subject' && state.subjectSource === 'database') return undefined;
    const accessions = accessionLines(state[role].paste);
    if (accessions === undefined) return undefined;
    const title = role === 'query' ? 'query' : 'subject';
    const noun = accessions.length === 1 ? 'accession' : 'accessions';
    const fetch = state[role].fetch?.state;
    return fetch === 'fetching' || fetch === 'racing'
      ? `The ${title} ${noun} ${accessions.length === 1 ? 'is' : 'are'} still being fetched.`
      : `Fetch the ${title} ${noun} first.`;
  }

  /**
   * Why it is not known what the search strategy file of the words supplies: none is chosen, it could not be read, or a part of
   * LOSAT could not be downloaded or refused the words before it was asked.
   */
  private strategyProblem(): { readonly message: string; readonly unavailable?: string } | undefined {
    const { program, extra, strategies, validation } = this.state.get();
    const name = strategyNameOf(extra[program]);
    if (name === undefined) return undefined;
    if (strategies[program] === undefined) return { message: `Choose the file that the search reads as ${name} (${STRATEGY_FLAG}).` };
    const supply = this.supply();
    if (supply !== undefined) return supply.unread === undefined ? undefined : { message: supply.unread };
    if (validation.state === 'unavailable') return { message: withRemedy(validation.message), unavailable: validation.message };
    return { message: validation.state === 'invalid' ? validation.message : `The search strategy file ${name} is still being read.` };
  }

  private problemOf(role: InputRole): { readonly message: string; readonly short: string; readonly unavailable?: string } | undefined {
    if (role === 'query' && this.state.get().querySource !== 'fasta') {
      const { querySource, queryFile } = this.state.get();
      if (queryFile.file === undefined) {
        const message =
          querySource === 'pssm'
            ? 'Choose a PSSM checkpoint file (-in_pssm).'
            : 'Choose a multiple sequence alignment file (-in_msa).';
        return { message, short: message };
      }
      if (normalizeRunPath(queryFile.file.name) === undefined) {
        const message = `Invalid file name: "${queryFile.file.name}".`;
        return { message, short: message };
      }
      return undefined;
    }
    if (role === 'subject' && this.state.get().subjectSource === 'database') {
      const { database, program } = this.state.get();
      if (database.scanning !== undefined) {
        const message = readingDatabaseMessage('database', database.scanning);
        return { message, short: message };
      }
      const other = this.otherKindOfDatabase();
      if (other !== undefined) return { message: other, short: other };
      const supply = this.supply();
      if (database.discovery === undefined && database.remembered === undefined && supply !== undefined) {
        const message =
          supply.databases.length > 0
            ? chooseDatabaseText(supply)
            : supply.subject === undefined
              ? undefined
              : 'Choose a local BLAST database folder or files. To search the subject of the search strategy file, choose FASTA sequences.';
        if (message !== undefined) return { message, short: message };
      }
      if (database.discovery === undefined) {
        const message =
          database.remembered !== undefined
            ? chooseAgainMessage(rememberedPickKind(database.remembered))
            : 'Choose a local BLAST database folder or files.';
        return { message, short: message };
      }
      if (database.selected === undefined) {
        const desc = programById(program);
        const message = noMatchingDatabaseMessage(database.discovery, desc.subject, desc.label);
        return { message, short: message };
      }
      const refusal = dbRefusal(this.state.get());
      if (refusal !== undefined) return { message: refusal, short: refusal };
      return undefined;
    }
    const draft = this.role(role);
    const title = role === 'query' ? 'query' : 'subject';
    const label = role === 'query' ? 'Query' : 'Subject';
    const accessions = this.accessionProblem(role);
    if (accessions !== undefined) return { message: accessions, short: accessions };
    if (this.ownSources(role).length === 0) {
      if (this.giver(role) === 'strategy') return undefined;
      const strategy = this.strategyProblem();
      if (strategy !== undefined) return { ...strategy, short: strategy.message };
      const supply = this.supply();
      const refused = supply?.refused[role];
      if (refused !== undefined) return { message: refused, short: refused };
      if (role === 'subject' && supply !== undefined && supply.databases.length > 0) {
        const message = this.otherKindOfDatabase() ?? turnToDatabaseText(supply);
        return { message, short: message };
      }
      const message = `Add the ${title} sequences: paste them or open FASTA files.`;
      return { message, short: message };
    }
    for (const source of draft.sources) {
      const where = `${label} (${describeSource(source)})`;
      if (source.status === 'failed' && source.unavailable === true) {
        // LOSAT's own failure, not the input's (line WQA's sweep, D1): what the page says.
        const unavailable = source.error ?? '';
        const message = withRemedy(unavailable);
        return { message, short: message, unavailable };
      }
      if (source.tooLarge === true) {
        return tooLargeProblem(where, tooLargeText(this.state.get(), role, source));
      }
      if (source.status === 'failed') {
        return { message: `${where}: ${source.error ?? 'the input cannot be read'}`, short: `${where} cannot be read.` };
      }
      if (source.status !== 'ready') {
        const message = `${where} is still being read.`;
        return { message, short: message };
      }
    }
    if (draft.sources.every(isLeftOut)) {
      const message = `Every ${title} record is excluded.`;
      return { message, short: message };
    }
    if (draft.mode === 'combined') {
      // The sources follow one another in one input, where a sequence without a defline
      // would join the record before it (NCBI's reader): only the first can start so. So can
      // neither a source whose reader's error is on its first line, read without a defline (a
      // byte order mark, a line of other text): the record before it would read that line
      // (review M2, 2026-11-20).
      const late = draft.sources.find((source) => cannotFollow(draft.sources, source));
      if (late !== undefined) {
        const message = `${label} (${describeSource(late)}) ${cannotFollowText(late)}`;
        return { message, short: message };
      }
    }
    for (const source of draft.sources) {
      const where = `${label} (${describeSource(source)})`;
      const check = source.check;
      if (check?.state === 'refused') {
        return {
          message: `${where}: ${check.message}`,
          short: `${where}: the engine refuses ${check.record === undefined ? 'this input' : 'a record'}. Exclude it or correct the input to search.`,
        };
      }
      // The search holds the input as the check does, and the rest of the search beside it.
      if (check?.state === 'error' && check.tooLarge === true) return tooLargeProblem(where, tooLargeText(this.state.get(), role, source));
      // Any other check that could not run is not the engine's verdict: the search reads the input
      // with the engine again, and reports what it finds.
    }
    const record = this.regionRecord(role);
    const region = this.region(role);
    if (region !== undefined && record !== undefined) {
      const problem = regionProblem(region, record.length);
      if (problem !== undefined) {
        const message = `${label} region: ${problem}`;
        return { message, short: message };
      }
    }
    return undefined;
  }

  /** The inputs of the role's runs: all sources together, or one per source (Separate). */
  private inputGroups(role: InputRole): ReadonlyArray<readonly DraftSource[]> {
    const draft = this.role(role);
    const own = this.supplied().includes(role) ? this.supply()?.[role] : undefined;
    if (own !== undefined) return [[own.source]];
    const usable = draft.sources.filter((source) => source.status === 'ready');
    if (draft.mode === 'separate' && usable.length > 1) {
      // A source whose records are all excluded has nothing to search alone.
      return usable.filter((source) => !isLeftOut(source)).map((source) => [source]);
    }
    return usable.length === 0 ? [] : [usable];
  }

  /**
   * An input of a run, from its sources: the user's file name where it is the user's file as given, otherwise (it is a file that
   * LOSAT makes) what it is made of, and the revisions. The name of a made input is the run's, given by the coordinator. What it
   * is made of is made here, when the run is resolved, not when the runs are counted (runCount): it reads the record tables.
   * The revisions are those that the run reads (readSources): what an input has is asked of them ("Edit Search").
   */
  private async resolveGroup(sources: readonly DraftSource[]) {
    const read = readSources(sources);
    const revisionIds = await Promise.all(read.map((source) => this.revisionFor(source)));
    const from = fromOf(sources);
    if (from !== undefined) return { revisionIds, from };
    // The source of a compressed file has the name that it has decompressed (addSource).
    const { file, name, inflatedFrom } = readSources(sources)[0]!;
    return { name: file.name, ...(inflatedFrom === undefined ? {} : { plainName: name }), revisionIds };
  }

  // --- asynchronous work ------------------------------------------------------------------

  /** Asks the engine for the program's options (once, while it answers); settles once the form has the answer. */
  private loadDescription(program: ProgramId): Promise<void> {
    let description = this.descriptions.get(program);
    if (description === undefined) {
      description = this.deps.engine.describe(program);
      this.descriptions.set(program, description);
      description.catch(() => this.descriptions.delete(program));
    }
    const answered = description.then(
      (value) => {
        this.described.set(program, value);
        if (this.state.get().program === program) this.set({ description: value, descriptionError: undefined, descriptionUnavailable: undefined });
        this.scheduleValidation();
        void this.askAgain();
      },
      (error: unknown) => {
        if (this.state.get().program === program) {
          this.set({ descriptionError: failureText(error).message, descriptionUnavailable: isUnavailable(error) ? true : undefined });
        }
      },
    );
    this.track(answered);
    return answered;
  }

  /**
   * Asks the engine again what the form could not ask it while a part of LOSAT could not be loaded: the options, the
   * inputs that could not be read or checked, the validation. An engine file that failed to download is downloaded
   * again by the next call, so one network error at load left "Not read." on the options and the page's "Reload the
   * page" for the whole session, also after searches completed (the second review of line WQA's D1 and D2, M1,
   * 2026-11-19). It is asked when the engine answers the options, an index or a check, when Run LOSAT is pressed, when
   * another form was answered or the engine started a run (Availability), and before an Example is loaded
   * (Availability.recheck). A question is pending until it answers; one that fails asks nothing again. Settles once
   * what it asked has answered (and a validation that it asked has run), and what an earlier call asked that has not
   * answered yet (asking), not the rest of the form's work: an Example waited for all of it, a large index or a fetch
   * too (the fourth review, M1).
   */
  askAgain(): Promise<void> {
    const state = this.state.get();
    const asked: Array<Promise<unknown>> = [];
    const options = this.askOptionsAgain();
    if (options !== undefined) asked.push(options);
    for (const role of ROLES) {
      for (const source of state[role].sources) {
        if (source.status === 'failed' && source.unavailable === true) asked.push(this.reindex(role, source.key, this.parserOf(role)));
        else if (source.status === 'ready' && source.check?.state === 'error' && source.check.unavailable === true) {
          asked.push(this.checkNow(role, source.key));
        }
      }
    }
    const validation = state.validation.state === 'unavailable';
    if (validation) this.scheduleValidation();
    // The answers schedule a validation of their own; one that was unavailable has answered once none is left.
    if (asked.length > 0 || validation) this.keepAsking(Promise.allSettled(asked).then(() => (validation ? this.validationSettled() : undefined)));
    return Promise.allSettled([...this.asking]).then(() => answered(this.state));
  }

  /** Keeps a question asked again among those on their way (asking) until it answers. */
  private keepAsking<T>(work: Promise<T>): Promise<T> {
    this.asking.add(work);
    const done = () => this.asking.delete(work);
    work.then(done, done);
    return work;
  }

  /** What the form asks LOSAT: the options, the check of the argv, and the index and check of each source. */
  private questions(state: DraftState): readonly Question[] {
    const sources = ROLES.flatMap((role) =>
      state[role].sources.flatMap(({ key, status, error, unavailable, check }) => {
        // A check follows each index.
        const checking = status === 'indexing' || (status === 'ready' && (check === undefined || check.state === 'pending'));
        return [
          question(`index:${role}:${key}`, status === 'indexing', status === 'failed' && unavailable === true ? error : undefined),
          question(`check:${role}:${key}`, checking, check?.state === 'error' && check.unavailable === true ? check.message : undefined),
        ];
      }),
    );
    return [...formQuestions(state), ...sources];
  }

  /**
   * Asks the engine for the options again if it could not answer them before. A validation that the engine answered
   * asks only this: a validation follows every index, also one that failed, which would otherwise be read again after
   * each validation; the options that answer ask the rest again (askAgain). They are on their way (asking) until they
   * answer, also when a validation asked them.
   */
  private askOptionsAgain(): Promise<void> | undefined {
    const { descriptionUnavailable, program } = this.state.get();
    return descriptionUnavailable === true && !this.descriptions.has(program) ? this.keepAsking(this.loadDescription(program)) : undefined;
  }

  private parserOf(role: InputRole): FastaParserKind {
    return fastaParser(programById(readingProgram(this.state.get())), role);
  }

  private kindOf(role: InputRole): SequenceKind {
    return sequenceKind(programById(readingProgram(this.state.get())), role);
  }

  /** The engine's reader of the role's input now: `readingProgram`'s, with the data loaders and `-parse_deflines` of the latest validation. */
  private readerOf(role: InputRole): FastaReader {
    const { dataLoaders, parseDeflines } = this.state.get();
    return { program: readingProgram(this.state.get()), role, dataLoaders, parseDeflines };
  }

  /** Whether the engine reads the input of the reader's role as `reader` does now (`readerOf`). */
  private isInForce(reader: FastaReader): boolean {
    const { program, dataLoaders, parseDeflines } = this.readerOf(reader.role);
    return program === reader.program && dataLoaders === reader.dataLoaders && parseDeflines === reader.parseDeflines;
  }

  /**
   * Applies the reader settings (`dataLoaders` and `parseDeflines`) reported by validation. When
   * `parseDeflines` changes, every source's cached record tables are cleared and every source is
   * reindexed (record lengths and stops can change for records whose Seq-id names the other
   * molecule). When only `dataLoaders` changes (line WQA's D16, 2026-11-20), failed sources are
   * read again and the rest checked again.
   */
  private setReaderSettings(dataLoaders: boolean | undefined, parseDeflines: boolean | undefined): void {
    const current = this.state.get();
    const loadersChanged = dataLoaders !== undefined && current.dataLoaders !== dataLoaders;
    const parseChanged = parseDeflines !== undefined && current.parseDeflines !== parseDeflines;
    if (!loadersChanged && !parseChanged) return;
    this.set({
      ...(loadersChanged ? { dataLoaders } : {}),
      ...(parseChanged ? { parseDeflines } : {}),
    });
    // The sequences of the search strategy file are read again with them too (`readSupply`).
    if (this.supply() !== undefined) this.scheduleValidation();
    if (!parseChanged) return this.readAsInForce();
    for (const role of ROLES) for (const source of this.role(role).sources) this.reindex(role, source.key, this.parserOf(role), true);
  }

  /** Reads a source again with `parser`; settles once it is read (or once its table of that kind is back). When `fresh` is true, cached tables are discarded and the source is rescanned while exclusions stay in the source's `excludedKeys`. */
  private reindex(role: InputRole, key: string, parser: FastaParserKind, fresh = false): Promise<void> {
    const source = this.role(role).sources.find((s) => s.key === key);
    if (source === undefined) return Promise.resolve();
    // Too large for every reader: not read again to say the same.
    if (source.overLimit === true) {
      this.updateSource(role, key, (s) => ({ ...s, parser }));
      return Promise.resolve();
    }
    const task = `${role}:${key}`;
    // A pending index of the pasted text would read it again after this one (and drop the exclusions made since).
    if (key === PASTE_KEY) this.cancelTask(`paste:${role}`);
    // Cache the table of the kind the source leaves unless `fresh` clears all cached tables
    // (a `-parse_deflines` change invalidates every cached table); exclusions belong to the
    // source (`excludedKeys`) so they survive mode changes while newly parsed records enter
    // as included (line WQA's D16, Owner Q2=B).
    const tables: Partial<Record<FastaParserKind, SourceTable>> = fresh ? {} : { ...source.tables };
    if (!fresh && source.base !== undefined) {
      tables[source.parser] = { base: source.base, ...(source.indexMs === undefined ? {} : { indexMs: source.indexMs }) };
    }
    const kept = fresh ? undefined : tables[parser];
    delete tables[parser];
    this.updateSource(role, key, (s) => {
      const next: DraftSource = {
        ...s,
        parser,
        tables,
        ...(kept === undefined
          ? { status: 'indexing', excluded: [] }
          : { status: 'ready', base: kept.base, excluded: excludedIndicesFor(kept.base.records, s.excludedKeys) }),
      };
      if (kept === undefined) delete (next as { base?: unknown }).base;
      delete (next as { check?: unknown }).check;
      delete (next as { error?: unknown }).error;
      delete (next as { unavailable?: unknown }).unavailable;
      delete (next as { tooLarge?: unknown }).tooLarge;
      delete (next as { indexMs?: unknown }).indexMs;
      if (kept?.indexMs !== undefined) return { ...next, indexMs: kept.indexMs };
      return next;
    });
    if (kept !== undefined) {
      // An index of the kind that was left, still running, must not replace this table.
      this.nextGeneration(task);
      this.scheduleCheck(role, key, 0);
      this.recheckReaderErrors(role, key);
      return Promise.resolve();
    }
    const read = this.index(role, key, source.file, source.sourceId);
    this.track(read, role);
    return read;
  }

  private async index(role: InputRole, key: string, file: File, known?: string): Promise<void> {
    const task = `${role}:${key}`;
    const generation = this.nextGeneration(task);
    // The engine's reader of the input now. What it finds (the records, or its refusal) stands only while it is the
    // reader in force: an index that ends after the program or the data loaders changed reads the input again
    // (`readAgain`), whatever the order of the change and the index (line WQA's D13 round 2, M1, 2026-11-20).
    const reader = this.readerOf(role);
    this.lastReaders.set(task, reader);
    const parser = this.parserOf(role);
    this.updateSource(role, key, (source) => (source.parser === parser ? source : { ...source, parser }));
    const current = () => this.generations.get(task) === generation;
    const stop = new AbortController();
    this.reads.set(task, stop);
    // The share that an earlier read of the source had taken does not stand for this one.
    if (this.role(role).sources.find((source) => source.key === key)?.readPercent !== undefined) {
      this.updateSource(role, key, withoutReadPercent);
    }
    /** Shows the share of the source that the scan has taken (of a compressed file, while it is inflated), while this read is the one in force. */
    const onRead = (read: number, size: number) => {
      if (!current()) return;
      // At most 99 while the call runs: after the last range, the records still go to the page (review L1, 2026-12-01).
      const readPercent = Math.min(99, Math.floor((read * 100) / size));
      const source = this.role(role).sources.find((s) => s.key === key);
      if (source?.status !== 'indexing' || source.readPercent === readPercent) return;
      this.updateSource(role, key, (s) => ({ ...s, readPercent }));
    };
    let ref: SourceRef | undefined;
    /** A disk that does not answer ends no call: nothing waits for a source that the form has let go. */
    const reading = <T>(call: Promise<T>): Promise<T> => untilAborted(call, stop.signal);
    const inMemory = this.role(role).sources.find((source) => source.key === key)?.inMemory === true;
    let sourceId: string | undefined;
    let head: string | undefined;
    // The index holds its source until the form shows it; a superseded or failed index lets it go.
    const holder = `index:${task}:${generation}`;
    const started = this.deps.now();
    // Kept for a source that cannot be read too: a byte order mark says why.
    let lead: InputLead | undefined;
    let unavailable = false;
    try {
      // The source is added once: its other kind's index reads the same data (no second inflation of a .gz).
      // A compressed file is scanned while it is inflated; indexSource then answers at once.
      if (known === undefined) {
        const adding = this.deps.data.addSource(file, reader, onRead, stop.signal, inMemory);
        ref = await reading(adding).catch((error: unknown) => {
          // One that came after all is nobody's.
          void adding.then((late) => this.deps.data.dropSource(late.sourceId)).catch(() => undefined);
          throw error;
        });
      }
      const id = known ?? ref!.sourceId;
      sourceId = id;
      this.refs.set(holder, [id]);
      if (!current()) return;
      const preview =
        ref === undefined ? undefined : await reading(this.deps.data.previewSource(id, HEAD_BYTES)).catch(() => undefined);
      head = preview === undefined ? undefined : headText(preview);
      lead = preview === undefined ? undefined : inputLead(preview, preview.length >= ref!.size);
      const base = await reading(this.deps.data.indexSource(id, reader, onRead, stop.signal));
      if (!current()) return;
      if (this.readAgain(role, key, file, reader, { ref, sourceId, head, lead })) return;
      const added = ref;
      this.updateSource(role, key, (source) => ({
        ...source,
        // A file named .gz is inflated by addSource: the card shows its plain name and inflated size.
        ...(added === undefined ? {} : addedFields(added)),
        sourceId: id,
        status: 'ready',
        base,
        excluded: excludedIndicesFor(base.records, source.excludedKeys),
        check: { state: 'pending' },
        indexMs: this.deps.now() - started,
        ...(head === undefined ? {} : { head }),
        ...(lead === undefined ? {} : { lead }),
      }));
      this.noteRevision(id, base.revisionId);
      this.scheduleCheck(role, key, 0);
      this.recheckReaderErrors(role, key);
      void this.askAgain();
    } catch (error) {
      // Also of a read that a newer one took the place of: it schedules no check (`finally`).
      unavailable = isUnavailable(error);
      if (!current()) return;
      const tooLarge = isInputTooLarge(error);
      const overLimit = isInputOverLimit(error);
      // Nor is a source read again for another reader here: askAgain reads it with the reader then in force.
      if (!overLimit && !unavailable && this.readAgain(role, key, file, reader, { ref, sourceId, head, lead })) return;
      if (tooLarge) {
        // One that does not start as FASTA (FASTQ, GenBank, a byte order mark) is neither to be split nor to become a database:
        // the card says what it is.
        const start = await reading(this.deps.data.previewFile(file, HEAD_BYTES, stop.signal)).catch(() => undefined);
        if (!current()) return;
        lead = start === undefined ? undefined : inputLead(start, false);
      }
      this.updateSource(role, key, (source) => ({
        ...source,
        // What was read of the file, for "Make database" of it (`subjectDatabaseInput`).
        ...(tooLarge && ref !== undefined ? { sourceId: ref.sourceId } : {}),
        status: 'failed',
        error: failureText(error).message,
        ...(unavailable ? { unavailable: true } : {}),
        ...(tooLarge ? { tooLarge: true } : {}),
        ...(overLimit ? { overLimit: true } : {}),
        ...(lead === undefined ? {} : { lead }),
      }));
      // It can only become a database, and an edit from now on is found.
      const source = this.role(role).sources.find((each) => each.key === key);
      if (role === 'subject' && tooLarge && lead === undefined && source !== undefined && source.inMemory !== true && !this.markings.has(key)) {
        this.markFile(source);
      }
    } finally {
      if (this.reads.get(task) === stop) this.reads.delete(task);
      this.refs.release(holder);
      // Not after a source that LOSAT could not read: the check would download the engine file once more, and one follows the
      // next index, without which no run starts.
      if (!unavailable) this.scheduleValidation();
    }
  }

  /**
   * Reads the input of a source again when the reader that an index of it used (`reader`) is no longer the reader in
   * force: the program or the data loaders changed while it was read, and what that reader found (its records or its
   * refusal) is not what the run's reader finds. The name, the first lines and the lead of the first read stay with the
   * source; the data layer's source (`sourceId`) is read again, or added again if the first read could not add it. Where the source
   * has kept its table for the reader in force, that one comes back (`reindex`), with the region that was chosen on it.
   */
  private readAgain(
    role: InputRole,
    key: string,
    file: File,
    reader: FastaReader,
    first: { ref: SourceRef | undefined; sourceId: string | undefined; head: string | undefined; lead: InputLead | undefined },
  ): boolean {
    if (this.isInForce(reader)) return false;
    const { ref, sourceId, head, lead } = first;
    this.updateSource(role, key, (source) => ({
      ...source,
      ...(ref === undefined ? {} : addedFields(ref)),
      ...(head === undefined ? {} : { head }),
      ...(lead === undefined ? {} : { lead }),
    }));
    const parser = this.parserOf(role);
    if (this.role(role).sources.find((source) => source.key === key)?.tables?.[parser] !== undefined) this.reindex(role, key, parser);
    // The new index holds the data layer's source before this one lets it go (its holder is set synchronously).
    else this.track(this.index(role, key, file, sourceId), role);
    return true;
  }

  private scheduleCheck(role: InputRole, key: string, delay?: number): void {
    this.updateSource(role, key, (source) => (source.status === 'ready' ? { ...source, check: { state: 'pending' } } : source));
    this.debounce(`check:${role}:${key}`, () => void this.checkSource(role, key), delay);
  }

  /** Checks a source now, instead of a check of it that waits (askAgain); settles once it is checked. */
  private checkNow(role: InputRole, key: string): Promise<void> {
    this.updateSource(role, key, (source) => (source.status === 'ready' ? { ...source, check: { state: 'pending' } } : source));
    const name = `check:${role}:${key}`;
    clearTimeout(this.timers.get(name));
    this.timers.delete(name);
    this.workers.delete(name);
    return this.checkSource(role, key);
  }

  /** The check of a source, which reads its file; nothing waits for it once a newer one begins or the form lets the source go. */
  private checkSource(role: InputRole, key: string): Promise<void> {
    const checked = this.untilNext(`check:${role}:${key}`, this.check(role, key));
    this.track(checked, role);
    return checked;
  }

  private async check(role: InputRole, key: string): Promise<void> {
    const task = `check:${role}:${key}`;
    const generation = this.nextGeneration(task);
    const source = this.role(role).sources.find((s) => s.key === key);
    if (source?.status !== 'ready' || source.base === undefined) return;
    const reader = this.readerOf(role);
    this.lastReaders.set(`${role}:${key}`, reader);
    // An input whose reading ends with the reader's error is checked whatever it includes: its run
    // input keeps the error (line WQA's D10, 2026-11-19).
    if (includedCountOf(source) === 0 && source.base.readerError === undefined) {
      this.updateSource(role, key, (s) => ({ ...s, check: { state: 'ok', records: 0 } }));
      return;
    }
    const { program, dataLoaders, parseDeflines } = reader;
    const started = this.deps.now();
    let check: SourceCheck;
    try {
      const revisionId = await this.revisionFor(source);
      // A source removed meanwhile is not checked (nor cached).
      if (source.sourceId === undefined || !this.formSources.has(source.sourceId)) return;
      const key = `${program}|${role}|${dataLoaders}|${parseDeflines}|${revisionId}`;
      let verdict = this.verdicts.get(key);
      if (verdict === undefined) {
        verdict = this.deps.data.checkInput(reader, [revisionId]);
        this.verdicts.set(key, verdict);
        // A check that could not run is tried again next time.
        verdict.catch(() => this.verdicts.delete(key));
      }
      check = toSourceCheck(await verdict, source);
      // A Combined input reads the sources before this one first: the run's error names its own
      // line, which the check of the sources together gives (review L2, 2026-11-20).
      const before = this.sourcesBefore(role, source);
      if (check.state === 'ok' && check.readerError !== undefined && before.length > 0) {
        const ids = [...(await Promise.all(before.map((s) => this.revisionFor(s)))), revisionId];
        const joined = await this.deps.data.checkInput(reader, ids).catch(() => undefined);
        if (joined?.ok === true && joined.readerError !== undefined) check = { ...check, readerError: joined.readerError };
      }
    } catch (error) {
      check = isInputTooLarge(error)
        ? { state: 'error', message: failureText(error).message, tooLarge: true }
        : { state: 'error', message: failureText(error).message, ...(isUnavailable(error) ? { unavailable: true as const } : {}) };
    }
    if (this.generations.get(task) !== generation) return;
    // What that reader found stands no more: the one in force checks the source.
    if (!this.isInForce(reader)) return this.scheduleCheck(role, key, 0);
    const checkMs = this.deps.now() - started;
    this.updateSource(role, key, (s) =>
      s.excluded === source.excluded && s.base === source.base ? { ...s, check, checkMs } : s,
    );
    if (check.state !== 'error') void this.askAgain();
  }

  /**
   * The sources that a Combined run of the query reads before `source`: every source of the run's
   * input before it, whose bytes the run passes as they are, those without records too
   * (`DataService.assembleRunInput`; review L-a, 2026-11-20). None otherwise, and none when a source
   * before ends the input with its reader's error, or `source` cannot follow them: a run then does
   * not read `source` after them, and its own check stands.
   */
  private sourcesBefore(role: InputRole, source: DraftSource): readonly DraftSource[] {
    const draft = this.role(role);
    if (role !== 'query' || draft.mode !== 'combined' || cannotFollow(draft.sources, source)) return [];
    const at = draft.sources.findIndex((s) => s.key === source.key);
    const before = draft.sources.slice(0, Math.max(0, at)).filter((s) => s.status === 'ready');
    return before.some((s) => endsInput(s.base)) ? [] : before;
  }

  /**
   * Checks again the query sources whose reader's error a run meets after other sources: the line
   * that its message names follows them (`check`, review L2, 2026-11-20).
   */
  private recheckReaderErrors(role: InputRole, except?: string): void {
    if (role !== 'query') return;
    for (const source of this.role(role).sources) {
      if (source.key !== except && source.status === 'ready' && source.base?.readerError !== undefined) {
        this.scheduleCheck(role, source.key, 0);
      }
    }
  }

  /** The revision of a source's selection: its record table, or a revision without the excluded records. */
  private revisionFor(source: DraftSource): Promise<string> {
    const base = source.base;
    if (base === undefined) return Promise.reject(new Error(`${source.name} has no record table`));
    if (source.excluded.length === 0) return Promise.resolve(base.revisionId);
    const key = `${base.revisionId}|${source.excluded.join(',')}`;
    let revision = this.revisions.get(key);
    if (revision === undefined) {
      revision = this.deps.data.reviseDataset(base.revisionId, source.excluded).then((r) => {
        this.noteRevision(base.sourceId, r.revisionId);
        return r.revisionId;
      });
      this.revisions.set(key, revision);
      revision.catch(() => this.revisions.delete(key));
    }
    return revision;
  }

  private scheduleValidation(): void {
    this.askStart();
    // A validation of an older argv that is still running is not shown.
    this.nextGeneration('validate');
    if (!isSame(this.conffileRead, this.conffileNow())) this.nextGeneration('conffile');
    this.debounce('validate', () => this.track(this.validateInTurn()));
  }

  /** Settles once no validation waits or runs; one that waits runs now, as idle runs it (askAgain). */
  private async validationSettled(): Promise<void> {
    for (;;) {
      if (this.timers.has('validate')) {
        clearTimeout(this.timers.get('validate'));
        this.timers.delete('validate');
        this.runTimer('validate');
      }
      const turn = this.validationTurn;
      await turn;
      if (!this.timers.has('validate') && turn === this.validationTurn) return;
    }
  }

  /**
   * One validation at a time, the latest winning: one that comes while another runs waits for it, and
   * then validates only if no newer change came meanwhile. So a validation with the file of -conffile,
   * which the Data worker reads on an instance of its own, never runs beside another one that reads the
   * file again, and none starts for an argv that is already out of date. Once the form lets that file go,
   * its reading is waited for no more (`scheduleValidation`): a disk that does not answer never ends it.
   *
   * A validation that waited for one which a part of LOSAT was unavailable for ends as that one did, and asks nothing: the
   * part would be downloaded once more, up to 90 s, for a question that waited for the download that failed.
   */
  private validateInTurn(): Promise<void> {
    const generation = this.generations.get('validate');
    const waits = this.validationsOpen++ > 0;
    const turn = this.validationTurn
      .then((failed) => {
        const before = waits ? failed : undefined;
        return this.generations.get('validate') === generation ? this.validate(before) : before;
      })
      .finally(() => this.validationsOpen--);
    this.validationTurn = turn.catch(() => undefined);
    return turn.then(() => undefined);
  }

  /** The program and the words of the Additional options as one key; undefined where they cannot be read (an unclosed quote, a word that the form sets). */
  private extraKey(): string | undefined {
    try {
      return JSON.stringify([this.state.get().program, this.extraWords()]);
    } catch {
      return undefined;
    }
  }

  /** The argv that the draft would validate and run now (names of the inputs as the argv gives them); throws where it cannot be built. */
  private currentArgv(supplied: readonly InputRole[] = this.supplied()): readonly string[] {
    const state = this.state.get();
    const { program, querySource, queryFile, subjectSource } = state;
    const querySpec =
      querySource !== 'fasta'
        ? {
            queryFile: {
              flag: querySource === 'pssm' ? ('-in_pssm' as const) : ('-in_msa' as const),
              name:
                (queryFile.file === undefined ? undefined : normalizeRunPath(queryFile.file.name)) ??
                (querySource === 'pssm' ? 'query.pssm' : 'query.msa'),
            },
          }
        : { queryName: this.inputName('query') };
    return buildArgv({
      program,
      ...querySpec,
      ...(subjectSource === 'database'
        ? { databaseName: argvDatabaseName(state) }
        : { subjectName: this.inputName('subject') }),
      // A repeats database that -filtering_db cannot name is not in the parameters: the option is on without it.
      parameters: this.parameters(),
      extra: this.extraWords(),
      supplied,
    });
  }

  /** What the search strategy file that the form has now supplies; undefined without one, and until the engine has read it. */
  supply(): StrategySupply | undefined {
    return supplyOf(this.state.get());
  }

  /**
   * The sources of the form that the next search can take. A box of spaces and line ends alone is an input without records, as on
   * the command line, but it does not take the place of what a search strategy file supplies for the role.
   */
  ownSources(role: InputRole): readonly DraftSource[] {
    const draft = this.role(role);
    const supply = this.supply();
    const supplies = supply?.[role] !== undefined || (role === 'subject' && supply !== undefined && supply.databases.length > 0);
    return supplies && isBlankBox(draft) ? [] : draft.sources;
  }

  /**
   * Who gives the next search the input of a role; undefined while nothing does. The one statement of it: what the form says of
   * the search strategy file, the argv (`supplied`) and the run (`RunSnapshot.supplied`) follow it. An input of the form comes
   * before the file's. A database of the file is the one of exactly that name in the files chosen; with a list or a mask of the
   * form it is the form's (`-db`), as the engine applies those to the argv's database only.
   */
  giver(role: InputRole): InputGiver | undefined {
    const supply = this.supply();
    const { querySource, queryFile, subjectSource, database } = this.state.get();
    if (role === 'query' && querySource !== 'fasta') return queryFile.file === undefined ? undefined : 'query file';
    if (role === 'subject' && subjectSource === 'database') {
      if (database.selected === undefined) return undefined;
      const files = database.selected === databaseOf(supply) && !this.parameters().some(([flag]) => ALL_DB_FILTER_FLAGS.has(flag));
      return files ? 'strategy' : 'database';
    }
    if (this.ownSources(role).length > 0 || this.role(role).paste.trim() !== '') return 'sequences';
    return supply?.[role] === undefined ? undefined : 'strategy';
  }

  /** The inputs that the next search takes from the search strategy file, which its argv does not name. */
  supplied(): readonly InputRole[] {
    return ROLES.filter((role) => this.giver(role) === 'strategy');
  }

  /**
   * Why no database can be searched in this form: the search strategy file is of a program that searches the other kind of database
   * (a BLASTX file in a TBLASTX form), and that program is the one that runs.
   */
  otherKindOfDatabase(): string | undefined {
    const supply = this.supply();
    if (supply === undefined || searchesDatabases(this.state.get())) return undefined;
    const { subjectSource } = this.state.get();
    const file = programById(readingProgram(this.state.get()));
    if (subjectSource === 'fasta' && (supply.databases.length === 0 || this.giver('subject') !== undefined)) return undefined;
    const { length } = supply.databases;
    const has = length === 0 ? `, which searches ${file.subject} databases` : ` and names ${databasesText(supply, file.subject)}`;
    return `The search strategy file is for ${file.label}${has}. To search ${length === 1 ? 'it' : 'one'}, use the file with ${file.label}.`;
  }

  /**
   * Asks the engine what the search strategy file supplies, and reads the sequences as those of an opened file are read
   * (`addSource`, `indexSource`). It depends on the program and on `-parse_deflines` alone, and is asked with these alone: an
   * option that the engine refuses takes nothing away, and a change of another one reads nothing again. Rejects for a file that
   * could not be read when it was chosen (`setStrategy`).
   */
  private async readSupply(strategy: ChosenFile): Promise<void> {
    const generation = this.generations.get('validate');
    try {
      // Not once the words name the file no more, or another program is chosen: it can be on a disk that does not answer.
      await this.untilNext('validate', this.strategyReads.get(strategy.file) ?? Promise.resolve());
    } catch (error) {
      const unread = unreadableFile(STRATEGY_FLAG, strategy.name, strategy.file.name, error);
      if (this.generations.get('validate') === generation) {
        this.setSupply(Object.freeze({ file: strategy.file, key: '', databases: [], refused: { query: unread, subject: unread }, unread }));
      }
      throw error;
    }
    // The copy has come, and its validation follows.
    if (this.generations.get('validate') !== generation) return;
    const { program, supply: before, dataLoaders, parseDeflines } = this.state.get();
    const key = JSON.stringify([program, dataLoaders, parseDeflines]);
    if (before?.file === strategy.file && before.key === key) return;
    const extra = [STRATEGY_FLAG, strategy.name, ...(parseDeflines === true ? ['-parse_deflines'] : [])];
    const answer = await strategyAnswer((named) =>
      this.deps.engine.strategyInputs(buildArgv({ program, parameters: [], extra, supplied: ROLES.filter((role) => !named.includes(role)) }), strategy),
    );
    if (this.generations.get('validate') !== generation) return;
    const { program: imported, queryRange, databases, refused } = answer;
    const searches = imported ?? program;
    const holder = `supply:${generation}`;
    const held: string[] = [];
    const read = async (role: InputRole): Promise<Partial<Record<InputRole, SuppliedInput>>> => {
      const fasta = answer[role];
      if (fasta === undefined) return {};
      // The program that searches is the file's, which can read other letters than the form's (a BLASTX file in a TBLASTX form).
      const reader = { ...this.readerOf(role), program: searches };
      const file = new File([fasta], strategy.file.name);
      const { sourceId, name, size } = await this.deps.data.addSource(file, reader, undefined, undefined, true);
      held.push(sourceId);
      this.refs.set(holder, held);
      const base = await this.deps.data.indexSource(sourceId, reader);
      const source: DraftSource = {
        key: `strategy-${role}`,
        origin: 'strategy',
        name,
        size,
        file,
        inMemory: true,
        sourceId,
        status: 'ready',
        base,
        parser: fastaParser(programById(searches), role),
        excluded: [],
        excludedKeys: EMPTY_EXCLUDED_KEYS,
      };
      return { [role]: { source, titles: await firstTitles(fasta) } };
    };
    let supply: StrategySupply;
    try {
      const inputs = { ...(await read('query')), ...(await read('subject')) };
      if (this.generations.get('validate') !== generation) return;
      supply = Object.freeze({ file: strategy.file, key, ...(imported === undefined ? {} : { program: imported }), ...inputs, ...(queryRange === undefined ? {} : { queryRange }), databases, refused });
      this.setSupply(supply);
    } finally {
      this.refs.release(holder);
    }
    this.showSubjectOf(supply);
  }

  /** What a search strategy file supplies has become known, or the form has no such file any more: its sequences are read as the search does. */
  private setSupply(supply: StrategySupply | undefined): void {
    if (supply?.file !== this.databaseShown) this.leaveShownDatabase();
    if (this.state.get().supply !== supply) this.set({ supply });
    this.readAsInForce();
  }

  /** The Subject goes back from the database that a file named which the form no longer has, unless the user has gone on there. */
  private leaveShownDatabase(): void {
    const { databaseShown: file } = this;
    const { database, subjectSource } = this.state.get();
    this.databaseShown = undefined;
    if (file === undefined || database.discovery !== undefined || database.scanning !== undefined || subjectSource === 'fasta') return;
    this.set({ subjectSource: 'fasta' });
    // It is shown again where the file comes back: its program is opened again, or its option typed again.
    this.strategiesToShow.add(file);
    this.scheduleValidation();
  }

  /**
   * Shows the database that the file names: in the files chosen, where the user selected none of them; and an empty Subject goes to
   * Database once, when the user has chosen the file, since the database's folder or files are chosen there.
   */
  private showSubjectOf(supply: StrategySupply): void {
    const first = this.strategiesToShow.delete(supply.file);
    if (first && supply.databases.length > 0 && this.state.get().subjectSource === 'fasta' && this.giver('subject') === undefined) {
      this.setSubjectSource('database');
      this.databaseShown = supply.file;
    }
    const { database, program } = this.state.get();
    const { subject: kind } = programById(program);
    const selected = selectionOf(database.discovery, database.picked, kind, databaseOf(supply));
    if (selected === undefined || selected === database.selected || selected !== databaseOf(supply)) return;
    const next = Object.freeze({ ...database, selected });
    if (this.state.get().subjectSource === 'database') this.rememberDb('subject', next);
    this.set({ database: next });
    this.scheduleValidation();
  }

  /** Validates the draft; `failed`: why LOSAT could not answer the validation that this one waited for. Gives the same for the next one. */
  private async validate(failed: UnavailableError | undefined): Promise<UnavailableError | undefined> {
    const generation = this.generations.get('validate');
    const extraKey = this.extraKey();
    const state = this.state.get();
    const { program } = state;
    // A database that its option's list cannot carry (-db, -filtering_db): the argv asked about leaves its name out
    // (`argvDatabaseName`; no writer writes a list that the command line cannot read back), and the check says why unless
    // the words print help or the version, which read no database, as in the tool tabs and on the command line (NCBI
    // BLAST+ 2.17.0 prints its help for `blastn -db 'q"d/ndb' -help`; line WW, WW4d R2).
    const refusal = databaseNameRefusal(state);
    let argv: readonly string[];
    try {
      argv = this.currentArgv();
    } catch (error) {
      // No argv, so no start of one: the -conffile row goes with the words that named the file, and the words print nothing.
      if (extraKey !== undefined) this.noteStart(extraKey, null);
      this.set({ validation: { state: 'invalid', message: failureText(error).message }, start: undefined });
      // The words are what is wrong; what the file supplies does not depend on them.
      const strategy = this.strategyFile(program);
      if (strategy === undefined) this.setSupply(undefined);
      else if (failed === undefined) await this.readSupply(strategy).catch(() => undefined);
      return failed;
    }
    this.set({ validation: { state: 'checking' } });
    let unavailable: UnavailableError | undefined;
    let validation: Validation;
    let start: StartInfo | undefined;
    let registry: ChosenFile | undefined;
    let strategy: ChosenFile | undefined;
    // The reader settings of the argv's run, where the engine read them.
    let dataLoaders: boolean | undefined;
    let parseDeflines: boolean | undefined;
    // Whether the engine answered (its start did), whatever the verdict.
    let answered = false;
    try {
      // NCBI's application start first (line RG E1w-3b): the name of the registry file that the argv
      // reads, under which the chosen file is checked. An argv that it cannot start (a program that
      // ABI v2 does not run) has the engine's message, as validate gives it.
      // The answer that `askStart` asked for the same argv, if it did: one start of the engine per argv.
      if (failed !== undefined) throw failed;
      let started = await this.answers.start(argv);
      // What the search strategy file supplies, which the argv does not name; a run that prints the help or the version reads none.
      strategy = this.strategyFile(program);
      if (strategy === undefined) {
        this.setSupply(undefined);
      } else if (!(started.ok && started.start.prints !== null) && this.generations.get('validate') === generation) {
        await this.readSupply(strategy);
        if (this.generations.get('validate') !== generation) return undefined;
        const without = this.currentArgv();
        if (!isSame(without, argv)) started = await this.answers.start((argv = without));
      }
      answered = true;
      if (extraKey !== undefined) this.noteStart(extraKey, started.ok ? started.start.prints : null);
      // A newer change came meanwhile: its validation follows, and this one reads no file.
      if (this.generations.get('validate') !== generation) return undefined;
      if (refusal !== undefined && !(started.ok && started.start.prints !== null)) {
        validation = { state: 'invalid', message: refusal };
      } else if (!started.ok) {
        validation = { state: 'invalid', message: started.message };
      } else {
        start = started.start;
        registry = this.registryFile(program, start);
        const asked = this.deps.engine.validate(argv, registry, strategy);
        this.conffileRead = this.conffileNow();
        const result = await (registry === undefined ? asked : this.untilNext('conffile', asked));
        // The form has let the file go, and its next validation waits for this one.
        if (result === undefined) return undefined;
        validation = result.ok ? { state: 'ok' } : { state: 'invalid', message: result.message };
        // Also from a refused argv whose registry the engine read (line WQA's D13 round 3, L1): the setting does not depend
        // on the option that it refuses.
        if (result.dataLoaders !== undefined) dataLoaders = result.dataLoaders;
        // Of an argv that ends at its search strategy file, which is not there or is not imported, it says how no input is read.
        const imports = strategyNameOf(state.extra[program]) === undefined || this.supply()?.program !== undefined;
        if (result.parseDeflines !== undefined && imports) parseDeflines = result.parseDeflines;
      }
    } catch (error) {
      // The chosen file changed or went after it was chosen: the browser no longer reads it. Of two, the one that it refuses is named.
      const message = isFileReadError(error) ? await this.untilNext('conffile', this.unreadable(registry, strategy, error)) : failureText(error).message;
      if (message === undefined) return undefined;
      // A part of LOSAT that could not be loaded is not a refusal of the options (line WQA's sweep, D1).
      if (isUnavailable(error)) unavailable = error;
      validation = unavailable !== undefined ? { state: 'unavailable', message } : { state: 'invalid', message };
    }
    if (this.generations.get('validate') !== generation) return unavailable;
    this.validArgv = validation.state === 'ok' ? argv : undefined;
    this.set({ validation, start });
    this.setReaderSettings(dataLoaders, parseDeflines);
    this.prepareEngine();
    if (answered) void this.askOptionsAgain();
    return unavailable;
  }

  /** What the reading of a -conffile file is for: the program, the name that the words give the file, and the file. */
  private conffileNow(): readonly unknown[] {
    const { program, conffiles, extra } = this.state.get();
    return [program, conffileNameOf(extra[program]), conffiles[program]];
  }

  /** The registry file of the argv's `-conffile`: the chosen file under the argv's name (`registryName`); undefined without either. */
  private registryFile(program: ProgramId, start: StartInfo): ChosenFile | undefined {
    const name = registryName(start);
    const file = this.state.get().conffiles[program];
    return name === undefined || file === undefined ? undefined : { name, file };
  }

  /** The search strategy file of the words' `-import_search_strategy`: the chosen file under the name that they give; undefined without either. */
  private strategyFile(program: ProgramId): ChosenFile | undefined {
    const name = strategyNameOf(this.state.get().extra[program]);
    const file = this.state.get().strategies[program];
    return name === undefined || file === undefined ? undefined : { name, file };
  }

  /** What to say of the file, of the two that a validation was given, that the browser no longer reads. */
  private async unreadable(registry: ChosenFile | undefined, strategy: ChosenFile | undefined, error: unknown): Promise<string> {
    const reads = async (file: File): Promise<boolean> => file.slice(0, 1).arrayBuffer().then(() => true, () => false);
    if (registry !== undefined && (strategy === undefined || !(await reads(registry.file)))) {
      return unreadableFile(CONFFILE_FLAG, registry.name, registry.file.name, error);
    }
    return strategy === undefined ? failureText(error).message : unreadableFile(STRATEGY_FLAG, strategy.name, strategy.file.name, error);
  }

  /**
   * Tells the engine that a search like the draft's may come (EngineGateway.prepare), once
   * its conditions are valid and both roles have indexed inputs, so that the engine can
   * start its runtime and compile the code of the search before "Run LOSAT". The size is
   * that of the largest run.
   */
  private prepareEngine(): void {
    const { threads, validation, querySource, queryFile, subjectSource, database } = this.state.get();
    if (this.deps.engine.prepare === undefined || validation.state !== 'ok') return;
    let inputBytes = 0;
    if (querySource !== 'fasta') {
      if (queryFile.file === undefined) return;
      inputBytes += queryFile.file.size;
    } else {
      const queryGroups = this.inputGroups('query');
      if (queryGroups.length === 0) return;
      inputBytes += Math.max(...queryGroups.map((sources) => sources.reduce((sum, source) => sum + source.size, 0)));
    }
    if (subjectSource === 'database') {
      if (database.discovery === undefined || database.selected === undefined) return;
      inputBytes += database.discovery.totalBytes;
    } else {
      const subjectGroups = this.inputGroups('subject');
      if (subjectGroups.length === 0) return;
      inputBytes += Math.max(...subjectGroups.map((sources) => sources.reduce((sum, source) => sum + source.size, 0)));
    }
    this.deps.engine.prepare({ requestedThreads: threads, inputBytes, ...(this.validArgv === undefined ? {} : { argv: this.validArgv }) });
  }

  // --- helpers ----------------------------------------------------------------------------

  private debounce(name: string, work: () => void, delay = this.deps.debounceMs ?? 300): void {
    const timer = this.timers.get(name);
    if (timer !== undefined) clearTimeout(timer);
    this.workers.set(name, work);
    this.timers.set(
      name,
      setTimeout(() => {
        this.timers.delete(name);
        this.runTimer(name);
      }, delay),
    );
  }

  private runTimer(name: string): void {
    const work = this.workers.get(name);
    this.workers.delete(name);
    work?.();
  }

  private cancelTask(name: string): void {
    const timer = this.timers.get(name);
    if (timer !== undefined) clearTimeout(timer);
    this.timers.delete(name);
    this.workers.delete(name);
    this.nextGeneration(name);
  }

  private nextGeneration(task: string): number {
    const generation = (this.generations.get(task) ?? 0) + 1;
    this.generations.set(task, generation);
    this.reads.get(task)?.abort();
    this.reads.delete(task);
    return generation;
  }

  /** Keeps `work` until it ends. `input` is what it reads (`inputTasks`): only a search that takes that input waits for it. */
  private track(work: Promise<unknown>, input?: string): void {
    this.pending.set(work, input);
    const done = () => this.pending.delete(work);
    work.then(done, done);
  }

  /** The reading of a database's folder or files, or of a search strategy file: the input's task (`untilNext`). */
  private trackRead(task: string, work: Promise<void>): Promise<void> {
    const read = this.untilNext(task, work);
    this.track(read, task);
    return read;
  }

  /**
   * Settles with `work`, the reading of a file for `task`, or once the task begins anew (`nextGeneration`): a disk that does not
   * answer never ends the reading, and nothing waits for a file that the form has let go. Undefined then.
   */
  private async untilNext<T>(task: string, work: Promise<T>): Promise<T | undefined> {
    const stop = new AbortController();
    this.reads.set(task, stop);
    try {
      return await untilAborted(work, stop.signal);
    } catch (error) {
      if (!stop.signal.aborted) throw error;
      return undefined;
    } finally {
      if (this.reads.get(task) === stop) this.reads.delete(task);
    }
  }

  /** Settles once no database or search strategy file that `takes` names is being read; rejects with the reason of `signal` before. */
  private async filesRead(takes: Omit<Taken, 'fasta'>, signal: AbortSignal | undefined): Promise<void> {
    const tasks = inputTasks({ ...takes, fasta: [] });
    const reads = () => [...this.pending].flatMap(([work, input]) => (input !== undefined && tasks.includes(input) ? [work] : []));
    while (reads().length > 0) await untilAborted(Promise.allSettled(reads()), signal);
  }

  private role(role: InputRole): RoleDraft {
    return this.state.get()[role];
  }

  private updateRole(role: InputRole, change: (draft: RoleDraft) => RoleDraft): void {
    this.set(role === 'query' ? { query: change(this.role(role)) } : { subject: change(this.role(role)) });
  }

  /** Changes a source; one that is no longer read keeps no share read (`readPercent`). */
  private updateSource(role: InputRole, key: string, change: (source: DraftSource) => DraftSource): void {
    this.updateRole(role, (draft) => ({
      ...draft,
      sources: draft.sources.map((source) => {
        if (source.key !== key) return source;
        const next = change(source);
        return next.status === 'indexing' ? next : withoutReadPercent(next);
      }),
    }));
  }

  /** Changes the state; a key given as undefined is removed. */
  private set(change: { readonly [K in keyof DraftState]?: DraftState[K] | undefined }): void {
    const next = { ...this.state.get(), ...change };
    for (const key of Object.keys(change) as Array<keyof DraftState>) {
      if (change[key] === undefined) delete next[key];
    }
    const state = afterChange(this.state.get(), next as DraftState, {
      questions: (each) => this.questions(each),
      waits: (each) => ROLES.map((role) => this.accessionProblem(role, each)),
    });
    // Before the listeners, which may change the state again.
    this.holdFormSources(state);
    this.state.set(state);
  }

  /** Holds the sources that the form shows; one it no longer shows goes, with the draft's caches of it. */
  private holdFormSources(state: DraftState): void {
    for (const [key, { stop }] of this.markings) {
      if (state.subject.sources.some((source) => source.key === key)) continue;
      this.markings.delete(key);
      stop.abort();
    }
    const shown = new Set<string>();
    for (const role of ROLES) {
      for (const source of state[role].sources) if (source.sourceId !== undefined) shown.add(source.sourceId);
      const supplied = state.supply?.[role]?.source.sourceId;
      if (supplied !== undefined) shown.add(supplied);
    }
    if (shown.size === this.formSources.size && [...shown].every((sourceId) => this.formSources.has(sourceId))) return;
    for (const sourceId of this.formSources) if (!shown.has(sourceId)) this.forget(sourceId);
    this.formSources = shown;
    this.refs.set('draft', shown);
  }

  private noteRevision(sourceId: string, revisionId: string): void {
    // A source that the form no longer shows keeps nothing in the caches.
    if (!this.formSources.has(sourceId)) return;
    let revisions = this.sourceRevisions.get(sourceId);
    if (revisions === undefined) this.sourceRevisions.set(sourceId, (revisions = new Set()));
    revisions.add(revisionId);
  }

  /** Drops the verdicts and the selections of a source's revisions. */
  private forget(sourceId: string): void {
    const revisions = this.sourceRevisions.get(sourceId);
    this.sourceRevisions.delete(sourceId);
    if (revisions === undefined) return;
    for (const key of [...this.verdicts.keys()]) {
      if (revisions.has(key.slice(key.lastIndexOf('|') + 1))) this.verdicts.delete(key);
    }
    for (const key of [...this.revisions.keys()]) {
      if (revisions.has(key.slice(0, key.indexOf('|')))) this.revisions.delete(key);
    }
  }
}

/** The draft without its fetch's state, and with `groups` also without the groups that have come. */
function withoutFetch(draft: RoleDraft, groups = false): RoleDraft {
  const next = { ...draft };
  delete (next as { fetch?: unknown }).fetch;
  if (groups) delete (next as { fetched?: unknown }).fetched;
  return next;
}

/** Why a fetch brought no record, for the line under the box. */
function fetchProblem(result: Exclude<FetchResult, { ok: true }>, source: FetchSourceId, kind: SequenceKind, accession: string): string {
  const label = sourceLabel(source);
  switch (result.reason) {
    case 'not-found':
      return `${label} has no ${kind} record ${accession}.`;
    case 'too-large':
      return `${accession} makes the fetched text larger than ${withUnit(FETCH_BYTE_LIMIT / 1_000_000, 'MB')}: download it from ${label} and open it with "Open FASTA files…".`;
    case 'unreachable':
      return `${label} could not be reached (${result.detail}).`;
    case 'refused':
      return result.status === 429
        ? `${label} asks to wait (too many requests): fetch again in a moment.`
        : `${label} answered HTTP ${result.status} for ${accession}.`;
  }
}

/** A copy in memory of a chosen file, and what tells it. */
interface FileCopy {
  readonly copy: File;
  readonly mark: FileMark;
}

/** A reading for the marks of a file (`SearchDraft.markFile`). */
interface Marking {
  /** `DataGateway.fileAsRead`'s. */
  readonly blocks: Promise<FileBlocks | undefined>;
  readonly stop: AbortController;
  ended: boolean;
}

/** A named file of a validation: the File chosen for `-conffile` or `-import_search_strategy`, under the argv's name. */
interface ChosenFile extends RegistryFile {
  readonly file: File;
}

/** The pick of a database read from files: its discovery, the selected database and whether a makeblastdb run made it. */
function databasePick(discovery: BlastDbDiscovery, selected: string | undefined, options: DatabaseFilesOptions): DatabasePickDraft {
  return Object.freeze({
    discovery,
    ...(selected === undefined ? {} : { selected }),
    ...(options.madeBy === undefined ? {} : { madeBy: options.madeBy }),
  });
}

/**
 * The database of the files chosen that the Subject searches: the one that the user selected (`picked`), else the one that the search
 * strategy file names (`named`), else the first (`defaultDatabase`).
 */
function selectionOf(discovery: BlastDbDiscovery | undefined, picked: SubjectDatabaseDraft['picked'], kind: SequenceKind, named?: string): string | undefined {
  const matches = matchingDatabases(discovery, kind);
  const own = [picked?.[kind], named].find((name) => matches.some((db) => db.name === name));
  return own ?? defaultDatabase(matches)?.name;
}

/** What the search strategy file that the form has now supplies (`SearchDraft.supply`). */
function supplyOf({ program, supply, strategies, extra }: DraftState): StrategySupply | undefined {
  return supply !== undefined && supply.file === strategies[program] && strategyNameOf(extra[program]) !== undefined ? supply : undefined;
}

/**
 * The program of the search strategy file, which is the one that searches; until the engine has read the file, that of the run which
 * "Edit Search" put into the form (`editedStrategies`). Undefined where neither tells it.
 */
export function strategyProgram(state: DraftState): ProgramId | undefined {
  const { program, extra, editedStrategies } = state;
  const supply = supplyOf(state);
  if (supply !== undefined) return supply.program;
  return strategyNameOf(extra[program]) === undefined ? undefined : editedStrategies[program]?.program;
}

/** The program that reads the form's sequences, as the search does: the search strategy file's, which can be another than the form's. */
export function readingProgram(state: DraftState): ProgramId {
  return strategyProgram(state) ?? state.program;
}

/** Whether the form can search a database of the kind that the search reads: not with a search strategy file of a program that searches the other kind. */
export function searchesDatabases(state: DraftState): boolean {
  return programById(state.program).subject === programById(readingProgram(state)).subject;
}

/** The statement of a run of what its search strategy file supplies (`RunSnapshot.supplied`). */
function suppliedInputs(roles: readonly InputRole[], program: ProgramId, { queryRange }: StrategySupply): SuppliedInputs {
  return Object.freeze({ roles, program, ...(queryRange === undefined || !roles.includes('query') ? {} : { queryRange }) });
}

/** Re-evaluates the selected subject database when switching to a program with a different subject molecule type. */
function reselectDatabaseForKind(database: SubjectDatabaseDraft, kind: SequenceKind): SubjectDatabaseDraft {
  if (database.discovery === undefined) return database;
  if (database.selected !== undefined && matchingDatabases(database.discovery, kind).some((db) => db.name === database.selected)) return database;
  const nextSelected = selectionOf(database.discovery, database.picked, kind);
  const { selected: _prev, ...rest } = database;
  void _prev;
  return Object.freeze(nextSelected === undefined ? rest : { ...rest, selected: nextSelected });
}

/** The part of a region's key (`regionIdentity`) that its source gives: its bytes and the kind of the reader. */
function regionSource({ key, sourceId, parser }: DraftSource): string {
  return `${key}|${sourceId}|${parser}|`;
}

/** Whether the form holds inputs: a pasted text (accessions too), a FASTA source, or a chosen local database. */
export function holdsInputs(state: DraftState): boolean {
  return (
    ROLES.some((role) => state[role].paste !== '' || state[role].sources.length > 0) ||
    state.queryFile?.file !== undefined ||
    state.database?.discovery !== undefined ||
    state.filteringDb?.discovery !== undefined
  );
}

/** Whether two files have the same bytes. */
function isSameBytes(one: Uint8Array, other: Uint8Array): boolean {
  return one.length === other.length && one.every((byte, at) => byte === other[at]);
}

/**
 * What of the form "Edit Search" of `run` replaces, each part by its identity: another text, file, selection or database is another
 * part. Of a database it is the user's choice: `selected` moves with the search strategy file, too. The page's copy of such a file is
 * the user's file (`disks`), which it can take the place of at any moment.
 */
function inputsOf(state: DraftState, disks: ReadonlyMap<ProgramId, File>, { program, queryFile, database }: RunSnapshot): readonly unknown[] {
  return [
    ...(queryFile === undefined ? fastaOf(state.query) : [state.queryFile.file]),
    ...(database === undefined ? fastaOf(state.subject) : [state.database.discovery, state.database.picked?.nucleotide, state.database.picked?.protein]),
    disks.get(program) ?? state.strategies[program],
  ];
}

/** The same for the FASTA of one role. */
function fastaOf({ paste, sources }: RoleDraft): readonly unknown[] {
  return [paste, sources.length, ...sources.flatMap((source) => [source.file, source.excludedKeys])];
}

const isSame = (a: readonly unknown[], b: readonly unknown[]): boolean => a.length === b.length && a.every((part, i) => part === b[i]);

/**
 * The FASTA of a run as a file under the name that the run shows: the bytes that the run read, without the records that it left
 * out. A run that read a compressed file keeps it inflated, so the file has the name without the suffix that would have it
 * inflated again.
 */
function inputFile({ bytes, name, plainName }: InputSnapshot): File {
  // The data layer gave the bytes in an ArrayBuffer of their own (never a shared one); the File is the browser's, no copy here.
  return new File([bytes as Uint8Array<ArrayBuffer>], plainName ?? name);
}

/** The tasks (`nextGeneration`) that read a database's folder or files, and a search strategy file; those of a FASTA are its role's. */
const SUBJECT_DB_TASK = 'subject-db';
const FILTERING_DB_TASK = 'filtering-db';
const strategyTask = (program: ProgramId): string => `strategy:${program}`;

/** Which inputs of the form a search takes. */
interface Taken {
  readonly program: ProgramId;
  /** The roles whose FASTA it reads. */
  readonly fasta: readonly InputRole[];
  readonly database: boolean;
  readonly filteringDb: boolean;
  readonly strategy: boolean;
}

/** What the next search takes of the form. An input that the form keeps beside these (a database under FASTA sequences) is not waited for. */
function taken({ program, querySource, subjectSource, values, extra }: DraftState): Taken {
  const repeats = program === 'blastn' ? values.blastn[FILTERING_DB_FLAG] : undefined;
  return {
    program,
    fasta: ROLES.filter((role) => (role === 'query' ? querySource : subjectSource) === 'fasta'),
    database: subjectSource === 'database',
    filteringDb: repeats !== undefined && repeats !== '',
    strategy: strategyNameOf(extra[program]) !== undefined,
  };
}

/**
 * The names under which the readings of these inputs are kept (`track`): the one answer to what a search waits for, for "Run LOSAT",
 * "Edit Search" and "Load settings". A wait belongs to an input that the search takes, and ends with the reading when the form
 * lets the input go (`untilNext`): a file on a disk that does not answer holds nothing else.
 */
function inputTasks({ program, fasta, database, filteringDb, strategy }: Taken): readonly string[] {
  return [
    ...fasta,
    ...(database ? [SUBJECT_DB_TASK] : []),
    ...(filteringDb ? [FILTERING_DB_TASK] : []),
    ...(strategy ? [strategyTask(program)] : []),
  ];
}

/** The user's files that `sources` were read from; the page holds the others. */
const filesOnDisk = (sources: readonly DraftSource[]): readonly File[] =>
  sources.filter(({ origin, inMemory }) => origin === 'file' && inMemory !== true).map(({ file }) => file);

/**
 * The readings of the user's files that one "Edit Search" waits for (until `signal`), and the one rule of how long: what a slow disk
 * needs for the bytes that one reading reads (`editLimit`). A file that took longer, as on a share that does not answer, is not
 * waited for a second time, and one that the form lets go (`hasFile`) is not waited for any more.
 */
class TimedReads {
  private readonly late = new Set<File>();
  private readonly asked = new Set<File>();

  constructor(
    private readonly signal: AbortSignal,
    private readonly form: Pick<Store<DraftState>, 'subscribe'>,
    private readonly hasFile: (file: File) => boolean,
  ) {}

  /**
   * Asks each of several files for a byte, all at once, before they are read together or one after another: those on a share that does
   * not answer take one limit then, not one each. One file is not asked: its reading tells it.
   */
  async ask(files: readonly File[]): Promise<void> {
    const asked = files.length < 2 ? [] : files.filter((file) => !this.asked.has(file) && this.hasFile(file));
    for (const file of asked) this.asked.add(file);
    await Promise.all(asked.map((file) => ifReadable(() => this.read([file], () => file.slice(0, 1).arrayBuffer(), 1))));
  }

  /**
   * What `read` gives, which reads `bytes` of `files`, all of each once: `late` where that takes too long. Rejects as `read`, where
   * the form lets one of the files go, and once `signal` is given.
   */
  async read<T>(files: readonly File[], read: (signal: AbortSignal) => Promise<T>, bytes = files.reduce((sum, { size }) => sum + size, 0)): Promise<T | 'late'> {
    this.signal.throwIfAborted();
    if (files.length === 0) return untilAborted(read(this.signal), this.signal);
    if (files.some((file) => this.late.has(file))) return 'late';
    const limit = editLimit(bytes);
    const letGo = new AbortController();
    const held = files.filter(this.hasFile);
    const stop = this.form.subscribe(() => {
      if (!held.every(this.hasFile)) letGo.abort(new Error('the form let the file go'));
    });
    const ends = firstOf(firstOf(this.signal, letGo.signal), limit);
    try {
      return await untilAborted(read(ends), ends);
    } catch (error) {
      if (!limit.aborted || this.signal.aborted || letGo.signal.aborted) throw error;
      if (files.length === 1) this.late.add(files[0]!);
      return 'late';
    } finally {
      stop();
    }
  }
}

/** What `read` gives; undefined where the input cannot be read. A part of LOSAT that failed says nothing about the input: rejects. */
async function ifReadable<T>(read: () => Promise<T>): Promise<T | undefined> {
  try {
    return await read();
  } catch (error) {
    if (isUnavailable(error)) throw error;
    return undefined;
  }
}

/** The source under each reader that has read it, the form's own first, with the records that are left out of it. */
function readings(source: DraftSource): readonly DraftSource[] {
  const others = Object.values(source.tables ?? {}).map(({ base }) => ({
    ...source,
    parser: base.parser,
    base,
    excluded: excludedIndicesFor(base.records, source.excludedKeys),
  }));
  return source.base === undefined ? others : [source, ...others];
}

/**
 * The source as the reader `parser` reads it. Where that reader has not read it, its reading by the other one does if a search
 * reads the same of both: no record is left out, and it is `alone` or read to its end.
 */
function readBy(source: DraftSource, parser: FastaParserKind, alone: boolean): DraftSource | undefined {
  const own = readings(source).find(({ base }) => base!.parser === parser);
  if (own !== undefined) return own;
  return source.status === 'ready' && source.excludedKeys.size === 0 && (alone || !endsInput(source.base)) ? source : undefined;
}

/** The lengths of the records of a source that are not left out, in order. */
function includedLengths(source: DraftSource): Float64Array {
  const { records } = source.base!;
  const lengths = new Float64Array(includedCountOf(source));
  let at = 0;
  forEachIncluded(records, source.excluded, (i) => (lengths[at++] = records.lengths[i]!));
  return lengths;
}

/** The bytes that a run reads of a source: the whole file, or its records that are not left out and what the reader's error ends it with. */
function sizeRead(source: DraftSource): number {
  if (source.excluded.length === 0) return source.size;
  const stop = source.base?.readerError?.offset ?? source.size;
  let size = source.size - stop;
  const { records } = source.base!;
  forEachIncluded(records, source.excluded, (i) => (size += records.endOffsets[i]! - records.headerOffsets[i]!));
  return size;
}

/**
 * What of a pasted or fetched text none of `inputs` has, as the question names it: its records, also those that are left out,
 * as the text is nowhere else. Nothing where they have all of it.
 */
async function unsearchedText(source: DraftSource, inputs: readonly InputSnapshot[]): Promise<readonly string[]> {
  const text = new Uint8Array(await source.file.arrayBuffer());
  const table = readings(source)[0]?.base;
  const records: Uint8Array[] = [];
  if (table !== undefined) {
    const { count, headerOffsets, endOffsets } = table.records;
    for (let i = 0; i < count; i++) records.push(text.subarray(headerOffsets[i]!, endOffsets[i]!));
  }
  let left = [...records, ...(table?.readerError === undefined ? [] : [text.subarray(table.readerError.offset)])];
  for (const { bytes } of inputs) {
    const [whole, ...held] = recordsWithin(bytes, [text, ...left]);
    if (whole) return [];
    left = left.filter((_, i) => !held[i]);
    if (left.length === 0 && records.length > 0) return [];
  }
  return [records.length === 0 ? 'pasted text' : counted(left.length, 'pasted sequence')];
}

function unsearchedDatabase({ database: pick }: DraftState, runs: readonly RunSnapshot[]): readonly string[] {
  // One that a makeblastdb run made is still that run's.
  if (pick.discovery === undefined || pick.selected === undefined || pick.madeBy !== undefined) return [];
  return runs.some(({ database }) => database !== undefined && isRunDatabase(pick, database)) ? [] : [`database ${pick.selected}`];
}

/** What the form has chosen for the options that take a file or a database, by option; none for an option that has none. */
export function chosenFor({ program, values, files, conffiles, strategies, querySource, queryFile, database, filteringDb }: DraftState): Readonly<Record<string, unknown>> {
  return {
    ...files[program],
    [WINDOW_MASKER_TAXID_FLAG]: parseTaxid(String(values[program][WINDOW_MASKER_TAXID_FLAG] ?? '')),
    ...database.filterFiles,
    [CONFFILE_FLAG]: conffiles[program],
    [STRATEGY_FLAG]: strategies[program],
    ...(querySource === 'fasta' ? {} : { [querySource === 'pssm' ? '-in_pssm' : '-in_msa']: queryFile.file }),
    [DB_FLAG]: database.selected === undefined ? undefined : database.discovery,
    [FILTERING_DB_FLAG]: filteringDb.selected === undefined ? undefined : filteringDb.discovery,
  };
}

/** The options that got a file, a database or a taxonomy ID between two states of the form, or another one. */
export function givenOptions(before: DraftState, now: DraftState): readonly string[] {
  const had = chosenFor(before);
  return Object.entries(chosenFor(now)).flatMap(([option, chosen]) => (chosen !== undefined && chosen !== had[option] ? [option] : []));
}

/** Whether the form has the PSSM, the alignment or the database of a role, or searches FASTA for it. */
export function hasInput({ querySource, queryFile, subjectSource, database }: DraftState, role: InputRole): boolean {
  return role === 'query' ? querySource === 'fasta' || queryFile.file !== undefined : subjectSource === 'fasta' || database.selected !== undefined;
}

/**
 * Whether the form has options, words in Additional options or a Job Title that differ from those of a new form, in any
 * program; of a program that is not shown, any value set counts, as the draft's state has no defaults of it.
 */
export function holdsOptions(state: DraftState): boolean {
  const { program, description, values, extra, title, threads, queryFile, database } = state;
  return (
    title.trim() !== '' ||
    threads !== 'auto' ||
    queryFile.msaMasterIdx.trim() !== '' ||
    queryFile.ignoreMsaMaster ||
    Object.keys({ ...database.filterValues, ...database.filterFiles, ...database.filterFilesAsked }).length > 0 ||
    PROGRAMS.some((each) => extra[each.id].trim() !== '' || changedFields(each, values[each.id], each.id === program ? description?.parameters : undefined) > 0)
  );
}

/** The source without the share read (`DraftSource.readPercent`). */
function withoutReadPercent(source: DraftSource): DraftSource {
  if (source.readPercent === undefined) return source;
  const next = { ...source };
  delete (next as { readPercent?: unknown }).readPercent;
  return next;
}

/** The number of included records of a ready source. */
export function includedCountOf(source: DraftSource): number {
  return source.base === undefined ? 0 : includedCount(source.base.records, source.excluded);
}

/** The `n`-th (from 0) included record of a ready source, if it has one. */
export function includedRecordOf(source: DraftSource, n: number): DatasetRecord | undefined {
  if (source.base === undefined) return undefined;
  const index = includedIndex(source.base.records, source.excluded, n);
  return index === undefined ? undefined : tableRecord(source.base.records, index);
}

/** Whether the source has records and none of them is included. */
function isLeftOut(source: DraftSource): boolean {
  return includedCountOf(source) === 0 && (source.base?.records.count ?? 0) > 0;
}

/**
 * The sources whose records a Combined run reads, in order: those with included records or the
 * reader's error, up to the first with the error, which ends the run's input
 * (`DataService.assembleRunInput`, line WQA's D10, 2026-11-19).
 */
function combinedSources(sources: readonly DraftSource[]): readonly DraftSource[] {
  return readSources(sources.filter((source) => source.status === 'ready')).filter(
    (source) => includedCountOf(source) > 0 || endsInput(source.base),
  );
}

/** What a source takes from the data layer's source of its file: a compressed file's name and size once decompressed. */
function addedFields(ref: SourceRef): Pick<DraftSource, 'name' | 'size' | 'inflatedFrom'> {
  return { name: ref.name, size: ref.size, ...(ref.inflatedFrom === undefined ? {} : { inflatedFrom: ref.inflatedFrom }) };
}

/**
 * The sources that a run's input reads, in order: up to and with the first whose reading ends with the reader's error, which
 * ends the input, the engine reading no record after it (`DataService.assembleRunInput`, line WQA's D10, 2026-11-19). The one
 * place in the draft that cuts a list of sources there: the readiness of a source after it (combinedSources), the name of the
 * input (inputName) and the words that say what it is made of (fromOf, line WQA's D22) take their sources from it, so that the name
 * and the words name what the bytes hold. `sourcesBefore` and `queryEndBefore` ask the same question of one source, with
 * `endsInput`, the one test of it (domain/dataset.ts). `DataService.assembleRunInput` is the data layer's own reading of the same
 * revisions: it needs the error's offset to keep the bytes after the records, and it is outside the draft (a layer, and held by
 * D17), so it tests the same field there.
 */
function readSources(sources: readonly DraftSource[]): readonly DraftSource[] {
  const stop = sources.findIndex((source) => endsInput(source.base));
  return stop < 0 ? sources : sources.slice(0, stop + 1);
}

/** Whether what a run reads of a source starts without a defline (review M2, 2026-11-20). */
function startsWithoutDefline(source: DraftSource): boolean {
  const first = includedRecordOf(source, 0);
  return first !== undefined ? first.sequence_offset === 0 : source.base?.readerError?.defline === false;
}

/**
 * Whether `source` starts without a defline after a source whose records a Combined input of
 * `sources` reads: the record before it would read its first line, so no run takes it
 * (`SearchDraft`'s readiness; review M2, 2026-11-20), and its card says only that (review L-c).
 */
export function cannotFollow(sources: readonly DraftSource[], source: DraftSource): boolean {
  return combinedSources(sources).findIndex((s) => s.key === source.key) > 0 && startsWithoutDefline(source);
}

/** What a source that cannot follow another input starts with (`cannotFollow`), after its name. */
export function cannotFollowText(source: DraftSource): string {
  return includedCountOf(source) > 0
    ? 'starts with a sequence without a defline (">"), which cannot follow another input.'
    : 'starts with a line that is not a defline (">"), which cannot follow another input. Correct that line or remove this input.';
}

/**
 * The source before `source` whose reader's error ends a Combined query input, after which the run
 * reads nothing (`DataService.assembleRunInput`): `source` is not searched (review L2, 2026-11-20). A
 * source that cannot follow another input ends no run: no run starts (review L-c, 2026-11-20).
 */
export function queryEndBefore(sources: readonly DraftSource[], source: DraftSource): DraftSource | undefined {
  for (const before of sources) {
    if (before.key === source.key) return undefined;
    if (before.status === 'ready' && endsInput(before.base) && !cannotFollow(sources, before)) return before;
  }
  return undefined;
}

/**
 * Why what runs take of a source that is read holds no residue, if it holds none: `none`, the input has
 * no residue at all (an empty file, white space only, deflines alone); `excluded`, it has records with
 * residues, but they are left out and the records included have none. The engine reads such an input,
 * as NCBI's reader does, and runs search it as the command line does: it adds nothing to the search,
 * and NCBI BLAST+ 2.17.0 warns of it or ends the run with an error, by role, program and the other
 * inputs (an empty subject alone: `Empty CBlastQueryVector`; a lone subject record without residues:
 * `The average subject length is too short` in BLASTN and TBLASTX, a warning in the others; an empty
 * query alone: `Query is Empty!`, a warning; a lone query record without residues: `Sequence contains
 * no data`, an error). So its card shows no "Accepted" mark (line WQA's sweep, D4, 2026-11-19; D4
 * review). Undefined for a source with an included record that has residues, and for one whose
 * records are all left out: runs leave it out.
 */
export function noSequenceOf(source: DraftSource): 'none' | 'excluded' | undefined {
  if (source.status !== 'ready' || source.base === undefined) return undefined;
  const { records } = source.base;
  if (records.count === 0) return 'none';
  if (includedCountOf(source) === 0 || includesLetters(records, source.excluded)) return undefined;
  return hasLetters(records) ? 'excluded' : 'none';
}

/**
 * The Subject FASTA that `Make database` offers to make a BLAST database of, if it offers one: the subject is FASTA and every
 * input shows the engine's "Accepted" (the card's mark: checked, no reader's error, residues to search, and in Combined none that
 * cannot follow another input), one input, or several in Combined, which one search's `-subject` reads as one (in Separate each
 * input is a search of its own, which one database cannot be). No size rule: every accepted subject gets it, and so does a
 * single input that is too large to be searched as FASTA, which makeblastdb reads as the user gave it (or as its records left
 * in), unless it starts as another format or with a byte order mark, which makeblastdb refuses. None where the form could not
 * search the database (`searchesDatabases`).
 */
export function subjectForDatabase(state: DraftState): SubjectForDatabase | undefined {
  const { sources, mode } = state.subject;
  if (state.subjectSource !== 'fasta' || !searchesDatabases(state) || sources.length === 0 || (mode === 'separate' && sources.length > 1)) return undefined;
  if (sources.length === 1 && sources[0]!.tooLarge === true) {
    if (sources[0]!.lead !== undefined) return undefined;
    return { kind: programById(state.program).subject, sources: [{ key: sources[0]!.key, excludedKeys: sources[0]!.excludedKeys }] };
  }
  const accepted = (source: DraftSource): boolean =>
    source.status === 'ready' &&
    source.sourceId !== undefined &&
    source.base !== undefined &&
    ((source.check?.state === 'ok' && source.check.readerError === undefined) ||
      (sources.length === 1 && source.lead === undefined && source.check?.state === 'error' && source.check.tooLarge === true)) &&
    noSequenceOf(source) === undefined &&
    !(mode === 'combined' && cannotFollow(sources, source));
  if (!sources.every(accepted) || !sources.some((source) => source.base !== undefined && includesLetters(source.base.records, source.excluded))) return undefined;
  return {
    kind: programById(state.program).subject,
    sources: sources.map((source) => ({
      key: source.key,
      sourceId: source.sourceId!,
      excludedKeys: source.excludedKeys,
    })),
  };
}

/**
 * Whether the form still has `subject`, as `subjectForDatabase` gave it. An input that is only being read or checked again, as
 * after a change to another program of the kind, cannot be made into a database for that moment, and is still there.
 */
export function hasSubject(state: DraftState, subject: SubjectForDatabase): boolean {
  const now = subjectForDatabase(state);
  if (now !== undefined) return sameSubject(now, subject);
  const { sources, mode } = state.subject;
  if (state.subjectSource !== 'fasta' || !searchesDatabases(state) || (mode === 'separate' && sources.length > 1)) return false;
  const isRead = ({ status, check }: DraftSource) => status === 'indexing' || (status === 'ready' && (check === undefined || check.state === 'pending'));
  return sources.some(isRead) && sameSubject({ kind: programById(state.program).subject, sources }, subject);
}

/** Whether two subjects of `subjectForDatabase` are the same: the molecule type, and the same inputs and records left out. */
export function sameSubject(a: SubjectForDatabase, b: SubjectForDatabase): boolean {
  if (a === b) return true;
  if (a.kind !== b.kind || a.sources.length !== b.sources.length) return false;
  return a.sources.every((source, i) => {
    const other = b.sources[i]!;
    // An edited text has the key of the one before; the file of a card stays its own, also while it has no source.
    const noSource = source.sourceId === undefined || other.sourceId === undefined;
    const isSource = source.sourceId === other.sourceId || (noSource && source.key !== PASTE_KEY);
    const [left, leftToo] = [source.excludedKeys, other.excludedKeys];
    return source.key === other.key && isSource && left.size === leftToo.size && [...left].every((key) => leftToo.has(key));
  });
}

/** What stands in the way of a run whose input `where` is too large (`message`: why, and what to do). */
function tooLargeProblem(where: string, message: string): { readonly message: string; readonly short: string } {
  return { message: `${where}: ${message}`, short: `${where} is too large to search as FASTA.` };
}

/** Whether the sources are one file of the user's, with every record in: the bytes of the run's input are the file's own. */
function isFileAsGiven(sources: readonly DraftSource[]): boolean {
  // Of the sources that the run reads: a Combined input whose first file ends with the reader's error is that file.
  const read = readSources(sources);
  return read.length === 1 && read[0]!.origin === 'file' && read[0]!.excluded.length === 0;
}

/**
 * What an input made of `sources` is made of, for the run's snapshot; undefined where it is the user's file as given. Only the
 * sources that the run reads (readSources), and of the records left out the first few IDs and their number: a file with a
 * million records and ten kept has a million left out, which the page names three of.
 */
function fromOf(sources: readonly DraftSource[]): readonly InputPart[] | undefined {
  if (isFileAsGiven(sources)) return undefined;
  return readSources(sources).map((source) => ({
    // The user's file by its own name (a compressed file by the name that the user gave), pasted text as such.
    name: source.origin === 'paste' ? 'pasted text' : source.origin === 'strategy' ? `the search strategy file ${source.file.name}` : source.file.name,
    records: includedCountOf(source),
    leftOut: leftOutIdsOf(source),
    leftOutCount: source.excluded.length,
  }));
}

/**
 * The IDs of the first records that a source leaves out, as the page names them: a record without a title by its place in the
 * file (`record 3`), a record whose ID another record has too by its place (`r1 (#2)`, the number of the card's list).
 */
function leftOutIdsOf(source: DraftSource): readonly string[] {
  const table = source.base?.records;
  if (table === undefined) return [];
  const named = source.excluded.slice(0, MOST_LEFT_OUT_IDS);
  const shared = named.length === 0 ? undefined : duplicateMarks(table);
  return named.map((index) => {
    const id = index < table.count ? recordId(table, index) : '';
    if (id === '') return `record ${index + 1}`;
    return shared![index] === 1 ? `${id} (#${index + 1})` : id;
  });
}

/** "1 accession", "1,200 pasted sequences". */
function counted(count: number, noun: string): string {
  return `${count.toLocaleString('en-US')} ${noun}${count === 1 ? '' : 's'}`;
}

function describeSource(source: DraftSource): string {
  return source.origin === 'paste' ? 'pasted' : `file ${source.name}`;
}

/** The engine's verdict, with the record its message names mapped to the record table. */
function toSourceCheck(check: InputVerdict, source: DraftSource): SourceCheck {
  if (check.ok) {
    const { readerError } = check;
    return { state: 'ok', records: check.records, ...(readerError === undefined ? {} : { readerError }) };
  }
  const match = RECORD_IN_MESSAGE.exec(check.message);
  const record = match === null ? undefined : includedRecordOf(source, Number(match[1]) - 1);
  return { state: 'refused', message: check.message, ...(record === undefined ? {} : { record: record.index }) };
}

/** The first lines of a source, decoded leniently and shortened, for its preview. */
function headText(bytes: Uint8Array): string {
  const text = new TextDecoder('utf-8', { fatal: false }).decode(bytes);
  const lines = text.split(/\r?\n/).slice(0, HEAD_LINES);
  // The last line may be cut by the read, unless the source is shorter than the read.
  return lines.map((line) => (line.length > HEAD_LINE_CHARS ? `${line.slice(0, HEAD_LINE_CHARS)}…` : line)).join('\n');
}

/** Why a repeats database cannot be BLASTN's `-filtering_db`: a name that the option's list cannot carry (`listNameRefusal`). */
function filteringDbRefusal(name: string): string | undefined {
  return listNameRefusal({ flag: FILTERING_DB_FLAG }, name, 'database');
}

/** Why the database chosen cannot be `-db`: a name that the option's list cannot carry (`listNameRefusal`). */
function dbRefusal(state: Pick<DraftState, 'subjectSource' | 'database'>): string | undefined {
  const { subjectSource, database } = state;
  if (subjectSource !== 'database' || database.selected === undefined) return undefined;
  return listNameRefusal({ flag: DB_FLAG }, database.selected, 'database');
}

/**
 * Why a database chosen cannot be written in its option's list (`-db`, then BLASTN's `-filtering_db`): what the check
 * says unless the words print help or the version (line WW, WW4d R2), and what "Run LOSAT" says.
 */
function databaseNameRefusal(state: Pick<DraftState, 'program' | 'values' | 'filteringDb' | 'subjectSource' | 'database'>): string | undefined {
  return dbRefusal(state) ?? repeatsRefusal(state);
}

/**
 * The `-db` name of the argv that the check asks about: the database chosen, or `database` while none is chosen or the
 * one chosen cannot be written (`dbRefusal`; the check then refuses, unless the words print help or the version, whose
 * run reads no database and has no `-db`).
 */
function argvDatabaseName(state: Pick<DraftState, 'subjectSource' | 'database'>): string {
  const selected = state.database.selected;
  return selected === undefined || dbRefusal(state) !== undefined ? 'database' : selected;
}

/**
 * Why the repeats database chosen cannot be the program's `-filtering_db` while the option is on (`filteringDbRefusal`;
 * the option is then written without a database): what the check, the line above "Run LOSAT" and "Run LOSAT" say.
 */
function repeatsRefusal(state: Pick<DraftState, 'program' | 'values' | 'filteringDb'>): string | undefined {
  const { program, values, filteringDb } = state;
  if (values[program][FILTERING_DB_FLAG] !== true || filteringDb.selected === undefined) return undefined;
  return filteringDbRefusal(filteringDb.selected);
}
