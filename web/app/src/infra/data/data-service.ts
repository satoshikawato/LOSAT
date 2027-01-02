// The data layer of one working session (plan §3.1, §5.4, §5.6). It runs inside the Data
// worker (src/infra/data-worker/data-worker.ts), and directly in unit tests. It keeps:
// - the sources: File references, read with `File.slice`, never copied into storage;
// - the record tables (dataset revisions), built with the index scan port;
//   both until `dropSource` (the application's SourceRefs says when no one uses a source);
// - the run registry: staged runs, whose outputs arrive from the engine (openRun's sink, or
//   postRunOutput in the Data worker), the runs of a session file while they are loaded (openSavedRuns), and committed
//   runs. All use the same blocks; the registry, not a move of files, says which runs are committed (plan §2.3).
// The sources and the record tables need no storage, and are used while the session's storage is still opening; the
// runs keep their blocks in that storage once it has opened (DataServiceDeps.session).
import { BLOB_WINDOW_BYTES, BlobRanges, BlobSource, pieceRanges, RunOutputReceiver, UnavailableError, type BlobRange, type BlobReader, type SourceChecker } from 'losat';
import {
  ARCHIVE_STREAM,
  CUSTOM_OUTPUT,
  failureText,
  OUTPUT_FORMATS,
  toError,
  type FastaReader,
  type RecordColumns,
  type OutputPlace,
  type RecordKeys,
  type RunOutput,
  type StoredOutput,
} from 'losat/domain';
import {
  DIAGNOSTICS_STREAM,
  HITS_STREAM,
  parseHitLines,
  parseSubjectScores,
  SUBJECT_SCORES_STREAM,
  type FileInflater,
  type HspRecord,
  type OutputStream,
  type RecordLetterReader,
  type RecordScanner,
  type ScanResponse,
  type RunOutputSink,
  type SubjectScores,
} from 'losat/ports';
import {
  checkRecordIndices,
  copyRecordTable,
  forEachIncluded,
  includedCount,
  kindCode,
  MAX_FASTA_BYTES,
  normalizeExclusion,
  sameReader,
  type DatasetRevision,
  type RecordTable,
  type RevisionSelection,
} from '../../domain/dataset';
import { fastaParser, programById } from '../../domain/programs';
import { estimateKind } from '../../domain/sequence-kind';
import { hspTable, type HspTable } from '../../domain/hsp-table';
import { OUTPUT_BLOCKS, SESSION_STREAMS, storedBytesOf, type SessionBlocks, type SessionStream } from '../../domain/saved-session';
import { subjectTable, type SubjectTable } from '../../domain/subject-values';
import { withUnit } from '../../domain/units';
import { untilAborted } from '../../domain/until-aborted';
import { InputTooLargeError, MEMORY_RESULTS_CAPACITY } from '../../ports/data';
import type {
  ArchiveLoss,
  CleanupState,
  DataGateway,
  InputIndex,
  InputVerdict,
  KeptRun,
  ResidueRead,
  ResultSetRef,
  RunInput,
  SavedRunBlocks,
  SessionFileRef,
  SourceRef,
  StorageInfo,
  StoredResultsCheck,
  StoredToolFile,
  ToolOutputCommand,
  ToolOutputReply,
  ToolOutputsSummary,
} from '../../ports/data';
import { concatBytes } from '../bytes';
import { asStorageFull, isStorageFull, isStorageRemoved, StorageFullError, type BlockStore, type BlockWriter } from './block-store';
import { inflateAndScan, inflateHead, InflatedTooLargeError, inflateToWriter, type Settled } from './inflate';
import { pageError, pageMemory, readRange, withinMemory } from './input-memory';
import { lineEndsBefore, readPieces, readWhole } from './run-input';
import { SourceFile } from './source-file';
import { hasEntryBytes } from './zip-entries';

/** The storage of the working session (session.ts, startDataSession). */
export interface SessionStorage {
  readonly store: BlockStore;
  /** Why the session keeps its data in memory instead of OPFS, in LOSAT's words (session.ts). */
  readonly fallbackReason?: string;
  /** The error behind fallbackReason, "<name>: <message>", for developers (session.ts). */
  readonly fallbackError?: string;
  /** Settles when the removal of abandoned sessions has finished (session.ts). */
  readonly cleanup: Promise<CleanupState>;
}

export interface DataServiceDeps {
  /**
   * The session's storage, or its start while the browser opens it (the Data worker's). The sources and their record
   * tables need none of it and are served before it has opened (the Data worker waits only for the session's lock); the
   * runs, the tool runs, the session files and the storage status use it, and are called only once it has opened
   * (`opened`; DATA_WORKER_NEEDS in the Data worker's methods.ts).
   */
  readonly session: SessionStorage | Promise<SessionStorage>;
  readonly scanner: RecordScanner;
  /** The engine's inflation of a file named `.gz`, `.bz2` or `.zst`, for addSource. */
  readonly inflater: FileInflater;
  /** The engine's reading of an input (`register`), for checkInput. */
  readonly checker: SourceChecker;
  /** The engine's reading of the letters of records, for openResidues. */
  readonly letters: RecordLetterReader;
  /** Lower-case hex SHA-256. */
  readonly digest: (bytes: Uint8Array) => Promise<string>;
  /** A new random token; tokens name blocks, so they never contain input names. */
  readonly newToken: () => string;
  readonly estimate?: () => Promise<{ readonly usage: number; readonly quota: number } | undefined>;
  /** Largest range of a source that a scan reads at once; 8 MiB by default. */
  readonly readChunkBytes?: number;
  /** The synchronous read of a source by a `checker` that reads on this thread; FileReaderSync's by default. */
  readonly readBlob?: BlobReader;
  /** Largest range of a source that a check reads at once and holds; BLOB_WINDOW_BYTES by default. */
  readonly checkPieceBytes?: number;
  /** The most bytes of text of one input; MAX_FASTA_BYTES by default. */
  readonly maxInputBytes?: number;
}

/** What the scan of a compressed source found while it was inflated (addSource), until indexSource takes it. */
interface FirstScan {
  readonly reader: FastaReader;
  readonly scanned: Settled<ScanResponse>;
}

/** A check of an input larger than a window, which runs alone among those (`inTurn`). */
interface Turn {
  /** Whether checkInput asked for it: those go before the early checks that wait. */
  asked: boolean;
  /** Whether it has begun. */
  begun: boolean;
  /** Ends an early check that runs with GAVE_WAY: it waits again, and begins anew in its next turn. */
  giveWay?: () => void;
}
/** Why an early check ended that another source's check, asked for, did not wait for. */
const GAVE_WAY = new Error('the check gave way to one that was asked for');

/** The check of a whole source that begins with its scan (indexSource), until checkInput takes it. */
interface EarlyCheck {
  readonly reader: FastaReader;
  readonly turn: Turn;
  readonly stop: AbortController;
  readonly verdict: Promise<InputVerdict>;
}

/** Block names of a run, tmp/<session-token>/runs/<run-token>/<name> in OPFS: those of a session file (domain/saved-session.ts). */
const BLOCK_NAMES: Readonly<Record<OutputStream, SessionStream>> = {
  ...OUTPUT_BLOCKS,
  [HITS_STREAM]: 'hits',
  [SUBJECT_SCORES_STREAM]: 'scores',
  [DIAGNOSTICS_STREAM]: 'diagnostics',
};
/** The stream of each block of a session file. */
const STREAM_OF = Object.fromEntries(
  Object.entries(BLOCK_NAMES).map(([stream, name]) => [name, Number(stream)]),
) as unknown as Readonly<Record<SessionStream, OutputStream>>;
/** The letters that `nextResidues` gives at a time, about: it gives what it has once it has this many. */
const RESIDUES_PART = 1024 * 1024;
/** The bytes of an input after which it gives the letters that it has, however few: a pass over a large input shows how far it is. */
const RESIDUES_PASS = 8 * 1024 * 1024;
/** Why `nextResidues` gives nothing of a reading that has ended. */
const READING_ENDED = 'this reading of records has ended';
const LF = 0x0a;

/** The bytes of each stream of a run: those of its outputs (`openRun`), the HSP records, the subjects' values and the diagnostics. */
type Lengths = Partial<Record<OutputStream, number>>;

/** What `checkStoredResults` found for a run. */
type StoredOutcome = 'kept' | 'removed' | 'unreadable';

/** How many reads `checkStoredResults` makes at a time. */
export const STORED_CHECK_READS = 16;

interface StagedRun {
  readonly state: 'staged';
  readonly token: string;
  /** The open blocks of the run; `dropArchive` takes the archive's out, so that `commit` and `keepFailedRun` never seal it. */
  readonly writers: Map<OutputStream, BlockWriter>;
  readonly receiver: RunOutputReceiver;
  readonly lengths: Lengths;
  /** The outputs that the engine said failed, with where their errors are (its discards, `clear`): `ResultSetRef.failed`. */
  readonly failed: Map<RunOutput, OutputPlace>;
  /** Why the run's archive is no longer stored (`dropArchive`): `ResultSetRef.archiveLost`. */
  archiveLost: ArchiveLoss | undefined;
  /** HSP records so far: the lines of stream 1 that are not blank, as `readHits` reads them. */
  hitLines: number;
  /** The current line of stream 1 has a character other than white space. */
  hitLineOpen: boolean;
  failure: Error | undefined;
  /** The commit in progress; a second commitRun waits for the same one. */
  commit: Promise<ResultSetRef> | undefined;
  /** A message to the Data worker could not be read while the run was staged (`messageUnread`). */
  unread: boolean;
}

interface CommittedRun {
  readonly state: 'committed';
  readonly token: string;
  readonly lengths: Readonly<Lengths>;
  /** Of a run of a session file: where each stream starts in the one block that has them all (`savedPath`). */
  readonly starts?: Readonly<Lengths>;
}

/** A run of a session file whose blocks arrive (`openSavedRuns`), until `takeSavedRuns` commits it. */
interface LoadingRun {
  readonly state: 'loading';
  readonly token: string;
  readonly blocks: SessionBlocks;
  /** The blocks that the run has, in the order in which they arrive, and which of them the next bytes belong to. */
  readonly streams: readonly SessionStream[];
  next: number;
  /** How many bytes that block has. */
  written: number;
  /**
   * The one stored block of the run, which has the file's blocks one after another. Firefox makes, opens and closes a file of
   * the site's storage in 26 ms, whatever its size: with a file for each block, 30 small runs took 6 to 8 s to open.
   */
  writer: BlockWriter | undefined;
  sealed: boolean;
  /** Settles when the calls so far have ended: a later call, and the removal of the blocks, wait for it. */
  chain: Promise<unknown>;
}

interface StagedToolFile {
  readonly key: string;
  /** Absent until the file's `close` for a file that was opened without a name. */
  name: string | undefined;
  readonly blockName: string;
  readonly writer: BlockWriter;
  length: number;
  closed: boolean;
}

interface StagedToolRun {
  readonly state: 'staged';
  /** The directory of the run's blocks: `tools/<token>`, or `made-<token>` in a search run's (`openToolRun`'s `madeFrom`). */
  readonly prefix: string;
  /** The search run whose archive the run formats (`openToolRun`'s `madeFrom`), whose deletion deletes it; absent for a run of Tools. */
  readonly madeFrom: string | undefined;
  /** The commands of the run, one after another (toolOutput). */
  chain: Promise<unknown>;
  readonly stdout: BlockWriter;
  readonly stderr: BlockWriter;
  stdoutSize: number;
  stderrSize: number;
  readonly files: Map<string, StagedToolFile>;
  /** The keys of the files in the order that their names came (with their `open` or their `close`). */
  readonly fileOrder: string[];
  failure: ToolFailure | undefined;
}

interface CommittedToolFile extends StoredToolFile {
  readonly blockName: string;
}

interface CommittedToolRun {
  readonly state: 'committed';
  readonly prefix: string;
  readonly madeFrom: string | undefined;
  readonly stdoutSize: number;
  readonly stderrSize: number;
  readonly files: ReadonlyMap<string, CommittedToolFile>;
}

const TOOL_FILE_KEY = /^file:(\d+)$/;

export class DataService implements DataGateway {
  private readonly sources = new Map<string, SourceFile>();
  private readonly firstScans = new Map<string, FirstScan>();
  /** The early checks that go on or have a verdict, by source. One that failed is none: checkInput makes the check anew. */
  private readonly earlyChecks = new Map<string, EarlyCheck>();
  private readonly revisions = new Map<string, DatasetRevision>();
  private readonly runs = new Map<string, StagedRun | CommittedRun | LoadingRun>();
  private readonly toolRuns = new Map<string, StagedToolRun | CommittedToolRun>();
  /** The readings of records in progress (`openResidues`). */
  private readonly readings = new Map<string, { readonly parts: AsyncGenerator<Uint8Array, void, void>; readonly stop: AbortController }>();
  private readonly sessionFiles = new Map<string, { readonly prefix: string; readonly path: string }>();
  private readonly chunkBytes: number;
  private readonly checkPieceBytes: number;
  private readonly maxInputBytes: number;
  /** The checks of inputs larger than one window that wait for the one that runs (`inTurn`), in the order in which they came. */
  private readonly largeWaiting: Array<{ readonly turn: Turn; readonly begin: () => Promise<void> }> = [];
  /** The one that runs. */
  private largeRuns: Turn | undefined;
  /** The checks that run, with the revisions that each reads: `dropSource` ends those of its source. */
  private readonly checks = new Set<{ readonly revisions: readonly DatasetRevision[]; readonly stop: AbortController }>();
  private cleanup: CleanupState = { state: 'pending' };
  /** The session's storage, once it has opened (`opened`). */
  private session: SessionStorage | undefined;
  /**
   * Settles once the session's storage has opened: at once when it was given open; rejects with the error of a start that
   * failed. Until then only the sources and their record tables can be used (DataServiceDeps.session).
   */
  readonly opened: Promise<void>;

  constructor(private readonly deps: DataServiceDeps) {
    this.chunkBytes = deps.readChunkBytes ?? 8 * 1024 * 1024;
    this.checkPieceBytes = deps.checkPieceBytes ?? BLOB_WINDOW_BYTES;
    this.maxInputBytes = deps.maxInputBytes ?? MAX_FASTA_BYTES;
    const { session } = deps;
    if ('then' in session) {
      this.opened = session.then((storage) => this.open(storage));
      // A start that failed is told to the calls that wait for it (`opened`), not as an unhandled rejection.
      this.opened.catch(() => undefined);
    } else {
      this.open(session);
      this.opened = Promise.resolve();
    }
  }

  private open(storage: SessionStorage): void {
    this.session = storage;
    void storage.cleanup.then((state) => {
      this.cleanup = state;
    });
  }

  /**
   * The session's storage. Only the calls that wait for `opened` use it (DATA_WORKER_NEEDS in the Data worker); any other
   * use before it has opened fails here instead of reaching a storage that is still opening.
   */
  private get storage(): SessionStorage {
    if (this.session === undefined) throw new Error('the storage of this session has not opened yet');
    return this.session;
  }

  // --- sources and record tables -------------------------------------------------------

  async addSource(
    given: File,
    reader?: FastaReader,
    onRead?: (read: number, size: number) => void,
    signal?: AbortSignal,
  ): Promise<SourceRef> {
    if (!(given instanceof Blob)) throw new TypeError('a source must be a File');
    const scan =
      reader === undefined
        ? undefined
        : (chunks: AsyncIterable<Uint8Array>, stop?: AbortSignal) => this.deps.scanner.scan(reader, chunks, stop);
    const first = await withinMemory(() =>
      inflateAndScan(given, this.deps.inflater, { maxBytes: this.maxInputBytes, scan, onRead, signal }),
    ).catch((error: unknown) => {
      throw error instanceof InflatedTooLargeError ? new InputTooLargeError() : error;
    });
    const file = first?.file ?? given;
    if (file.size > this.maxInputBytes) throw new InputTooLargeError();
    const sourceId = this.deps.newToken();
    this.sources.set(sourceId, new SourceFile(file, this.chunkBytes, file === given));
    if (reader !== undefined && first?.scanned !== undefined) this.firstScans.set(sourceId, { reader, scanned: first.scanned });
    return { sourceId, name: file.name, size: file.size, ...(first === undefined ? {} : { inflatedFrom: given.name }) };
  }

  async indexSource(
    sourceId: string,
    reader: FastaReader,
    onRead?: (read: number, size: number) => void,
    signal?: AbortSignal,
  ): Promise<DatasetRevision> {
    const file = this.source(sourceId);
    const early = this.startEarlyCheck(sourceId, file.size, reader);
    try {
      const { records, reader_error: stop } = await withinMemory(
        async () =>
          this.firstScan(sourceId, reader) ??
          (await this.deps.scanner.scan(reader, file.blocks(onRead, signal), signal)),
      );
      if (stop !== undefined) this.endEarlyCheck(sourceId, early);
      return await this.keepRecords(sourceId, file.size, reader, records, stop);
    } catch (error) {
      this.endEarlyCheck(sourceId, early);
      throw error;
    }
  }

  /** Keeps the record table of a source; gives the page its own. */
  private keepRecords(
    sourceId: string,
    size: number,
    reader: FastaReader,
    records: RecordColumns,
    stop: ScanResponse['reader_error'],
  ): Promise<DatasetRevision> {
    const parser = fastaParser(programById(reader.program), reader.role);
    return pageMemory(() => {
      const revision: DatasetRevision = {
        revisionId: this.deps.newToken(),
        sourceId,
        parser,
        records: recordTable(records, size, stop?.offset),
        excluded: Object.freeze([]),
        ...(stop === undefined ? {} : { readerError: Object.freeze({ offset: stop.offset, defline: stop.defline, message: stop.message }) }),
      };
      // The page gets the table in buffers of its own, which the Data worker's channel moves (rpc.ts): this one stays for runs,
      // and is kept only once the page's exists.
      const answer = Object.freeze({ ...revision, records: copyRecordTable(revision.records) });
      this.keep(revision);
      return answer;
    });
  }

  /**
   * What the scan of the source found while the file was inflated, if `reader` was its reader; throws the scan's error. It is
   * taken once, whatever the reader: the record table holds it from then on.
   */
  private firstScan(sourceId: string, reader: FastaReader): ScanResponse | undefined {
    const first = this.firstScans.get(sourceId);
    this.firstScans.delete(sourceId);
    if (first === undefined || !sameReader(first.reader, reader)) return undefined;
    if (!first.scanned.ok) throw first.scanned.error;
    return first.scanned.value;
  }

  async reviseDataset(revisionId: string, excluded: readonly number[]): Promise<RevisionSelection> {
    const base = this.revision(revisionId);
    // An index outside the table is the caller's error, not a want of memory.
    checkRecordIndices(excluded, base.records.count);
    return pageMemory(() => {
      const { records, ...selection } = this.keep({
        ...base,
        revisionId: this.deps.newToken(),
        excluded: normalizeExclusion(excluded, base.records.count),
      });
      void records;
      return selection;
    });
  }

  async buildRunInput(revisionIds: readonly string[]): Promise<RunInput> {
    // A check that nobody asked for would hold the engine's memory for the input beside the run's.
    for (const revisionId of revisionIds) this.endEarlyCheck(this.revisions.get(revisionId)?.sourceId);
    return pageMemory(async () => {
      const { ranges, parts, assembled } = await this.assembleRunInput(revisionIds);
      const bytes = await readWhole(ranges);
      // The engine accepts any records of an assembled input, so nothing after this would notice a part that is missing.
      if (bytes.length !== ranges.size) throw new UnavailableError(`LOSAT put together ${bytes.length} of the ${ranges.size} bytes of the input`);
      return {
        bytes,
        sha256: await this.deps.digest(bytes),
        records: includedKeys(parts.map(({ revision }) => revision)),
        ...includedPlaces(parts),
        ...(assembled ? { assembled: true } : {}),
      };
    });
  }

  /**
   * The bytes of a run input as ranges of the sources of its dataset revisions, their number exact; `parts` are the revisions that
   * it reads, and where each starts. A source whose reading ends with the reader's error (`DatasetRevision.readerError`) keeps
   * the bytes from the error on after its included records, so that the run meets the error as the command line meets it in the
   * file, and ends the input: the engine reads no record after it (line WQA's D10, 2026-11-19). Between the parts go the line
   * ends of `lineEndsBefore`, whose reads are the only ones made here. InputTooLargeError(true) for more than the limit.
   */
  private async assembleRunInput(
    revisionIds: readonly string[],
  ): Promise<{ readonly ranges: BlobRanges; readonly parts: readonly InputPart[]; readonly assembled: boolean }> {
    this.checkRunInputBytes(revisionIds);
    const revisions: DatasetRevision[] = [];
    const rangesOf: BlobRange[][] = [];
    for (const revisionId of revisionIds) {
      const revision = this.revision(revisionId);
      const file = this.source(revision.sourceId);
      const ranges = runInputRanges(revision, file.size);
      revisions.push(revision);
      const read = file.reader();
      rangesOf.push(ranges.filter(([start, end]) => end > start).map(([start, end]) => ({ blob: file.file, start, end, read })));
      if (revision.readerError !== undefined) break;
    }
    const inPieces = (ranges: readonly BlobRange[]) => new BlobRanges(ranges, this.checkPieceBytes);
    const lineEnds = await lineEndsBefore(rangesOf, inPieces);
    const all: BlobRange[] = [];
    const parts: InputPart[] = [];
    let size = 0;
    for (const [i, revision] of revisions.entries()) {
      const lineEnd = lineEnds[i];
      if (lineEnd !== undefined) all.push(lineEnd);
      parts.push({ revision, start: size + (lineEnd === undefined ? 0 : 1) });
      for (const range of rangesOf[i]!) all.push(range);
      size = rangesOf[i]!.reduce((sum, { start, end }) => sum + end - start, parts[i]!.start);
    }
    // The line ends added between the parts count too.
    if (size > this.maxInputBytes) throw new InputTooLargeError(true);
    return { ranges: inPieces(all), parts, assembled: revisionIds.length > 1 || revisions.some(({ excluded }) => excluded.length > 0) };
  }

  /**
   * How many bytes the revisions' parts of a run input hold together, without the line ends between them; refuses more than the
   * limit. Nothing is read.
   */
  private checkRunInputBytes(revisionIds: readonly string[]): number {
    if (revisionIds.length === 0) throw new Error('a run input needs at least one dataset revision');
    let sum = 0;
    for (const revisionId of revisionIds) {
      const revision = this.revision(revisionId);
      for (const [start, end] of runInputRanges(revision, this.source(revision.sourceId).size)) sum += end - start;
      if (sum > this.maxInputBytes) throw new InputTooLargeError(true);
      if (revision.readerError !== undefined) break;
    }
    return sum;
  }

  /**
   * The engine's check of the run input of the revisions. It runs in another worker (WorkerInputChecker), so this service answers
   * its other calls meanwhile, and gets the bytes of the sources a window at a time, so that neither the page nor the engine
   * holds them whole: this thread reads the windows ahead of the engine, or, where threads share no memory, the worker reads
   * them itself (BlobSource). What this thread has not read of an input when its check ends, all of it in the second case, is
   * read here then, one window at a time: a file that was changed since its record table was read (SourceFile), or that cannot
   * be read any more, says so whatever the engine made of it. Without an error of those reads the check ends with its own.
   *
   * Inputs larger than one window (`checkPieceBytes`) are checked one after another: the engine's memory of a check is about its
   * input, and two large inputs given together would fill both at the same time (line WPUB-BIGFA, 2026-12-26). A smaller input,
   * such as a query typed meanwhile, waits for none. Those asked for here wait for no early check. What the sizes
   * refuse is refused at once; a source dropped while its check waits is let go, and never read, and one dropped during its
   * check ends the check.
   *
   * The check of a whole source began with its scan (`startEarlyCheck`): it is taken, unless the reader is another one.
   */
  async checkInput(reader: FastaReader, revisionIds: readonly string[]): Promise<InputVerdict> {
    const early = this.takeEarlyCheck(reader, revisionIds);
    return withinMemory(async () => {
      if (early !== undefined) return this.finishEarlyCheck(early.check, early.revision);
      const check = async () => {
        // Those that the input reads: none after one that the reader ends it in (`assembleRunInput`).
        const given = revisionIds.map((revisionId) => this.revision(revisionId));
        const end = given.findIndex(({ readerError }) => readerError !== undefined);
        const running = { revisions: end < 0 ? given : given.slice(0, end + 1), stop: new AbortController() };
        const { signal } = running.stop;
        this.checks.add(running);
        try {
          // The list of the ranges to read is the page's too: an entry for each run of included records. A source may be dropped
          // while the line ends between the inputs are read.
          const { ranges } = await untilAborted(pageMemory(() => this.assembleRunInput(revisionIds)), signal);
          return await this.checkRanges(reader, ranges, signal);
        } finally {
          this.checks.delete(running);
        }
      };
      const bytes = await pageMemory(() => this.checkRunInputBytes(revisionIds));
      return this.inTurn(bytes, { asked: true, begun: false }, check);
    });
  }

  /** The engine's verdict on the bytes of `ranges`; whatever it is, all of them have been read. */
  private async checkRanges(reader: FastaReader, ranges: BlobRanges, signal: AbortSignal): Promise<InputVerdict> {
    const source = new BlobSource(ranges, this.deps.readBlob);
    const ended = await this.deps.checker.check(reader, source, signal).then(
      (checked) => ({ checked }),
      (error: unknown) => ({ error }),
    );
    signal.throwIfAborted();
    await readRest(ranges, source.unread, signal);
    if ('error' in ended) throw source.failed ? pageError(ended.error) : ended.error;
    // The IDs and lengths that the engine read end here: the page keeps the verdict of each selection, and reads their number.
    const { checked } = ended;
    return checked.ok ? { ...checked, records: checked.records.count } : checked;
  }

  /**
   * Begins the check of a whole source beside its scan: the two read the same bytes on different threads. It takes the place
   * of the source's last one. Its failure is no one's: checkInput then makes the check as it would without it.
   */
  private startEarlyCheck(sourceId: string, size: number, reader: FastaReader): EarlyCheck {
    this.endEarlyCheck(sourceId);
    const stop = new AbortController();
    const turn: Turn = { asked: false, begun: false };
    const check = async () => {
      stop.signal.throwIfAborted();
      const run = new AbortController();
      const end = () => run.abort(stop.signal.reason);
      stop.signal.addEventListener('abort', end);
      turn.giveWay = () => run.abort(GAVE_WAY);
      try {
        return await this.checkRanges(reader, this.wholeSource(sourceId), run.signal);
      } finally {
        stop.signal.removeEventListener('abort', end);
      }
    };
    const early: EarlyCheck = { reader, turn, stop, verdict: withinMemory(() => this.inTurn(size, turn, check)) };
    this.earlyChecks.set(sourceId, early);
    early.verdict.catch(() => this.endEarlyCheck(sourceId, early));
    return early;
  }

  /** Ends the early check of a source, or `early` alone if that is given, unless checkInput has taken it. */
  private endEarlyCheck(sourceId: string | undefined, early?: EarlyCheck): void {
    if (sourceId === undefined) return;
    const current = this.earlyChecks.get(sourceId);
    if (current === undefined || (early !== undefined && current !== early)) return;
    this.earlyChecks.delete(sourceId);
    current.stop.abort();
  }

  /** The early check of the input that the revisions make, if it is that of a whole source with `reader`; ends any other of their sources. */
  private takeEarlyCheck(
    reader: FastaReader,
    revisionIds: readonly string[],
  ): { readonly check: EarlyCheck; readonly revision: DatasetRevision } | undefined {
    const revision = this.revisions.get(revisionIds[0] ?? '');
    const check = revision === undefined ? undefined : this.earlyChecks.get(revision.sourceId);
    if (revisionIds.length === 1 && check !== undefined && revision!.excluded.length === 0 && sameReader(check.reader, reader)) {
      this.earlyChecks.delete(revision!.sourceId);
      return { check, revision: revision! };
    }
    for (const revisionId of revisionIds) this.endEarlyCheck(this.revisions.get(revisionId)?.sourceId);
    return undefined;
  }

  /**
   * The verdict of an early check that checkInput took. What it has read by now may have been changed since: the source is read
   * once more, as the scan reads it, beside the rest of the check, so that it says so as a check that begins now.
   */
  private async finishEarlyCheck({ turn, stop, verdict }: EarlyCheck, revision: DatasetRevision): Promise<InputVerdict> {
    const running = { revisions: [revision], stop };
    this.checks.add(running);
    turn.asked = true;
    this.nextLargeCheck();
    try {
      if (turn.begun) {
        for await (const block of this.source(revision.sourceId).blocks(undefined, stop.signal)) void block;
      }
      return await verdict;
    } catch (error) {
      stop.abort(error);
      throw error;
    } finally {
      this.checks.delete(running);
    }
  }

  /** All bytes of a source as the ranges of an input. */
  private wholeSource(sourceId: string): BlobRanges {
    const file = this.source(sourceId);
    return new BlobRanges(file.size === 0 ? [] : [{ blob: file.file, start: 0, end: file.size, read: file.reader() }], this.checkPieceBytes);
  }

  /**
   * Runs `check`, the check of an input of `bytes`: at once if it is no larger than one window, else once the large one that runs
   * has ended, well or not. One that was asked for waits for no early check: one that runs gives way to it. So the early check of
   * a large source never makes another source wait. A closure that waits holds no source.
   */
  private async inTurn(bytes: number, turn: Turn, check: () => Promise<InputVerdict>): Promise<InputVerdict> {
    if (bytes <= this.checkPieceBytes) {
      turn.begun = true;
      return check();
    }
    return new Promise((resolve, reject) => {
      const begin = async () => {
        try {
          resolve(await check());
        } catch (error) {
          if (error !== GAVE_WAY) return reject(error as Error);
          turn.begun = false;
          this.largeWaiting.unshift({ turn, begin });
        }
      };
      this.largeWaiting.push({ turn, begin });
      this.nextLargeCheck();
    });
  }

  /** Begins the next check that waits, unless one runs; has an early one that runs give way to one that was asked for. */
  private nextLargeCheck(): void {
    const asked = this.largeWaiting.findIndex(({ turn }) => turn.asked);
    if (this.largeRuns !== undefined) {
      if (asked >= 0 && !this.largeRuns.asked) this.largeRuns.giveWay?.();
      return;
    }
    const [next] = this.largeWaiting.splice(Math.max(0, asked), 1);
    if (next === undefined) return;
    this.largeRuns = next.turn;
    next.turn.begun = true;
    void next.begin().then(() => {
      this.largeRuns = undefined;
      this.nextLargeCheck();
    });
  }

  async indexInput(reader: FastaReader, bytes: Blob): Promise<InputIndex> {
    const { records, reader_error: stop } = await withinMemory(() => this.deps.scanner.scan(reader, readChunks(bytes, this.chunkBytes)));
    return pageMemory(() => {
      const { count, idBytes, idEnds, lengths, headerOffsets, endOffsets } = recordTable(records, bytes.size, stop?.offset);
      return { records: { count, idBytes, idEnds, lengths }, recordStarts: headerOffsets, recordEnds: endOffsets };
    });
  }

  async openResidues(bytes: Blob, reads: readonly ResidueRead[]): Promise<string> {
    const reading = this.deps.newToken();
    const stop = new AbortController();
    this.readings.set(reading, { parts: this.readResidues(bytes, reads, stop.signal), stop });
    return reading;
  }

  async nextResidues(reading: string): Promise<Uint8Array | undefined> {
    const open = this.readings.get(reading);
    if (open === undefined) throw new Error(READING_ENDED);
    try {
      const { value, done } = await open.parts.next();
      if (done !== true) return value;
    } catch (error) {
      this.readings.delete(reading);
      throw error;
    }
    this.readings.delete(reading);
    return undefined;
  }

  async closeResidues(reading: string): Promise<void> {
    const open = this.readings.get(reading);
    this.readings.delete(reading);
    // `return` alone waits until the part that is being read is full, which may take a whole pass over a run's input.
    open?.stop.abort(new Error(READING_ENDED));
    await open?.parts.return();
  }

  /** The letters of the intervals of `reads`, from one pass over the bytes of each, in parts of about RESIDUES_PART, or of RESIDUES_PASS bytes. */
  private async *readResidues(bytes: Blob, reads: readonly ResidueRead[], stop: AbortSignal): AsyncGenerator<Uint8Array, void, void> {
    let parts: Uint8Array[] = [];
    let held = 0;
    const file = new ForwardReader(bytes, this.chunkBytes);
    for (const { reader, start, end, records } of reads) {
      /** How many of the bytes the reader has taken, and how many when letters were given last. */
      let taken = 0;
      let given = 0;
      const chunks = file.range(start, end, (count) => (taken = count));
      /** The record whose letters come, and how many of them were read. */
      let at = 0;
      let read = 0;
      let next = 0;
      for await (const { record, letters } of this.deps.letters.letters({ reader, records }, untilStopped(chunks, stop))) {
        for (; records[at]!.record !== record; at++) read = next = 0;
        const { intervals } = records[at]!;
        for (; next < intervals.length && intervals[next]!.from <= read + letters.length; next++) {
          const { from, to } = intervals[next]!;
          const start = Math.max(0, from - 1 - read);
          const end = Math.min(letters.length, to - read);
          const part = start === 0 && end === letters.length ? letters : letters.slice(start, end);
          parts.push(part);
          held += part.length;
          if (to > read + letters.length) break;
        }
        read += letters.length;
        if (held === 0 || (held < RESIDUES_PART && taken - given < RESIDUES_PASS)) continue;
        given = taken;
        yield concatBytes(parts);
        parts = [];
        held = 0;
      }
    }
    if (held > 0) yield concatBytes(parts);
  }

  async dropSource(sourceId: string): Promise<void> {
    this.sources.delete(sourceId);
    this.endEarlyCheck(sourceId);
    this.firstScans.delete(sourceId);
    for (const [revisionId, revision] of this.revisions) {
      if (revision.sourceId === sourceId) {
        this.revisions.delete(revisionId);
      }
    }
    for (const { revisions, stop } of this.checks) {
      const dropped = revisions.find((revision) => revision.sourceId === sourceId);
      if (dropped !== undefined) stop.abort(unknownRevision(dropped.revisionId));
    }
  }

  async previewSource(sourceId: string, maxBytes: number): Promise<Uint8Array> {
    return this.source(sourceId).head(maxBytes);
  }

  async previewFile(file: File, maxBytes: number, signal?: AbortSignal): Promise<Uint8Array> {
    return (await inflateHead(file, this.deps.inflater, maxBytes, signal)) ?? readRange(file, 0, Math.min(file.size, maxBytes));
  }

  // --- runs -----------------------------------------------------------------------------

  async openRun(runId: string, outputs: readonly StoredOutput[]): Promise<RunOutputSink> {
    if (this.runs.has(runId)) throw new Error(`run ${runId} already exists`);
    const token = this.deps.newToken();
    const writers = new Map<OutputStream, BlockWriter>();
    const streams: readonly OutputStream[] = [...new Set([...OUTPUT_FORMATS, ...outputs]), HITS_STREAM, SUBJECT_SCORES_STREAM, DIAGNOSTICS_STREAM];
    try {
      for (const stream of streams) writers.set(stream, await this.storage.store.create(blockPath(token, stream)));
    } catch (error) {
      await this.storage.store.removeAll(runPrefix(token)).catch(() => undefined);
      throw isStorageFull(error) ? asStorageFull(error) : error;
    }
    const lengths: Lengths = Object.fromEntries(streams.map((stream) => [stream, 0]));
    const run: StagedRun = {
      state: 'staged',
      token,
      writers,
      receiver: new RunOutputReceiver(
        (stream, bytes) => this.append(run, stream, bytes),
        (stream, error) => this.clear(run, stream, error),
      ),
      lengths,
      failed: new Map(),
      archiveLost: undefined,
      hitLines: 0,
      hitLineOpen: false,
      failure: undefined,
      commit: undefined,
      unread: false,
    };
    this.runs.set(runId, run);
    return run.receiver;
  }

  /**
   * A message of the output of staged run `runId`, which the page posted to the Data worker (serve.ts): as if posted to
   * the sink of `openRun`. A run that is not staged (discarded, committed) drops it.
   */
  postRunOutput(runId: string, message: unknown): void {
    const run = this.runs.get(runId);
    if (run?.state === 'staged') run.receiver.postMessage(message);
  }

  /**
   * A message to the Data worker could not be read, and the browser does not say which: it may have been a part of the
   * output of a staged run. The totals of the output's `end` or `fail` show a chunk or a `discard` that is missing. The
   * page asks for the commit after it posted the whole output (coordinator.ts), so an output of such a run that has not
   * ended by then lost its last message (`endLost`).
   */
  messageUnread(): void {
    for (const run of this.runs.values()) if (run.state === 'staged') run.unread = true;
  }

  /** At the commit of `run`, or the keeping of it as a failed run: its output is broken if its last message was lost. */
  private endLost(run: StagedRun): void {
    if (run.unread) run.receiver.lose();
  }

  commitRun(runId: string): Promise<ResultSetRef> {
    const run = this.runs.get(runId);
    if (run?.state !== 'staged') return Promise.reject(new Error(`run ${runId} is not staged`));
    run.commit ??= this.commit(runId, run);
    return run.commit;
  }

  private async commit(runId: string, run: StagedRun): Promise<ResultSetRef> {
    this.endLost(run);
    const result = await run.receiver.finished;
    if (this.runs.get(runId) !== run) throw new Error(`run ${runId} was discarded`);
    const failure =
      run.failure ??
      (result.state === 'broken'
        ? new Error(`The output of the run arrived incomplete: ${result.detail}`)
        : result.state === 'failed'
          ? new Error('The engine failed the run')
          : undefined);
    // A failure to clean up must not hide why the run failed.
    if (failure !== undefined) {
      await this.discardRun(runId).catch(() => undefined);
      throw failure;
    }
    try {
      for (const writer of run.writers.values()) await writer.seal();
    } catch (error) {
      await this.discardRun(runId).catch(() => undefined);
      throw isStorageFull(error) ? asStorageFull(error) : error;
    }
    this.runs.set(runId, { state: 'committed', token: run.token, lengths: Object.freeze({ ...run.lengths }) });
    return this.resultOf(runId, run);
  }

  /** The result of a run that was committed: the sizes of its outputs, its HSP records and the outputs that it could not write. */
  private resultOf(runId: string, run: StagedRun): ResultSetRef {
    const hitCount = run.hitLines + (run.hitLineOpen ? 1 : 0);
    const custom = run.lengths[CUSTOM_OUTPUT];
    const byteLengths = { 0: run.lengths[0]!, 6: run.lengths[6]!, 7: run.lengths[7]!, ...(custom === undefined ? {} : { [CUSTOM_OUTPUT]: custom }) };
    const failed = [...run.failed].sort(([a], [b]) => a - b).map(([output, error]) => ({ output, error }));
    const archive = run.lengths[ARCHIVE_STREAM];
    return {
      runId,
      byteLengths,
      hitCount,
      failed,
      ...(run.archiveLost === undefined ? {} : { archiveLost: run.archiveLost }),
      ...(archive === undefined ? {} : { archiveByteLength: archive }),
    };
  }

  async discardRun(runId: string): Promise<void> {
    const run = this.runs.get(runId);
    if (run?.state !== 'staged') return;
    await this.drop(runId, run);
  }

  async keepFailedRun(runId: string): Promise<KeptRun | undefined> {
    const run = this.runs.get(runId);
    if (run?.state !== 'staged') return undefined;
    // The chunks of a failed run, then its `fail`: the outputs and stream 3 are whole once `fail` arrived.
    this.endLost(run);
    const result = await run.receiver.finished;
    if (result.state === 'failed' && run.failure === undefined && this.runs.get(runId) === run) {
      try {
        for (const writer of run.writers.values()) await writer.seal();
        const length = run.lengths[DIAGNOSTICS_STREAM]!;
        const diagnostics =
          length === 0 ? '' : new TextDecoder().decode(await this.storage.store.read(blockPath(run.token, DIAGNOSTICS_STREAM), 0, length));
        if (this.runs.get(runId) === run) {
          if (!(await this.keptBytes(run))) {
            // Nothing was written to a kept output (an empty file, an archive of empty entries): the run keeps only
            // its warnings, as a failed run did before version 7.
            await this.drop(runId, run).catch(() => undefined);
            return { diagnostics };
          }
          // The commit of a completed run: its outputs are read, and exported, as a completed run's are.
          this.runs.set(runId, { state: 'committed', token: run.token, lengths: Object.freeze({ ...run.lengths }) });
          return { diagnostics, result: this.resultOf(runId, run) };
        }
      } catch {
        // The outputs could not be kept: the run is dropped, as a failed run was.
      }
    }
    // As the callers of `discardRun` do, a failure to remove the blocks does not hide why the run failed.
    const current = this.runs.get(runId);
    if (current !== undefined) await this.drop(runId, current).catch(() => undefined);
    return undefined;
  }

  /**
   * Whether a failed run wrote something to an output that it keeps: bytes of its own, or, for an archive (outfmt 13
   * and 14), bytes in its entries, not in the archive's own records (the empty master file of a run that failed
   * before writing it is an archive of 22 + 46 + 30 bytes of records and no data).
   */
  private async keptBytes(run: StagedRun): Promise<boolean> {
    for (const output of [0, 6, 7, CUSTOM_OUTPUT] as const) {
      const length = run.lengths[output] ?? 0;
      if (length === 0 || run.failed.has(output)) continue;
      const read = (start: number, end: number) => this.storage.store.read(blockPath(run.token, output), start, end - start);
      if (await hasEntryBytes(read, length)) return true;
    }
    return false;
  }

  async readOutput(runId: string, output: StoredOutput): Promise<Uint8Array> {
    return this.readStream(runId, output);
  }

  async getOutputFile(runId: string, output: StoredOutput, fileName: string, type: string): Promise<File> {
    const length = this.committed(runId, output);
    const { path, start } = placeOf(this.runs.get(runId) as CommittedRun, output);
    return this.storage.store.readFile(path, fileName, type, { offset: start, length });
  }

  async readOutputRange(runId: string, format: RunOutput, start: number, end: number): Promise<Uint8Array> {
    return this.readStreamRange(runId, format, `outfmt ${format}`, start, end);
  }

  /** Bytes [start, end) of a stream of a committed run; `what` names it in an error. */
  private async readStreamRange(runId: string, stream: OutputStream, what: string, start: number, end: number): Promise<Uint8Array> {
    const length = this.committed(runId, stream);
    if (!Number.isSafeInteger(start) || !Number.isSafeInteger(end) || start < 0 || end < start || end > length) {
      throw new RangeError(`bytes [${start}, ${end}) are not in ${what} of run ${runId} (${length} bytes)`);
    }
    return this.readRange(this.runs.get(runId) as CommittedRun, stream, start, end);
  }

  private readRange(run: CommittedRun, stream: OutputStream, start: number, end: number): Promise<Uint8Array> {
    const place = placeOf(run, stream);
    return this.storage.store.read(place.path, place.start + start, end - start);
  }

  async readHits(runId: string): Promise<readonly HspRecord[]> {
    return parseHitLines(new TextDecoder().decode(await this.readStream(runId, HITS_STREAM)));
  }

  async readHitTable(runId: string): Promise<HspTable> {
    return hspTable(await this.readHits(runId));
  }

  async readSubjectScores(runId: string): Promise<readonly SubjectScores[]> {
    return parseSubjectScores(new TextDecoder().decode(await this.readStream(runId, SUBJECT_SCORES_STREAM)));
  }

  async readSubjectTable(runId: string): Promise<SubjectTable> {
    return subjectTable(await this.readStream(runId, SUBJECT_SCORES_STREAM));
  }

  async readDiagnostics(runId: string): Promise<string> {
    return new TextDecoder().decode(await this.readStream(runId, DIAGNOSTICS_STREAM));
  }

  async deleteRun(runId: string): Promise<void> {
    const run = this.runs.get(runId);
    if (run !== undefined) await this.drop(runId, run);
    const tool = this.toolRuns.get(runId);
    if (tool !== undefined) await this.dropTool(runId, tool);
  }

  // --- the runs of session files (docs/web/session_file.md) ------------------------------

  async savedStreams(runId: string): Promise<SessionBlocks> {
    // Every run has the six required ones (`openRun`, `openSavedRuns`).
    this.committed(runId, HITS_STREAM);
    const { lengths } = this.runs.get(runId) as CommittedRun;
    return Object.fromEntries(
      SESSION_STREAMS.flatMap((stream) => {
        const length = lengths[STREAM_OF[stream]];
        return length === undefined ? [] : [[stream, length] as const];
      }),
    ) as unknown as SessionBlocks;
  }

  async readSavedStream(runId: string, stream: SessionStream, start: number, end: number): Promise<Uint8Array> {
    return this.readStreamRange(runId, STREAM_OF[stream], `block ${stream}`, start, end);
  }

  async openSavedRuns(runs: readonly SavedRunBlocks[]): Promise<void> {
    const needed = runs.reduce((sum, run) => sum + storedBytesOf(run), 0);
    const { store } = this.storage;
    const free = store.capacityBytes === undefined ? await this.freeInBrowser() : store.capacityBytes() - store.usage();
    if (free !== undefined && needed > free) {
      const kept = store.capacityBytes === undefined ? `the browser has ${megabytes(Math.floor, free)} left for this site` : MEMORY_KEPT;
      throw new StorageFullError(`${LOAD_FULL}: they take ${megabytes(Math.ceil, needed)}, and ${kept}.`);
    }
    // Every ID is looked up before one is registered: nothing is loading where one is in use.
    const ids = new Set<string>();
    for (const { runId } of runs) {
      if (this.runs.has(runId) || this.toolRuns.has(runId) || ids.has(runId)) throw new Error(`run ${runId} already exists`);
      ids.add(runId);
    }
    // No block is made yet: a thousand runs would keep thousands of files open.
    for (const { runId, blocks } of runs) {
      this.runs.set(runId, {
        state: 'loading',
        token: this.deps.newToken(),
        blocks,
        streams: SESSION_STREAMS.filter((stream) => blocks[stream] !== undefined),
        next: 0,
        written: 0,
        writer: undefined,
        sealed: false,
        chain: Promise.resolve(),
      });
    }
  }

  /** The bytes that the browser says it has left for the site, or undefined where it does not say. */
  private async freeInBrowser(): Promise<number | undefined> {
    const estimate = await this.deps.estimate?.().catch(() => undefined);
    return estimate === undefined ? undefined : Math.max(0, estimate.quota - estimate.usage);
  }

  appendSavedRun(runId: string, stream: SessionStream, bytes: Uint8Array): Promise<void> {
    return this.loadStep(runId, async (run) => {
      if (bytes.length === 0) return;
      // The blocks before this one that have no bytes.
      while (run.streams[run.next] !== stream) {
        const current = run.streams[run.next];
        if (current === undefined) throw new Error(`bytes of block ${stream} of run ${runId} came after its last block`);
        if (run.blocks[current] !== 0) throw new Error(`bytes of block ${stream} of run ${runId} came where block ${current} belongs`);
        nextLoaded(run);
      }
      const length = run.blocks[stream]!;
      if (run.written + bytes.length > length) throw new Error(`block ${stream} of run ${runId} is longer than its ${length} bytes`);
      run.writer ??= await this.storage.store.create(savedPath(run.token));
      run.writer.append(bytes);
      run.written += bytes.length;
      if (run.written === length) nextLoaded(run);
      // Its file closes before the next run's opens.
      if (run.streams.slice(run.next).every((rest) => run.blocks[rest] === 0)) await this.sealLoaded(run);
    });
  }

  /** Ends the stored block of a loading run that has all its bytes; one of no bytes is made here. */
  private async sealLoaded(run: LoadingRun): Promise<void> {
    if (run.sealed) return;
    run.writer ??= await this.storage.store.create(savedPath(run.token));
    await run.writer.seal();
    run.sealed = true;
  }

  async takeSavedRuns(runIds: readonly string[]): Promise<void> {
    for (const runId of runIds) {
      await this.loadStep(runId, async (run) => {
        for (let stream = run.streams[run.next]; stream !== undefined; stream = run.streams[run.next]) {
          if (run.blocks[stream] !== 0) throw new Error(`block ${stream} of run ${runId} has ${run.written} of its ${run.blocks[stream]} bytes`);
          nextLoaded(run);
        }
        await this.sealLoaded(run);
      });
    }
    // All in one step, after the last of them is whole.
    const taken = runIds.map((runId) => {
      const run = this.runs.get(runId);
      if (run?.state !== 'loading') throw new Error(`run ${runId} is not being loaded`);
      return [runId, run] as const;
    });
    for (const [runId, { token, blocks }] of taken) {
      const lengths: Lengths = {};
      const starts: Lengths = {};
      let start = 0;
      for (const stream of SESSION_STREAMS) {
        const length = blocks[stream];
        if (length === undefined) continue;
        lengths[STREAM_OF[stream]] = length;
        starts[STREAM_OF[stream]] = start;
        start += length;
      }
      this.runs.set(runId, { state: 'committed', token, lengths: Object.freeze(lengths), starts: Object.freeze(starts) });
    }
  }

  async discardSavedRuns(runIds: readonly string[]): Promise<void> {
    const loading = runIds.flatMap((runId) => {
      const run = this.runs.get(runId);
      return run?.state === 'loading' ? [[runId, run] as const] : [];
    });
    // Each is out of the registry before the first removal, so that no call stores more.
    for (const [runId] of loading) this.runs.delete(runId);
    // A removal that fails does not keep the blocks of the other runs.
    let failure: { readonly error: unknown } | undefined;
    for (const [runId, run] of loading) await this.drop(runId, run).catch((error: unknown) => (failure ??= { error }));
    if (failure !== undefined) throw toError(failure.error);
  }

  /** Runs `step` on a loading run after its earlier calls. A step that fails drops the run's blocks, and the later calls reject. */
  private loadStep<T>(runId: string, step: (run: LoadingRun) => Promise<T>): Promise<T> {
    const run = this.runs.get(runId);
    if (run?.state !== 'loading') return Promise.reject(new Error(`run ${runId} is not being loaded`));
    const done = run.chain.then(() => {
      this.loading(runId, run);
      return step(run);
    });
    const ended = () => undefined;
    run.chain = done.then(ended, ended);
    return done.catch(async (error: unknown) => {
      if (this.runs.get(runId) === run) await this.drop(runId, run).catch(() => undefined);
      throw isStorageFull(error) ? new StorageFullError(`${LOAD_FULL}.`, error) : error;
    });
  }

  /** Throws unless `run` is still the loading run `runId`. */
  private loading(runId: string, run: LoadingRun): void {
    if (this.runs.get(runId) !== run) throw new Error(`run ${runId} is not being loaded`);
  }

  // --- tool runs and OPFS-backed session files (WW3b) -----------------------------------

  async openToolRun(runId: string, madeFrom?: string): Promise<void> {
    if (this.runs.has(runId) || this.toolRuns.has(runId)) throw new Error(`run ${runId} already exists`);
    // An output made from a search run's archive is kept among that run's blocks, in a directory of its own (WUX-3 design
    // §5.2's `out-<hash>` and `diag-<hash>` are its `stdout` and `stderr`), so that it goes with the run. Each making has
    // its own: the removal of one that was cancelled never reaches the next making of the same format.
    let prefix: string;
    if (madeFrom === undefined) prefix = toolRunPrefix(this.deps.newToken());
    else {
      const search = this.runs.get(madeFrom);
      if (search?.state !== 'committed') throw new Error(`run ${madeFrom} has no stored results`);
      prefix = `${runPrefix(search.token)}/made-${this.deps.newToken()}`;
    }
    let stdout: BlockWriter;
    let stderr: BlockWriter;
    try {
      stdout = await this.storage.store.create(`${prefix}/stdout`);
      stderr = await this.storage.store.create(`${prefix}/stderr`);
    } catch (error) {
      await this.storage.store.removeAll(prefix).catch(() => undefined);
      throw isStorageFull(error) ? asStorageFull(error) : error;
    }
    const run: StagedToolRun = {
      state: 'staged',
      prefix,
      madeFrom,
      chain: Promise.resolve(),
      stdout,
      stderr,
      stdoutSize: 0,
      stderrSize: 0,
      files: new Map(),
      fileOrder: [],
      failure: undefined,
    };
    this.toolRuns.set(runId, run);
  }

  toolOutput(runId: string, cmd: ToolOutputCommand): Promise<ToolOutputReply> {
    const run = this.toolRuns.get(runId);
    if (run?.state !== 'staged') {
      return Promise.resolve({ id: cmd.id, ok: false, error: { name: 'Error', message: `run ${runId} was discarded` } });
    }
    const answer = run.chain.then(() => this.handleToolCommand(runId, run, cmd));
    run.chain = answer;
    return answer;
  }

  async readToolOutputRange(runId: string, key: string, start: number, end: number): Promise<Uint8Array> {
    const { path, size } = this.committedToolOutput(runId, key);
    if (!Number.isSafeInteger(start) || !Number.isSafeInteger(end) || start < 0 || end < start || end > size) {
      throw new RangeError(`bytes [${start}, ${end}) are not in output ${key} of run ${runId} (${size} bytes)`);
    }
    return this.storage.store.read(path, start, end - start);
  }

  async getToolOutputFile(runId: string, key: string, fileName: string): Promise<File> {
    const { path } = this.committedToolOutput(runId, key);
    return this.storage.store.readFile(path, fileName, 'application/octet-stream');
  }

  async inflateToSessionFile(file: File, signal?: AbortSignal): Promise<SessionFileRef> {
    if (!(file instanceof Blob)) throw new TypeError('an input must be a File');
    const token = this.deps.newToken();
    const prefix = sessionFilePrefix(token);
    const path = `${prefix}/data`;
    const inflated = await inflateToWriter(file, this.deps.inflater, () => this.storage.store.create(path), { signal });
    if (inflated === undefined) {
      return { file, name: file.name, size: file.size };
    }
    this.sessionFiles.set(token, { prefix, path });
    const stored = await this.storage.store.readFile(path, inflated.plainName, 'text/plain');
    return { token, file: stored, name: inflated.plainName, size: inflated.size, inflatedFrom: file.name };
  }

  async dropSessionFile(token: string): Promise<void> {
    const entry = this.sessionFiles.get(token);
    if (entry === undefined) return;
    this.sessionFiles.delete(token);
    await this.storage.store.removeAll(entry.prefix).catch(() => undefined);
  }

  async checkStoredResults(): Promise<StoredResultsCheck> {
    type Entry =
      | { readonly kind: 'search'; readonly runId: string; readonly run: StagedRun | CommittedRun | LoadingRun }
      | { readonly kind: 'tool'; readonly runId: string; readonly run: StagedToolRun | CommittedToolRun };
    const entries: Entry[] = [
      ...[...this.runs].map(([runId, run]): Entry => ({ kind: 'search', runId, run })),
      // An output made from a search run's archive is in that run's directory, which the run's check reads.
      ...[...this.toolRuns].filter(([, run]) => run.madeFrom === undefined).map(([runId, run]): Entry => ({ kind: 'tool', runId, run })),
    ];
    const outcomes: StoredOutcome[] = entries.map(() => 'kept');
    let next = 0;
    // At most STORED_CHECK_READS reads at a time, so that hundreds of runs do not flood the browser with requests.
    const reader = async () => {
      for (let i = next++; i < entries.length; i = next++) {
        const entry = entries[i]!;
        outcomes[i] =
          entry.kind === 'search'
            ? await this.checkStored(entry.runId, entry.run)
            : await this.checkStoredTool(entry.runId, entry.run);
      }
    };
    await Promise.all(Array.from({ length: Math.min(STORED_CHECK_READS, entries.length) }, reader));
    const of = (outcome: StoredOutcome) => entries.filter((_, i) => outcomes[i] === outcome).map((entry) => entry.runId);
    return { removed: of('removed'), unreadable: of('unreadable') };
  }

  /**
   * Opens the HSP records of a committed run, the first block that opening its results asks for, and reads its
   * first byte (none of an empty block). The other blocks of the run are in the same directory, which the
   * application removes only as a whole.
   */
  private async checkStored(runId: string, run: StagedRun | CommittedRun | LoadingRun): Promise<StoredOutcome> {
    if (run.state !== 'committed') return 'kept';
    let failure: { readonly error: unknown } | undefined;
    try {
      await this.readRange(run, HITS_STREAM, 0, Math.min(1, run.lengths[HITS_STREAM]!));
    } catch (error) {
      failure = { error };
    }
    // A run deleted while it was checked is not reported.
    if (failure === undefined || this.runs.get(runId) !== run) return 'kept';
    return isStorageRemoved(failure.error) ? 'removed' : 'unreadable';
  }

  private async checkStoredTool(runId: string, run: StagedToolRun | CommittedToolRun): Promise<StoredOutcome> {
    if (run.state !== 'committed') return 'kept';
    let failure: { readonly error: unknown } | undefined;
    try {
      await this.storage.store.read(`${run.prefix}/stdout`, 0, Math.min(1, run.stdoutSize));
    } catch (error) {
      failure = { error };
    }
    if (failure === undefined || this.toolRuns.get(runId) !== run) return 'kept';
    return isStorageRemoved(failure.error) ? 'removed' : 'unreadable';
  }

  /** Runs `cmd` of staged tool run `runId` and returns its answer (toolOutput). */
  private async handleToolCommand(runId: string, run: StagedToolRun, cmd: ToolOutputCommand): Promise<ToolOutputReply> {
    let answer: ToolOutputReply | undefined;
    await this.runToolCommand(runId, run, cmd, (msg) => (answer ??= msg));
    return answer ?? { id: cmd.id, ok: false, error: { name: 'Error', message: `tool output command ${cmd.op} got no answer` } };
  }

  private async runToolCommand(
    runId: string,
    run: StagedToolRun,
    cmd: ToolOutputCommand,
    reply: (msg: ToolOutputReply) => void,
  ): Promise<void> {
    // Best effort, and never throws: a store that throws at once is caught like one that rejects.
    const removeToolBlocks = async () => {
      try {
        await this.storage.store.removeAll(run.prefix);
      } catch {
        // Ignored, as a removal that failed always was.
      }
    };
    const requireOpenFile = (key: string) => {
      const file = run.files.get(key);
      if (file === undefined || file.closed) throw new Error(`tool output ${key} is not open`);
      return file;
    };
    // Never throws (`toolFailure`, `removeToolBlocks`).
    const fail = (error: unknown) => {
      const failure = (run.failure ??= toolFailure(error));
      void removeToolBlocks();
      reply({ id: cmd.id, ok: false, error: failure });
    };
    // Every command runs inside the try: whatever throws or rejects is the run's failure, answered and kept (line WQA,
    // D49b), so the run's command chain (toolOutput) never rejects and its later commands are still answered.
    try {
      if (cmd.op === 'discard') {
        if (this.toolRuns.get(runId) === run) {
          this.toolRuns.delete(runId);
          await removeToolBlocks();
        }
        reply({ id: cmd.id, ok: true });
        return;
      }
      if (this.toolRuns.get(runId) !== run) {
        reply({ id: cmd.id, ok: false, error: { name: 'Error', message: `run ${runId} was discarded` } });
        return;
      }
      if (run.failure !== undefined) {
        if (cmd.op === 'commit') {
          this.toolRuns.delete(runId);
          await removeToolBlocks();
        }
        reply({ id: cmd.id, ok: false, error: run.failure });
        return;
      }
      if (cmd.op === 'stdout') {
        run.stdout.append(cmd.bytes);
        run.stdoutSize += cmd.bytes.length;
        reply({ id: cmd.id, ok: true });
      } else if (cmd.op === 'stderr') {
        run.stderr.append(cmd.bytes);
        run.stderrSize += cmd.bytes.length;
        reply({ id: cmd.id, ok: true });
      } else if (cmd.op === 'open') {
        const match = TOOL_FILE_KEY.exec(cmd.key);
        if (match === null) throw new Error(`invalid tool output key ${cmd.key}`);
        if (run.files.has(cmd.key)) throw new Error(`tool output ${cmd.key} is already open`);
        const blockName = `f${match[1]}`;
        const writer = await this.storage.store.create(`${run.prefix}/${blockName}`);
        if (this.toolRuns.get(runId) !== run) {
          await removeToolBlocks();
          reply({ id: cmd.id, ok: false, error: { name: 'Error', message: `run ${runId} was discarded` } });
          return;
        }
        run.files.set(cmd.key, { key: cmd.key, name: cmd.name, blockName, writer, length: 0, closed: false });
        if (cmd.name !== undefined) run.fileOrder.push(cmd.key);
        reply({ id: cmd.id, ok: true });
      } else if (cmd.op === 'write') {
        const file = requireOpenFile(cmd.key);
        file.writer.writeAt(cmd.offset, cmd.bytes);
        if (cmd.bytes.length > 0) file.length = Math.max(file.length, cmd.offset + cmd.bytes.length);
        reply({ id: cmd.id, ok: true });
      } else if (cmd.op === 'truncate') {
        const file = requireOpenFile(cmd.key);
        file.writer.truncate(cmd.length);
        file.length = cmd.length;
        reply({ id: cmd.id, ok: true });
      } else if (cmd.op === 'close') {
        const file = run.files.get(cmd.key);
        if (file !== undefined && !file.closed) {
          file.length = await file.writer.seal();
          file.closed = true;
          if (file.name === undefined && cmd.name !== undefined) {
            file.name = cmd.name;
            run.fileOrder.push(cmd.key);
          }
        }
        reply({ id: cmd.id, ok: true });
      } else if (cmd.op === 'drop') {
        const file = requireOpenFile(cmd.key);
        run.files.delete(cmd.key);
        // Bytes that the browser does not remove now go with the run's folder: the run's own result or error stands.
        await file.writer.discard().catch(() => undefined);
        reply({ id: cmd.id, ok: true });
      } else if (cmd.op === 'commit') {
        const unnamed = [...run.files.values()].find((file) => file.name === undefined);
        if (unnamed !== undefined) throw new Error(`tool output ${unnamed.key} has no name`);
        const stdoutSize = await run.stdout.seal();
        const stderrSize = await run.stderr.seal();
        const committedFiles = new Map<string, CommittedToolFile>();
        const summaryFiles: StoredToolFile[] = [];
        for (const key of run.fileOrder) {
          const file = run.files.get(key)!;
          const name = file.name!;
          if (!file.closed) {
            file.length = await file.writer.seal();
            file.closed = true;
          }
          committedFiles.set(key, { key: file.key, name, size: file.length, blockName: file.blockName });
          summaryFiles.push({ key: file.key, name, size: file.length });
        }
        if (this.toolRuns.get(runId) !== run) {
          await removeToolBlocks();
          reply({ id: cmd.id, ok: false, error: { name: 'Error', message: `run ${runId} was discarded` } });
          return;
        }
        this.toolRuns.set(runId, {
          state: 'committed',
          prefix: run.prefix,
          madeFrom: run.madeFrom,
          stdoutSize,
          stderrSize,
          files: committedFiles,
        });
        const summary: ToolOutputsSummary = { stdoutSize, stderrSize, files: summaryFiles };
        reply({ id: cmd.id, ok: true, summary });
      }
    } catch (error) {
      if (cmd.op === 'commit') this.toolRuns.delete(runId);
      fail(error);
    }
  }

  private committedToolOutput(runId: string, key: string): { readonly path: string; readonly size: number } {
    const run = this.toolRuns.get(runId);
    if (run?.state !== 'committed') throw new Error(`tool run ${runId} has no committed output`);
    if (key === 'stdout') return { path: `${run.prefix}/stdout`, size: run.stdoutSize };
    if (key === 'stderr') return { path: `${run.prefix}/stderr`, size: run.stderrSize };
    const file = run.files.get(key);
    if (file === undefined) throw new Error(`tool run ${runId} has no output ${key}`);
    return { path: `${run.prefix}/${file.blockName}`, size: file.size };
  }

  private async dropTool(runId: string, run: StagedToolRun | CommittedToolRun): Promise<void> {
    this.toolRuns.delete(runId);
    await this.storage.store.removeAll(run.prefix);
  }

  async storageInfo(): Promise<StorageInfo> {
    const { store, fallbackReason, fallbackError } = this.storage;
    const estimate = await this.deps.estimate?.().catch(() => undefined);
    return {
      backend: store.backend,
      ...(fallbackReason === undefined ? {} : { fallbackReason }),
      ...(fallbackError === undefined ? {} : { fallbackError }),
      sessionBytes: store.usage(),
      ...(estimate === undefined ? {} : { estimate }),
      cleanup: this.cleanup,
    };
  }

  // --- helpers --------------------------------------------------------------------------

  /**
   * Stores one chunk of a staged run. After a failure, the run keeps nothing. Where the storage is full, the run's
   * archive goes first (`dropArchive`): a chunk of the archive is then not stored and the run goes on without it; a
   * chunk of another stream is stored again, once, in the space that the archive held; with no archive bytes to give
   * back, the run fails as before the archive was stored (WUX-3 design §5.2).
   */
  private append(run: StagedRun, stream: OutputStream, bytes: Uint8Array): void {
    if (run.failure !== undefined || bytes.length === 0) return;
    // The archive is lost (`dropArchive`): its later chunks are stored nowhere and fail nothing.
    if (stream === ARCHIVE_STREAM && run.archiveLost !== undefined) return;
    try {
      const writer = run.writers.get(stream);
      // The engine writes the outputs of the run's argv (`openRun`); another output is not this run's.
      if (writer === undefined) throw new Error(`The engine wrote output stream ${stream}, which this run does not write`);
      try {
        writer.append(bytes);
      } catch (error) {
        // A failed append leaves its block as it was, and open (BlockWriter): the chunk can be stored again.
        if (!isStorageFull(error) || !run.writers.has(ARCHIVE_STREAM)) throw error;
        if (stream === ARCHIVE_STREAM) {
          this.dropArchive(run, { reason: 'storage-full' });
          return;
        }
        if (run.lengths[ARCHIVE_STREAM] === 0) throw error;
        this.dropArchive(run, { reason: 'storage-full' });
        try {
          writer.append(bytes);
        } catch (retry) {
          // A block that its store could not truncate back after the first failure takes no more bytes (OPFS 'full':
          // "block ... is not open"): the run fails for the storage, as before the archive was stored.
          throw isStorageFull(retry) ? retry : error;
        }
      }
    } catch (error) {
      run.failure = toRunFailure(error);
      // Give the space back at once; the commit reports the failure.
      void this.storage.store.removeAll(runPrefix(run.token)).catch(() => undefined);
      return;
    }
    run.lengths[stream] = run.lengths[stream]! + bytes.length;
    if (stream === HITS_STREAM) {
      for (const byte of bytes) {
        if (byte === LF) {
          if (run.hitLineOpen) run.hitLines++;
          run.hitLineOpen = false;
        } else if (byte !== 0x20 && byte !== 0x09 && byte !== 0x0d) {
          run.hitLineOpen = true;
        }
      }
    }
  }

  /**
   * Records that one output of a staged run failed, and where its error is, as the engine said (docs/web/abi_v2.md
   * §5: it failed alone, or its search failed in a run of two searches), and drops what the run received of it: the
   * output stays empty. After a failure, the run keeps nothing.
   */
  private clear(run: StagedRun, stream: StoredOutput, error: OutputPlace): void {
    if (run.failure !== undefined) return;
    // The engine discarded the run's archive (stream 13): the run goes on without it, and says where its error is
    // (`ResultSetRef.archiveLost`, not `failed`, which names the outputs of `runOutputs`).
    if (stream === ARCHIVE_STREAM && (run.writers.has(ARCHIVE_STREAM) || run.archiveLost !== undefined)) {
      this.dropArchive(run, { reason: 'failed', error });
      return;
    }
    try {
      const writer = run.writers.get(stream);
      // An archive that the run did not open is not this run's.
      if (writer === undefined || stream === ARCHIVE_STREAM) {
        throw new Error(`The engine discarded output stream ${stream}, which this run does not write`);
      }
      writer.clear();
    } catch (error) {
      run.failure = toError(error);
      void this.storage.store.removeAll(runPrefix(run.token)).catch(() => undefined);
      return;
    }
    run.lengths[stream] = 0;
    run.failed.set(stream, error);
  }

  /**
   * Takes the run's archive out of the run, the one place that does (WUX-3 design §5.2): records why (a later `failed`
   * replaces `storage-full`), and, while the archive is one of the run's blocks, empties it, takes it out of the blocks
   * that `commit` and `keepFailedRun` seal and of the run's lengths, and discards it, which gives its space back before
   * this returns (BlockWriter `discard`; line WUX's W3-C1, 2026-12-09). A second call only records why.
   */
  private dropArchive(run: StagedRun, loss: ArchiveLoss): void {
    run.archiveLost = loss;
    const archive = run.writers.get(ARCHIVE_STREAM);
    if (archive === undefined) return;
    try {
      // The closed file is then empty, whenever the browser removes it.
      archive.clear();
    } catch {
      // The store could not truncate the archive back after its own failed append (OPFS): the discard below still
      // gives its space back.
    }
    run.writers.delete(ARCHIVE_STREAM);
    delete run.lengths[ARCHIVE_STREAM];
    void archive.discard().catch(() => undefined);
  }

  private async readStream(runId: string, stream: OutputStream): Promise<Uint8Array> {
    const length = this.committed(runId, stream);
    return this.readRange(this.runs.get(runId) as CommittedRun, stream, 0, length);
  }

  /** The bytes of a stream of a committed run; throws for a run that is not committed, and for an output that it does not write. */
  private committed(runId: string, stream: OutputStream): number {
    const run = this.runs.get(runId);
    if (run?.state !== 'committed') throw new Error(`run ${runId} has no committed result`);
    const length = run.lengths[stream];
    if (length === undefined) throw new Error(`run ${runId} does not write output ${stream}`);
    return length;
  }

  private async drop(runId: string, run: StagedRun | CommittedRun | LoadingRun): Promise<void> {
    this.runs.delete(runId);
    if (run.state === 'staged') run.receiver.close();
    // A call in progress can make a block: the removal comes after it, and later calls find the run gone.
    if (run.state === 'loading') await run.chain;
    // The outputs made from its archive are blocks of its directory.
    for (const [id, made] of [...this.toolRuns]) if (made.madeFrom === runId) this.toolRuns.delete(id);
    await this.storage.store.removeAll(runPrefix(run.token));
  }

  private keep(revision: DatasetRevision): DatasetRevision {
    const frozen = Object.freeze(revision);
    this.revisions.set(frozen.revisionId, frozen);
    return frozen;
  }

  private source(sourceId: string): SourceFile {
    const file = this.sources.get(sourceId);
    if (file === undefined) throw new Error(`unknown source ${sourceId}`);
    return file;
  }

  private revision(revisionId: string): DatasetRevision {
    const revision = this.revisions.get(revisionId);
    if (revision === undefined) throw unknownRevision(revisionId);
    return revision;
  }
}

/** Why the runs of a session file cannot be stored, in LOSAT's words. */
const LOAD_FULL = 'Not enough temporary storage for the runs of this session file';
const MEMORY_KEPT = `this browser keeps results in memory, at most ${MEMORY_RESULTS_CAPACITY} in a tab`;
const megabytes = (round: (value: number) => number, bytes: number): string =>
  withUnit(round(bytes / (1024 * 1024)).toLocaleString('en-US'), 'MB');

function unknownRevision(revisionId: string): Error {
  return new Error(`unknown dataset revision ${revisionId}`);
}

function runPrefix(token: string): string {
  return `runs/${token}`;
}

/** The block of a run of a session file: all its streams, in the order of SESSION_STREAMS. */
const savedPath = (token: string): string => `${runPrefix(token)}/saved`;

/** The block that has a stream of a committed run, and where the stream starts in it. */
const placeOf = ({ token, starts }: CommittedRun, stream: OutputStream): { readonly path: string; readonly start: number } =>
  starts === undefined ? { path: blockPath(token, stream), start: 0 } : { path: savedPath(token), start: starts[stream]! };

/** The next bytes of a loading run belong to its next block. */
function nextLoaded(run: LoadingRun): void {
  run.written = 0;
  run.next++;
}

function blockPath(token: string, stream: OutputStream): string {
  return `${runPrefix(token)}/${BLOCK_NAMES[stream]}`;
}

function toolRunPrefix(token: string): string {
  return `tools/${token}`;
}

function sessionFilePrefix(token: string): string {
  return `tool-inputs/${token}`;
}

/**
 * The record table of a revision, made in one pass over the index scan's columns: its IDs, lengths and offsets as the scan
 * gives them, and the kind that each record's letter counts suggest (`estimateKind`) in place of the counts. Rejects a record
 * table whose offsets do not describe ordered records inside the source, and the offset of a reader's error (`stop`) that is
 * not after them inside the source. Only a first record without a defline starts its sequence at its header offset (both 0).
 */
function recordTable(columns: RecordColumns, size: number, stop: number | undefined): RecordTable {
  const { headerOffsets, sequenceOffsets, endOffsets, countEnds, countLetters, countValues } = columns;
  const kinds = new Uint8Array(columns.count);
  let previousEnd = 0;
  let countStart = 0;
  for (let i = 0; i < columns.count; i++) {
    const header = headerOffsets[i]!;
    const sequence = sequenceOffsets[i]!;
    const end = endOffsets[i]!;
    const ordered =
      previousEnd <= header && (header < sequence || (i === 0 && header === 0 && sequence === 0)) && sequence <= end && end <= size;
    if (!ordered) throw new Error(`the index scan returned an invalid record table (record ${i + 1})`);
    previousEnd = end;
    const countEnd = countEnds[i]!;
    kinds[i] = kindCode(estimateKind(countLetters, countValues, countStart, countEnd));
    countStart = countEnd;
  }
  if (stop !== undefined && !(Number.isSafeInteger(stop) && previousEnd <= stop && stop <= size)) {
    throw new Error('the index scan returned an invalid offset of the reader\'s error');
  }
  const { count, idBytes, idEnds, lengths } = columns;
  return Object.freeze({ count, idBytes, idEnds, lengths, headerOffsets, sequenceOffsets, endOffsets, kinds });
}

/**
 * The IDs and lengths of the records that the revisions include, in order (`RunInput.records`): the bytes of their IDs copied
 * from the tables, no string per record.
 */
function includedKeys(revisions: readonly DatasetRevision[]): RecordKeys {
  let count = 0;
  let idLength = 0;
  for (const { records: table, excluded } of revisions) {
    count += includedCount(table, excluded);
    forEachIncluded(table, excluded, (i) => (idLength += table.idEnds[i]! + 1 - (i === 0 ? 0 : table.idEnds[i - 1]! + 1)));
  }
  const idBytes = new Uint8Array(idLength);
  const idEnds = new Float64Array(count);
  const lengths = new Float64Array(count);
  let record = 0;
  let at = 0;
  for (const { records: table, excluded } of revisions) {
    forEachIncluded(table, excluded, (i) => {
      const start = i === 0 ? 0 : table.idEnds[i - 1]! + 1;
      const end = table.idEnds[i]! + 1;
      idBytes.set(table.idBytes.subarray(start, end), at);
      at += end - start;
      idEnds[record] = at - 1;
      lengths[record] = table.lengths[i]!;
      record++;
    });
  }
  return Object.freeze({ count, idBytes, idEnds, lengths });
}

/** A revision that a run input reads, and where its bytes start in the input. */
interface InputPart {
  readonly revision: DatasetRevision;
  readonly start: number;
}

/**
 * Where the records that the parts of a run input include start and end in its bytes, in order (`RunInput.recordStarts` and
 * `recordEnds`): a source without records left out is in the input as it is, else its included records alone, one after another.
 */
function includedPlaces(parts: readonly InputPart[]): Pick<RunInput, 'recordStarts' | 'recordEnds'> {
  const count = parts.reduce((sum, { revision }) => sum + includedCount(revision.records, revision.excluded), 0);
  const recordStarts = new Float64Array(count);
  const recordEnds = new Float64Array(count);
  let record = 0;
  for (const { revision, start: partStart } of parts) {
    const { records: table, excluded } = revision;
    let at = partStart;
    forEachIncluded(table, excluded, (i) => {
      const start = excluded.length === 0 ? partStart + table.headerOffsets[i]! : at;
      at = start + table.endOffsets[i]! - table.headerOffsets[i]!;
      recordStarts[record] = start;
      recordEnds[record] = at;
      record++;
    });
  }
  return { recordStarts, recordEnds };
}

/** Reads the bytes of `ranges` from `from` on, a window at a time, for the error of a read alone. */
async function readRest(ranges: BlobRanges, from: number, signal: AbortSignal): Promise<void> {
  for await (const piece of readPieces(ranges, from, signal)) {
    void piece;
    signal.throwIfAborted();
  }
}

/** The bytes of a Blob in ranges of `chunkBytes`, in order; InputMemoryError at a range that the page has no memory for (readRange). */
async function* readChunks(file: Blob, chunkBytes: number): AsyncGenerator<Uint8Array> {
  for (const [start, end] of pieceRanges(0, file.size, chunkBytes)) yield readRange(file, start, end);
}

/**
 * The ranges of a source of `size` bytes that a run input takes for a revision: all of it, or its included records and, where
 * its reading ends with the reader's error, the bytes from the error on. Exported for its test.
 */
export function runInputRanges(revision: DatasetRevision, size: number): ReadonlyArray<readonly [number, number]> {
  if (revision.excluded.length === 0) return [[0, size]];
  const { records: table, excluded, readerError } = revision;
  // Ranges that touch are one range: a range for each run of included records, not for each record.
  const ranges: Array<[number, number]> = [];
  forEachIncluded(table, excluded, (i) => {
    const last = ranges[ranges.length - 1];
    if (last !== undefined && last[1] === table.headerOffsets[i]) last[1] = table.endOffsets[i]!;
    else ranges.push([table.headerOffsets[i]!, table.endOffsets[i]!]);
  });
  if (readerError !== undefined) ranges.push([readerError.offset, size]);
  return ranges;
}

/**
 * The ranges of a Blob in chunks of at most `chunkBytes`, from reads of `chunkBytes` that go forward: a range that begins
 * in the chunk read last, as the next reading of `openResidues` does where the last one ended, is given from it, and a
 * range elsewhere is read from its start.
 */
class ForwardReader {
  private chunk: Uint8Array = new Uint8Array();
  /** Where `chunk` is in the Blob. */
  private at = 0;

  constructor(
    private readonly file: Blob,
    private readonly chunkBytes: number,
  ) {}

  /** The bytes [start, end); `onRead` is told, once the reader has taken a chunk and asks for the next one (or ends), how many of them it has taken. */
  async *range(start: number, end: number, onRead: (read: number) => void): AsyncGenerator<Uint8Array> {
    if (!(Number.isSafeInteger(start) && Number.isSafeInteger(end) && start >= 0 && start <= end && end <= this.file.size)) {
      throw new RangeError(`the bytes ${start}-${end} of a reading are not in its ${this.file.size} bytes`);
    }
    for (let from = start; from < end; ) {
      if (from < this.at || from >= this.at + this.chunk.length) {
        this.at = from;
        this.chunk = await readRange(this.file, from, Math.min(this.file.size, from + this.chunkBytes));
      }
      const to = Math.min(end, this.at + this.chunk.length);
      yield this.chunk.subarray(from - this.at, to - this.at);
      from = to;
      onRead(from - start);
    }
  }
}

/** The chunks, up to the one during whose reading `stop` is aborted: there it throws the signal's reason. */
async function* untilStopped(chunks: AsyncIterable<Uint8Array>, stop: AbortSignal): AsyncGenerator<Uint8Array> {
  for await (const chunk of chunks) {
    stop.throwIfAborted();
    yield chunk;
  }
}

/**
 * `error` as the failure a run keeps: its StorageFullError for a full store (a StorageFullError, the browser's
 * QuotaExceededError), else `toError`'s Error. Never throws, as none of its parts does: `isStorageFull` and `toError`
 * read a reason only through failure.ts, and StorageFullError's constructor reads nothing of it. A reason that
 * `failureText` cannot read as a whole (a revoked Proxy) is kept as an Error with UNREADABLE_FAILURE.
 */
function toRunFailure(error: unknown): Error {
  return isStorageFull(error) ? asStorageFull(error) : toError(error);
}

/** What a tool run answers for its failure: plain strings, read once, so answering with it again cannot throw. */
type ToolFailure = Extract<ToolOutputReply, { ok: false }>['error'];

/**
 * The name and message of `toRunFailure(error)`, read once (`failureText`). Never throws: each field of the Error that
 * cannot be read gives its fallback ("Error" for a `name` getter that throws, UNREADABLE_FAILURE for a `message` one),
 * so an Error whose `name` getter throws keeps its message.
 */
function toolFailure(error: unknown): ToolFailure {
  return failureText(toRunFailure(error));
}
