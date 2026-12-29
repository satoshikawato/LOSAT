// The data layer of one working session (plan §3.1, §5.4, §5.6). It runs inside the Data
// worker (src/infra/data-worker/data-worker.ts), and directly in unit tests. It keeps:
// - the sources: File references, read with `File.slice`, never copied into storage;
// - the record tables (dataset revisions), built with the index scan port;
//   both until `dropSource` (the application's SourceRefs says when no one uses a source);
// - the run registry: staged runs, whose outputs arrive from the engine (openRun's sink, or
//   postRunOutput in the Data worker), and committed runs. Staged and committed runs use the same blocks; the
//   registry, not a move of files, says which runs are committed (plan §2.3).
// The sources and the record tables need no storage, and are used while the session's storage is still opening; the
// runs keep their blocks in that storage once it has opened (DataServiceDeps.session).
import { pieceRanges, RunOutputReceiver } from 'losat';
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
  type InputChecker,
  type InputPieces,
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
import { subjectTable, type SubjectTable } from '../../domain/subject-values';
import { InputTooLargeError } from '../../ports/data';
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
import { asStorageFull, isStorageFull, isStorageRemoved, type BlockStore, type BlockWriter } from './block-store';
import { inflateAndScan, inflateHead, InflatedTooLargeError, inflateToWriter, type Settled } from './inflate';
import { pageMemory, withinMemory } from './input-memory';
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
  readonly checker: InputChecker;
  /** The engine's reading of the letters of records, for openResidues. */
  readonly letters: RecordLetterReader;
  /** Lower-case hex SHA-256. */
  readonly digest: (bytes: Uint8Array) => Promise<string>;
  /** A new random token; tokens name blocks, so they never contain input names. */
  readonly newToken: () => string;
  readonly estimate?: () => Promise<{ readonly usage: number; readonly quota: number } | undefined>;
  /** Largest range of a source that a scan reads at once; 8 MiB by default. */
  readonly readChunkBytes?: number;
  /** Largest range of a source that a check reads at once; CHECK_PIECE_BYTES by default. */
  readonly checkPieceBytes?: number;
  /** The most bytes of text of one input; MAX_FASTA_BYTES by default. */
  readonly maxInputBytes?: number;
}

/** What the scan of a compressed source found while it was inflated (addSource), until indexSource takes it. */
interface FirstScan {
  readonly reader: FastaReader;
  readonly scanned: Settled<ScanResponse>;
}

/** Block names of a run; tmp/<session-token>/runs/<run-token>/<name> in OPFS. */
const BLOCK_NAMES: Readonly<Record<OutputStream, string>> = {
  0: 'out0',
  6: 'out6',
  7: 'out7',
  [CUSTOM_OUTPUT]: 'outcustom',
  [ARCHIVE_STREAM]: 'arch',
  [HITS_STREAM]: 'hits',
  [SUBJECT_SCORES_STREAM]: 'scores',
  [DIAGNOSTICS_STREAM]: 'diagnostics',
};
/** The letters that `nextResidues` gives at a time, about: it gives what it has once it has this many. */
const RESIDUES_PART = 1024 * 1024;
/** The bytes of an input after which it gives the letters that it has, however few: a pass over a large input shows how far it is. */
const RESIDUES_PASS = 8 * 1024 * 1024;
/** Why `nextResidues` gives nothing of a reading that has ended. */
const READING_ENDED = 'this reading of records has ended';
/** The most bytes between two wanted HSP records that `readHspRecords` reads over rather than read twice. */
const HIT_GAP_BYTES = 64 * 1024;
const LF = 0x0a;
const CR = 0x0d;
const NEWLINE = new Uint8Array([LF]);
const CR_NEWLINE = new Uint8Array([CR]);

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
  /** Where the HSP records are in stream 1, found by the first `readHspRecords`. */
  hitLines?: Promise<HitLines>;
}

/** The lines of stream 1 that are not blank: the bytes [starts[i], ends[i]) of line i. */
interface HitLines {
  readonly starts: Float64Array;
  readonly ends: Float64Array;
  /** The line of each HSP index, where the records are not in the order of their index. */
  lineOf?: ReadonlyMap<number, number>;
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

/**
 * The most bytes of an input that its check reads at once: 64 MiB. Each read of a Blob has a cost of its own, whatever its
 * length: in Chromium, an input of 320 MB read one piece after another took about 1.4 times as long as one read of it in
 * pieces of 8 MiB, and no longer in pieces of 64 MiB (line WPUB-BIGFA, 2026-12-26).
 */
const CHECK_PIECE_BYTES = 64 * 1024 * 1024;

export class DataService implements DataGateway {
  private readonly sources = new Map<string, File>();
  private readonly firstScans = new Map<string, FirstScan>();
  private readonly revisions = new Map<string, DatasetRevision>();
  private readonly runs = new Map<string, StagedRun | CommittedRun>();
  private readonly toolRuns = new Map<string, StagedToolRun | CommittedToolRun>();
  /** The readings of records in progress (`openResidues`). */
  private readonly readings = new Map<string, { readonly parts: AsyncGenerator<Uint8Array, void, void>; readonly stop: AbortController }>();
  private readonly sessionFiles = new Map<string, { readonly prefix: string; readonly path: string }>();
  private readonly chunkBytes: number;
  private readonly checkPieceBytes: number;
  private readonly maxInputBytes: number;
  /**
   * Settles, never with an error, when the last check of an input larger than one piece has ended (checkInput). It holds no
   * answer: the records of a large input are not kept for the session.
   */
  private largeCheck: Promise<void> = Promise.resolve();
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
    this.checkPieceBytes = deps.checkPieceBytes ?? CHECK_PIECE_BYTES;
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
    this.sources.set(sourceId, file);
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
    const parser = fastaParser(programById(reader.program), reader.role);
    const { records, reader_error: stop } = await withinMemory(
      async () =>
        this.firstScan(sourceId, reader) ??
        (await this.deps.scanner.scan(reader, readChunks(file, this.chunkBytes, onRead, signal), signal)),
    );
    return pageMemory(() => {
      const revision: DatasetRevision = {
        revisionId: this.deps.newToken(),
        sourceId,
        parser,
        records: recordTable(records, file.size, stop?.offset),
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
    return pageMemory(async () => {
      const { bytes, parts, assembled } = await this.assembleRunInput(revisionIds);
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
   * Assembles the bytes of a run input from its dataset revisions; `parts` are those that it reads, and where each starts. A source whose reading ends with
   * the reader's error (`DatasetRevision.readerError`) keeps the bytes from the error on after its
   * included records, so that the run meets the error as the command line meets it in the file, and
   * ends the input: the engine reads no record after it (line WQA's D10, 2026-11-19). Between parts,
   * a pure-CR stream stays in CR mode so joining CR files without a trailing CR does not switch
   * NCBI's line reader to mixed mode (line WQA's D17).
   */
  private async assembleRunInput(
    revisionIds: readonly string[],
  ): Promise<{ readonly bytes: Uint8Array; readonly parts: readonly InputPart[]; readonly assembled: boolean }> {
    if (revisionIds.length === 0) throw new Error('a run input needs at least one dataset revision');
    this.checkRunInputBytes(revisionIds);
    const parts: Uint8Array[] = [];
    const read: InputPart[] = [];
    /** The bytes of `parts`. */
    let size = 0;
    const add = (part: Uint8Array) => {
      parts.push(part);
      size += part.length;
    };
    let assembled = revisionIds.length > 1;
    const joints = new PartJoints();
    for (const revisionId of revisionIds) {
      const revision = this.revision(revisionId);
      const file = this.source(revision.sourceId);
      const stop = revision.readerError?.offset;
      if (revision.excluded.length > 0) assembled = true;
      const bytes = await readRanges(file, runInputRanges(revision, file.size));
      if (bytes.length > 0) {
        const joint = joints.next();
        if (joint !== undefined) add(joint);
      }
      read.push({ revision, start: size });
      if (bytes.length > 0) {
        add(bytes);
        joints.saw(bytes);
      }
      if (stop !== undefined) break;
    }
    // The line ends added between the parts count too.
    if (parts.reduce((sum, part) => sum + part.length, 0) > this.maxInputBytes) throw new InputTooLargeError(true);
    return { bytes: concatBytes(parts), parts: read, assembled };
  }

  /** Refuses the revisions whose parts of a run input hold too much together, by their sizes: nothing is read. */
  private checkRunInputBytes(revisionIds: readonly string[]): void {
    let sum = 0;
    for (const revisionId of revisionIds) {
      const revision = this.revision(revisionId);
      for (const [start, end] of runInputRanges(revision, this.source(revision.sourceId).size)) sum += end - start;
      if (sum > this.maxInputBytes) throw new InputTooLargeError(true);
      if (revision.readerError !== undefined) return;
    }
  }

  /**
   * The engine's check of the run input of the revisions: its bytes (assembleRunInput's) go to the engine in pieces read
   * from the sources as it takes them (runInputPieces), so that the page holds no copy of the whole input beside the
   * engine's (line WPUB-BIGFA, 2026-12-22). A check that fails before it has taken them all reads the rest, one piece at a
   * time, and ends with the first error of those reads (a read's, or the line ends that take the input over the limit),
   * else with its own: as when the input was read whole before the engine started.
   *
   * Inputs larger than one piece (`checkPieceBytes`) are checked one after another. The engine's memory of a check is about
   * twice its input, and the reads of two large inputs given together would fill both at the same time (two of 1.2 GB: 4.8 GB;
   * line WPUB-BIGFA, 2026-12-26). A smaller input, such as a query typed meanwhile, waits for none. What the sizes refuse is
   * refused at once; a source dropped while its check waits is let go, and never read.
   */
  async checkInput(reader: FastaReader, revisionIds: readonly string[]): Promise<InputVerdict> {
    return withinMemory(async () => {
      const check = async (input: InputPieces<AsyncGenerator<Uint8Array>>) => {
        try {
          const checked = await this.deps.checker.check(reader, input);
          // The IDs and lengths that the engine read end here: the page keeps the verdict of each selection, and reads their number.
          return checked.ok ? { ...checked, records: checked.records.count } : checked;
        } catch (error) {
          for await (const piece of input.pieces) void piece;
          throw error;
        }
      };
      // The list of the ranges to read is the page's too: an entry for each run of included records.
      const pieces = () => pageMemory(() => this.runInputPieces(revisionIds));
      const input = await pieces();
      if (input.size <= this.checkPieceBytes) return check(input);
      return this.afterLargeCheck(async () => check(await pieces()));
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

  /** Runs `check` once the check of the last large input has ended, well or not. Its closure holds no source. */
  private afterLargeCheck(check: () => Promise<InputVerdict>): Promise<InputVerdict> {
    const checked = this.largeCheck.then(check);
    this.largeCheck = checked.then(
      () => undefined,
      () => undefined,
    );
    return checked;
  }

  /**
   * The bytes of the run input of the revisions, exactly those of assembleRunInput, as pieces of at most
   * `checkPieceBytes`, each read when it is asked for (readRange, as a scan reads its ranges): the ranges of each part,
   * and between two parts the line end that assembleRunInput puts there, decided from the bytes given before it, so that
   * nothing is read twice. Refuses by their sizes what checkRunInputBytes refuses; the pieces end with
   * InputTooLargeError(true) where the line ends added between the parts take the input over the limit, and with
   * InputMemoryError at a range that the page has no memory for (pageMemory). `size`, the engine's memory for them, is
   * their sum with a line end at each joint, at most the limit.
   */
  private runInputPieces(revisionIds: readonly string[]): InputPieces<AsyncGenerator<Uint8Array>> {
    if (revisionIds.length === 0) throw new Error('a run input needs at least one dataset revision');
    this.checkRunInputBytes(revisionIds);
    const parts: Array<{ readonly file: Blob; readonly ranges: ReadonlyArray<readonly [number, number]> }> = [];
    let sum = 0;
    for (const revisionId of revisionIds) {
      const revision = this.revision(revisionId);
      const file = this.source(revision.sourceId);
      const ranges = joinRanges(runInputRanges(revision, file.size));
      const bytes = ranges.reduce((total, [start, end]) => total + end - start, 0);
      if (bytes > 0) {
        parts.push({ file, ranges });
        sum += bytes;
      }
      if (revision.readerError !== undefined) break;
    }
    const { checkPieceBytes, maxInputBytes } = this;
    return {
      size: Math.min(maxInputBytes, sum + Math.max(0, parts.length - 1)),
      pieces: (async function* () {
        let given = 0;
        const joints = new PartJoints();
        for (const [index, { file, ranges }] of parts.entries()) {
          const joint = joints.next();
          if (joint !== undefined) {
            if (given + joint.length > maxInputBytes) throw new InputTooLargeError(true);
            given += joint.length;
            yield joint;
          }
          // No joint follows the last part.
          const more = index < parts.length - 1;
          for (const [start, end] of ranges) {
            for (const [from, to] of pieceRanges(start, end, checkPieceBytes)) {
              const piece = await readRange(file, from, to);
              if (given + piece.length > maxInputBytes) throw new InputTooLargeError(true);
              given += piece.length;
              joints.saw(piece, more);
              yield piece;
            }
          }
        }
      })(),
    };
  }

  async dropSource(sourceId: string): Promise<void> {
    this.sources.delete(sourceId);
    this.firstScans.delete(sourceId);
    for (const [revisionId, revision] of this.revisions) {
      if (revision.sourceId === sourceId) {
        this.revisions.delete(revisionId);
      }
    }
  }

  async previewSource(sourceId: string, maxBytes: number): Promise<Uint8Array> {
    const file = this.source(sourceId);
    return readRange(file, 0, Math.min(file.size, Math.max(0, maxBytes)));
  }

  async previewFile(file: File, maxBytes: number): Promise<Uint8Array> {
    return (await inflateHead(file, this.deps.inflater, maxBytes)) ?? readRange(file, 0, Math.min(file.size, maxBytes));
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
    this.committed(runId, output);
    return this.storage.store.readFile(blockPath(this.runs.get(runId)!.token, output), fileName, type);
  }

  async readOutputRange(runId: string, format: RunOutput, start: number, end: number): Promise<Uint8Array> {
    const length = this.committed(runId, format);
    const run = this.runs.get(runId)!;
    if (!Number.isSafeInteger(start) || !Number.isSafeInteger(end) || start < 0 || end < start || end > length) {
      throw new RangeError(`bytes [${start}, ${end}) are not in outfmt ${format} of run ${runId} (${length} bytes)`);
    }
    return this.storage.store.read(blockPath(run.token, format), start, end - start);
  }

  async readHits(runId: string): Promise<readonly HspRecord[]> {
    return parseHitLines(new TextDecoder().decode(await this.readStream(runId, HITS_STREAM)));
  }

  async readHspRecords(runId: string, indices: readonly number[]): Promise<readonly HspRecord[]> {
    const length = this.committed(runId, HITS_STREAM);
    const run = this.runs.get(runId) as CommittedRun;
    const path = blockPath(run.token, HITS_STREAM);
    // A search for the lines that failed is not kept, so that the next call tries again.
    run.hitLines ??= this.findHitLines(path, length).catch((error: unknown) => {
      delete run.hitLines;
      throw error;
    });
    const lines = await run.hitLines;
    const lineOf = (index: number): number => {
      const line = lines.lineOf === undefined ? index : lines.lineOf.get(index);
      if (line === undefined || !Number.isSafeInteger(line) || line < 0 || line >= lines.starts.length) {
        throw new RangeError(`run ${runId} has no HSP ${index} (it has ${lines.starts.length} HSP records)`);
      }
      return line;
    };
    // The adapter writes the records in the order of their index, so that line `index` is the record. Where one is not,
    // every line is read once for its index.
    let records = await this.readHitLines(path, lines, indices.map(lineOf));
    if (records.some((record, k) => record.index !== indices[k])) {
      lines.lineOf = new Map((await this.readHits(runId)).map((record, line) => [record.index, line]));
      records = await this.readHitLines(path, lines, indices.map(lineOf));
    }
    return Object.freeze(records);
  }

  /** Finds the lines of stream 1 that are not blank, as `parseHitLines` reads them, in ranges of `readChunkBytes`. */
  private async findHitLines(path: string, length: number): Promise<HitLines> {
    const starts: number[] = [];
    const ends: number[] = [];
    let start = 0;
    let open = false;
    const close = (end: number) => {
      if (open) {
        starts.push(start);
        ends.push(end);
      }
      open = false;
      start = end + 1;
    };
    for (let offset = 0; offset < length; offset += this.chunkBytes) {
      const bytes = await this.storage.store.read(path, offset, Math.min(this.chunkBytes, length - offset));
      for (let i = 0; i < bytes.length; i++) {
        const byte = bytes[i]!;
        if (byte === LF) close(offset + i);
        else if (byte !== 0x20 && byte !== 0x09 && byte !== CR) open = true;
      }
    }
    close(length);
    return { starts: Float64Array.from(starts), ends: Float64Array.from(ends) };
  }

  /**
   * The records on lines `wanted` of stream 1, in that order. Lines close together are read with one read of at most
   * `readChunkBytes` (a longer line alone): one read of the store costs about as much as reading a thousand short lines.
   */
  private async readHitLines(path: string, lines: HitLines, wanted: readonly number[]): Promise<HspRecord[]> {
    const { starts, ends } = lines;
    const order = wanted.map((_, k) => k).sort((a, b) => wanted[a]! - wanted[b]!);
    const lineAt = (k: number): number => wanted[order[k]!]!;
    const records = new Array<HspRecord>(wanted.length);
    const decoder = new TextDecoder();
    for (let first = 0; first < order.length; ) {
      const start = starts[lineAt(first)]!;
      let end = first + 1;
      while (end < order.length && ends[lineAt(end)]! - start <= this.chunkBytes && starts[lineAt(end)]! - ends[lineAt(end - 1)]! <= HIT_GAP_BYTES) end++;
      const bytes = await this.storage.store.read(path, start, ends[lineAt(end - 1)]! - start);
      for (; first < end; first++) {
        const line = lineAt(first);
        records[order[first]!] = JSON.parse(decoder.decode(bytes.subarray(starts[line]! - start, ends[line]! - start))) as HspRecord;
      }
    }
    return records;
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
      | { readonly kind: 'search'; readonly runId: string; readonly run: StagedRun | CommittedRun }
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
  private async checkStored(runId: string, run: StagedRun | CommittedRun): Promise<StoredOutcome> {
    if (run.state !== 'committed') return 'kept';
    let failure: { readonly error: unknown } | undefined;
    try {
      await this.storage.store.read(blockPath(run.token, HITS_STREAM), 0, Math.min(1, run.lengths[HITS_STREAM]!));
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
    return this.storage.store.read(blockPath(this.runs.get(runId)!.token, stream), 0, length);
  }

  /** The bytes of a stream of a committed run; throws for a run that is not committed, and for an output that it does not write. */
  private committed(runId: string, stream: OutputStream): number {
    const run = this.runs.get(runId);
    if (run?.state !== 'committed') throw new Error(`run ${runId} has no committed result`);
    const length = run.lengths[stream];
    if (length === undefined) throw new Error(`run ${runId} does not write output ${stream}`);
    return length;
  }

  private async drop(runId: string, run: StagedRun | CommittedRun): Promise<void> {
    this.runs.delete(runId);
    if (run.state === 'staged') run.receiver.close();
    // The outputs made from its archive are blocks of its directory.
    for (const [id, made] of [...this.toolRuns]) if (made.madeFrom === runId) this.toolRuns.delete(id);
    await this.storage.store.removeAll(runPrefix(run.token));
  }

  private keep(revision: DatasetRevision): DatasetRevision {
    const frozen = Object.freeze(revision);
    this.revisions.set(frozen.revisionId, frozen);
    return frozen;
  }

  private source(sourceId: string): File {
    const file = this.sources.get(sourceId);
    if (file === undefined) throw new Error(`unknown source ${sourceId}`);
    return file;
  }

  private revision(revisionId: string): DatasetRevision {
    const revision = this.revisions.get(revisionId);
    if (revision === undefined) throw new Error(`unknown dataset revision ${revisionId}`);
    return revision;
  }
}

function runPrefix(token: string): string {
  return `runs/${token}`;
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

/**
 * The bytes of a source in ranges of `chunkBytes`, in order. `onRead` is told, once the reader has taken
 * a range and asks for the next one (or ends), how many bytes it has taken and the source's size. Ends with the reason of
 * `signal` at the range after it was given, and with InputMemoryError at a range that the page has no memory for (readRange).
 */
async function* readChunks(
  file: Blob,
  chunkBytes: number,
  onRead?: (read: number, size: number) => void,
  signal?: AbortSignal,
): AsyncGenerator<Uint8Array> {
  for (const [start, end] of pieceRanges(0, file.size, chunkBytes)) {
    signal?.throwIfAborted();
    yield readRange(file, start, end);
    onRead?.(end, file.size);
  }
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
 * The bytes of a source from `start` to `end` (a scan and a check read a range a piece at a time); InputMemoryError when the
 * page has no memory for them (pageMemory).
 */
async function readRange(file: Blob, start: number, end: number): Promise<Uint8Array> {
  return pageMemory(async () => new Uint8Array(await file.slice(start, end).arrayBuffer()));
}

/**
 * The line ends that a run input puts between its parts (assembleRunInput, runInputPieces): after a part that does not end
 * with LF an LF, but none after a CR and a CR after anything else while the parts before held CR and no LF, so that a pure-CR
 * stream stays in CR mode (line WQA's D17). `saw` takes the bytes of the parts in order, whole or in pieces.
 */
class PartJoints {
  private last: number | undefined;
  private hasLf = false;
  private hasCr = false;

  /** The line end that goes before the next part (none before the first). */
  next(): Uint8Array | undefined {
    if (this.last === undefined || this.last === LF) return undefined;
    if (!this.hasLf && this.hasCr) return this.last === CR ? undefined : CR_NEWLINE;
    this.hasLf = true;
    return NEWLINE;
  }

  /** Bytes of the part that is given; `more`: whether a part can follow, which only then needs their line ends. */
  saw(bytes: Uint8Array, more = true): void {
    if (bytes.length === 0) return;
    this.last = bytes[bytes.length - 1];
    if (!more) return;
    if (!this.hasLf && bytes.includes(LF)) this.hasLf = true;
    if (!this.hasCr && bytes.includes(CR)) this.hasCr = true;
  }
}

/** Ranges in order, with those that touch joined into one. */
function joinRanges(ranges: ReadonlyArray<readonly [number, number]>): ReadonlyArray<readonly [number, number]> {
  const joined: Array<[number, number]> = [];
  for (const [start, end] of ranges) {
    const last = joined[joined.length - 1];
    if (last !== undefined && last[1] === start) last[1] = end;
    else joined.push([start, end]);
  }
  return joined;
}

/** Reads ranges in order, joining ranges that touch into one read. */
async function readRanges(file: Blob, ranges: ReadonlyArray<readonly [number, number]>): Promise<Uint8Array> {
  const parts: Uint8Array[] = [];
  for (const [start, end] of joinRanges(ranges)) parts.push(await readRange(file, start, end));
  return concatBytes(parts);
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
