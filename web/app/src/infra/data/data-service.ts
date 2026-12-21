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
import { RunOutputReceiver } from 'losat';
import {
  ARCHIVE_STREAM,
  CUSTOM_OUTPUT,
  failureText,
  OUTPUT_FORMATS,
  toError,
  type FastaReader,
  type IndexedRecord,
  type OutputPlace,
  type RecordKey,
  type RunOutput,
  type StoredOutput,
} from 'losat/domain';
import {
  DIAGNOSTICS_STREAM,
  HITS_STREAM,
  type FileInflater,
  type HspRecord,
  type InputCheck,
  type InputChecker,
  type OutputStream,
  type RecordScanner,
  type RunOutputSink,
} from 'losat/ports';
import { includedRecords, normalizeExclusion, recordKey, type DatasetRecord, type DatasetRevision } from '../../domain/dataset';
import { fastaParser, programById } from '../../domain/programs';
import { estimateKind } from '../../domain/sequence-kind';
import { hspTable, type HspTable } from '../../domain/hsp-table';
import { HspRecordCheck, type HspRecordBounds } from '../../domain/saved-hsp-records';
import { SESSION_STREAMS, storedBytesOf, type SessionBlocks, type SessionStream } from '../../domain/saved-session';
import { withUnit } from '../../domain/units';
import type { RecordLetterReader } from '../../ports/letters';
import { MEMORY_RESULTS_CAPACITY } from '../../ports/data';
import type {
  ArchiveLoss,
  CleanupState,
  DataGateway,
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
import { inflateFile, inflateToWriter } from './inflate';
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
  /** The engine's reading of one record's letters, for openResidues. */
  readonly letters: RecordLetterReader;
  /** Lower-case hex SHA-256. */
  readonly digest: (bytes: Uint8Array) => Promise<string>;
  /** A new random token; tokens name blocks, so they never contain input names. */
  readonly newToken: () => string;
  readonly estimate?: () => Promise<{ readonly usage: number; readonly quota: number } | undefined>;
  /** Largest range read from a source at once; 8 MiB by default. */
  readonly readChunkBytes?: number;
}

/** Block names of a run, tmp/<session-token>/runs/<run-token>/<name> in OPFS; a session file names them so too. */
const BLOCK_NAMES: Readonly<Record<OutputStream, SessionStream>> = {
  0: 'out0',
  6: 'out6',
  7: 'out7',
  [CUSTOM_OUTPUT]: 'outcustom',
  [ARCHIVE_STREAM]: 'arch',
  [HITS_STREAM]: 'hits',
  [DIAGNOSTICS_STREAM]: 'diagnostics',
};
/** The stream of each block of a session file. */
const STREAM_OF = Object.fromEntries(
  Object.entries(BLOCK_NAMES).map(([stream, name]) => [name, Number(stream)]),
) as unknown as Readonly<Record<SessionStream, OutputStream>>;
/** The longest line of the HSP records of a session file that is read: the longest text that Chromium's engine can hold (2^29 - 24 characters). */
export const MOST_HIT_LINE_BYTES = 2 ** 29 - 24;
/** The letters that `nextResidues` gives at a time, about: it gives what it has once it has this many. */
const RESIDUES_PART = 1024 * 1024;
/** The most bytes between two wanted HSP records that `readHspRecords` reads over rather than read twice. */
const HIT_GAP_BYTES = 64 * 1024;
const LF = 0x0a;
const CR = 0x0d;
const NEWLINE = new Uint8Array([LF]);
const CR_NEWLINE = new Uint8Array([CR]);

/** The bytes of each stream of a run: those of its outputs (`openRun`), the HSP records and the diagnostics. */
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
}

interface CommittedRun {
  readonly state: 'committed';
  readonly token: string;
  readonly lengths: Readonly<Lengths>;
  /** Where the HSP records are in stream 1, found by the first `readHspRecords`. */
  hitLines?: Promise<HitLines>;
}

/** A run of a session file whose blocks arrive (`openSavedRuns`), until `takeSavedRuns` commits it. */
interface LoadingRun {
  readonly state: 'loading';
  readonly token: string;
  readonly blocks: SessionBlocks;
  /** The blocks that the run has, in the order in which they arrive, and which of them the next bytes belong to. */
  readonly streams: readonly SessionStream[];
  next: number;
  /** That block once it has bytes, and how many it has. */
  writer: BlockWriter | undefined;
  written: number;
  /** Settles when the calls so far have ended: a later call, and the removal of the blocks, wait for it. */
  chain: Promise<unknown>;
  /** The run has every block, and its HSP records passed the check. */
  checked: boolean;
}

/** The lines of stream 1 that are not blank: the bytes [starts[i], ends[i]) of line i. */
interface HitLines {
  readonly starts: ArrayLike<number>;
  readonly ends: ArrayLike<number>;
  /** The line of each HSP index, where the records are not in the order of their index. */
  lineOf?: ReadonlyMap<number, number>;
}

interface StagedToolFile {
  readonly key: string;
  readonly name: string;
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
  private readonly sources = new Map<string, File>();
  private readonly revisions = new Map<string, DatasetRevision>();
  private readonly runs = new Map<string, StagedRun | CommittedRun | LoadingRun>();
  private readonly toolRuns = new Map<string, StagedToolRun | CommittedToolRun>();
  /** The readings of records in progress (`openResidues`). */
  private readonly readings = new Map<string, AsyncGenerator<Uint8Array, void, void>>();
  private readonly sessionFiles = new Map<string, { readonly prefix: string; readonly path: string }>();
  private readonly chunkBytes: number;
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

  async addSource(file: File): Promise<SourceRef> {
    if (!(file instanceof Blob)) throw new TypeError('a source must be a File');
    file = await inflateFile(file, this.deps.inflater);
    const sourceId = this.deps.newToken();
    this.sources.set(sourceId, file);
    return { sourceId, name: file.name, size: file.size };
  }

  async indexSource(sourceId: string, reader: FastaReader, onRead?: (read: number, size: number) => void): Promise<DatasetRevision> {
    const file = this.source(sourceId);
    const parser = fastaParser(programById(reader.program), reader.role);
    const { records, reader_error: stop } = await this.deps.scanner.scan(reader, readChunks(file, this.chunkBytes, onRead));
    const revision = this.keep({
      revisionId: this.deps.newToken(),
      sourceId,
      parser,
      records: recordTable(records, file.size, stop?.offset),
      excluded: Object.freeze([]),
      ...(stop === undefined ? {} : { readerError: Object.freeze({ offset: stop.offset, defline: stop.defline, message: stop.message }) }),
    });
    return revision;
  }

  async reviseDataset(revisionId: string, excluded: readonly number[]): Promise<DatasetRevision> {
    const base = this.revision(revisionId);
    const revision = this.keep({
      ...base,
      revisionId: this.deps.newToken(),
      excluded: normalizeExclusion(excluded, base.records.length),
    });
    return revision;
  }

  async buildRunInput(revisionIds: readonly string[]): Promise<RunInput> {
    const { bytes, records, recordStarts, recordEnds, assembled } = await this.assembleRunInput(revisionIds);
    return {
      bytes,
      sha256: await this.deps.digest(bytes),
      records,
      recordStarts,
      recordEnds,
      ...(assembled ? { assembled: true } : {}),
    };
  }

  /**
   * Assembles the bytes of a run input from its dataset revisions. A source whose reading ends with
   * the reader's error (`DatasetRevision.readerError`) keeps the bytes from the error on after its
   * included records, so that the run meets the error as the command line meets it in the file, and
   * ends the input: the engine reads no record after it (line WQA's D10, 2026-11-19). Between parts,
   * a pure-CR stream stays in CR mode so joining CR files without a trailing CR does not switch
   * NCBI's line reader to mixed mode (line WQA's D17).
   */
  private async assembleRunInput(revisionIds: readonly string[]): Promise<Omit<RunInput, 'sha256' | 'assembled'> & { readonly assembled: boolean }> {
    if (revisionIds.length === 0) throw new Error('a run input needs at least one dataset revision');
    const parts: Uint8Array[] = [];
    const records: RecordKey[] = [];
    const starts: number[] = [];
    const ends: number[] = [];
    /** The bytes of `parts`. */
    let size = 0;
    const add = (part: Uint8Array) => {
      parts.push(part);
      size += part.length;
    };
    let assembled = revisionIds.length > 1;
    let hasLf = false;
    let hasCr = false;
    for (const revisionId of revisionIds) {
      const revision = this.revision(revisionId);
      const file = this.source(revision.sourceId);
      const included = includedRecords(revision);
      const stop = revision.readerError?.offset;
      if (revision.excluded.length > 0) assembled = true;
      const bytes =
        revision.excluded.length === 0
          ? await readRange(file, 0, file.size)
          : await readRanges(file, [
              ...included.map((record) => [record.header_offset, record.end_offset] as const),
              ...(stop === undefined ? [] : [[stop, file.size] as const]),
            ]);
      const previous = parts[parts.length - 1];
      if (bytes.length > 0 && previous !== undefined) {
        const last = previous[previous.length - 1];
        if (last !== LF) {
          if (!hasLf && hasCr) {
            if (last !== CR) add(CR_NEWLINE);
          } else {
            add(NEWLINE);
            hasLf = true;
          }
        }
      }
      // Where the next record of the source starts in the input: the source as it is, or its included records alone.
      let at = size;
      for (const record of included) {
        const start = revision.excluded.length === 0 ? size + record.header_offset : at;
        at = start + record.end_offset - record.header_offset;
        starts.push(start);
        ends.push(at);
      }
      if (bytes.length > 0) {
        add(bytes);
        if (!hasLf && bytes.includes(LF)) hasLf = true;
        if (!hasCr && bytes.includes(CR)) hasCr = true;
      }
      for (const record of included) records.push(recordKey(record));
      if (stop !== undefined) break;
    }
    return {
      bytes: concatBytes(parts),
      records: Object.freeze(records),
      recordStarts: Float64Array.from(starts),
      recordEnds: Float64Array.from(ends),
      assembled,
    };
  }

  async checkInput(reader: FastaReader, revisionIds: readonly string[]): Promise<InputCheck> {
    const { bytes } = await this.assembleRunInput(revisionIds);
    return this.deps.checker.check(reader, bytes);
  }

  async openResidues(reads: readonly ResidueRead[]): Promise<string> {
    const reading = this.deps.newToken();
    this.readings.set(reading, this.readResidues(reads));
    return reading;
  }

  async nextResidues(reading: string): Promise<Uint8Array | undefined> {
    const parts = this.readings.get(reading);
    if (parts === undefined) throw new Error('this reading of records has ended');
    try {
      const { value, done } = await parts.next();
      if (done !== true) return value;
    } catch (error) {
      this.readings.delete(reading);
      throw error;
    }
    this.readings.delete(reading);
    return undefined;
  }

  async closeResidues(reading: string): Promise<void> {
    const parts = this.readings.get(reading);
    this.readings.delete(reading);
    await parts?.return();
  }

  /** The letters of the intervals of `reads`, from one pass over each record, in parts of about RESIDUES_PART. */
  private async *readResidues(reads: readonly ResidueRead[]): AsyncGenerator<Uint8Array, void, void> {
    let parts: Uint8Array[] = [];
    let held = 0;
    for (const { reader, bytes, record, length, intervals } of reads) {
      /** The letters of the record read so far. */
      let read = 0;
      let next = 0;
      for await (const letters of this.deps.letters.letters({ reader, record, length }, readChunks(bytes, this.chunkBytes))) {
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
        if (held < RESIDUES_PART) continue;
        yield concatBytes(parts);
        parts = [];
        held = 0;
      }
      // The intervals are positions of the record table's length: letters of another number are not at those positions.
      if (read !== length) throw new Error(`the reader found ${read} letters in a record of ${length}`);
    }
    if (held > 0) yield concatBytes(parts);
  }

  async dropSource(sourceId: string): Promise<void> {
    this.sources.delete(sourceId);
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

  // --- runs -----------------------------------------------------------------------------

  async openRun(runId: string, outputs: readonly StoredOutput[]): Promise<RunOutputSink> {
    if (this.runs.has(runId)) throw new Error(`run ${runId} already exists`);
    const token = this.deps.newToken();
    const writers = new Map<OutputStream, BlockWriter>();
    const streams: readonly OutputStream[] = [...new Set([...OUTPUT_FORMATS, ...outputs]), HITS_STREAM, DIAGNOSTICS_STREAM];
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

  commitRun(runId: string): Promise<ResultSetRef> {
    const run = this.runs.get(runId);
    if (run?.state !== 'staged') return Promise.reject(new Error(`run ${runId} is not staged`));
    run.commit ??= this.commit(runId, run);
    return run.commit;
  }

  private async commit(runId: string, run: StagedRun): Promise<ResultSetRef> {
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
    return this.readStreamRange(runId, format, `outfmt ${format}`, start, end);
  }

  /** Bytes [start, end) of a stream of a committed run; `what` names it in an error. */
  private async readStreamRange(runId: string, stream: OutputStream, what: string, start: number, end: number): Promise<Uint8Array> {
    const length = this.committed(runId, stream);
    const run = this.runs.get(runId)!;
    if (!Number.isSafeInteger(start) || !Number.isSafeInteger(end) || start < 0 || end < start || end > length) {
      throw new RangeError(`bytes [${start}, ${end}) are not in ${what} of run ${runId} (${length} bytes)`);
    }
    return this.storage.store.read(blockPath(run.token, stream), start, end - start);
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

  /** Finds the lines of stream 1 that are not blank. */
  private async findHitLines(path: string, length: number): Promise<HitLines> {
    const starts: number[] = [];
    const ends: number[] = [];
    for await (const lines of this.hitLineRanges(path, length)) {
      for (let i = 0; i < lines.starts.length; i++) {
        starts.push(lines.starts[i]!);
        ends.push(lines.ends[i]!);
      }
    }
    return { starts: Float64Array.from(starts), ends: Float64Array.from(ends) };
  }

  /** The lines of stream 1 that are not blank, as `parseHitLines` reads them: those that end in each range of `readChunkBytes`, in order. */
  private async *hitLineRanges(path: string, length: number): AsyncGenerator<HitLines, void, void> {
    let starts: number[] = [];
    let ends: number[] = [];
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
      if (starts.length > 0) {
        yield { starts, ends };
        starts = [];
        ends = [];
      }
    }
    close(length);
    if (starts.length > 0) yield { starts, ends };
  }

  /** The records on lines `wanted` of stream 1, in that order. */
  private async readHitLines(path: string, lines: HitLines, wanted: readonly number[]): Promise<HspRecord[]> {
    const records = new Array<HspRecord>(wanted.length);
    const decoder = new TextDecoder();
    await this.eachHitLine(path, lines, wanted, (k, bytes) => {
      records[k] = JSON.parse(decoder.decode(bytes)) as HspRecord;
    });
    return records;
  }

  /**
   * Gives `take` the bytes of each line `wanted[k]` of stream 1, in the order of the lines. Lines close together are read
   * with one read of at most `readChunkBytes` (a longer line alone): one read of the store costs about as much as reading
   * a thousand short lines.
   */
  private async eachHitLine(path: string, lines: HitLines, wanted: readonly number[], take: (k: number, bytes: Uint8Array) => void): Promise<void> {
    const { starts, ends } = lines;
    const order = wanted.map((_, k) => k).sort((a, b) => wanted[a]! - wanted[b]!);
    const lineAt = (k: number): number => wanted[order[k]!]!;
    for (let first = 0; first < order.length; ) {
      const start = starts[lineAt(first)]!;
      let end = first + 1;
      while (end < order.length && ends[lineAt(end)]! - start <= this.chunkBytes && starts[lineAt(end)]! - ends[lineAt(end - 1)]! <= HIT_GAP_BYTES) end++;
      const bytes = await this.storage.store.read(path, start, ends[lineAt(end - 1)]! - start);
      for (; first < end; first++) {
        const line = lineAt(first);
        take(order[first]!, bytes.subarray(starts[line]! - start, ends[line]! - start));
      }
    }
  }

  async readHitTable(runId: string): Promise<HspTable> {
    return hspTable(await this.readHits(runId));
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
    // Every run has the five required ones (`openRun`, `openSavedRuns`).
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
        writer: undefined,
        written: 0,
        chain: Promise.resolve(),
        checked: false,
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
        await this.sealLoaded(run, current);
      }
      const length = run.blocks[stream]!;
      if (run.written + bytes.length > length) throw new Error(`block ${stream} of run ${runId} is longer than its ${length} bytes`);
      run.writer ??= await this.storage.store.create(blockPath(run.token, STREAM_OF[stream]));
      run.writer.append(bytes);
      run.written += bytes.length;
      if (run.written === length) await this.sealLoaded(run, stream);
    });
  }

  /** Ends the block that the next bytes of a loading run belong to, which has all its bytes (it is made here where it has none). */
  private async sealLoaded(run: LoadingRun, stream: SessionStream): Promise<void> {
    const writer = run.writer ?? (await this.storage.store.create(blockPath(run.token, STREAM_OF[stream])));
    await writer.seal();
    run.writer = undefined;
    run.written = 0;
    run.next++;
  }

  async checkSavedRun(runId: string, bounds: HspRecordBounds): Promise<string | undefined> {
    const problem = await this.loadStep(runId, async (run) => {
      for (let stream = run.streams[run.next]; stream !== undefined; stream = run.streams[run.next]) {
        if (run.blocks[stream] !== 0) throw new Error(`block ${stream} of run ${runId} has ${run.written} of its ${run.blocks[stream]} bytes`);
        await this.sealLoaded(run, stream);
      }
      const found = await this.hitProblem(blockPath(run.token, HITS_STREAM), run.blocks.hits, bounds, () => this.loading(runId, run));
      run.checked = found === undefined;
      return found;
    });
    if (problem !== undefined) await this.discardSavedRuns([runId]).catch(() => undefined);
    return problem;
  }

  /**
   * Why the lines of stream 1 are not HSP records that a run with `bounds` can have, or undefined: each line through
   * JSON.parse and HspRecordCheck, up to the first that is not. The lines are read in ranges of `readChunkBytes`, a longer
   * line alone. `live` throws once the run is dropped.
   */
  private async hitProblem(path: string, length: number, bounds: HspRecordBounds, live: () => void): Promise<string | undefined> {
    const check = new HspRecordCheck(bounds);
    // A byte order mark is part of the line, as `parseHitLines` reads it on every line but the first.
    const decoder = new TextDecoder('utf-8', { fatal: true, ignoreBOM: true });
    let problem: string | undefined;
    let before = 0;
    for await (const lines of this.hitLineRanges(path, length)) {
      live();
      const count = lines.starts.length;
      for (let i = 0; i < count; i++) {
        const bytes = lines.ends[i]! - lines.starts[i]!;
        if (bytes > MOST_HIT_LINE_BYTES) return `HSP record ${before + i + 1} has ${bytes} bytes, more than the ${MOST_HIT_LINE_BYTES} that LOSAT Web reads`;
      }
      await this.eachHitLine(path, lines, Array.from({ length: count }, (_, k) => k), (k, bytes) => {
        if (problem !== undefined) return;
        let record: unknown;
        try {
          record = JSON.parse(decoder.decode(bytes)) as unknown;
        } catch (error) {
          problem = `HSP record ${before + k + 1} is not JSON (${failureText(error).message})`;
          return;
        }
        problem = check.next(record);
      });
      if (problem !== undefined) return problem;
      before += count;
    }
    return check.finish();
  }

  async takeSavedRuns(runIds: readonly string[]): Promise<void> {
    const taken = runIds.map((runId) => {
      const run = this.runs.get(runId);
      if (run?.state !== 'loading' || !run.checked) throw new Error(`run ${runId} is not loaded`);
      return [runId, run] as const;
    });
    for (const [runId, { token, blocks }] of taken) {
      const lengths = SESSION_STREAMS.flatMap((stream) => (blocks[stream] === undefined ? [] : [[STREAM_OF[stream], blocks[stream]] as const]));
      this.runs.set(runId, { state: 'committed', token, lengths: Object.freeze(Object.fromEntries(lengths) as Lengths) });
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

  async inflateToSessionFile(file: File): Promise<SessionFileRef> {
    if (!(file instanceof Blob)) throw new TypeError('an input must be a File');
    const token = this.deps.newToken();
    const prefix = sessionFilePrefix(token);
    const path = `${prefix}/data`;
    const inflated = await inflateToWriter(file, this.deps.inflater, () => this.storage.store.create(path));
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
        run.fileOrder.push(cmd.key);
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
        }
        reply({ id: cmd.id, ok: true });
      } else if (cmd.op === 'commit') {
        const stdoutSize = await run.stdout.seal();
        const stderrSize = await run.stderr.seal();
        const committedFiles = new Map<string, CommittedToolFile>();
        const summaryFiles: StoredToolFile[] = [];
        for (const key of run.fileOrder) {
          const file = run.files.get(key)!;
          if (!file.closed) {
            file.length = await file.writer.seal();
            file.closed = true;
          }
          committedFiles.set(key, { key: file.key, name: file.name, size: file.length, blockName: file.blockName });
          summaryFiles.push({ key: file.key, name: file.name, size: file.length });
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

/** Why the runs of a session file cannot be stored, in LOSAT's words. */
const LOAD_FULL = 'Not enough temporary storage for the runs of this session file';
const MEMORY_KEPT = `this browser keeps results in memory, at most ${MEMORY_RESULTS_CAPACITY} in a tab`;
const megabytes = (round: (value: number) => number, bytes: number): string =>
  withUnit(round(bytes / (1024 * 1024)).toLocaleString('en-US'), 'MB');

/** Decodes the HSP records of ABI stream 1 (JSON Lines, docs/web/abi_v2.md §8). */
export function parseHitLines(text: string): readonly HspRecord[] {
  const records: HspRecord[] = [];
  for (const line of text.split('\n')) {
    if (line.trim() !== '') records.push(JSON.parse(line) as HspRecord);
  }
  return Object.freeze(records);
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
 * The record table of a revision, made in one pass over the index scan's records: each record's fields
 * without its residue counts, and the kind that they suggest (`estimateKind`). Rejects a record table
 * whose offsets do not describe ordered records inside the source, and the offset of a reader's error
 * (`stop`) that is not after them inside the source. Only a first record without a defline starts its
 * sequence at its header offset (both 0).
 */
function recordTable(records: readonly IndexedRecord[], size: number, stop: number | undefined): readonly DatasetRecord[] {
  const table: DatasetRecord[] = [];
  let previousEnd = 0;
  for (let i = 0; i < records.length; i++) {
    const record = records[i]!;
    const ordered =
      record.index === i &&
      previousEnd <= record.header_offset &&
      (record.header_offset < record.sequence_offset || (i === 0 && record.header_offset === 0 && record.sequence_offset === 0)) &&
      record.sequence_offset <= record.end_offset &&
      record.end_offset <= size;
    if (!ordered) throw new Error(`the index scan returned an invalid record table (record ${i + 1})`);
    previousEnd = record.end_offset;
    const entry: { -readonly [K in keyof DatasetRecord]: DatasetRecord[K] } = {
      index: record.index,
      id: record.id,
      header_offset: record.header_offset,
      sequence_offset: record.sequence_offset,
      end_offset: record.end_offset,
      length: record.length,
    };
    const kind = estimateKind(record.residue_counts);
    if (kind !== undefined) entry.kind = kind;
    table.push(Object.freeze(entry));
  }
  if (stop !== undefined && !(Number.isSafeInteger(stop) && previousEnd <= stop && stop <= size)) {
    throw new Error('the index scan returned an invalid offset of the reader\'s error');
  }
  return Object.freeze(table);
}

/**
 * The bytes of a source in ranges of `chunkBytes`, in order. `onRead` is told, once the reader has taken
 * a range and asks for the next one (or ends), how many bytes it has taken and the source's size.
 */
async function* readChunks(file: Blob, chunkBytes: number, onRead?: (read: number, size: number) => void): AsyncGenerator<Uint8Array> {
  for (let offset = 0; offset < file.size; offset += chunkBytes) {
    const end = Math.min(file.size, offset + chunkBytes);
    yield readRange(file, offset, end);
    onRead?.(end, file.size);
  }
}

async function readRange(file: Blob, start: number, end: number): Promise<Uint8Array> {
  return new Uint8Array(await file.slice(start, end).arrayBuffer());
}

/** Reads ranges in order, joining ranges that touch into one read. */
async function readRanges(file: Blob, ranges: ReadonlyArray<readonly [number, number]>): Promise<Uint8Array> {
  const joined: Array<[number, number]> = [];
  for (const [start, end] of ranges) {
    const last = joined[joined.length - 1];
    if (last !== undefined && last[1] === start) last[1] = end;
    else joined.push([start, end]);
  }
  const parts: Uint8Array[] = [];
  for (const [start, end] of joined) parts.push(await readRange(file, start, end));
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
