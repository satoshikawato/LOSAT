// Data port (plan §5.4, §5.6): sources and their record tables, the outputs of runs, and
// the temporary storage that holds them. The implementation runs in the Data worker
// (src/infra/data-worker), so every argument and result is structured-cloneable, except the
// callback of `indexSource` (whose calls the worker's channel sends back, rpc.ts) and the sink
// of `openRun`: the outputs of a run go to the sink that `openRun` returns
// (losat/ports: run-output.ts), not through these methods. In the page, a sink posts each message
// to the Data worker itself (data-worker/gateway.ts).
import type { CUSTOM_OUTPUT, FastaReader, OutputFormat, OutputPlace, RecordKey, RunOutput, StoredOutput } from 'losat/domain';
import type { HspRecord, InputCheck, RunOutputSink } from 'losat/ports';
import type { Interval } from '../domain/coordinates';
import type { DatasetRevision } from '../domain/dataset';
import type { HspTable } from '../domain/hsp-table';
import type { HspRecordBounds } from '../domain/saved-hsp-records';
import type { SessionBlocks, SessionStream } from '../domain/saved-session';
import { withUnit } from '../domain/units';

export interface SourceRef {
  readonly sourceId: string;
  /** File name; pasted text arrives as a File named `query.fa` or `subject.fa` (plan §5.3). */
  readonly name: string;
  readonly size: number;
}

/** The engine input of one role of a run. */
export interface RunInput {
  /** The included original records of the revisions, in order (PD-LOSAT-WEB-APP-BOUNDARY 2.1). */
  readonly bytes: Uint8Array;
  /** Lower-case hex SHA-256 of `bytes`. */
  readonly sha256: string;
  /** ID and length of each record from the per-file record tables, in order. */
  readonly records: readonly RecordKey[];
  /** Where each of `records` starts and ends in `bytes`: the byte of its `>`, and the byte after its last line. */
  readonly recordStarts: Float64Array;
  readonly recordEnds: Float64Array;
  /**
   * Whether `bytes` was assembled from parts (several sources joined, or a source with records
   * left out; line WQA's D17). Absent for a single unmodified source.
   */
  readonly assembled?: boolean;
}

/** One record to read, and the intervals of it whose letters to give (`openResidues`). */
export interface ResidueRead {
  /** The engine's reader of the input that the record is of. */
  readonly reader: FastaReader;
  /** Bytes that the reader reads the record from: the record's own (`InputSnapshot.recordStarts`), or more of its input. */
  readonly bytes: Blob;
  /** Which record of `bytes` it is, from 0. */
  readonly record: number;
  /** The record's length in the record table, which the reading must find. */
  readonly length: number;
  /** Positions of the record, ascending and without overlap (`covered`, domain/coordinates.ts). */
  readonly intervals: readonly Interval[];
}

export interface DatasetStore {
  /**
   * Keeps a reference to `file`. Its bytes are read with `File.slice` when needed and are
   * never copied into storage (design §6.1). A File named `.gz`, `.bz2` or `.zst` is inflated first
   * by the engine's decoders (losat/ports: inflate.ts) and kept under its name without the suffix; its ref
   * carries that name and the inflated size. A file whose bytes are not what its name says is
   * refused with the engine's sentence.
   */
  addSource(file: File): Promise<SourceRef>;
  /**
   * Builds the record table of a source with the index scan of the engine's reader `reader` (its
   * program, role and data loaders), with the kind that each record's residues suggest. `onRead` is
   * told, after each range of the source that the scan has taken, how many bytes it has taken and the
   * source's size; never after the call has settled. Rejects with the reader's error, or its refusal
   * in the CLI's words.
   */
  indexSource(sourceId: string, reader: FastaReader, onRead?: (read: number, size: number) => void): Promise<DatasetRevision>;
  /** A new revision of the same record table that leaves out the records `excluded`. */
  reviseDataset(revisionId: string, excluded: readonly number[]): Promise<DatasetRevision>;
  /**
   * The engine input made of the included records of the revisions, in order. A revision
   * that includes every record contributes its source unchanged; a newline is added after
   * a source that does not end with one when another follows (plan §5.3; a CR-only stream
   * keeps CR so NCBI's line reader stays in CR mode, line WQA's D17). `records` comes from
   * the revisions' record tables without rescanning `bytes`; when assembled from multiple
   * sources or a record selection, `assembled` is true so the engine's `register` may report
   * its own reading if line-reader state across parts changes what it reads.
   */
  buildRunInput(revisionIds: readonly string[]): Promise<RunInput>;
  /**
   * The engine's reading of the run input of the revisions with the reader `reader` (its program,
   * role and data loaders; losat/ports: input-check.ts). Resolves with the engine's verdict;
   * rejects only when the check itself cannot run.
   */
  checkInput(reader: FastaReader, revisionIds: readonly string[]): Promise<InputCheck>;
  /**
   * Begins a reading of records with the engine's reader, for the extraction of sequences (domain/extraction.ts):
   * `nextResidues` gives, in parts of about 1 MiB, the letters of the intervals one after another, in the order of
   * `reads`, and undefined at the end. Each record is read once, from its first byte to its last, whatever its
   * intervals, and nothing is read ahead of the calls. A record that the reader does not read as its `length` says
   * rejects `nextResidues`, and ends the reading. `closeResidues` ends it early; an unknown or ended reading is ignored.
   * `residues` (below) wraps the three.
   */
  openResidues(reads: readonly ResidueRead[]): Promise<string>;
  nextResidues(reading: string): Promise<Uint8Array | undefined>;
  closeResidues(reading: string): Promise<void>;
  /** The first `maxBytes` bytes of a source, for its preview. */
  previewSource(sourceId: string, maxBytes: number): Promise<Uint8Array>;
  /**
   * Forgets a source and every revision of it, giving back their memory; later calls that
   * name them reject as for an unknown id. The caller drops only what no one uses
   * (src/application/source-refs.ts). An unknown id is ignored.
   */
  dropSource(sourceId: string): Promise<void>;
}

/** The letters of `reads` (`DatasetStore.openResidues`), read as they are taken; leaving the loop ends the reading. */
export async function* residues(store: DatasetStore, reads: readonly ResidueRead[]): AsyncGenerator<Uint8Array, void, void> {
  const reading = await store.openResidues(reads);
  try {
    for (let part = await store.nextResidues(reading); part !== undefined; part = await store.nextResidues(reading)) yield part;
  } finally {
    await store.closeResidues(reading);
  }
}

export interface ResultSetRef {
  readonly runId: string;
  /** The bytes of each output of the run: the formats that every run writes, and the output of its -outfmt where it has one. */
  readonly byteLengths: Readonly<Record<OutputFormat, number> & Partial<Record<typeof CUSTOM_OUTPUT, number>>>;
  readonly hitCount: number;
  /**
   * The outputs that the run could not write, by stream number: those that the engine said failed (its signal of
   * stream 9, docs/web/abi_v2.md §5: a format that failed alone, or the formats of a search that failed in a run of
   * two searches), each with where its error is, as the engine said. Each is empty (line WQA's sweep, D7, 2026-11-19
   * and 2026-11-20).
   */
  readonly failed: readonly FailedOutput[];
  /**
   * Why the run's archive (stream 13, `archiveOutput` of domain/output-format.ts) is not stored, where the run opened
   * one and lost it; absent where it is stored, or the run opened none. The run keeps its other outputs.
   */
  readonly archiveLost?: ArchiveLoss;
  /**
   * The bytes of the run's archive (stream 13) where the run stored it; absent where it opened none, or lost it
   * (`archiveLost`). An archive of no bytes is none (`archiveOf`, application/run-kept.ts).
   */
  readonly archiveByteLength?: number;
}

/**
 * Why a run's archive is not stored: the storage was full (it is dropped first, so that the run keeps the outputs that
 * dev keeps), or the engine discarded it, with where its error is (its signal of stream 9, docs/web/abi_v2.md §5).
 */
export type ArchiveLoss = { readonly reason: 'storage-full' } | { readonly reason: 'failed'; readonly error: OutputPlace };

/** An output that a run could not write, and where its error is (`ResultSetRef.failed`). */
export interface FailedOutput {
  readonly output: RunOutput;
  readonly error: OutputPlace;
}

/** What `RunStore.keepFailedRun` keeps of a failed run: its outputs, and its warnings. */
export interface KeptRun {
  /** The outputs that the run wrote before its error; undefined where no kept output has bytes, and the run is dropped. */
  readonly result?: ResultSetRef;
  /** What the run wrote to the CLI's standard error before its error; '' where it wrote nothing. */
  readonly diagnostics: string;
}

/** The committed runs whose stored outputs cannot be read back (`RunStore.checkStoredResults`), in the order of the runs. */
export interface StoredResultsCheck {
  /** The browser removed their stored outputs: it answers that they are not found. */
  readonly removed: readonly string[];
  /** Their stored outputs failed to read for another reason. */
  readonly unreadable: readonly string[];
}

/**
 * Outputs of runs. A run is staged from `openRun` until `commitRun`; only committed runs
 * can be read. A staged run that is discarded (cancel, failure) leaves nothing behind.
 */
export interface RunStore {
  /**
   * Stages a run that writes `outputs` (`runStreams` of its argv, domain/output-format.ts: its outputs and its archive;
   * the formats that every run writes always) and returns the sink that its engine writes to. A stream that the run
   * did not open fails it as the engine writes it; an output that the run does not write fails it at the commit.
   * Where the storage runs out, the run's archive (stream 13) is dropped first and the run goes on without it
   * (`ResultSetRef.archiveLost`).
   */
  openRun(runId: string, outputs: readonly StoredOutput[]): Promise<RunOutputSink>;
  /**
   * Waits for the `end` of the run's output and commits it. Rejects, and discards the run,
   * if the output is incomplete or the storage ran out (the error then says so).
   */
  commitRun(runId: string): Promise<ResultSetRef>;
  /** Drops a staged run. Committed and unknown runs are left alone. */
  discardRun(runId: string): Promise<void>;
  /**
   * Keeps a staged run that the engine failed after it began to write (its rejection says so: `runOutputFailedOf`),
   * once its `fail` arrived (losat/ports run-output.ts): the outputs that the engine did not discard, the bytes that the
   * CLI leaves in the output of the argv before its error, are committed as a completed run's are, to be read and
   * exported (`readOutput`, `readOutputRange`), and the warnings that the run wrote to stream 3 before its error come
   * back (UTF-8, as `readDiagnostics` reads a committed run's; docs/web/abi_v2.md §5). The run has no HSP records. Line
   * WQA's sweep, D15, 2026-11-20 (before, a failed run was dropped and only its warnings were read: D3, 2026-11-19).
   * Resolves to undefined, and drops the run, where its output arrived incomplete or could not be stored, and for a run
   * that is not staged.
   */
  keepFailedRun(runId: string): Promise<KeptRun | undefined>;
  /** One output of a committed run, or its archive (stream 13) where the run stored it. */
  readOutput(runId: string, output: StoredOutput): Promise<Uint8Array>;
  /**
   * One output of a committed run, or its archive, as a `File` named `fileName` of media type `type`: the store's file
   * (OPFS: on the disk), not a copy of its bytes, as `getToolOutputFile` gives a tool run's (blast_formatter reads the
   * archive from it: `Coordinator.getArchiveFile`).
   */
  getOutputFile(runId: string, output: StoredOutput, fileName: string, type: string): Promise<File>;
  /** Bytes [start, end) of one output of a committed run (an HSP's row or section). */
  readOutputRange(runId: string, output: RunOutput, start: number, end: number): Promise<Uint8Array>;
  readHits(runId: string): Promise<readonly HspRecord[]>;
  /**
   * The HSP records of a committed run with these indices (`HspRecord.index`, any order, repeats allowed), in that order,
   * with their aligned sequences. It reads the lines of those records only, once it has found where the run's lines are.
   */
  readHspRecords(runId: string, indices: readonly number[]): Promise<readonly HspRecord[]>;
  /**
   * The HSP records of a committed run as columns, without the aligned sequences
   * (domain/hsp-table.ts). The Data worker builds it, so the records never cross to the
   * UI thread as objects (design §10.2).
   */
  readHitTable(runId: string): Promise<HspTable>;
  readDiagnostics(runId: string): Promise<string>;
  deleteRun(runId: string): Promise<void>;
  /**
   * Whether the stored outputs of every committed run are still there: it opens the HSP records
   * of each run (the first block that opening the run asks for) and reads its first byte, a few
   * runs at a time, so it stays quick for hundreds of runs. The browser can remove them under an
   * open tab (WA2-SC-05); the check after the page was hidden (application/attention.ts) asks.
   */
  checkStoredResults(): Promise<StoredResultsCheck>;
}

/** A run of a session file to load: its new ID in this session, and the lengths of its blocks, as the checked manifest gives them. */
export interface SavedRunBlocks {
  readonly runId: string;
  readonly blocks: SessionBlocks;
}

/**
 * The stored streams of runs for session files (docs/web/session_file.md), named as the file's blocks are. A run is
 * saved with `savedStreams` and `readSavedStream`. The runs of a file are loaded all or none: `openSavedRuns`, then for
 * each run its blocks (`appendSavedRun`) and their check (`checkSavedRun`), and `takeSavedRuns` once every run has passed;
 * until then no other method reads one, and `discardSavedRuns` drops them. A call that fails drops the blocks of its run.
 */
export interface SavedRunStore {
  /** The bytes of each stored stream of a committed run. */
  savedStreams(runId: string): Promise<SessionBlocks>;
  /** Bytes [start, end) of a stored stream of a committed run. */
  readSavedStream(runId: string, stream: SessionStream, start: number, end: number): Promise<Uint8Array>;
  /**
   * Begins the loading of runs. Rejects with a StorageFullError, before anything is stored, where their blocks take more
   * than the storage has free, as far as the browser tells. A run ID that is in use is refused.
   */
  openSavedRuns(runs: readonly SavedRunBlocks[]): Promise<void>;
  /**
   * Stores the next bytes of a run that is being loaded: the bytes of each block in order, and the blocks in the order of
   * SESSION_STREAMS. Bytes of another block, and more bytes than the block has, are refused. The caller waits for each
   * call, so that no more than its `bytes` is on the way. Every call is a message to the Data worker, and a view of a
   * larger buffer is copied with all of it: give whole buffers of about 1 MiB (SESSION_READ_BYTES), which are moved.
   */
  appendSavedRun(runId: string, stream: SessionStream, bytes: Uint8Array): Promise<void>;
  /**
   * After the last bytes of a run: checks that each of its blocks is whole, then its HSP records, one by one as the JSON
   * of their lines, before anything makes typed arrays of them (domain/saved-hsp-records.ts). Resolves to why they are
   * not records that the run can have, and the run is then dropped, or to undefined.
   */
  checkSavedRun(runId: string, bounds: HspRecordBounds): Promise<string | undefined>;
  /** Commits the loaded runs `runIds`, all in one step; rejects, and commits none, unless every one has passed `checkSavedRun`. */
  takeSavedRuns(runIds: readonly string[]): Promise<void>;
  /** Drops the runs of `runIds` that are still being loaded, those that passed the check too. Others are left alone. */
  discardSavedRuns(runIds: readonly string[]): Promise<void>;
}

export type StorageBackend = 'opfs' | 'memory';

/**
 * Results kept in memory (no OPFS) may take at most this many bytes in a tab (S09). Memory
 * is then the only copy of the results, so running out of it would end the tab and lose
 * every result; the budget makes it the same recoverable failure as a full OPFS instead.
 * The engine's own memory comes on top (up to 4 GiB less one page, plan TD-7).
 */
export const MEMORY_RESULTS_CAPACITY_BYTES = 512 * 1024 * 1024;
/**
 * MEMORY_RESULTS_CAPACITY_BYTES as the page says it, "512 MB" (of 1024 × 1024 bytes): in the
 * message when it is reached, and in the note that says results are kept in memory. The number and
 * its unit are joined by a no-break space, so that the note never breaks "at most 512" / "MB" on a
 * narrow screen (line WQA's sweep, D9, 2026-11-19).
 */
export const MEMORY_RESULTS_CAPACITY = withUnit(MEMORY_RESULTS_CAPACITY_BYTES / (1024 * 1024), 'MB');

/** Removal of the temporary data that closed tabs left behind (plan §5.6). */
export type CleanupState =
  | { readonly state: 'pending' }
  | { readonly state: 'done'; readonly removedSessions: number }
  | {
      readonly state: 'unavailable';
      /** In LOSAT's words, never the browser's message. */
      readonly reason: string;
      /** The error behind it, "<name>: <message>", for developers (data-error). */
      readonly error?: string;
    };

export interface StorageInfo {
  readonly backend: StorageBackend;
  /** Why OPFS is not used, when the backend is memory: LOSAT's words, never the browser's message. */
  readonly fallbackReason?: string;
  /** The error behind fallbackReason, "<name>: <message>", for developers (data-error). */
  readonly fallbackError?: string;
  /** Bytes that this working session holds in temporary storage. */
  readonly sessionBytes: number;
  /** The browser's estimate for the whole site (`navigator.storage.estimate`); not a guarantee. */
  readonly estimate?: { readonly usage: number; readonly quota: number };
  readonly cleanup: CleanupState;
}

/** Inflated session file stored in session OPFS (`tmp/`) without keeping inflated bytes in page memory. */
export interface SessionFileRef {
  /** Storage token for `dropSessionFile`; undefined when the input file was plain and kept as-is. */
  readonly token?: string;
  readonly file: File;
  readonly name: string;
  readonly size: number;
  /** Original compressed file name when inflated (for example `genome.fa.gz`). */
  readonly inflatedFrom?: string;
}

/** One sealed output kept for a tool run in the Data worker's session storage. */
export interface StoredToolFile {
  readonly key: string;
  readonly name: string;
  readonly size: number;
}

/** Result of sealing a tool run's outputs in the Data worker. */
export interface ToolOutputsSummary {
  readonly stdoutSize: number;
  readonly stderrSize: number;
  readonly files: readonly StoredToolFile[];
}

/** The commands of a staged tool run (`DataGateway.toolOutput`), each answered with a `ToolOutputReply`. */
export type ToolOutputCommand =
  | { readonly id: number; readonly op: 'stdout'; readonly bytes: Uint8Array }
  | { readonly id: number; readonly op: 'stderr'; readonly bytes: Uint8Array }
  | { readonly id: number; readonly op: 'open'; readonly key: string; readonly name: string }
  | { readonly id: number; readonly op: 'write'; readonly key: string; readonly offset: number; readonly bytes: Uint8Array }
  | { readonly id: number; readonly op: 'truncate'; readonly key: string; readonly length: number }
  | { readonly id: number; readonly op: 'close'; readonly key: string }
  | { readonly id: number; readonly op: 'commit' }
  | { readonly id: number; readonly op: 'discard' };

export type ToolOutputReply =
  | { readonly id: number; readonly ok: true; readonly summary?: ToolOutputsSummary }
  | { readonly id: number; readonly ok: false; readonly error: { readonly name: string; readonly message: string } };

export interface ToolRunStore {
  /**
   * Stages a tool run in session storage (`tmp/`), whose outputs `toolOutput` writes. With `madeFrom`, the run is
   * blast_formatter making an output from the archive of that committed search run (WUX-3 design §5.3): its outputs are
   * kept among the search run's, and go with it (`deleteRun` of the search run).
   */
  openToolRun(runId: string, madeFrom?: string): Promise<void>;
  /**
   * Runs a command of staged tool run `runId` (ToolStorageSink), after the run's earlier commands, and answers it; a run that
   * is not staged answers with an error. The command's `bytes` are the gateway's from the call on: the Data worker's client
   * moves their buffer to the worker (infra/data-worker/rpc.ts).
   */
  toolOutput(runId: string, command: ToolOutputCommand): Promise<ToolOutputReply>;
  /** Reads bytes `[start, end)` of a sealed output (`'stdout'`, `'stderr'`, or `'file:N'`) of a tool run. */
  readToolOutputRange(runId: string, key: string, start: number, end: number): Promise<Uint8Array>;
  /** Returns a disk/OPFS-backed `File` for a sealed tool output (for Download, "Use in BLASTN", or Mask). */
  getToolOutputFile(runId: string, key: string, fileName: string): Promise<File>;
  /**
   * Inflates a compressed file (`.gz`, `.bz2`, `.zst`) directly into session OPFS (`tmp/`) and returns
   * an OPFS-backed `File` under its plain name. A plain file is returned as-is without copying.
   */
  inflateToSessionFile(file: File): Promise<SessionFileRef>;
  /** Drops a session file created by `inflateToSessionFile`. Unknown tokens are ignored. */
  dropSessionFile(token: string): Promise<void>;
}

export interface DataGateway extends DatasetStore, RunStore, SavedRunStore, ToolRunStore {
  storageInfo(): Promise<StorageInfo>;
}
