// The engine inside the Engine worker (plan §3.1, §4.6, §4.7): one warm reactor instance,
// serial or threaded, the subject it holds (R1), and one search at a time.
//
// A search: choose the module (threaded for more than one thread, unless threaded
// searches are not possible here, then serial with one thread and the reason), append
// -num_threads and validate that argv (ABI v2 §7), register the query and, unless the
// instance holds it, the subject, compare the records that the engine read with the
// record tables (plan §5.4; a difference stops the run before any output), run, and send
// the output streams to the Data worker (through the page; ports/run-output.ts), with the engine's signal of each output that
// failed (stream 9: the Data worker drops what it received of that output). A BLASTN search
// with -window_masker_db also gives the engine the counts file, which the instance holds for
// later BLASTN searches. A search with -conffile gives the engine the registry file for that
// search only, and one with -import_search_strategy the search strategy file; the files that a run makes besides its outputs (stream 8: the file of
// -logfile) come back with its result, or with its error when it fails (line RG E1w-3b); they
// never go to the Data worker. Where the run's messages go (stream 10: the diagnostics, the file of
// -logfile, or nowhere) comes back with its result too (line WQA's sweep, D7, 2026-11-20), and so does
// the text that a run prints in place of a search (stream 11: the command line's help or version), which
// registers no input (line WQA's D14, 2026-11-20). The warnings of a run (stream 3) go to the Data worker;
// a run that the engine failed ends its output with `fail`, so that the Data worker keeps those of a failed
// run (line WQA's sweep, D3, 2026-11-19). A run's files (`files`: the database of -db, the lists of its
// filters) are the files of the instance's working directory for that run (run-directory.ts), which the
// engine opens by name and reads in place; a run of -db takes no subject (line WQA D12a, 2026-11-20).
import { recordMismatch, withFoundSubjects, type RecordKeys } from '../../domain/dataset.js';
import { failureText, isInstanceOf } from '../../domain/failure.js';
import { namedRunFiles, readStoredZip, type MessagePlace, type OutputPlace, type RunFile } from '../../domain/run-files.js';
import { InputMismatchError, RunFileChangedError, withRunFiles, withRunOutputFailed, type EnginePhase, type StartInfo, type ToolValidation } from '../../ports/engine.js';
import { DIAGNOSTICS_STREAM, isStoredOutput, OUTPUT_STREAMS, type OutputStream, type RunOutputSink } from '../../ports/run-output.js';
import { countsEnds, type CountsUse } from '../../domain/counts.js';
import type { StoredOutput } from '../../domain/output-format.js';
import { type DirectoryFrame, ownedFrame, type ToolFrame } from '../../domain/tool-frames.js';
import {
  discardSignal,
  DISCARD_STREAM,
  EngineCallError,
  FILE_REGISTRY,
  FILE_SEARCH_STRATEGY,
  FILE_WINDOW_MASKER_COUNTS,
  loadFile,
  MESSAGES_STREAM,
  messagesSignal,
  PRINTED_STREAM,
  ROLE_QUERY,
  ROLE_SUBJECT,
  RUN_FILES_STREAM,
  type FileInfo,
  type RegisteredInputs,
  type RunResponse,
  EngineStoppedError,
} from '../reactor/abi.js';
import { sha256Hex } from '../digest.js';
import type { ReactorArtifact } from '../reactor/artifact.js';
import { InputShare } from '../reactor/input-share.js';
import { instantiateSerial, instantiateThreadedMain, type ReactorInstance } from '../reactor/instance.js';
import { RunDirectory, TABLE_BYTES } from '../reactor/run-directory.js';
import { createSharedMemory } from '../reactor/shared-memory.js';
import { RunOutputWriter } from '../run-output/writer.js';
import { PieceSource } from '../reactor/input-source.js';
import type { InstanceUse } from './instance-use.js';
import type {
  RuntimePath,
  WorkerCounts,
  WorkerInput,
  WorkerRun,
  WorkerRunResult,
  WorkerTool,
  WorkerToolResult,
  WorkerToolValidate,
} from './protocol.js';
import { ThreadHost } from './thread-host.js';
import { warmUp } from './warm-up.js';

export interface RuntimeOptions {
  readonly serial: () => Promise<WebAssembly.Module>;
  readonly threads: () => Promise<{ readonly module: WebAssembly.Module; readonly artifact: ReactorArtifact }>;
  readonly builds: { readonly serial: string; readonly threads: string };
  /**
   * Whether the threaded instance is in use, shared with the Gateway (instance-use.ts): the
   * calls into it and the threads of its search pool count, and the Gateway ends this worker
   * during a use only after the keeper's grow (gateway.ts, retire). Undefined where the page
   * cannot share memory with a worker: the threaded module does not start then.
   */
  readonly use: InstanceUse | undefined;
  /** Test builds only: called before each output of a search, which it may stop by throwing. */
  readonly beforeOutput?: () => void;
  /** Test builds only: called at the start of each use of the threaded instance (a search, a warm-up). */
  readonly onUse?: () => void;
}

/**
 * Where a tool run's streams go as the tool writes them (`EngineRuntime.tool`). Each chunk is a copy that the receiver owns
 * (the Engine worker transfers its buffer), and a frame of bytes holds its own copy.
 */
export interface ToolPosts {
  chunk(stream: 'stdout' | 'stderr', bytes: Uint8Array): void;
  file(frame: ToolFrame): void;
  /** A frame of a file that the run writes in its directory, posted while the run goes on (run-directory.ts). */
  directory(frame: DirectoryFrame): void;
  /** A new whole percent of the input that the run has read (`WorkerTool.input`). */
  inputRead(percent: number): void;
}

interface Retained {
  readonly key: string;
  /** Whether the engine read the subject with NCBI's data loaders on (a run with them on takes no subject read with them off). */
  readonly dataLoaders: boolean;
  readonly handle: number;
  readonly records: RecordKeys;
}

/** The WindowMasker counts file that the instance holds: at most one (DESIGN_ww1 §5). */
interface HeldCounts {
  readonly key: string;
  readonly handle: number;
  readonly info: FileInfo;
}

interface Loaded {
  readonly path: RuntimePath;
  readonly instance: ReactorInstance;
  /** The run's working directory of the instance (run-directory.ts): the files of the run that it runs. */
  readonly directory: RunDirectory;
  readonly threads?: ThreadHost;
  runs: number;
  retained: Retained | undefined;
  /** The counts file of BLASTN's -window_masker_db that the instance holds. */
  counts: HeldCounts | undefined;
  /** The argvs (without -num_threads) of the searches and warm-ups that ran on this instance. */
  readonly ran: Set<string>;
  /** A serial instance that a check of a tool's words loaded because none was loaded, which nothing else has used (`unused`). */
  checkOnly: boolean;
}

/** Why this worker cannot run the threaded module, or undefined if it may. */
export function threadedSupport(): string | undefined {
  if (globalThis.crossOriginIsolated !== true) {
    return 'this page is not cross-origin isolated, so the browser does not allow memory shared between threads';
  }
  if (typeof SharedArrayBuffer !== 'function') return 'this browser has no SharedArrayBuffer';
  if (typeof Atomics?.wait !== 'function') return 'this browser cannot wait on shared memory in a worker';
  // The page waits for its threads' signals without blocking (signals.ts): a browser without Atomics.waitAsync (Firefox
  // before 145, Safari before 16.4) gets no InstanceUse from the Gateway (gateway.ts, pageSharesMemory). Its own reason
  // here, before the Worker check: Firefox 79-144 was told "this page cannot share memory" (prepare), which sent the
  // user to the page's isolation; Safari 15.2-15.4, which starts no worker from a worker (MDN browser-compat-data
  // api/Worker.json: worker_support Safari 16.4, nested workers from 15.5 by a note under ecmascript_modules), "this
  // browser cannot start workers from a worker", which did not say that a newer version can; Safari 15.5-16.3 most
  // likely the Firefox words (not checked on a device).
  if (typeof Atomics.waitAsync !== 'function') return 'this browser version cannot run a search on several threads; a newer version can';
  if (typeof Worker !== 'function') return 'this browser cannot start workers from a worker';
  return undefined;
}

export class EngineRuntime {
  private loaded: Loaded | undefined;
  private threadedUnavailable: string | undefined;

  constructor(private readonly options: RuntimeOptions) {}

  async run(request: WorkerRun, output: RunOutputSink, phase: (phase: EnginePhase) => void): Promise<WorkerRunResult> {
    phase('preparing');
    // A search of more than one thread that cannot run threaded runs on the serial module
    // with -num_threads 1 and the reason (plan §4.7).
    let fallbackReason: string | undefined;
    let loaded: Loaded | undefined;
    if (request.threads > 1) fallbackReason = this.threadedUnavailable;
    if (request.threads > 1 && fallbackReason === undefined) {
      try {
        loaded = await this.load('threaded');
      } catch (error) {
        // Not possible in this browser or page: later searches of this runtime run serially too.
        this.threadedUnavailable = `the threaded engine could not start: ${failureText(error).message}`;
        fallbackReason = this.threadedUnavailable;
      }
      try {
        await loaded?.threads!.prepare(request.threads - 1);
      } catch (error) {
        // A thread worker that did not become ready: the next search tries with new ones.
        fallbackReason = `the threaded engine could not start: ${failureText(error).message}`;
        this.dispose();
        loaded = undefined;
      }
    }
    loaded ??= await this.load('serial');
    // The calls into the threaded instance are a use from the first until the last has
    // returned; its threads count themselves (ThreadHost.spawn). The search is synchronous.
    const use = loaded.path === 'threaded' ? this.options.use : undefined;
    // The counts file first: `validate` (in `search`) checks it where the command line does
    // (after -dust, before the query range and the other options; ABI v2 §4), and the command
    // line reads it before the queries. A counts file that is released or loaded here is not
    // held together with the inputs of this run, and a replaced one is not held with its
    // successor. Its calls into the instance are uses of their own, with the file's chunks read
    // between them.
    let windowMasker: CountsUse | undefined;
    const named: number[] = [];
    try {
      windowMasker = await this.counts(loaded, request, use);
      // The registry file of -conffile, which the start of `validate` and `run` reads (ABI v2 §4),
      // for this search only (`search` releases it): the start of every later call would read a file
      // named `.ncbirc` or `<program>.ini` as the CLI reads one in its directory. After the counts
      // file, whose name it cannot take while the instance holds that file.
      if (request.conffile !== undefined) {
        const { name, file } = request.conffile;
        named.push((await loadFile(loaded.instance.abi, FILE_REGISTRY, name, file, (body) => inUse(use, body))).handle);
      }
      // The search strategy of -import_search_strategy, which `validate`, `register_inputs` and `run` read: in the same way.
      if (request.strategy !== undefined) {
        const { name, file } = request.strategy;
        named.push((await loadFile(loaded.instance.abi, FILE_SEARCH_STRATEGY, name, file, (body) => inUse(use, body))).handle);
      }
    } catch (error) {
      // A trap while a file was given to the engine: the next search loads the module again
      // (a stopped threaded instance is ended by the Gateway, as in `search`).
      const { abi } = loaded.instance;
      if (abi.stoppedBy === undefined && named.length > 0) inUse(use, () => named.forEach((handle) => abi.fileRelease(handle)));
      if (abi.stoppedBy !== undefined && loaded.path === 'serial') this.dispose();
      throw error;
    }
    if (use !== undefined && !use.enter()) throw new Error(ENDING);
    try {
      if (use !== undefined) this.options.onUse?.();
      return this.search(loaded, request, output, fallbackReason, phase, windowMasker, named);
    } finally {
      use?.leave();
    }
  }

  /**
   * Runs a tool (ABI v2 `losat_web2_tool`, version 13) on the serial instance, in the run's working directory that
   * `request.files` makes (as a search of -db has it), and gives its standard output, standard error and the frames of its
   * files to `posts` as the engine emits them: nothing of them is held here (D-WW3-6). The directory is writable for the
   * run (version 17; line NP WW4b1, D-WW4b-1, 2026-11-27): the files that the tool writes with the command line's file
   * calls (makeblastdb's database) go to `posts` as frames numbered apart from those of stream 12: the bytes of a large
   * file while the run writes them, and, after the engine's call, the rest of the files that the run left there with
   * their names, by name in byte order (run-directory.ts).
   * The instance's retained subject and counts file are released first, so that the memory and the names of the instance
   * are the tool's, and the files go back to nothing after the run. Resolves with the exit status, which the engine
   * returns for every status; an error is the engine's (a name that is not a tool), a stop of the instance, which the
   * next run starts again, or a file that is not as the page read it (`failureOf`), whatever status the tool ended with.
   */
  async tool(request: WorkerTool, posts: ToolPosts, phase: (phase: EnginePhase) => void = () => undefined): Promise<WorkerToolResult> {
    const loaded = await this.load('serial');
    const abi = loaded.instance.abi;
    try {
      this.releaseRetained(loaded);
      this.releaseCounts(loaded, undefined);
      const files = request.files ?? [];
      loaded.directory.open(files, {
        writable: true,
        ...(request.blastdb === undefined ? {} : { blastdb: request.blastdb }),
        ...(request.input === undefined ? {} : { share: new InputShare(files, request.input, (percent) => posts.inputRead(percent)) }),
        give: (frame) => posts.directory(frame),
      });
      // The engine's standard error of this run only, for a stop message.
      loaded.instance.wasi.clear();
      const linearBytesBefore = abi.memoryBytes();
      phase('running');
      const status = abi.tool(request.argv, {
        stdout: (bytes) => posts.chunk('stdout', bytes.slice()),
        stderr: (bytes) => posts.chunk('stderr', bytes.slice()),
        file: (frame) => posts.file(ownedFrame(frame)),
      });
      const { refused } = loaded.directory;
      if (refused !== undefined) throw refused;
      loaded.directory.giveWritten();
      const { marks } = loaded.directory;
      loaded.runs++;
      return {
        status,
        memory: { linearBytesBefore, linearBytesAfter: abi.memoryBytes(), instanceRuns: loaded.runs },
        ...(loaded.counts === undefined ? {} : { countsBytes: loaded.counts.info.size }),
        ...(marks.size === 0 ? {} : { marks }),
      };
    } catch (error) {
      throw failureOf(loaded.directory, error);
    } finally {
      // The run's files are let go (as after a search); a stopped instance is loaded again by the next run.
      if (abi.stoppedBy === undefined) loaded.directory.open([]);
      else this.dispose();
    }
  }

  /**
   * The check of a tool's words (`losat_web2_validate` with a tool's name as `argv[0]`) on the instance that is loaded, with the
   * files of the run's directory opened as `tool` opens them: the check reads the run's registry files (`-conffile`,
   * `.ncbirc`, `windowmasker.ini`) as the command line does. Both modules export it, so a threaded runtime that the searches
   * use stays as it is (its thread workers, the subject and the counts file that it retains, its warm-up): the check takes
   * none of it and needs no memory of its own, and the files go afterwards. The serial instance is loaded only when none is.
   * The calls into a threaded instance are a use, as a search's are. A stopped instance is handled as after a search: the
   * serial one is loaded again by the next call, and the threaded one is ended with its worker by the Gateway (`search`).
   */
  async validateTool(request: WorkerToolValidate): Promise<ToolValidation> {
    const held = this.loaded;
    const none = held === undefined || held.instance.abi.stoppedBy !== undefined;
    const loaded = none ? await this.load('serial') : held;
    // The check made this instance: a preparation for a threaded search may replace it (`prepare`).
    if (none) loaded.checkOnly = true;
    const abi = loaded.instance.abi;
    const use = loaded.path === 'threaded' ? this.options.use : undefined;
    try {
      return inUse(use, () => {
        loaded.directory.open(request.files ?? []);
        loaded.instance.wasi.clear();
        const verdict = abi.validateTool(request.argv);
        const { refused } = loaded.directory;
        if (refused !== undefined) throw refused;
        return verdict;
      });
    } catch (error) {
      throw failureOf(loaded.directory, error);
    } finally {
      if (abi.stoppedBy === undefined) loaded.directory.open([]);
      else if (loaded.path === 'serial') this.dispose();
    }
  }

  /** The search of `run` on the instance that `run` chose, with the handles of the named files (registry, search strategy) that `run` gave the engine. */
  private search(
    loaded: Loaded,
    request: WorkerRun,
    output: RunOutputSink,
    fallbackReason: string | undefined,
    phase: (phase: EnginePhase) => void,
    windowMasker: CountsUse | undefined,
    named: number[],
  ): WorkerRunResult {
    const threads = loaded.path === 'threaded' ? request.threads : 1;
    const argv = [...request.argv, '-num_threads', String(threads)];
    const abi = loaded.instance.abi;
    // What the engine holds for this search alone: the files of -conffile and -import_search_strategy, the query, and the
    // subject of inputs read together for this argv (`registerInputs`). Each is released once, before
    // `end` or when the search fails, unless the instance stopped.
    let query: number | undefined;
    let ownSubject: number | undefined;
    const release = () => {
      if (abi.stoppedBy !== undefined) return;
      if (query !== undefined) {
        const handle = query;
        query = undefined;
        abi.release(handle);
      }
      if (ownSubject !== undefined) {
        const handle = ownSubject;
        ownSubject = undefined;
        abi.release(handle);
      }
      for (const handle of named.splice(0)) abi.fileRelease(handle);
    };
    try {
      // The files that the argv names, opened by the engine from here on (validate checks some of them, as the CLI does),
      // and the BLASTDB of the run's command, which the engine reads at the start of the run (ABI v2 §3).
      loaded.directory.open(request.files ?? [], request.blastdb === undefined ? { threads } : { blastdb: request.blastdb, threads });
      const validation = abi.validate(argv);
      if (!validation.ok) throw new EngineCallError(validation.message);
      // The inputs are read with the data loaders of the argv's registry, as the CLI reads them (line WQA's D16, 2026-11-20).
      const { dataLoaders } = validation;
      const started = abi.start(argv);
      if (!started.ok) throw new EngineCallError(started.message);
      // A run that prints the command line's help or version in place of a search reads no input, as the command line
      // reads no file for it (ABI v2 §4): nothing is registered, and the run takes the handles 0 (line WQA's D14).
      const prints = started.start.prints !== null;
      // A search of -db searches the database of its directory: it has no subject, and the engine takes subject handle 0
      // (ABI v2 §4). A search of -in_pssm or -in_msa reads its query from its directory: it has no FASTA query, and the
      // engine takes query handle 0 (ABI v2 §4, version 16).
      const database = started.start.database;
      const fileQuery = started.start.queryFile != null;
      if (!prints && fileQuery && request.query !== undefined) throw new EngineCallError('a run of -in_pssm or -in_msa has no query: give no query');
      if (!prints && !fileQuery && request.query === undefined) throw new EngineCallError('this run needs a query (or -in_pssm / -in_msa)');
      if (!prints && database && request.subject !== undefined) throw new EngineCallError('a run of -db has no subject: give no subject');
      if (!prints && !database && request.subject === undefined) throw new EngineCallError('this run needs a subject (or -db)');
      // -parse_deflines (line WQA's sweep, D7, 2026-11-19): the CLI reads the subjects and then the
      // query of this argv in one scope of IDs, so the engine reads both inputs together for it, and
      // the two handles are this search's alone. The retained subject, read without the IDs, is
      // released first: the instance does not hold two copies of the subject.
      let together: RegisteredInputs | undefined;
      if (!prints && started.start.registerInputs && !(database && fileQuery)) {
        if (!database) this.releaseRetained(loaded);
        together = fromPieces([request.query, request.subject], (query, subject) => abi.registerInputs(argv, query, subject));
        ownSubject = together.subject?.handle;
      }
      let handles: readonly [number, number] = [0, 0];
      let subjectRetained = false;
      let readQuery: RecordKeys | undefined;
      let readSubject: RecordKeys | undefined;
      // The program of a search strategy file reads the inputs (`registerInputs`), another one than the argv's where the
      // file is of another: its reading stands, as that of an assembled input does.
      const readingStands = (input: { readonly assembled?: boolean }) => input.assembled === true || request.strategy !== undefined;
      if (!prints) {
        let queryHandle = 0;
        const givenQuery = request.query;
        if (givenQuery !== undefined) {
          const registered = together?.query ?? fromPieces([givenQuery], (source) => abi.register(request.program, ROLE_QUERY, dataLoaders, false, source));
          query = registered.handle;
          const queryMismatch = recordMismatch(givenQuery.records, registered.records);
          if (queryMismatch !== undefined) {
            if (readingStands(givenQuery)) readQuery = registered.records;
            else throw new InputMismatchError('query', queryMismatch);
          }
          queryHandle = registered.handle;
        }
        const given = request.subject;
        subjectRetained = given !== undefined && together === undefined && this.retains(loaded, given, dataLoaders);
        let subjectHandle = 0;
        if (given !== undefined) {
          const subject = together?.subject ?? this.subject(loaded, given, request.program, dataLoaders);
          const subjectMismatch = recordMismatch(given.records, subject.records);
          if (subjectMismatch !== undefined) {
            if (readingStands(given)) readSubject = subject.records;
            else throw new InputMismatchError('subject', subjectMismatch);
          }
          subjectHandle = subject.handle;
        }
        handles = [queryHandle, subjectHandle];
      }
      const readRecords =
        readQuery === undefined && readSubject === undefined
          ? undefined
          : { ...(readQuery === undefined ? {} : { query: readQuery }), ...(readSubject === undefined ? {} : { subject: readSubject }) };
      const readIds = together?.shownIds;

      const writer = new RunOutputWriter(output);
      const linearBytesBefore = abi.memoryBytes();
      // The engine's standard error of this search only, for a stop message.
      loaded.instance.wasi.clear();
      phase('running');
      // The run's files (stream 8) stay here, apart from the outputs, and so does where its messages go (stream 10).
      // The text that the run prints in place of a search (stream 11) stays here too.
      const archive: Uint8Array[] = [];
      const printed: Uint8Array[] = [];
      let messages: MessagePlace | undefined;
      let response: RunResponse;
      try {
        response = abi.run(argv, ...handles, (stream, bytes) => {
          this.options.beforeOutput?.();
          if (stream === RUN_FILES_STREAM) archive.push(bytes.slice());
          else if (stream === PRINTED_STREAM) printed.push(bytes.slice());
          else if (stream === MESSAGES_STREAM) messages = messagesPlace(bytes);
          else if (stream === DISCARD_STREAM) writer.discard(...discardedOutput(bytes));
          else if (OUTPUT_STREAMS.includes(stream as OutputStream)) writer.write(stream as OutputStream, bytes);
        });
      } catch (error) {
        // A run that the engine failed gives the files that it made (TBLASTX's file of -logfile holds
        // its error), and ends its output with `fail`, so that the Data worker keeps what it wrote to
        // the CLI's standard error before its error (stream 3; line WQA's sweep, D3, 2026-11-19); a
        // stop does neither (the chunks before a trap are discarded, ABI v2 §4), nor does a run that was refused a file.
        if (abi.stoppedBy !== undefined || loaded.directory.refused !== undefined) throw error;
        writer.fail();
        throw failedWithFiles(error, archive, started.start);
      }
      const { refused } = loaded.directory;
      if (refused !== undefined) throw refused;
      const runFiles = readRunFiles(archive, started.start);
      if (messages === undefined) throw new Error(`the engine did not say where the messages of the run go (stream ${MESSAGES_STREAM})`);
      // A subject that the run found as a query is shown as that query in every output of the run: the ID that the run
      // reported replaces the one read before the search, and its letters the record's (ABI v2 §9 *found*; decisions
      // D-53-1 and D-53-2). Only a run that read its inputs with their IDs (-parse_deflines) finds one.
      const { found, databaseListApplied } = response;
      if (found.length > 0 && readIds === undefined) throw new Error('the run reported found subjects without reading the IDs of its inputs');
      const shownIds = readIds === undefined ? undefined : withFoundSubjects(readIds, found);
      const linearBytesAfter = abi.memoryBytes();
      loaded.runs++;
      loaded.ran.add(request.argv.join('\0'));
      // The last call into the instance comes before `end`: a failure after it must not
      // follow an output that the data layer may already commit.
      release();
      phase('finalizing');
      writer.end();
      const path = loaded.path;
      return {
        path,
        threads,
        engineBuild: path === 'threaded' ? this.options.builds.threads : this.options.builds.serial,
        ...(fallbackReason === undefined ? {} : { fallbackReason }),
        memory: { linearBytesBefore, linearBytesAfter, instanceRuns: loaded.runs },
        subjectRetained,
        messages,
        ...(shownIds === undefined ? {} : { shownIds }),
        ...(windowMasker === undefined ? {} : { windowMasker }),
        ...(loaded.counts === undefined ? {} : { countsBytes: loaded.counts.info.size }),
        ...(runFiles.length === 0 ? {} : { runFiles }),
        ...(prints ? { printed: joined(printed) } : {}),
        ...(readRecords === undefined ? {} : { readRecords }),
        ...(databaseListApplied === undefined ? {} : { databaseListApplied }),
      };
    } catch (error) {
      throw failureOf(loaded.directory, error);
    } finally {
      if (abi.stoppedBy === undefined) {
        release();
        // The run's files are let go: an idle worker keeps no File of the user's (review of D12a, low 6).
        loaded.directory.open([]);
      }
      // A stopped threaded instance keeps its thread workers and the keeper: threads of the
      // search may still run and grow the memory. They count as a use, so the Gateway, which
      // ends the runtime on the stop, ends this worker once the keeper has grown the memory
      // (gateway.ts, retire).
      else if (loaded.path === 'serial') this.dispose();
    }
  }

  /**
   * Starts what a search of `threads` threads starts before it runs: the module's instance
   * and, for the threaded module, its thread workers. With the search's `argv` (program
   * first, without -num_threads), it then runs that search once on one thread on built-in
   * sequences (warm-up.ts) unless one like it ran on the instance. It never ends a working
   * instance of the other module: a queued search may still use it and the subject it holds (a serial instance that only a check
   * loaded does not count: `unused`).
   * A failure is thrown; `run` loads and prepares again and handles it as before. The Engine
   * worker calls `prepare` and `run` one after another, never together.
   */
  async prepare(threads: number, argv?: readonly string[]): Promise<void> {
    const path: RuntimePath = threads > 1 && this.threadedUnavailable === undefined ? 'threaded' : 'serial';
    const current = this.loaded;
    // A serial instance that only a check of a tool's words loaded (none was loaded) holds nothing that a queued search
    // needs: the preparation for a threaded search replaces it.
    if (current !== undefined && current.path !== path && current.instance.abi.stoppedBy === undefined && !unused(current)) return;
    if (path === 'serial') {
      const loaded = await this.load('serial');
      loaded.checkOnly = false;
      if (argv !== undefined) this.warmUp(loaded, argv);
      return;
    }
    let loaded: Loaded;
    try {
      loaded = await this.load('threaded');
    } catch (error) {
      // As in run: later searches of this runtime run serially, with this reason.
      this.threadedUnavailable = `the threaded engine could not start: ${failureText(error).message}`;
      throw error;
    }
    try {
      await loaded.threads!.prepare(threads - 1);
    } catch (error) {
      // The search starts new thread workers rather than meeting the failed one.
      this.dispose();
      throw error;
    }
    if (argv !== undefined) this.warmUp(loaded, argv);
  }

  /** The warm-up of `argv`, unless a search or warm-up like it ran on the instance. */
  private warmUp(loaded: Loaded, argv: readonly string[]): void {
    const key = argv.join('\0');
    if (loaded.ran.has(key)) return;
    // Its calls into the threaded instance are a use, as a search's are (run).
    const use = loaded.path === 'threaded' ? this.options.use : undefined;
    if (use !== undefined && !use.enter()) return;
    try {
      if (use !== undefined) this.options.onUse?.();
      loaded.ran.add(key);
      // On built-in sequences, with no file.
      loaded.directory.open([]);
      warmUp(loaded.instance.abi, argv);
      loaded.instance.wasi.clear();
    } finally {
      use?.leave();
    }
    // The next search loads the module again.
    if (loaded.instance.abi.stoppedBy !== undefined) this.dispose();
  }

  /**
   * Ends the instance and its thread workers, and returns true; false, ending nothing, once the
   * Gateway ends this runtime: it may be waiting for the answer of the keeper, which ends with
   * the thread workers (ThreadHost.terminate).
   */
  dispose(): boolean {
    const threads = this.loaded?.threads;
    if (threads !== undefined ? !threads.terminate() : this.options.use?.retiring() === true) return false;
    this.loaded = undefined;
    return true;
  }

  /**
   * The counts file of the search, by the rules of retention (DESIGN_ww1 §5): the instance holds
   * at most one; the same one (key) is used again; it is released before a search of another
   * program (the memory goes back to that search), before a different one is loaded (never two at
   * once), and with the instance (`dispose`). A BLASTN search without -window_masker_db keeps
   * it. A file is given to the engine in the 'preparing' phase only. Returns what the search did
   * with the file, if it has one.
   */
  private async counts(loaded: Loaded, request: WorkerRun, use: InstanceUse | undefined): Promise<CountsUse | undefined> {
    const wanted = request.windowMasker;
    if (request.program !== 'blastn') {
      this.releaseCounts(loaded, use);
      return undefined;
    }
    if (wanted === undefined) return undefined;
    const ends = await sha256Hex(await countsEnds(wanted.blob));
    const key = `${wanted.key} ${ends}`;
    const held = loaded.counts;
    if (held?.key === key) {
      return { name: wanted.name, size: held.info.size, sha256: held.info.sha256, ends, retained: true, loadMs: 0 };
    }
    this.releaseCounts(loaded, use);
    const started = performance.now();
    const info = await this.loadCounts(loaded, wanted, key, use);
    return { name: wanted.name, size: info.size, sha256: info.sha256, ends, retained: false, loadMs: Math.round(performance.now() - started) };
  }

  private releaseCounts(loaded: Loaded, use: InstanceUse | undefined): void {
    const held = loaded.counts;
    if (held === undefined) return;
    loaded.counts = undefined;
    inUse(use, () => loaded.instance.abi.fileRelease(held.handle));
  }

  /** Gives the file to the engine in chunks (`loadFile`), ends it, and holds it. */
  private async loadCounts(loaded: Loaded, wanted: WorkerCounts, key: string, use: InstanceUse | undefined): Promise<FileInfo> {
    const info = await loadFile(loaded.instance.abi, FILE_WINDOW_MASKER_COUNTS, wanted.name, wanted.blob, (body) => inUse(use, body));
    loaded.counts = { key, handle: info.handle, info };
    return info;
  }

  /**
   * Whether the instance retains the run's subject: the same key, read with the data loaders on, or
   * off as the run has them (a subject read with them on is the one that a reader without them reads).
   */
  private retains(loaded: Loaded, given: WorkerInput, dataLoaders: boolean): boolean {
    const retained = loaded.retained;
    return retained !== undefined && retained.key === given.key && (retained.dataLoaders || !dataLoaders);
  }

  /** The subject handle: the retained one if it is the run's (`retains`), else a new registration. */
  private subject(loaded: Loaded, given: WorkerInput, program: string, dataLoaders: boolean): Retained {
    const abi = loaded.instance.abi;
    if (this.retains(loaded, given, dataLoaders)) return loaded.retained!;
    this.releaseRetained(loaded);
    const registered = fromPieces([given], (source) => abi.register(program, ROLE_SUBJECT, dataLoaders, false, source));
    loaded.retained = { key: given.key, dataLoaders, handle: registered.handle, records: registered.records };
    return loaded.retained;
  }

  /** Releases the subject that the instance retains, if it retains one. */
  private releaseRetained(loaded: Loaded): void {
    if (loaded.retained === undefined) return;
    const handle = loaded.retained.handle;
    loaded.retained = undefined;
    loaded.instance.abi.release(handle);
  }

  private async load(path: RuntimePath): Promise<Loaded> {
    const current = this.loaded;
    if (current?.path === path && current.instance.abi.stoppedBy === undefined) return current;
    // The keeper of the latest ThreadHost answers the Gateway (signals.ts, keep): the keeper of the other memory ends first.
    if (!this.dispose()) throw new Error(ENDING);
    if (path === 'serial') {
      const directory = new RunDirectory();
      const instance = await instantiateSerial(await this.options.serial(), directory);
      this.loaded = { path, instance, directory, runs: 0, retained: undefined, counts: undefined, ran: new Set(), checkOnly: false };
      return this.loaded;
    }
    const unsupported = threadedSupport();
    if (unsupported !== undefined) throw new Error(unsupported);
    const { use } = this.options;
    if (use === undefined) throw new Error('this page cannot share memory with the engine worker');
    const { module, artifact } = await this.options.threads();
    // The maximum that the module declares, or a smaller one where the browser cannot
    // reserve it; never a larger one (plan TD-7).
    const { memory, maximumPages } = createSharedMemory(artifact.memory);
    // The table of the directory's descriptors, which every thread of the instance shares.
    const directory = new RunDirectory(new SharedArrayBuffer(TABLE_BYTES));
    const threads = new ThreadHost({
      module,
      memory,
      maximumPages,
      ...(artifact.guardCellsBase === undefined ? {} : { guardCellsBase: artifact.guardCellsBase }),
      use,
      directory,
    });
    try {
      const instance = await instantiateThreadedMain(module, memory, threads.spawn, directory);
      this.loaded = { path, instance, directory, threads, runs: 0, retained: undefined, counts: undefined, ran: new Set(), checkOnly: false };
      return this.loaded;
    } catch (error) {
      threads.terminate();
      throw error;
    }
  }
}

/** Whether a serial instance was loaded by a check and has run nothing and holds no subject, counts file or warm-up since. */
function unused(loaded: Loaded): boolean {
  return loaded.checkOnly && loaded.runs === 0 && loaded.ran.size === 0 && loaded.retained === undefined && loaded.counts === undefined;
}

/**
 * What a run on the files of `directory` that failed with `error` is told as: the file that it was refused, where there is one
 * (`RunDirectory.refused`), because the engine's error or stop came of that. Its `cause` is a stop, which the page is to know of
 * (engine-worker.ts), else the browser's error, else the engine's.
 */
function failureOf(directory: RunDirectory, error: unknown): unknown {
  const { refused } = directory;
  if (refused === undefined || error instanceof RunFileChangedError) return error;
  return refused.cause === undefined || error instanceof EngineStoppedError ? new RunFileChangedError(refused.fileName, { cause: error }) : refused;
}

/**
 * Registers inputs from the pieces that the run's message moved here (none: an empty input), and gives their memory back, so
 * that no input is held a second time during the search.
 */
function fromPieces<T>(inputs: ReadonlyArray<WorkerInput | undefined>, register: (...sources: PieceSource[]) => T): T {
  const sources = inputs.map((input) => new PieceSource(input?.pieces ?? []));
  try {
    return register(...sources);
  } finally {
    for (const source of sources) source.free();
  }
}

/** A runtime that the Gateway ends starts nothing and makes no call into its threaded instance. */
const ENDING = 'the runtime is ending';

/**
 * Calls into the instance without a wait between them, counted as a use of the threaded
 * instance (instance-use.ts): `use` is undefined for the serial instance.
 */
function inUse<T>(use: InstanceUse | undefined, body: () => T): T {
  if (use !== undefined && !use.enter()) throw new Error(ENDING);
  try {
    return body();
  } finally {
    use?.leave();
  }
}

/**
 * The output that the engine's signal of stream 9 names (ABI v2 §5), an output stream of the run
 * that failed, and where its error is: stream 3 (the diagnostics), stream 8 (the run's files: the
 * file of -logfile), nowhere, or the error that ended the run (an output that a failed run does not keep, version 7). Another
 * number breaks the ABI.
 */
function discardedOutput(bytes: Uint8Array): [StoredOutput, OutputPlace] {
  const { stream, errorStream, ended } = discardSignal(bytes);
  if (!isStoredOutput(stream)) throw new Error(`the engine discarded stream ${stream}, which is not an output of a run`);
  const error: OutputPlace | undefined = ended ? 'run' : errorStream === undefined ? 'nowhere' : PLACES.get(errorStream);
  if (error === undefined) throw new Error(`the engine put the error of output stream ${stream} on stream ${errorStream}, which holds no error`);
  return [stream, error];
}

/**
 * Where the run's messages go, as the engine's signal of stream 10 says (ABI v2 §5): stream 3 (the diagnostics), stream 8
 * (the run's files: the file of -logfile) or nowhere. Another number breaks the ABI (line WQA's sweep, D7, 2026-11-20).
 */
function messagesPlace(bytes: Uint8Array): MessagePlace {
  const stream = messagesSignal(bytes);
  const place = stream === undefined ? 'nowhere' : PLACES.get(stream);
  if (place === undefined) throw new Error(`the engine put the messages of the run on stream ${stream}, which holds no messages`);
  return place;
}

/** The place of messages that a signal of stream 9 or 10 gives as a stream (ABI v2 §5). */
const PLACES: ReadonlyMap<number, MessagePlace> = new Map([
  [DIAGNOSTICS_STREAM, 'diagnostics'],
  [RUN_FILES_STREAM, 'logfile'],
]);

/** The chunks of a stream as one array. */
function joined(chunks: readonly Uint8Array[]): Uint8Array {
  const bytes = new Uint8Array(chunks.reduce((total, chunk) => total + chunk.length, 0));
  let offset = 0;
  for (const chunk of chunks) {
    bytes.set(chunk, offset);
    offset += chunk.length;
  }
  return bytes;
}

/**
 * The files of a run's archive (stream 8, in chunks), each with the option that the engine labels it
 * with (its entry's comment), checked against the argv's *start* `start`, or named by the start for
 * an archive without labels (`namedRunFiles`); none when the run sent none.
 */
function readRunFiles(chunks: readonly Uint8Array[], start: StartInfo): RunFile[] {
  if (chunks.length === 0) return [];
  const archive = new Uint8Array(chunks.reduce((total, chunk) => total + chunk.length, 0));
  let offset = 0;
  for (const chunk of chunks) {
    archive.set(chunk, offset);
    offset += chunk.length;
  }
  return namedRunFiles(readStoredZip(archive), start);
}

/**
 * The error of a run that the engine failed after it ended the run's output with `fail`
 * (`withRunOutputFailed`), with the files that the run made (`withRunFiles`). An archive that cannot
 * be read is told after the run's error, which stays the run's.
 */
function failedWithFiles(error: unknown, chunks: readonly Uint8Array[], start: StartInfo): unknown {
  if (!isInstanceOf(error, Error)) return error;
  const failed = withRunOutputFailed(error);
  let runFiles: RunFile[];
  try {
    runFiles = readRunFiles(chunks, start);
  } catch (unreadable) {
    failed.message = `${failed.message} (${failureText(unreadable).message})`;
    return failed;
  }
  return runFiles.length === 0 ? failed : withRunFiles(failed, runFiles);
}
