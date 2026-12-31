// The application on the built serial reactor, in this process: for unit tests that search with the real engine
// (LOSAT_WEB_REACTORS, build/reactors.ts). `NodeEngine` runs a search as the Engine worker does (the package's
// EngineRuntime, on one thread) and checks an argv as the Data worker does, without the workers. A tool (makeblastdb, and
// the blastdbcmd of `Coordinator.lettersTurn`) runs on the same runtime, with the package's router for its outputs.
import { instantiateSerial, reactorControl, type ReactorAbi, ReactorInputChecker, ReactorLetterReader, ReactorScanner, reopening, sha256Hex, type EngineControl, type ToolControl } from 'losat';
import type { EngineGateway, EngineInput, EnginePhase, EngineRunRequest, RunOutputSink, ToolRunOptions, ToolRunResult, ToolValidateOptions } from 'losat/ports';
import { workerInput } from '../../../../packages/losat/src/infra/engine-worker/gateway';
import { EngineRuntime } from '../../../../packages/losat/src/infra/engine-worker/runtime';
import { ToolOutputRouter } from '../../../../packages/losat/src/infra/engine-worker/tool-output';
import { Coordinator, type SearchRequest, type SearchRunView } from '../../../src/application/coordinator';
import { ResultsBrowser } from '../../../src/application/results';
import { SequenceFiles } from '../../../src/application/sequence-files';
import { DataService } from '../../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../../src/infra/data/memory-block-store';
import { memoryDownloader, type SavedFile } from './memory-downloader';
import { NodeInflater } from './node-inflater';
import { until } from './wait';

export class NodeEngine implements EngineGateway {
  private readonly runtime: EngineRuntime;
  private readonly control: EngineControl & ToolControl;

  constructor(module: WebAssembly.Module) {
    const instantiate = async () => (await instantiateSerial(module)).abi;
    this.control = reactorControl(reopening(instantiate), instantiate);
    this.runtime = new EngineRuntime({
      serial: async () => module,
      threads: () => Promise.reject(new Error('this engine runs one thread')),
      builds: { serial: 'serial', threads: 'threads' },
      use: undefined,
    });
  }

  describe: EngineGateway['describe'] = (program) => this.control.describe(program);
  start: EngineGateway['start'] = (argv) => this.control.start(argv);
  validate: EngineGateway['validate'] = (argv, registry, strategy) => this.control.validate(argv, registry, strategy);
  strategyInputs: EngineGateway['strategyInputs'] = (argv, strategy) => this.control.strategyInputs(argv, strategy);

  describeTool: ToolControl['describeTool'] = (tool) => this.control.describeTool(tool);

  async run({ runId, argv, query, subject, files, blastdb, conffile, strategy }: EngineRunRequest, output: RunOutputSink, onPhase: (phase: EnginePhase) => void) {
    const program = argv[0]!;
    // As the gateway gives them to the Engine worker.
    const input = (role: 'query' | 'subject', given: EngineInput | undefined) => (given === undefined ? {} : { [role]: workerInput(program, given) });
    return this.runtime.run(
      {
        ...{ type: 'run', generation: 1, runId, program, argv, threads: 1 },
        ...input('query', query),
        ...input('subject', subject),
        ...(files === undefined ? {} : { files }),
        ...(blastdb === undefined ? {} : { blastdb }),
        ...(conffile === undefined ? {} : { conffile }),
        ...(strategy === undefined ? {} : { strategy }),
      },
      output,
      onPhase,
    );
  }

  async validateTool(argv: readonly string[], { directory = [] }: ToolValidateOptions = {}) {
    return this.runtime.validateTool({ type: 'tool-validate', generation: 1, id: 'validate', argv, files: directory });
  }

  async runTool(argv: readonly string[], { directory = [], blastdb, sinks }: ToolRunOptions = {}): Promise<ToolRunResult> {
    // A sink that fails is told by `finish`.
    const router = new ToolOutputRouter(sinks, () => undefined);
    try {
      const result = await this.runtime.tool(
        { type: 'tool', generation: 1, runId: 'tool', argv, files: directory, ...(blastdb === undefined ? {} : { blastdb }) },
        { chunk: (stream, bytes) => router[stream](bytes), file: (frame) => router.frame(frame), directory: (frame) => router.directoryFrame(frame), inputRead: () => undefined },
      );
      return { ...result, ...(await router.finish()) };
    } catch (error) {
      await router.abort(error);
      throw error;
    }
  }

  cancel(): void {
    // A search on this thread cannot be stopped.
  }
}

/**
 * A working session on the serial reactor `bytes`: the data layer with the engine's readers, the queue and the files of hit
 * sequences. `openForCheck` opens the instance of each check, the serial reactor's unless it is given.
 */
export function engineSession(bytes: Uint8Array, openForCheck?: () => Promise<ReactorAbi>) {
  const module = new WebAssembly.Module(bytes as BufferSource);
  const engine = new NodeEngine(module);
  const instantiate = async () => (await instantiateSerial(module)).abi;
  // The scan of an input on an instance of its own, as in LOSAT Web, and its check on one too, which a check's worker there keeps
  // for the next; the rest on the shared one.
  const reactor = reopening(instantiate);
  let token = 0;
  let id = 0;
  const data = new DataService({
    session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new ReactorScanner(instantiate),
    inflater: new NodeInflater(),
    checker: new ReactorInputChecker(openForCheck ?? instantiate),
    letters: new ReactorLetterReader(reactor),
    digest: sha256Hex,
    newToken: () => `token-${++token}`,
  });
  const coordinator = new Coordinator({
    engine,
    data,
    downloader: { save: () => undefined } as never,
    now: () => 1000,
    newRunId: () => `run-${++id}`,
    digest: sha256Hex,
  });
  const find = (runId: string) => coordinator.state.get().runs.find((run) => run.snapshot.runId === runId) as SearchRunView | undefined;
  const saved: SavedFile[] = [];
  const files = new SequenceFiles({
    runs: coordinator.state,
    residues: { run: find, lettersTurn: (...args) => coordinator.lettersTurn(...args), data },
    downloader: memoryDownloader((file) => saved.push(file)),
  });

  /** Runs a search to its end, and gives the completed run. */
  async function search(request: Omit<SearchRequest, 'requestedThreads'>): Promise<SearchRunView> {
    const queued = await coordinator.enqueue({ ...request, requestedThreads: 1 });
    if (!queued.ok) throw new Error(queued.message);
    const ended = () => ['completed', 'failed', 'cancelled'].includes(find(queued.runId!)!.status);
    await until(ended, 60_000);
    const run = find(queued.runId!)!;
    if (run.status !== 'completed') throw new Error(`${run.snapshot.argv.join(' ')}: ${run.status}, ${run.record.error ?? 'no message'}`);
    return run;
  }

  /** The results of a run, opened. */
  async function opened(runId: string): Promise<ResultsBrowser> {
    const results = new ResultsBrowser({
      data,
      describe: (program) => engine.describe(program),
      runs: coordinator.state,
      alignments: (id, alignments) => coordinator.alignments(id, alignments),
    });
    await results.open(runId);
    if (results.state.get().phase !== 'ready') throw new Error(`run ${runId} did not open: ${results.state.get().message}`);
    return results;
  }

  /** The HSPs of a run in its results' order, as the results screen gives them to the files. */
  async function sources(runId: string) {
    const results = await opened(runId);
    const hits = await data.readHits(runId);
    return results.hitSources(hits.map((hsp) => ({ runId, qIdx: hsp.q_idx, round: hsp.round ?? 0, rank: hsp.rank })));
  }

  return { engine, data, coordinator, files, saved, search, opened, sources };
}
