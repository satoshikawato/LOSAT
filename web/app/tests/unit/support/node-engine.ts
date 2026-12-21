// The application on the built serial reactor, in this process: for unit tests that search with the real engine
// (LOSAT_WEB_REACTORS, build/reactors.ts). `NodeEngine` runs a search as the Engine worker does (the package's
// EngineRuntime, on one thread) and checks an argv as the Data worker does, without the workers. It runs no tool, so a
// session of it writes no letters of a database's subjects (`Coordinator.lettersTurn` runs blastdbcmd).
import { instantiateSerial, reactorControl, ReactorInputChecker, ReactorLetterReader, ReactorScanner, reopening, sha256Hex, type EngineControl } from 'losat';
import type { EngineGateway, EngineInput, EnginePhase, EngineRunRequest, RunOutputSink } from 'losat/ports';
import { inputKey } from '../../../../packages/losat/src/infra/engine-worker/gateway';
import { EngineRuntime } from '../../../../packages/losat/src/infra/engine-worker/runtime';
import { Candidates } from '../../../src/application/candidates';
import { Coordinator, type SearchRequest, type SearchRunView } from '../../../src/application/coordinator';
import { openRunResidues } from '../../../src/application/residues';
import { ResultsBrowser } from '../../../src/application/results';
import { DataService } from '../../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../../src/infra/data/memory-block-store';
import { memoryDownloader, type SavedFile } from './memory-downloader';
import { NodeInflater } from './node-inflater';
import { until } from './wait';

export class NodeEngine implements EngineGateway {
  private readonly runtime: EngineRuntime;
  private readonly control: EngineControl;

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
  validate: EngineGateway['validate'] = (argv, registry) => this.control.validate(argv, registry);

  run({ runId, argv, query, subject, files, blastdb, conffile }: EngineRunRequest, output: RunOutputSink, onPhase: (phase: EnginePhase) => void) {
    const program = argv[0]!;
    const input = (role: 'query' | 'subject', given: EngineInput | undefined) =>
      given === undefined ? {} : { [role]: { bytes: given.bytes, records: given.records, key: inputKey(program, given), ...(given.assembled === true ? { assembled: true } : {}) } };
    return this.runtime.run(
      {
        ...{ type: 'run', generation: 1, runId, program, argv, threads: 1 },
        ...input('query', query),
        ...input('subject', subject),
        ...(files === undefined ? {} : { files }),
        ...(blastdb === undefined ? {} : { blastdb }),
        ...(conffile === undefined ? {} : { conffile }),
      },
      output,
      onPhase,
    );
  }

  cancel(): void {
    // A search on this thread cannot be stopped.
  }
}

/** A working session on the serial reactor `bytes`: the data layer with the engine's readers, the queue and the candidates. */
export function engineSession(bytes: Uint8Array) {
  const module = new WebAssembly.Module(bytes as BufferSource);
  const engine = new NodeEngine(module);
  const reactor = reopening(async () => (await instantiateSerial(module)).abi);
  let token = 0;
  let id = 0;
  const data = new DataService({
    session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new ReactorScanner(reactor),
    inflater: new NodeInflater(),
    checker: new ReactorInputChecker(reactor),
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
  const candidates = new Candidates({
    runs: coordinator.state,
    residues: (signal) => openRunResidues({ run: find, lettersTurn: (...args) => coordinator.lettersTurn(...args), data }, signal),
    data,
    downloader: memoryDownloader((file) => saved.push(file)),
    now: () => 1000,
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

  /** The HSPs of a run in its results' order, as the results screen gives them to the candidates. */
  async function sources(runId: string) {
    const results = new ResultsBrowser({ data, describe: (program) => engine.describe(program), runs: coordinator.state });
    await results.open(runId);
    if (results.state.get().phase !== 'ready') throw new Error(`run ${runId} did not open: ${results.state.get().message}`);
    const hits = await data.readHits(runId);
    return results.candidateSources(hits.map((hsp) => ({ runId, qIdx: hsp.q_idx, round: hsp.round ?? 0, rank: hsp.rank })));
  }

  return { engine, data, coordinator, candidates, saved, search, sources };
}
