import { createHash } from 'node:crypto';
import { gzipSync } from 'node:zlib';
import { describe, expect, it, vi } from 'vitest';
import { RunOutputWriter, sha256Hex } from 'losat';
import {
  ARCHIVE_STREAM,
  CUSTOM_OUTPUT,
  OUTPUT_FORMATS,
  recordIds,
  recordKeyList,
  recordKeys,
  type DirectoryFile,
  type MessagePlace,
  type OutputFormat,
  type OutputPlace,
  type RegistryFile,
  type StrategyFile,
  type RunFile,
  type ShownIds,
} from 'losat/domain';
import {
  DIAGNOSTICS_STREAM,
  RunCancelledError,
  runOutputFailedOf,
  UnavailableError,
  withRunFiles,
  withRunOutputFailed,
  type EngineDownloadProgress,
  type EngineGateway,
  type EnginePhase,
  type EngineRunRequest,
  type RunOutputSink,
  type RuntimeInfo,
  type StartInfo,
  type StartResult,
  type ToolRunOptions,
  type ToolRunResult,
  type ToolValidateOptions,
  type ToolValidation,
  type ValidationResult,
} from 'losat/ports';
import { BlastFormatterDraft } from '../../src/application/blast-formatter-draft';
import {
  Coordinator,
  type CoordinatorDeps,
  formatCommand,
  madeAlignments,
  madeFormat,
  NotMadeError,
  outfmtsOfRun,
  sessionArchiveOf,
  type MadeOutput,
  type RunView,
  type SearchRequest,
  type ToolRequest,
} from '../../src/application/coordinator';
import { formatChoices } from '../../src/application/format-choices';
import { archiveOf, isToolRun } from '../../src/application/run-kept';
import { countsLockName, countsUrl, type CountsOrigin } from '../../src/domain/counts';
import { archiveFileName, archiveMediaType, archiveOutput, formatFileName } from '../../src/domain/output-format';
import { webCountsLocks } from '../../src/infra/browser/counts-locks';
import { OpfsCountsStore } from '../../src/infra/data/counts-store';
import { searchedProgram, type RunStatus, type ToolRunSnapshot } from '../../src/domain/run';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine, FAKE_MARKER, fakeDatabaseLetters, fakeDatabaseTitle } from '../../src/infra/fake/fake-engine';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { COUNTS_IN_USE, type CountsLocks } from '../../src/ports/counts';
import type { DataGateway } from '../../src/ports/data';
import type { Downloader } from '../../src/ports/download';
import { runTime } from '../../src/domain/run';
import { filesWaiting } from '../../src/ui/run-phase';
import { DiskFile } from './support/disk-file';
import { servedHashing } from './support/hashing';
import { MemoryOpfs } from './support/memory-opfs';
import { NodeInflater } from './support/node-inflater';
import { renderHtml } from './support/ssr';
import { changedFileMessage } from '../../src/domain/chosen-file';
import RunStatusBlock from '../../src/ui/RunStatus.vue';

const request: SearchRequest = {
  program: 'blastn',
  query: { text: '>q\nACGT\n' },
  subject: { text: '>s\nACGT\n' },
  parameters: [],
  requestedThreads: 'auto',
};

/** A WindowMasker run that the FakeEngine runs (`-mk_counts`). */
const toolRequest: ToolRequest = {
  tool: 'windowmasker',
  stage: 'mk_counts',
  argv: ['windowmasker', '-mk_counts', '-in', 'a.fa', '-out', 'wmasker.ascii'],
  directory: [{ name: 'a.fa', file: new Blob(['>a\nACGT\n']), origin: { kind: 'picked' } }],
};

function setup(
  engine: EngineGateway = new FakeEngine(),
  wrap: (data: DataService) => DataGateway = (d) => d,
  dataWorkerEnded?: Promise<Error>,
  countsLocks?: CountsLocks,
) {
  const store = new MemoryBlockStore();
  let token = 0;
  const data = new DataService({
    session: { store, cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker: new FakeInputChecker(),
    letters: new FakeLetterReader(),
    digest: sha256Hex,
    newToken: () => `token-${++token}`,
  });
  const saved: Array<{ fileName: string; text: string; type: string }> = [];
  const downloader: CoordinatorDeps['downloader'] = {
    save: (fileName, bytes, type) => saved.push({ fileName, text: new TextDecoder().decode(bytes), type }),
  };
  let id = 0;
  const coordinator = new Coordinator({
    engine,
    data: wrap(data),
    downloader,
    now: () => 1000,
    newRunId: () => `run-${++id}`,
    digest: sha256Hex,
    ...(dataWorkerEnded === undefined ? {} : { dataWorkerEnded }),
    ...(countsLocks === undefined ? {} : { countsLocks }),
  });
  return { coordinator, data, store, saved };
}

const viewOf = (coordinator: Coordinator, runId: string): RunView | undefined => {
  const run = coordinator.state.get().runs.find((entry) => entry.snapshot.runId === runId);
  return run !== undefined && !isToolRun(run) ? run : undefined;
};
/** The status of a search or tool run. */
const statusOf = (coordinator: Coordinator, runId: string): RunStatus | undefined =>
  coordinator.state.get().runs.find((entry) => entry.snapshot.runId === runId)?.status;
/** Lets the promise reactions of what was just done run (a cancel ends a run in them, without the Data worker's answer). */
const tick = () => new Promise<void>((resolve) => setTimeout(resolve, 0));

function waitFor(coordinator: Coordinator, runId: string, status: RunStatus): Promise<void> {
  return new Promise((resolve) => {
    const check = () => {
      if (statusOf(coordinator, runId) === status) {
        unsubscribe();
        resolve();
      }
    };
    const unsubscribe = coordinator.state.subscribe(check);
    check();
  });
}

/** An engine whose runs finish only when the test releases them. */
class ManualEngine implements EngineGateway {
  readonly started: string[] = [];
  readonly requests: EngineRunRequest[] = [];
  /** The registry files that `validate` was given, in order. */
  readonly registries: Array<RegistryFile | undefined> = [];
  readonly strategies: Array<StrategyFile | undefined> = [];
  /** The reports (outfmt 0 and 7) that the runs write. */
  readonly reports: { 0?: string; 7?: string } = {};
  /** What the engine's start reads of every argv, or its message. */
  startResult: StartResult = { ok: true, start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false } };
  private readonly pending = new Map<
    string,
    { resolve: (runFiles?: readonly RunFile[]) => void; reject: (e: Error) => void; output: RunOutputSink }
  >();
  lateFinish?: () => void;
  /** The IDs that the outputs of the next runs show (a run of -parse_deflines). */
  shownIds?: ShownIds;
  /** Where the runs' messages go, as the engine says (`RuntimeInfo.messages`). */
  messages: MessagePlace = 'diagnostics';
  /** The text that the next runs print in place of a search (`RuntimeInfo.printed`). */
  printed?: Uint8Array;
  /** Where the error is of the archive (stream 13) that the next runs discard, as the engine does when it cannot write it. */
  archiveDiscard?: OutputPlace;
  /**
   * The archive (stream 13) that the next runs write where their argv stores it (`archiveOutput`; an own -outfmt 11 is
   * written as output 4, which this engine does not write); `''` writes none, as the engine before line WUX's WUX-3 W1.
   */
  archive = 'Blast4-archive ::= {}\n';

  /** How many times the engine was asked to describe a program. */
  described = 0;
  async describe() {
    this.described += 1;
    // The engine's -outfmt words of blastn (describe.json), with formats and parameters of its own.
    const { outfmts, fields, delimiter } = await new FakeEngine().describe('blastn');
    return { program: 'blastn' as const, formats: [6] as const, outfmts, fields, delimiter, parameters: [] };
  }
  async start(): Promise<StartResult> {
    return this.startResult;
  }
  strategyInputs(): Promise<never> {
    return Promise.reject(new Error('unused'));
  }

  async validate(_argv?: readonly string[], registry?: RegistryFile, strategy?: StrategyFile): Promise<ValidationResult> {
    this.registries.push(registry);
    this.strategies.push(strategy);
    return { ok: true, dataLoaders: true, parseDeflines: false };
  }
  run(req: EngineRunRequest, output: RunOutputSink, onPhase: (phase: EnginePhase) => void): Promise<RuntimeInfo> {
    this.started.push(req.runId);
    this.requests.push(req);
    onPhase('running');
    return new Promise((resolve, reject) => {
      this.pending.set(req.runId, {
        resolve: (runFiles) => {
          const writer = new RunOutputWriter(output);
          writer.write(6, new TextEncoder().encode(`${req.runId}\n`));
          for (const format of [0, 7] as const) if (this.reports[format] !== undefined) writer.write(format, new TextEncoder().encode(this.reports[format]));
          writer.write(DIAGNOSTICS_STREAM, new TextEncoder().encode(`Warning: ${req.runId}\n`));
          if (this.archiveDiscard !== undefined) writer.discard(ARCHIVE_STREAM, this.archiveDiscard);
          else if (this.archive !== '' && archiveOutput(req.argv) === ARCHIVE_STREAM) writer.write(ARCHIVE_STREAM, new TextEncoder().encode(this.archive));
          writer.end();
          resolve({
            path: 'fake',
            threads: 1,
            engineBuild: 'manual',
            messages: this.messages,
            ...(runFiles === undefined ? {} : { runFiles }),
            ...(this.shownIds === undefined ? {} : { shownIds: this.shownIds }),
            ...(this.printed === undefined ? {} : { printed: this.printed }),
          });
        },
        reject,
        output,
      });
      // Simulates a phase event that arrives after the run was cancelled.
      this.lateFinish = () => onPhase('finalizing');
    });
  }
  /** The runs that were cancelled, in order. */
  readonly cancelled: string[] = [];
  cancel(runId: string): void {
    this.cancelled.push(runId);
  }
  /** Ends a run, with the files that it made besides its outputs. */
  finish(runId: string, runFiles?: readonly RunFile[]) {
    this.pending.get(runId)?.resolve(runFiles);
  }
  /**
   * Fails a run, with the files that it made besides its outputs. With `diagnostics` the run fails as the
   * engine fails a run that began to write: it writes them to stream 3 and ends its output with `fail`,
   * then rejects (with `late`, it rejects first, as a slow port might deliver them after the rejection).
   */
  fail(runId: string, message: string, runFiles?: readonly RunFile[], diagnostics?: string, late = false, kept?: { readonly output: OutputFormat; readonly text: string }) {
    const pending = this.pending.get(runId);
    if (pending === undefined) return;
    const error = new Error(message);
    const failed = diagnostics === undefined ? error : withRunOutputFailed(error);
    const write = () => {
      const writer = new RunOutputWriter(pending.output);
      // The output that the CLI leaves before its error, and the others dropped (line WQA's sweep, D15, 2026-11-20).
      if (kept !== undefined) {
        writer.write(kept.output, new TextEncoder().encode(kept.text));
        for (const format of OUTPUT_FORMATS) if (format !== kept.output) writer.discard(format, 'run');
      }
      if (diagnostics !== '') writer.write(DIAGNOSTICS_STREAM, new TextEncoder().encode(diagnostics));
      writer.fail();
    };
    if (diagnostics !== undefined && !late) write();
    pending.reject(runFiles === undefined ? failed : withRunFiles(failed, runFiles));
    if (diagnostics !== undefined && late) setTimeout(write, 50);
  }
}

const startOf = (start: Partial<StartInfo>): StartResult => ({ ok: true, start: { conffile: null, logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false, ...start } });
const logFile = (text: string): RunFile => ({ name: 'run.log', bytes: new TextEncoder().encode(text) });

describe('Coordinator', () => {
  it('runs one job at a time in FIFO order and stores the outputs and diagnostics', async () => {
    const engine = new ManualEngine();
    const { coordinator, data } = setup(engine);
    const first = (await coordinator.enqueue(request)).runId!;
    const second = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, first, 'running');
    expect(engine.started).toEqual([first]);
    expect(statusOf(coordinator, second)).toBe('queued');

    engine.finish(first);
    await waitFor(coordinator, first, 'completed');
    await waitFor(coordinator, second, 'running');
    expect(engine.started).toEqual([first, second]);
    expect(new TextDecoder().decode(await data.readOutput(first, 6))).toBe(`${first}\n`);
    expect(await data.readDiagnostics(first)).toBe(`Warning: ${first}\n`);
  });

  // Line WQA's sweep, D2 (2026-11-19): a Data worker that did not answer the commit kept the run "Organizing results"
  // for good, with no Cancel, and the queue behind it waited.
  it('a cancel ends a run whose results are not committed, the next run starts, and results that come later are deleted', async () => {
    const engine = new ManualEngine();
    let commit: (value: unknown) => void = () => undefined;
    let made: Promise<unknown> = Promise.resolve();
    const deleted: string[] = [];
    const { coordinator } = setup(engine, (data) =>
      Object.assign(Object.create(data) as DataService, {
        // The first run's commit is made, and its answer comes only when the test lets it.
        commitRun: (runId: string) => {
          const commitment = data.commitRun(runId);
          if (viewOf(coordinator, runId)!.snapshot.number !== 1) return commitment;
          made = commitment;
          return new Promise((resolve) => (commit = resolve)).then(() => commitment);
        },
        deleteRun: async (runId: string) => {
          deleted.push(runId);
          await data.deleteRun(runId);
        },
      }),
    );
    const first = (await coordinator.enqueue(request)).runId!;
    const second = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, first, 'running');
    engine.finish(first);
    await waitFor(coordinator, first, 'finalizing');
    // The Data worker committed the results; its answer does not come.
    await made;
    coordinator.cancel(first);
    await waitFor(coordinator, first, 'cancelled');
    await waitFor(coordinator, second, 'running');
    expect(deleted).toEqual([]);
    commit(undefined);
    await new Promise((resolve) => setTimeout(resolve, 10));
    expect(deleted).toEqual([first]);
    expect(statusOf(coordinator, first)).toBe('cancelled');
  });

  // Line WQA's sweep, D1 and D2: a part of LOSAT that could not be loaded or stopped is said as the page says it.
  it('a run whose Data worker stopped fails with what stopped and the remedy', async () => {
    const engine = new ManualEngine();
    const { coordinator } = setup(engine, (data) =>
      Object.assign(Object.create(data) as DataService, {
        commitRun: () => Promise.reject(new UnavailableError('The part of LOSAT that keeps the results stopped')),
      }),
    );
    const runId = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, runId, 'running');
    engine.finish(runId);
    await waitFor(coordinator, runId, 'failed');
    expect(viewOf(coordinator, runId)!.record.error).toBe('The part of LOSAT that keeps the results stopped. Reload the page.');
  });

  // Line WQA's sweep, D2, its review, L2 (2026-11-19): when the Data worker ended during a search, the page said so at
  // once, but the run went on "Searching" and failed only when the search ended, at the commit of its results.
  it('a run whose Data worker ended during its search fails at once, and its search ends', async () => {
    const engine = new ManualEngine();
    let end: (error: Error) => void = () => undefined;
    const ended = new Promise<Error>((resolve) => (end = resolve));
    const { coordinator } = setup(engine, undefined, ended);
    const first = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, first, 'running');
    end(new UnavailableError('The part of LOSAT that keeps the results stopped'));
    await waitFor(coordinator, first, 'failed');
    expect(viewOf(coordinator, first)!.record.error).toBe('The part of LOSAT that keeps the results stopped. Reload the page.');
    expect(engine.cancelled).toEqual([first]);
  });

  it('a run whose Data worker ended while its outputs were staged fails at once and starts no search', async () => {
    const engine = new ManualEngine();
    let end: (error: Error) => void = () => undefined;
    const ended = new Promise<Error>((resolve) => (end = resolve));
    let stage: () => void = () => undefined;
    const staged = new Promise<void>((resolve) => (stage = resolve));
    const { coordinator } = setup(
      engine,
      (inner) => {
        const gateway = Object.create(inner) as DataGateway;
        // The outputs are staged, and the answer comes after the Data worker ended.
        gateway.openRun = async (runId, outputs) => {
          const port = await inner.openRun(runId, outputs);
          await staged;
          return port;
        };
        return gateway;
      },
      ended,
    );
    const first = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, first, 'preparing');
    end(new UnavailableError('The part of LOSAT that keeps the results stopped'));
    await ended;
    // At once, before the answer for its outputs (line WQA's D30, 2026-11-27).
    await tick();
    expect(statusOf(coordinator, first)).toBe('failed');
    expect(viewOf(coordinator, first)!.record.error).toBe('The part of LOSAT that keeps the results stopped. Reload the page.');
    stage();
    await tick();
    expect(statusOf(coordinator, first)).toBe('failed');
    expect(viewOf(coordinator, first)!.record.error).toBe('The part of LOSAT that keeps the results stopped. Reload the page.');
    expect(engine.started).toEqual([]);
  });

  it('refuses a request with the remedy, not as a fault of the options or the input, when a part of LOSAT is unavailable', async () => {
    const engine = new ManualEngine();
    const unavailable = new UnavailableError('LOSAT could not download its engine file /engine/serial.wasm (network error)');
    engine.start = () => Promise.reject(unavailable);
    const { coordinator } = setup(engine);
    expect(await coordinator.enqueue(request)).toEqual({
      ok: false,
      reason: 'unavailable',
      message: 'LOSAT could not download its engine file /engine/serial.wasm (network error). Reload the page.',
      problem: unavailable.message,
    });
    const reading = new ManualEngine();
    const { coordinator: other } = setup(reading, (data) =>
      Object.assign(Object.create(data) as DataService, { indexSource: () => Promise.reject(unavailable) }),
    );
    expect(await other.enqueue(request)).toEqual({
      ok: false,
      reason: 'unavailable',
      message: 'LOSAT could not download its engine file /engine/serial.wasm (network error). Reload the page.',
      problem: unavailable.message,
    });
  });

  it('freezes the snapshot so later edits cannot change a queued job', async () => {
    const engine = new ManualEngine();
    const { coordinator } = setup(engine);
    const params: Array<[string, string]> = [['-evalue', '10']];
    const runId = (await coordinator.enqueue({ ...request, parameters: params })).runId!;
    params[0]![1] = '1e-50';
    const snapshot = viewOf(coordinator, runId)!.snapshot;
    expect(Object.isFrozen(snapshot)).toBe(true);
    expect(snapshot.argv).toContain('10');
    expect(snapshot.argv).not.toContain('1e-50');
    // Pasted text is a file that the run names: its own prefix (number, program, time) and the role (DECISIONS 44).
    expect(snapshot.query.name).toBe('losat-run1-blastn-19700101T000001Z.query.fa');
    expect(snapshot.argv.slice(1, 5)).toEqual(['-query', snapshot.query.name, '-subject', snapshot.subject.name]);
    expect(snapshot.subject.sha256).toBe(createHash('sha256').update('>s\nACGT\n').digest('hex'));
    expect(recordKeyList(snapshot.subject.records)).toEqual([{ id: 's', length: 4 }]);
    expect(snapshot.subject.revisionIds).toHaveLength(1);
  });

  // Line WQA's D22 (2026-11-23): an input that is not a file of the user's as given is a file that the run's command names, which
  // the page offers: pasted text, and what the draft says is made of a file (InputSnapshot.from).
  it('keeps what a made input is made of, and saves its bytes under its name', async () => {
    const { coordinator, saved } = setup(new ManualEngine());
    const pasted = (await coordinator.enqueue(request)).runId!;
    expect(viewOf(coordinator, pasted)!.snapshot.query.from).toEqual([{ name: 'pasted text', records: 1, leftOut: [], leftOutCount: 0 }]);
    const file = new File(['>chr1\nACGTACGT\n'], 'genome.fa');
    const given = (await coordinator.enqueue({ ...request, subject: { file } })).runId!;
    expect(viewOf(coordinator, given)!.snapshot.subject.from).toBeUndefined();
    await expect(coordinator.exportInput(given, 'subject')).rejects.toThrow('a file of yours as you gave it');
    await coordinator.exportInput(pasted, 'query');
    expect(saved).toEqual([{ fileName: viewOf(coordinator, pasted)!.snapshot.query.name, text: '>q\nACGT\n', type: 'text/plain' }]);
    expect(saved[0]!.fileName).toMatch(/^losat-run1-blastn-\d{8}T\d{6}Z\.query\.fa$/);
  });

  it('reads a chosen file by reference and names the input after it', async () => {
    const { coordinator } = setup(new ManualEngine());
    const file = new File(['>chr1 genome\nACGTACGT\n>chr2\nGG\n'], 'genome.fa');
    const runId = (await coordinator.enqueue({ ...request, subject: { file } })).runId!;
    const snapshot = viewOf(coordinator, runId)!.snapshot;
    expect(snapshot.argv).toEqual(['blastn', '-query', snapshot.query.name, '-subject', 'genome.fa']);
    expect(snapshot.query.name).toMatch(/^losat-run1-blastn-\d{8}T\d{6}Z\.query\.fa$/);
    expect(snapshot.subject.name).toBe('genome.fa');
    expect(recordKeyList(snapshot.subject.records)).toEqual([
      { id: 'chr1', length: 8 },
      { id: 'chr2', length: 2 },
    ]);
  });

  it('does not queue an input that the index scan cannot read', async () => {
    const { coordinator } = setup(new ManualEngine());
    expect(await coordinator.enqueue({ ...request, query: { text: '>q\n>?2147483647\nA\n' } })).toEqual({
      ok: false,
      reason: 'argv',
      message: "Query FASTA: a query record longer than 2147483647 letters is not supported by LOSAT's BLASTN",
    });
    expect(coordinator.state.get().runs).toHaveLength(0);
  });

  it('cancels a queued job without starting it', async () => {
    const engine = new ManualEngine();
    const { coordinator } = setup(engine);
    const first = (await coordinator.enqueue(request)).runId!;
    const second = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, first, 'running');
    coordinator.cancel(second);
    expect(statusOf(coordinator, second)).toBe('cancelled');
    engine.finish(first);
    await waitFor(coordinator, first, 'completed');
    expect(engine.started).toEqual([first]);
  });

  it('discards a cancelled run and ignores its late events', async () => {
    const engine = new ManualEngine();
    const { coordinator, data, store } = setup(engine);
    const runId = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, runId, 'running');
    coordinator.cancel(runId);
    engine.lateFinish?.();
    expect(statusOf(coordinator, runId)).toBe('running');
    engine.finish(runId);
    await waitFor(coordinator, runId, 'cancelled');
    await expect(data.readOutput(runId, 6)).rejects.toThrow();
    expect(store.usage()).toBe(0);
  });

  // Line WQA's D30 (2026-11-27): a Cancel while the Data worker had not answered for the run's outputs changed nothing
  // until it answered (seconds, behind the index scan of an input; or never), and the queue behind the run waited.
  for (const late of ['staging', 'answer'] as const) {
    it(`cancels a run at once while its outputs are being staged (the Data worker's ${late} late); the next run starts, and the outputs staged later are dropped (WA-RN-01)`, async () => {
      // ManualEngine ignores a cancel of a run that it has not started, as the Wasm engine does.
      const engine = new ManualEngine();
      let release!: () => void;
      const released = new Promise<void>((resolve) => (release = resolve));
      let dropped!: () => void;
      const discarded = new Promise<void>((resolve) => (dropped = resolve));
      /** The first run, whose outputs come late. */
      let slow: string | undefined;
      const { coordinator, data, store } = setup(engine, (inner) => {
        const gateway = Object.create(inner) as DataGateway;
        // The first run's outputs: staged only when the test lets it (the Data worker is busy), or staged at once and
        // answered only then. The Data side can drop a run only once it has staged it.
        gateway.openRun = async (runId, outputs) => {
          if (slow !== undefined) return inner.openRun(runId, outputs);
          slow = runId;
          if (late === 'staging') await released;
          const port = await inner.openRun(runId, outputs);
          if (late === 'answer') await released;
          return port;
        };
        gateway.discardRun = async (runId) => {
          await inner.discardRun(runId);
          if (runId === slow) dropped();
        };
        return gateway;
      });
      const first = (await coordinator.enqueue(request)).runId!;
      await waitFor(coordinator, first, 'preparing');
      expect(slow).toBe(first);
      coordinator.cancel(first);
      await tick();
      expect(statusOf(coordinator, first)).toBe('cancelled');
      expect(viewOf(coordinator, first)!.record.error).toBeUndefined();
      // The next run starts and runs while the Data worker has not answered for the first one.
      const next = (await coordinator.enqueue(request)).runId!;
      await waitFor(coordinator, next, 'running');
      expect(engine.started).toEqual([next]);
      release();
      await discarded;
      // Nothing of the first run is kept or readable, and the Data side holds nothing of it: its outputs can be staged
      // again (this probe's are dropped).
      expect(store.usage()).toBe(0);
      await expect(data.readOutput(first, 6)).rejects.toThrow();
      await data.openRun(first, OUTPUT_FORMATS);
      await data.discardRun(first);
      // The first run's late drop leaves the next run's outputs alone.
      engine.finish(next);
      await waitFor(coordinator, next, 'completed');
      expect(new TextDecoder().decode(await data.readOutput(next, 6))).toBe(`${next}\n`);
      expect(statusOf(coordinator, first)).toBe('cancelled');
      expect(engine.started).toEqual([next]);
    });
  }

  // Item WPUB-DBREAD-MSGERR (2026-12-27): the Data worker did what it was asked and its answer was lost (rpc.ts): the failed
  // run's outputs stayed stored until the tab closed.
  it.each(['openRun', 'commitRun'] as const)('keeps nothing stored of a search whose %s was answered but the answer lost', async (method) => {
    const engine = new ManualEngine();
    let openRun!: DataGateway['openRun'];
    const { coordinator, store } = setup(engine, (inner) => {
      openRun = inner.openRun.bind(inner);
      const call = (inner[method] as (...args: unknown[]) => Promise<unknown>).bind(inner);
      (inner as unknown as Record<string, unknown>)[method] = async (...args: unknown[]) => {
        await call(...args);
        throw new Error('the answer was lost');
      };
      return inner;
    });
    const runId = (await coordinator.enqueue(request)).runId!;
    if (method === 'commitRun') {
      await waitFor(coordinator, runId, 'running');
      engine.finish(runId);
    }
    await waitFor(coordinator, runId, 'failed');
    await tick();
    expect(store.usage()).toBe(0);
    // Its id is free again: neither a staged nor a committed run holds it.
    await expect(openRun(runId, [6])).resolves.toBeDefined();
  });

  it('cancels a tool run at once while its outputs are being staged; the outputs staged later are deleted, and the next run starts', async () => {
    let release!: () => void;
    const released = new Promise<void>((resolve) => (release = resolve));
    let dropped!: () => void;
    const deleted = new Promise<void>((resolve) => (dropped = resolve));
    /** The first tool run, whose outputs come late. */
    let slow: string | undefined;
    const { coordinator, data, store } = setup(new FakeEngine(), (inner) => {
      const gateway = Object.create(inner) as DataGateway;
      // The first tool run's outputs are staged at once; the Data worker's answer comes only when the test lets it.
      gateway.openToolRun = async (runId) => {
        await inner.openToolRun(runId);
        if (slow === undefined) {
          slow = runId;
          await released;
        }
      };
      gateway.deleteRun = async (runId) => {
        await inner.deleteRun(runId);
        if (runId === slow) dropped();
      };
      return gateway;
    });
    const first = (await coordinator.enqueueTool(toolRequest)).runId!;
    await waitFor(coordinator, first, 'preparing');
    expect(slow).toBe(first);
    coordinator.cancel(first);
    await tick();
    expect(statusOf(coordinator, first)).toBe('cancelled');
    release();
    await deleted;
    expect(store.usage()).toBe(0);
    await expect(data.readToolOutputRange(first, 'stdout', 0, 0)).rejects.toThrow();
    // The Data side holds nothing of the first run: its outputs can be staged again (this probe's are deleted).
    await data.openToolRun(first);
    await data.deleteRun(first);
    const next = (await coordinator.enqueueTool(toolRequest)).runId!;
    await waitFor(coordinator, next, 'completed');
    expect(statusOf(coordinator, first)).toBe('cancelled');
  });

  it('cancels a run at once while its outputs are being staged, and ignores the refusal of them that comes later', async () => {
    const engine = new ManualEngine();
    let refuse!: (error: Error) => void;
    let opened = 0;
    const { coordinator } = setup(engine, (inner) => {
      const gateway = Object.create(inner) as DataGateway;
      gateway.openRun = (runId, outputs) =>
        ++opened === 1 ? new Promise<RunOutputSink>((_, reject) => (refuse = reject)) : inner.openRun(runId, outputs);
      return gateway;
    });
    const first = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, first, 'preparing');
    coordinator.cancel(first);
    await tick();
    expect(statusOf(coordinator, first)).toBe('cancelled');
    // The refusal after the cancel changes nothing (and is no unhandled rejection).
    refuse(new Error('Not enough temporary storage'));
    await tick();
    expect(statusOf(coordinator, first)).toBe('cancelled');
    expect(viewOf(coordinator, first)!.record.error).toBeUndefined();
    const next = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, next, 'running');
    expect(engine.started).toEqual([next]);
  });

  it('cancels a run whose outputs the Data worker never answers for, and the next run starts and completes', async () => {
    const engine = new ManualEngine();
    let opened = 0;
    const { coordinator, data } = setup(engine, (inner) => {
      const gateway = Object.create(inner) as DataGateway;
      gateway.openRun = (runId, outputs) => (++opened === 1 ? new Promise<RunOutputSink>(() => undefined) : inner.openRun(runId, outputs));
      return gateway;
    });
    const first = (await coordinator.enqueue(request)).runId!;
    const second = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, first, 'preparing');
    expect(statusOf(coordinator, second)).toBe('queued');
    coordinator.cancel(first);
    await tick();
    expect(statusOf(coordinator, first)).toBe('cancelled');
    await waitFor(coordinator, second, 'running');
    expect(engine.started).toEqual([second]);
    engine.finish(second);
    await waitFor(coordinator, second, 'completed');
    expect(new TextDecoder().decode(await data.readOutput(second, 6))).toBe(`${second}\n`);
  });

  it('cancels a FakeEngine run between phases', async () => {
    const { coordinator, data } = setup(new FakeEngine({ phaseDelayMs: 20 }));
    const runId = (await coordinator.enqueue(request)).runId!;
    coordinator.cancel(runId);
    await waitFor(coordinator, runId, 'cancelled');
    await expect(data.readOutput(runId, 0)).rejects.toThrow();
  });

  it('marks a failed run and keeps earlier results', async () => {
    const engine = new ManualEngine();
    const { coordinator, data } = setup(engine);
    const first = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, first, 'running');
    engine.finish(first);
    await waitFor(coordinator, first, 'completed');
    const second = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, second, 'running');
    engine.fail(second, 'engine error');
    await waitFor(coordinator, second, 'failed');
    expect(viewOf(coordinator, second)!.record.error).toBe('engine error');
    expect(new TextDecoder().decode(await data.readOutput(first, 6))).toBe(`${first}\n`);
  });

  it('fails a run whose records the engine reads differently from the record table', async () => {
    const { coordinator } = setup(new FakeEngine(), (data) => {
      const gateway = Object.create(data) as DataGateway;
      gateway.buildRunInput = async (ids) => {
        const input = await data.buildRunInput(ids);
        return { ...input, records: recordKeys(recordKeyList(input.records).map((r) => ({ ...r, id: `${r.id}-stale` }))) };
      };
      return gateway;
    });
    const runId = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, runId, 'failed');
    expect(viewOf(coordinator, runId)!.record.error).toBe(
      'The query records that the engine read differ from the record table: ' +
        'record 1 is "q-stale" (length 4) in the record table, but the engine read "q" (length 4)',
    );
  });

  it('fails a run with the reason when storage runs out, keeps earlier results and recovers', async () => {
    const { coordinator, store, saved } = setup();
    const first = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, first, 'completed');
    store.setCapacity(store.usage());
    const second = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, second, 'failed');
    expect(viewOf(coordinator, second)!.record.error).toMatch(/^Not enough temporary storage/);
    await coordinator.exportOutput(first, 6);
    expect(saved[0]!.text).toContain(FAKE_MARKER);
    store.setCapacity(Number.POSITIVE_INFINITY);
    const third = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, third, 'completed');
  });

  it('publishes the temporary storage in use', async () => {
    const { coordinator } = setup();
    const runId = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, runId, 'completed');
    await coordinator.refreshStorage();
    const storage = coordinator.state.get().storage!;
    expect(storage.backend).toBe('memory');
    expect(storage.sessionBytes).toBeGreaterThan(0);
    expect(storage.cleanup).toEqual({ state: 'done', removedSessions: 0 });
  });

  it('runs BLASTX as the other programs (line SX)', async () => {
    const { coordinator } = setup();
    const runId = (await coordinator.enqueue({ ...request, program: 'blastx', subject: { text: '>s\nMKLV\n' } })).runId!;
    await waitFor(coordinator, runId, 'completed');
    const snapshot = viewOf(coordinator, runId)!.snapshot;
    expect(snapshot.argv).toEqual(['blastx', '-query', snapshot.query.name, '-subject', snapshot.subject.name]);
    expect(snapshot.subject.name).toMatch(/^losat-run1-blastx-blastx-\d{8}T\d{6}Z\.subject\.fa$/);
    expect(recordKeyList(snapshot.subject.records)).toEqual([{ id: 's', length: 4 }]);
  });

  it('does not queue a request that the engine rejects', async () => {
    const engine = new ManualEngine();
    engine.validate = async () => ({ ok: false, message: 'bad option' });
    const { coordinator } = setup(engine);
    expect(await coordinator.enqueue(request)).toEqual({ ok: false, reason: 'argv', message: 'bad option' });
    expect(coordinator.state.get().runs).toHaveLength(0);
  });

  // The search strategy file of -import_search_strategy is read once at enqueue and given to the validation and the run
  // under the argv's name, as the registry file of -conffile is; the run has no task to say, because the file gives it.
  it('gives the search strategy file of -import_search_strategy to the validation and the run', async () => {
    const engine = new ManualEngine();
    const { coordinator } = setup(engine);
    const text = 'Blast4-request ::= {}\n';
    const sha256 = createHash('sha256').update(text).digest('hex');
    const chosen = new File([text], 'saved search.asn');
    const held = (coordinator as unknown as { strategies: Map<string, Blob> }).strategies;
    const extra = ['-import_search_strategy', 's.asn'];
    const runId = (await coordinator.enqueue({ ...request, extra, strategy: chosen })).runId!;
    expect(engine.registries).toEqual([undefined]);
    expect(engine.strategies.map((strategy) => strategy?.name)).toEqual(['s.asn']);
    expect(await engine.strategies[0]!.file.text()).toBe(text);
    const { snapshot } = viewOf(coordinator, runId)!;
    expect(snapshot.strategy).toEqual({ name: 's.asn', fileName: 'saved search.asn', size: text.length, sha256 });
    expect('conffile' in snapshot).toBe(false);
    expect('task' in snapshot).toBe(false);
    await waitFor(coordinator, runId, 'running');
    expect(engine.requests[0]!.strategy).toEqual({ name: 's.asn', file: engine.strategies[0]!.file });
    expect(held.size).toBe(1);
    // A run that waits lets its file go when it is cancelled, and any run when it ends.
    const waiting = (await coordinator.enqueue({ ...request, extra, strategy: chosen })).runId!;
    expect(held.size).toBe(2);
    coordinator.cancel(waiting);
    expect(held.size).toBe(1);
    engine.finish(runId);
    await waitFor(coordinator, runId, 'completed');
    expect(held.size).toBe(0);

    // Without the option a chosen file is not read; one that the browser no longer reads is named with its option.
    const plain = (await coordinator.enqueue({ ...request, strategy: chosen })).runId!;
    expect(engine.strategies.at(-1)).toBeUndefined();
    expect('strategy' in viewOf(coordinator, plain)!.snapshot).toBe(false);
    const gone = new File([text], 'gone.asn');
    gone.arrayBuffer = () => Promise.reject(new DOMException('The file could not be read.', 'NotReadableError'));
    expect(await coordinator.enqueue({ ...request, extra, strategy: gone })).toEqual({
      ok: false,
      reason: 'argv',
      message: 'The file chosen for -import_search_strategy s.asn (gone.asn) could not be read: The file could not be read. Choose it again.',
    });
  });

  // The strategy's program searches: the run's own report names it (outfmt 7's first line, else outfmt 0's), and the results,
  // the formats and Format Archive are that program's. Where no report tells it the run completes and names none.
  it('reads the program of a run with a search strategy file from its report', async () => {
    const engine = new ManualEngine();
    let unreadable = false;
    const { coordinator } = setup(engine, (data) => {
      const read = data.readOutputRange.bind(data);
      data.readOutputRange = (...args) => (unreadable ? Promise.reject(new Error('the stored output is gone')) : read(...args));
      return data;
    });
    const strategy = new File(['Blast4-request ::= {}\n'], 'my.ss');
    const extra = ['-import_search_strategy', 's.asn'];
    const run = async (reports: ManualEngine['reports'], more: Partial<SearchRequest> = { extra, strategy }) => {
      delete engine.reports[0];
      delete engine.reports[7];
      Object.assign(engine.reports, reports);
      const id = (await coordinator.enqueue({ ...request, program: 'blastx', ...more })).runId!;
      await waitFor(coordinator, id, 'running');
      expect(searchedProgram(viewOf(coordinator, id)!)).toBe(more.strategy === undefined ? 'blastx' : undefined);
      engine.finish(id);
      await waitFor(coordinator, id, 'completed');
      return viewOf(coordinator, id)!;
    };
    const outfmts = { blastx: { fields: [['x', 'x']] }, tblastx: { fields: [['t', 't']] } } as unknown as NonNullable<Parameters<typeof outfmtsOfRun>[0]>;
    const seven = await run({ 0: 'BLASTN (LOSAT 0.2.0)\n', 7: '# TBLASTX (LOSAT 0.2.0)\n# Query: q\n' });
    expect(seven.record.program).toBe('tblastx');
    expect(seven.snapshot.program).toBe('blastx');
    expect(outfmtsOfRun(outfmts, seven)).toBe(outfmts.tblastx);
    expect(sessionArchiveOf(seven)).toMatchObject({ program: 'tblastx', name: expect.stringMatching(/^losat-run1-search-strategy-\d+T\d+Z\.outfmt11\.asn$/) });
    expect((await run({ 0: '\n<b>TBLASTX (LOSAT 0.2.0)</b>\n' })).record.program).toBe('tblastx');

    // A report that names no program, and one that cannot be read.
    const none = await run({ 7: '# Query: q\n' });
    expect('program' in none.record).toBe(false);
    expect(searchedProgram(none)).toBeUndefined();
    expect(outfmtsOfRun(outfmts, none)).toBe(outfmts.blastx);
    expect(sessionArchiveOf(none)!.program).toBeUndefined();
    unreadable = true;
    expect('program' in (await run({ 7: '# TBLASTX (LOSAT 0.2.0)\n' })).record).toBe(false);
    unreadable = false;

    // A run without a strategy file is the command's program's, and its report is not read for it.
    const plain = await run({ 7: '# TBLASTX (LOSAT 0.2.0)\n' }, {});
    expect('program' in plain.record).toBe(false);
    expect(searchedProgram(plain)).toBe('blastx');
  });

  // NCBI's application start (line RG E1w-3b): the engine's start of the argv names the registry
  // file of -conffile and tells a dry run. Enqueue reads the chosen file once (once for a group), and
  // validates and runs with those bytes under the argv's name; the snapshot keeps the file's names,
  // size and SHA-256, and the bytes go when the run ends.
  it("reads the engine's start at enqueue: the -conffile file read once, under the argv's name, and the dry run", async () => {
    const engine = new ManualEngine();
    engine.startResult = startOf({ conffile: 'settings.ini', dryRun: true });
    // A dry run searches nothing and writes no archive.
    engine.archive = '';
    const { coordinator } = setup(engine);
    const text = '[BLAST]\n';
    const sha256 = createHash('sha256').update(text).digest('hex');
    let reads = 0;
    const chosen = new File([text], 'my settings.ini');
    const read = chosen.arrayBuffer.bind(chosen);
    chosen.arrayBuffer = () => (reads++, read());
    const held = (coordinator as unknown as { conffiles: Map<string, Blob> }).conffiles;
    const runId = (await coordinator.enqueue({ ...request, extra: ['-conffile', 'settings.ini', '-dryrun'], conffile: chosen })).runId!;
    expect(engine.registries.map((registry) => registry?.name)).toEqual(['settings.ini']);
    expect(await engine.registries[0]!.file.text()).toBe(text);
    const snapshot = viewOf(coordinator, runId)!.snapshot;
    expect(snapshot.conffile).toEqual({ name: 'settings.ini', fileName: 'my settings.ini', size: 8, sha256 });
    expect(Object.isFrozen(snapshot.conffile)).toBe(true);
    expect(snapshot.dryRun).toBe(true);
    await waitFor(coordinator, runId, 'running');
    // The run reads the bytes that enqueue read and validated.
    expect(engine.requests[0]!.conffile!.name).toBe('settings.ini');
    expect(engine.requests[0]!.conffile!.file).toBe(engine.registries[0]!.file);
    engine.finish(runId);
    await waitFor(coordinator, runId, 'completed');
    // A completed run with no archive makes nothing from it: its registry file goes.
    expect(held.size).toBe(0);
    engine.archive = new ManualEngine().archive;

    // An argv without -conffile does not read a chosen file, and a run that is not a dry run says nothing of one.
    engine.startResult = startOf({});
    const plain = (await coordinator.enqueue({ ...request, conffile: chosen })).runId!;
    expect(engine.registries.at(-1)).toBeUndefined();
    expect('conffile' in viewOf(coordinator, plain)!.snapshot).toBe(false);
    expect('dryRun' in viewOf(coordinator, plain)!.snapshot).toBe(false);
    await waitFor(coordinator, plain, 'running');
    expect('conffile' in engine.requests[1]!).toBe(false);
    engine.finish(plain);
    await waitFor(coordinator, plain, 'completed');

    // `-conffile=` names no file that the engine can hold: the engine's message stands, without the file.
    engine.startResult = startOf({ conffile: '' });
    const empty = (await coordinator.enqueue({ ...request, extra: ['-conffile='], conffile: chosen })).runId!;
    expect(engine.registries.at(-1)).toBeUndefined();
    expect('conffile' in viewOf(coordinator, empty)!.snapshot).toBe(false);
    await waitFor(coordinator, empty, 'running');
    engine.finish(empty);
    await waitFor(coordinator, empty, 'completed');
    expect(reads).toBe(1);

    // A group reads the file once and shares its bytes; its SHA-256 is counted once. A cancelled run lets them go.
    engine.startResult = startOf({ conffile: 'settings.ini' });
    let digests = 0;
    (coordinator as unknown as { deps: { digest: (bytes: Uint8Array) => Promise<string> } }).deps.digest = async (b) => {
      digests++;
      return sha256Hex(b);
    };
    const group = await coordinator.enqueueAll([
      { ...request, extra: ['-conffile', 'settings.ini'], conffile: chosen },
      { ...request, extra: ['-conffile', 'settings.ini'], conffile: chosen },
      { ...request, extra: ['-conffile', 'settings.ini'], conffile: chosen },
    ]);
    expect(reads).toBe(2);
    expect(digests).toBe(1);
    const ids = group.runIds!;
    const snapshots = ids.map((id) => viewOf(coordinator, id)!.snapshot);
    expect(snapshots.map((s) => s.conffile?.sha256)).toEqual([sha256, sha256, sha256]);
    expect(new Set(ids.map((id) => held.get(id))).size).toBe(1);
    coordinator.cancel(ids[2]!);
    expect(held.has(ids[2]!)).toBe(false);
    for (const id of ids.slice(0, 2)) {
      await waitFor(coordinator, id, 'running');
      engine.finish(id);
      await waitFor(coordinator, id, 'completed');
    }
    // The runs of the group read the one copy, and keep it with their archives for the outputs made from them (WUX-3
    // design §5.2: blast_formatter reads the registry as the search did).
    expect(engine.requests.at(-2)!.conffile!.file).toBe(engine.requests.at(-1)!.conffile!.file);
    expect([...held.keys()]).toEqual(ids.slice(0, 2));
    expect(new Set(held.values()).size).toBe(1);
  });

  // Review 3 L4: the bytes of a run's registry file go when the run ends however it ends: completed (above),
  // failed, or cancelled while it runs.
  it("lets the run's registry file go when the run fails or is cancelled while it runs", async () => {
    const engine = new ManualEngine();
    engine.startResult = startOf({ conffile: 'settings.ini' });
    const { coordinator } = setup(engine);
    const held = (coordinator as unknown as { conffiles: Map<string, Blob> }).conffiles;
    const chosen = new File(['[BLAST]\n'], 'my settings.ini');
    const failed = (await coordinator.enqueue({ ...request, extra: ['-conffile', 'settings.ini'], conffile: chosen })).runId!;
    await waitFor(coordinator, failed, 'running');
    expect(held.has(failed)).toBe(true);
    engine.fail(failed, 'LOSAT engine error: x');
    await waitFor(coordinator, failed, 'failed');
    expect(held.size).toBe(0);
    const cancelled = (await coordinator.enqueue({ ...request, extra: ['-conffile', 'settings.ini'], conffile: chosen })).runId!;
    await waitFor(coordinator, cancelled, 'running');
    expect(held.has(cancelled)).toBe(true);
    coordinator.cancel(cancelled);
    engine.fail(cancelled, 'cancelled');
    await waitFor(coordinator, cancelled, 'cancelled');
    expect(held.size).toBe(0);
  });

  // Review 3 L2: a chosen file that changed or went after it was chosen cannot be read at "Run LOSAT".
  it('does not queue a request whose -conffile file cannot be read, says so, and holds nothing', async () => {
    const engine = new ManualEngine();
    engine.startResult = startOf({ conffile: 'settings.ini' });
    const { coordinator } = setup(engine);
    const held = (coordinator as unknown as { conffiles: Map<string, Blob> }).conffiles;
    const chosen = new File(['[BLAST]\n'], 'my settings.ini');
    chosen.arrayBuffer = () =>
      Promise.reject(new DOMException('The requested file could not be read, typically due to permission problems that have occurred after a reference to a file was acquired.', 'NotReadableError'));
    expect(await coordinator.enqueue({ ...request, extra: ['-conffile', 'settings.ini'], conffile: chosen })).toEqual({
      ok: false,
      reason: 'argv',
      message:
        'The file chosen for -conffile settings.ini (my settings.ini) could not be read: The requested file could not be read, typically due to permission problems that have occurred after a reference to a file was acquired. Choose it again.',
    });
    expect(engine.registries).toEqual([]);
    expect(coordinator.state.get().runs).toHaveLength(0);
    expect(held.size).toBe(0);
  });

  it('does not queue a request whose argv the engine cannot start, with its message', async () => {
    const engine = new ManualEngine();
    engine.startResult = { ok: false, message: 'the engine cannot start this argv' };
    const { coordinator } = setup(engine);
    expect(await coordinator.enqueue({ ...request, extra: ['-unstartable'] })).toEqual({
      ok: false,
      reason: 'argv',
      message: 'the engine cannot start this argv',
    });
    expect(engine.registries).toEqual([]);
    expect(coordinator.state.get().runs).toHaveLength(0);
  });

  // ABI v2 stream 8 (line RG E1w-3b): the file of -logfile comes with the engine's answer, also when
  // the run fails, and the run keeps it; a cancelled run keeps none.
  // line WQA's sweep, D7, 2026-11-19: the results name the records of a -parse_deflines run as its outputs do.
  it('keeps the IDs that the outputs of a run show, where the engine read them from the deflines', async () => {
    const engine = new ManualEngine();
    const { coordinator } = setup(engine);
    const plain = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, plain, 'running');
    engine.finish(plain);
    await waitFor(coordinator, plain, 'completed');
    expect('shownIds' in viewOf(coordinator, plain)!.record).toBe(false);
    engine.shownIds = { query: recordIds(['AB000001.1']), subject: recordIds(['NP_000006.1']) };
    const parsed = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, parsed, 'running');
    engine.finish(parsed);
    await waitFor(coordinator, parsed, 'completed');
    expect(viewOf(coordinator, parsed)!.record.shownIds).toEqual({ query: recordIds(['AB000001.1']), subject: recordIds(['NP_000006.1']) });
  });

  // line WQA's sweep, D7, 2026-11-20: where the run's messages went is the engine's word, kept with the completed run.
  it("keeps where the run's messages went, as the engine said", async () => {
    const engine = new ManualEngine();
    const { coordinator } = setup(engine);
    for (const messages of ['diagnostics', 'logfile', 'nowhere'] as const) {
      engine.messages = messages;
      const runId = (await coordinator.enqueue(request)).runId!;
      await waitFor(coordinator, runId, 'running');
      engine.finish(runId);
      await waitFor(coordinator, runId, 'completed');
      expect(viewOf(coordinator, runId)!.record.messages).toBe(messages);
    }
  });

  // Line WQA's D14, 2026-11-20: an argv with a help or version word prints the command line's text and searches nothing,
  // as the CLI does. The run reads no input (none is chosen), keeps the text, and saves it under the run's names.
  it("runs an argv that prints the command line's help or version without inputs, and keeps and saves its text", async () => {
    const engine = new ManualEngine();
    engine.startResult = startOf({ prints: 'version' });
    engine.printed = new TextEncoder().encode('blastn: 2.17.0+ compatible (LOSAT 0.2.0)\n');
    const { coordinator, saved } = setup(engine);
    const runId = (await coordinator.enqueue({ ...request, query: { text: '' }, subject: { text: '' }, extra: ['-version'] })).runId!;
    const snapshot = viewOf(coordinator, runId)!.snapshot;
    expect(snapshot.prints).toBe('version');
    expect(snapshot.query).toMatchObject({ bytes: new Uint8Array(0), records: recordKeys([]), revisionIds: [] });
    expect(snapshot.subject).toMatchObject({ bytes: new Uint8Array(0), records: recordKeys([]), revisionIds: [] });
    await waitFor(coordinator, runId, 'running');
    engine.finish(runId);
    await waitFor(coordinator, runId, 'completed');
    expect(new TextDecoder().decode(viewOf(coordinator, runId)!.record.printed)).toBe('blastn: 2.17.0+ compatible (LOSAT 0.2.0)\n');
    await coordinator.exportPrinted(runId);
    expect(saved).toEqual([{ fileName: 'losat-run1-blastn-19700101T000001Z.version.txt', text: 'blastn: 2.17.0+ compatible (LOSAT 0.2.0)\n', type: 'text/plain' }]);
    // NCBI's XML and JSON are saved as what they are (the bytes unchanged).
    for (const [word, kind, text, name, type] of [
      ['-xmlhelp', 'help', '<?xml version="1.0"?>\n<ncbi_application/>\n', 'help.xml', 'application/xml'],
      ['-version-full-json', 'version', '{\n  "appname": "blastn"\n}\n', 'version.json', 'application/json'],
    ] as const) {
      engine.printed = new TextEncoder().encode(text);
      engine.startResult = startOf({ prints: kind });
      const other = (await coordinator.enqueue({ ...request, query: { text: '' }, subject: { text: '' }, extra: [word] })).runId!;
      await waitFor(coordinator, other, 'running');
      engine.finish(other);
      await waitFor(coordinator, other, 'completed');
      saved.length = 0;
      await coordinator.exportPrinted(other);
      expect(saved).toEqual([{ fileName: expect.stringMatching(new RegExp(`\\.${name.replace('.', '\\.')}$`)), text, type }]);
    }

    // A search has no printed text, and says nothing of one.
    engine.startResult = startOf({});
    delete engine.printed;
    const search = (await coordinator.enqueue(request)).runId!;
    expect('prints' in viewOf(coordinator, search)!.snapshot).toBe(false);
    await waitFor(coordinator, search, 'running');
    engine.finish(search);
    await waitFor(coordinator, search, 'completed');
    expect('printed' in viewOf(coordinator, search)!.record).toBe(false);
    await expect(coordinator.exportPrinted(search)).rejects.toThrow('the run printed no text');
  });

  it('keeps the files that a run made besides its outputs, of a completed and of a failed run, and none of a cancelled one', async () => {
    const engine = new ManualEngine();
    const { coordinator, saved } = setup(engine);
    const completed = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, completed, 'running');
    engine.finish(completed, [logFile('Warning: [tblastx] Examining 5 or more matches is recommended\n')]);
    await waitFor(coordinator, completed, 'completed');
    expect(viewOf(coordinator, completed)!.record.runFiles).toEqual([logFile('Warning: [tblastx] Examining 5 or more matches is recommended\n')]);

    const failed = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, failed, 'running');
    engine.fail(failed, 'LOSAT engine error: The average subject length is too short', [logFile('LOSAT engine error: The average subject length is too short\n')]);
    await waitFor(coordinator, failed, 'failed');
    expect(viewOf(coordinator, failed)!.record).toMatchObject({
      error: 'LOSAT engine error: The average subject length is too short',
      runFiles: [logFile('LOSAT engine error: The average subject length is too short\n')],
    });

    const plain = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, plain, 'running');
    engine.fail(plain, 'no files');
    await waitFor(coordinator, plain, 'failed');
    expect('runFiles' in viewOf(coordinator, plain)!.record).toBe(false);

    const cancelled = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, cancelled, 'running');
    coordinator.cancel(cancelled);
    engine.finish(cancelled, [logFile('late\n')]);
    await waitFor(coordinator, cancelled, 'cancelled');
    expect('runFiles' in viewOf(coordinator, cancelled)!.record).toBe(false);

    // A file is saved byte for byte under the run's names (a program without a default task here), a failed run's too.
    await coordinator.exportRunFile(completed, 0);
    await coordinator.exportRunFile(failed, 0);
    expect(saved).toEqual([
      { fileName: 'losat-run1-blastn-19700101T000001Z.logfile.run.log', text: 'Warning: [tblastx] Examining 5 or more matches is recommended\n', type: 'text/plain' },
      { fileName: 'losat-run2-blastn-19700101T000001Z.logfile.run.log', text: 'LOSAT engine error: The average subject length is too short\n', type: 'text/plain' },
    ]);
    await expect(coordinator.exportRunFile(plain, 0)).rejects.toThrow('the run has no such file');
  });

  // Line WQA's sweep, D3 (2026-11-19): the warnings that the command line writes before its error
  // (stream 3) arrive at the data layer before the engine's `fail`, and the failed run keeps them, also
  // where the rejection comes first; a cancelled run keeps none, and a failed run without warnings has
  // none.
  it('keeps the warnings that a failed run wrote before its error, and none of a cancelled run', async () => {
    const engine = new ManualEngine();
    const { coordinator, data } = setup(engine);
    const warning = 'Warning: [blastn] Subject_1 empty record: Subject sequence contains no data\n';
    const failed = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, failed, 'running');
    engine.fail(failed, 'LOSAT engine error: The average subject length is too short', undefined, warning);
    await waitFor(coordinator, failed, 'failed');
    expect(viewOf(coordinator, failed)!.record).toMatchObject({ error: 'LOSAT engine error: The average subject length is too short', diagnostics: warning });
    expect('runFiles' in viewOf(coordinator, failed)!.record).toBe(false);
    // The run kept no output (none has bytes), so it is dropped as before version 7: only its record holds the warnings.
    await expect(data.readDiagnostics(failed)).rejects.toThrow();
    await expect(data.keepFailedRun(failed)).resolves.toBeUndefined();
    expect(viewOf(coordinator, failed)!.result).toBeUndefined();

    // The rejection before the chunks and the `fail`: the data layer waits for them.
    const late = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, late, 'running');
    engine.fail(late, 'LOSAT engine error: The average subject length is too short', undefined, warning, true);
    await waitFor(coordinator, late, 'failed');
    expect(viewOf(coordinator, late)!.record).toMatchObject({ diagnostics: warning });

    // A failed run whose output ended with `fail` but holds no warning keeps none.
    const silent = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, silent, 'running');
    engine.fail(silent, 'LOSAT engine error: Empty sequence list', undefined, '');
    await waitFor(coordinator, silent, 'failed');
    expect('diagnostics' in viewOf(coordinator, silent)!.record).toBe(false);

    const plain = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, plain, 'running');
    engine.fail(plain, 'LOSAT engine error: Empty sequence list');
    await waitFor(coordinator, plain, 'failed');
    expect('diagnostics' in viewOf(coordinator, plain)!.record).toBe(false);

    const cancelled = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, cancelled, 'running');
    coordinator.cancel(cancelled);
    engine.fail(cancelled, 'cancelled', undefined, warning);
    await waitFor(coordinator, cancelled, 'cancelled');
    expect('diagnostics' in viewOf(coordinator, cancelled)!.record).toBe(false);
  });

  // Line WQA's sweep, D15 (2026-11-20): a failed run keeps the output that the CLI leaves before its error, the bytes
  // written to the output of the argv, and the engine drops the other outputs (stream 9, place `run`); the data layer
  // commits the run as a completed run's, so that the output is read and exported as a completed run's is. A
  // cancelled run keeps nothing.
  it('keeps the output that a failed run wrote before its error, reads and exports it', async () => {
    const engine = new ManualEngine();
    const { coordinator, data, saved } = setup(engine);
    const failed = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, failed, 'running');
    engine.fail(failed, 'LOSAT engine error: The average subject length is too short', undefined, 'Warning: one\n', false, { output: 0, text: 'BLASTN 2.17.0+\n\nDatabase: x\n' });
    await waitFor(coordinator, failed, 'failed');
    const view = viewOf(coordinator, failed)!;
    expect(view.result).toMatchObject({ byteLengths: { 0: 28, 6: 0, 7: 0 }, hitCount: 0 });
    expect(view.result!.failed).toEqual([
      { output: 6, error: 'run' },
      { output: 7, error: 'run' },
    ]);
    expect(await coordinator.readOutput(failed, 0)).toBe('BLASTN 2.17.0+\n\nDatabase: x\n');
    expect(new TextDecoder().decode(await data.readOutput(failed, 6))).toBe('');
    await coordinator.exportOutput(failed, 0);
    expect(saved.at(-1)!.text).toBe('BLASTN 2.17.0+\n\nDatabase: x\n');
    await expect(coordinator.readHits(failed)).rejects.toThrow('run is not completed');

    const cancelled = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, cancelled, 'running');
    coordinator.cancel(cancelled);
    engine.fail(cancelled, 'cancelled', undefined, 'Warning: one\n', false, { output: 0, text: 'kept?' });
    await waitFor(coordinator, cancelled, 'cancelled');
    expect(viewOf(coordinator, cancelled)!.result).toBeUndefined();
    await expect(coordinator.readOutput(cancelled, 0)).rejects.toThrow('run has no outputs');
  });

  it('gives the FakeEngine\'s failed run its marked warning', async () => {
    const { coordinator } = setup();
    const runId = (await coordinator.enqueue({ ...request, subject: { text: '' } })).runId!;
    await waitFor(coordinator, runId, 'failed');
    expect(viewOf(coordinator, runId)!.record).toMatchObject({ error: expect.stringContaining('No sequence input was provided'), diagnostics: `Warning: ${FAKE_MARKER}\n` });
    expect(runOutputFailedOf(new Error('x'))).toBe(false);
  });

  // WUX-3 design §5.2, §7 (r8 L-r8-1): the FakeEngine writes the run's archive where `archiveOutput` puts it (stream 13,
  // or the argv's own -outfmt 11) with what its -outfmt 11 writes, and its failed run discards stream 13 as the adapter
  // does; a failed run of an own -outfmt 11 keeps that output, its archive.
  it("gives the FakeEngine's run its archive where archiveOutput puts it, and discards it in a failed run", async () => {
    const { coordinator, data } = setup();
    const runId = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, runId, 'completed');
    const archive = new TextDecoder().decode(await data.readOutput(runId, ARCHIVE_STREAM));
    expect(archive).toContain(`# ${FAKE_MARKER}\n# -outfmt 11\n`);
    expect(viewOf(coordinator, runId)!.result!.archiveLost).toBeUndefined();
    const own = (await coordinator.enqueue({ ...request, extra: ['-outfmt', '11'] })).runId!;
    await waitFor(coordinator, own, 'completed');
    expect(await coordinator.readOutput(own, CUSTOM_OUTPUT)).toBe(archive);
    await expect(data.readOutput(own, ARCHIVE_STREAM)).rejects.toThrow(`run ${own} does not write output 13`);

    const failed = (await coordinator.enqueue({ ...request, subject: { text: '' } })).runId!;
    await waitFor(coordinator, failed, 'failed');
    expect(viewOf(coordinator, failed)!.result!.archiveLost).toEqual({ reason: 'failed', error: 'run' });
    await expect(data.readOutput(failed, ARCHIVE_STREAM)).rejects.toThrow(`run ${failed} does not write output 13`);
    const ownFailed = (await coordinator.enqueue({ ...request, subject: { text: '' }, extra: ['-outfmt', '11'] })).runId!;
    await waitFor(coordinator, ownFailed, 'failed');
    expect(viewOf(coordinator, ownFailed)!.result!.archiveLost).toBeUndefined();
    expect(await coordinator.readOutput(ownFailed, CUSTOM_OUTPUT)).toBe(`# ${FAKE_MARKER}\n`);
  });

  // WUX-3 design §5.3 (review r4 L-r4-2): the run's task is resolved once, when it is queued, and kept in its snapshot, so
  // that every name of its archive is the same one (`archiveFileName`): its Download, the session's archive list and the
  // file in Format Archive's run directory (`-archive`).
  it('names the archive of a blastn run without -task once, with the engine\'s default task, wherever it goes', async () => {
    const { coordinator, saved } = setup();
    const runId = (await coordinator.enqueue({ ...request, extra: ['-outfmt', '11'] })).runId!;
    await waitFor(coordinator, runId, 'completed');
    const view = viewOf(coordinator, runId)!;
    expect(view.snapshot.task).toBe('megablast');
    const name = 'losat-run1-blastn-megablast-19700101T000001Z.outfmt11.asn';
    expect(archiveFileName(view.snapshot)).toBe(name);
    await coordinator.exportOutput(runId, CUSTOM_OUTPUT);
    expect(saved.map((file) => [file.fileName, file.type])).toEqual([[name, archiveMediaType()]]);
    const entry = sessionArchiveOf(view)!;
    expect(entry).toEqual({ runId, runNumber: 1, program: 'blastn', name });
    const fake = new FakeEngine();
    const queued: ToolRequest[] = [];
    const draft = new BlastFormatterDraft({
      engine: {
        describeTool: (tool: string) => fake.describeTool(tool),
        validateTool: (argv: readonly string[]) => fake.validateTool(argv),
        start: (argv: readonly string[]) => fake.start(argv),
      },
      enqueueToolAll: async (requests) => {
        queued.push(...requests);
        return { ok: true, runIds: requests.map((_, index) => `tool-${index + 1}`) };
      },
      getSessionArchiveFile: (id, fileName) => coordinator.getArchiveFile(id, fileName),
      getSessionArchiveReads: (id) => coordinator.archiveReadsOf(id),
      isBusy: () => false,
      debounceMs: 0,
    });
    draft.useSessionArchive(entry);
    await vi.waitFor(() => expect(draft.state.get().description).toBeDefined());
    expect((await draft.submit()).ok).toBe(true);
    expect(queued[0]!.argv).toEqual(['blast_formatter', '-archive', name]);
    expect(queued[0]!.directory[0]!.name).toBe(name);
    expect(new TextDecoder().decode(await queued[0]!.directory[0]!.file.arrayBuffer())).toBe(saved[0]!.text);
  });

  it('names the files of a run by the task it was queued with, without asking the engine again', async () => {
    const engine = new ManualEngine();
    const { coordinator, saved } = setup(engine);
    const runId = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, runId, 'running');
    engine.finish(runId);
    await waitFor(coordinator, runId, 'completed');
    expect(engine.described).toBe(1);
    await coordinator.exportOutput(runId, 6);
    // The ManualEngine describes no -task: the run has none, and its files are named without one.
    expect(viewOf(coordinator, runId)!.snapshot.task).toBeUndefined();
    expect(saved.map((file) => file.fileName)).toEqual(['losat-run1-blastn-19700101T000001Z.outfmt6.txt']);
    expect(engine.described).toBe(1);
  });

  // WUX-3 design §5.3 (reviews r6 L-r6-1, r7 L-r7-1): Format Archive is offered the stored archive of every completed
  // search, and its read asks `archiveOf` which output holds it: stream 13, or the output of an own -outfmt 11.
  it('reads the archive of a completed search from the output that holds it, as a file of the archive type', async () => {
    const { coordinator, data } = setup();
    const runId = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, runId, 'completed');
    const own = (await coordinator.enqueue({ ...request, extra: ['-outfmt', '11'] })).runId!;
    await waitFor(coordinator, own, 'completed');
    expect(coordinator.sessionArchives().map((entry) => [entry.runId, entry.name])).toEqual([
      [own, 'losat-run2-blastn-megablast-19700101T000001Z.outfmt11.asn'],
      [runId, 'losat-run1-blastn-megablast-19700101T000001Z.outfmt11.asn'],
    ]);
    for (const [id, output] of [
      [runId, ARCHIVE_STREAM],
      [own, CUSTOM_OUTPUT],
    ] as const) {
      const file = await coordinator.getArchiveFile(id, 'archive.asn');
      expect(file.name).toBe('archive.asn');
      expect(file.type).toBe(archiveMediaType());
      expect(new Uint8Array(await file.arrayBuffer())).toEqual(await data.readOutput(id, output));
    }
    // A failed run keeps no archive.
    const failed = (await coordinator.enqueue({ ...request, subject: { text: '' } })).runId!;
    await waitFor(coordinator, failed, 'failed');
    expect(sessionArchiveOf(viewOf(coordinator, failed)!)).toBeUndefined();
    expect(coordinator.sessionArchives()).toHaveLength(2);
    await expect(coordinator.getArchiveFile(failed, 'archive.asn')).rejects.toThrow('run 3 keeps no archive');
    await expect(coordinator.getArchiveFile('no-such-run', 'archive.asn')).rejects.toThrow('run has no outputs');
  });

  it('offers no lost archive to Format Archive, and does not read one', async () => {
    const engine = new ManualEngine();
    const { coordinator } = setup(engine);
    const kept = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, kept, 'running');
    engine.finish(kept);
    await waitFor(coordinator, kept, 'completed');
    // The engine discards the next run's archive (it could not write it): the run completes without it.
    engine.archiveDiscard = 'diagnostics';
    const lost = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, lost, 'running');
    engine.finish(lost);
    await waitFor(coordinator, lost, 'completed');
    const view = viewOf(coordinator, lost)!;
    expect(view.result!.archiveLost).toEqual({ reason: 'failed', error: 'diagnostics' });
    expect(sessionArchiveOf(view)).toBeUndefined();
    expect(coordinator.sessionArchives().map((entry) => entry.runId)).toEqual([kept]);
    await expect(coordinator.getArchiveFile(lost, 'archive.asn')).rejects.toThrow('the archive of run 2 is not stored');
    // An archive that the storage could not hold is not offered either.
    const full = viewOf(coordinator, kept)!;
    expect(sessionArchiveOf(full)).toBeDefined();
    expect(sessionArchiveOf({ ...full, result: { ...full.result!, archiveLost: { reason: 'storage-full' } } })).toBeUndefined();
  });

  it('exports a completed output byte for byte under a name with the task and the time of the run (WA-RS-05)', async () => {
    const { coordinator, data, saved } = setup();
    const runId = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, runId, 'completed');
    await coordinator.exportOutput(runId, 7);
    expect(saved).toHaveLength(1);
    // The engine's default task, and the UTC time of "Run LOSAT" (now() is 1000 ms).
    expect(saved[0]!.fileName).toBe('losat-run1-blastn-megablast-19700101T000001Z.outfmt7.txt');
    expect(saved[0]!.text).toBe(new TextDecoder().decode(await data.readOutput(runId, 7)));
    expect(saved[0]!.text).toContain(FAKE_MARKER);
    const short = (await coordinator.enqueue({ ...request, parameters: [['-task', 'blastn-short']] })).runId!;
    await waitFor(coordinator, short, 'completed');
    await coordinator.exportOutput(short, 0);
    expect(saved[1]!.fileName).toBe('losat-run2-blastn-blastn-short-19700101T000001Z.outfmt0.txt');
    // A program without tasks.
    const tblastx = (await coordinator.enqueue({ ...request, program: 'tblastx' })).runId!;
    await waitFor(coordinator, tblastx, 'completed');
    await coordinator.exportOutput(tblastx, 6);
    expect(saved[2]!.fileName).toBe('losat-run3-tblastx-19700101T000001Z.outfmt6.txt');
  });

  // The output of the argv's -outfmt with fields (WA2-OP-03): run, stored and exported besides the
  // formats of every run; the engine refuses the formats that a run does not write.
  it("runs, stores and exports the output of the argv's -outfmt with fields", async () => {
    const { coordinator, data, saved } = setup();
    const runId = (await coordinator.enqueue({ ...request, extra: ['-outfmt', '7 std qcovs'] })).runId!;
    await waitFor(coordinator, runId, 'completed');
    const view = coordinator.state.get().runs.find((run) => run.snapshot.runId === runId)!;
    expect(Object.keys(view.result!.byteLengths)).toEqual(['0', '4', '6', '7']);
    const custom = await coordinator.readOutput(runId, CUSTOM_OUTPUT);
    expect(custom).toContain('# -outfmt 7 std qcovs');
    await coordinator.exportOutput(runId, CUSTOM_OUTPUT);
    expect(saved[0]!.fileName).toBe('losat-run1-blastn-megablast-19700101T000001Z.outfmt7-custom.txt');
    expect(saved[0]!.text).toBe(custom);
    expect(saved[0]!.type).toBe('text/plain');
    // Its formats are those of a run without -outfmt.
    const plain = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, plain, 'completed');
    for (const format of [0, 6, 7] as const) {
      expect(await coordinator.readOutput(runId, format)).toBe(await coordinator.readOutput(plain, format));
    }
    await expect(data.readOutput(plain, CUSTOM_OUTPUT)).rejects.toThrow('does not write output 4');
  });

  // Every other format that the CLI writes is the output of the argv's -outfmt too (W11), saved
  // with its format's extension and media type.
  it("runs, stores and exports the output of an -outfmt besides 0, 6 and 7", async () => {
    const { coordinator, saved } = setup();
    const runId = (await coordinator.enqueue({ ...request, extra: ['-outfmt', '5'] })).runId!;
    await waitFor(coordinator, runId, 'completed');
    const view = coordinator.state.get().runs.find((run) => run.snapshot.runId === runId)!;
    expect(Object.keys(view.result!.byteLengths)).toEqual(['0', '4', '6', '7']);
    expect(await coordinator.readOutput(runId, CUSTOM_OUTPUT)).toContain('# -outfmt 5');
    await coordinator.exportOutput(runId, CUSTOM_OUTPUT);
    expect(saved[0]!.fileName).toBe('losat-run1-blastn-megablast-19700101T000001Z.outfmt5.xml');
    expect(saved[0]!.type).toBe('application/xml');
    await coordinator.exportOutput(runId, 0);
    expect(saved[1]!.type).toBe('text/plain');
    // An output is opened without being read (a binary one, which the Outputs do not show).
    await expect(coordinator.checkOutput(runId, CUSTOM_OUTPUT)).resolves.toBeUndefined();
    // The files of 13 and 14 are one ZIP archive.
    const files = (await coordinator.enqueue({ ...request, extra: ['-outfmt', '13'] })).runId!;
    await waitFor(coordinator, files, 'completed');
    await coordinator.exportOutput(files, CUSTOM_OUTPUT);
    expect(saved[2]!.fileName).toBe('losat-run2-blastn-megablast-19700101T000001Z.outfmt13.zip');
    expect(saved[2]!.type).toBe('application/zip');
  });

  it('queues a group in order, numbered without gaps, and cancels the group together', async () => {
    const engine = new ManualEngine();
    const { coordinator } = setup(engine);
    const result = await coordinator.enqueueAll([request, { ...request, query: { text: '>q2\nACGT\n' } }, request]);
    expect(result.ok).toBe(true);
    const ids = result.runIds!;
    const runs = coordinator.state.get().runs;
    expect(runs.map((run) => run.snapshot.number)).toEqual([1, 2, 3]);
    expect(runs.map((run) => run.snapshot.group?.position)).toEqual([1, 2, 3]);
    expect(new Set(runs.map((run) => run.snapshot.group?.groupId)).size).toBe(1);
    expect(runs.every((run) => run.snapshot.group?.size === 3)).toBe(true);
    await waitFor(coordinator, ids[0]!, 'running');
    coordinator.cancelGroup(runs[0]!.snapshot.group!.groupId);
    expect(statusOf(coordinator, ids[1]!)).toBe('cancelled');
    expect(statusOf(coordinator, ids[2]!)).toBe('cancelled');
    engine.finish(ids[0]!);
    await waitFor(coordinator, ids[0]!, 'cancelled');
    // The cancelled runs of the group never started.
    expect(engine.started).toEqual([ids[0]]);
  });

  it('keeps the Job Title trimmed in each snapshot of a group, outside the argv, and none when it is empty', async () => {
    const { coordinator } = setup(new ManualEngine());
    const titled = { ...request, title: '  Plasmid screen  ' };
    const group = await coordinator.enqueueAll([titled, titled]);
    const snapshots = group.runIds!.map((id) => viewOf(coordinator, id)!.snapshot);
    expect(snapshots.map((snapshot) => snapshot.title)).toEqual(['Plasmid screen', 'Plasmid screen']);
    // Each run of the group has its own number, so its own names (the same time).
    expect(snapshots.map((snapshot) => snapshot.argv.slice(1, 5))).toEqual(
      snapshots.map((snapshot) => ['-query', snapshot.query.name, '-subject', snapshot.subject.name]),
    );
    expect(snapshots.map((snapshot) => snapshot.query.name)).toEqual([
      expect.stringMatching(/^losat-run1-blastn-.*\.query\.fa$/),
      expect.stringMatching(/^losat-run2-blastn-.*\.query\.fa$/),
    ]);
    for (const title of [undefined, '', '   ']) {
      const runId = (await coordinator.enqueue(title === undefined ? request : { ...request, title })).runId!;
      expect('title' in viewOf(coordinator, runId)!.snapshot).toBe(false);
    }
  });

  it('queues nothing of a group when one request is invalid, and keeps the numbering', async () => {
    const engine = new ManualEngine();
    engine.validate = async (argv?: readonly string[]): Promise<ValidationResult> =>
      argv?.includes('-word_size') === true ? { ok: false, message: 'bad word size' } : { ok: true, dataLoaders: true, parseDeflines: false };
    const { coordinator } = setup(engine);
    const bad = { ...request, parameters: [['-word_size', '1']] as const };
    expect(await coordinator.enqueueAll([request, bad])).toEqual({ ok: false, reason: 'argv', message: 'bad word size' });
    expect(coordinator.state.get().runs).toHaveLength(0);
    const runId = (await coordinator.enqueue(request)).runId!;
    expect(viewOf(coordinator, runId)!.snapshot.number).toBe(1);
    expect(viewOf(coordinator, runId)!.snapshot.group).toBeUndefined();
  });

  // DECISIONS 44 (line WQA's D22): every input that the page makes is named with the run's own prefix and its role, in the argv that
  // runs and in the file that the page saves; the user's file as given keeps the user's name (D21).
  it('names a made input after its run: the prefix of the run\'s outputs and the role, each run of a group its own', async () => {
    const { coordinator, data } = setup(new ManualEngine());
    const made = async (text: string) => ({ dataset: { revisionIds: [(await data.indexSource((await data.addSource(new File([text], 'x.fa'))).sourceId, { program: 'blastn', role: 'query', dataLoaders: true, parseDeflines: false })).revisionId], from: [{ name: 'x.fa', records: 1, leftOut: [], leftOutCount: 1 }] } });
    const given = { file: new File(['>g\nACGT\n'], 'My file.fa') };
    const group = await coordinator.enqueueAll([
      { ...request, query: await made('>a\nACGT\n'), subject: given, parameters: [['-task', 'blastn']] },
      { ...request, query: await made('>b\nACGT\n'), subject: given, parameters: [['-task', 'blastn']] },
    ]);
    const snapshots = group.runIds!.map((id) => viewOf(coordinator, id)!.snapshot);
    expect(snapshots.map((snapshot) => snapshot.query.name)).toEqual([
      'losat-run1-blastn-blastn-19700101T000001Z.query.fa',
      'losat-run2-blastn-blastn-19700101T000001Z.query.fa',
    ]);
    // The user's own name is kept as it is, and the argv names what the run holds.
    expect(snapshots.map((snapshot) => snapshot.subject.name)).toEqual(['My file.fa', 'My file.fa']);
    for (const snapshot of snapshots) expect(snapshot.argv.slice(1, 5)).toEqual(['-query', snapshot.query.name, '-subject', 'My file.fa']);
  });

  it('keeps the name that a compressed file has once decompressed beside the name that the user gave', async () => {
    const { coordinator, data } = setup(new ManualEngine());
    const source = await data.addSource(new File(['>s\nACGT\n'], 's.fa'));
    const { revisionId } = await data.indexSource(source.sourceId, { program: 'blastn', role: 'subject', dataLoaders: true, parseDeflines: false });
    const runId = (
      await coordinator.enqueue({
        ...request,
        query: { file: new File([gzipSync('>q\nACGT\n')], 'q.fa.gz') },
        subject: { dataset: { name: 's.fa.zst', plainName: 's.fa', revisionIds: [revisionId] } },
      })
    ).runId!;
    const { snapshot } = viewOf(coordinator, runId)!;
    expect(snapshot.argv.slice(0, 5)).toEqual(['blastn', '-query', 'q.fa.gz', '-subject', 's.fa.zst']);
    expect(snapshot.query).toMatchObject({ name: 'q.fa.gz', plainName: 'q.fa' });
    expect(snapshot.subject).toMatchObject({ name: 's.fa.zst', plainName: 's.fa' });
    const plain = viewOf(coordinator, (await coordinator.enqueue({ ...request, query: { file: new File(['>q\nACGT\n'], 'q.fa') } })).runId!)!.snapshot;
    expect([plain.query, plain.subject].some((input) => 'plainName' in input)).toBe(false);
  });

  it('asks the engine to describe a program once for the requests of a press', async () => {
    const engine = new ManualEngine();
    const { coordinator } = setup(engine);
    await coordinator.enqueueAll([request, request, request, request]);
    expect(engine.described).toBe(1);
    // A press of its own asks again (a description is not kept between presses: the engine may change).
    await coordinator.enqueueAll([request]);
    expect(engine.described).toBe(2);
  });

  it('numbers the runs of two enqueues made at once one after the other, and names them by those numbers', async () => {
    const { coordinator } = setup(new ManualEngine());
    const [first, second] = await Promise.all([coordinator.enqueueAll([request, request]), coordinator.enqueueAll([request])]);
    const names = [...first.runIds!, ...second.runIds!].map((id) => viewOf(coordinator, id)!.snapshot).map((snapshot) => [snapshot.number, snapshot.query.name.slice(0, 15)]);
    expect(names).toEqual([
      [1, 'losat-run1-blas'],
      [2, 'losat-run2-blas'],
      [3, 'losat-run3-blas'],
    ]);
  });

  it('drops the sources that it makes of text and files once the snapshots have their inputs (SURVEY #15)', async () => {
    const { coordinator, data } = setup();
    const inner = data as unknown as { sources: Map<string, File>; revisions: Map<string, unknown> };
    const runId = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, runId, 'completed');
    expect([inner.sources.size, inner.revisions.size]).toEqual([0, 0]);
    expect(new TextDecoder().decode(viewOf(coordinator, runId)!.snapshot.query.bytes)).toBe('>q\nACGT\n');
    expect(await coordinator.readOutput(runId, 6)).toContain('q\ts\t');
  });

  it('keeps nothing of a request whose input cannot be read: no source and no cached run input', async () => {
    const { coordinator, data } = setup();
    const inner = data as unknown as { sources: Map<string, File>; revisions: Map<string, unknown> };
    const runInputs = (coordinator as unknown as { runInputs: Map<string, unknown> }).runInputs;
    const source = await data.addSource(new File(['>q\nACGT\n'], 'q.fa'));
    const query = (await data.indexSource(source.sourceId, { program: 'blastn', role: 'query', dataLoaders: true, parseDeflines: false })).revisionId;
    const result = await coordinator.enqueueAll([
      // A record over 2147483647 letters, which LOSAT's reader refuses (a reader's error ends the records
      // instead: line WQA's D10, 2026-11-19).
      { ...request, query: { dataset: { name: 'q.fa', revisionIds: [query] } }, subject: { text: '>s\nAC\n>?2147483647\nAC\n' } },
    ]);
    expect(result.ok).toBe(false);
    expect(runInputs.size).toBe(0);
    // Only the caller's source is left: the subject's is dropped.
    expect([...inner.sources.keys()]).toEqual([source.sourceId]);
  });

  it('runs dataset inputs as the revisions say, and shares the bytes of the same revisions', async () => {
    const { coordinator, data } = setup();
    const add = async (name: string, text: string) => {
      const source = await data.addSource(new File([text], name));
      return (await data.indexSource(source.sourceId, { program: 'blastn', role: 'query', dataLoaders: true, parseDeflines: false })).revisionId;
    };
    const subject = await add('s.fa', '>s1\nACGT\n>s2\nGGCC\n');
    const query = await add('q.fa', '>q\nACGT\n');
    const revised = (await data.reviseDataset(subject, [0])).revisionId;
    const result = await coordinator.enqueueAll([
      { ...request, query: { dataset: { name: 'q.fa', revisionIds: [query] } }, subject: { dataset: { name: 's.fa', revisionIds: [subject] } } },
      { ...request, query: { dataset: { name: 'q.fa', revisionIds: [query] } }, subject: { dataset: { name: 's.fa', revisionIds: [subject] } } },
      { ...request, query: { dataset: { name: 'q.fa', revisionIds: [query] } }, subject: { dataset: { name: 's2.fa', revisionIds: [revised] } } },
    ]);
    const [a, b, c] = result.runIds!.map((id) => viewOf(coordinator, id)!.snapshot);
    expect(a!.argv).toEqual(['blastn', '-query', 'q.fa', '-subject', 's.fa']);
    expect(a!.subject.revisionIds).toEqual([subject]);
    expect(a!.subject.bytes).toBe(b!.subject.bytes);
    expect(new TextDecoder().decode(c!.subject.bytes)).toBe('>s2\nGGCC\n');
    expect(recordKeyList(c!.subject.records)).toEqual([{ id: 's2', length: 4 }]);
  });

  it("indexes text and file inputs with the validation's parseDeflines setting", async () => {
    const engine = new ManualEngine();
    engine.validate = async (argv?: readonly string[]): Promise<ValidationResult> => ({
      ok: true,
      dataLoaders: true,
      parseDeflines: argv?.includes('-parse_deflines') === true,
    });
    const { coordinator, data } = setup(engine);
    const seen: boolean[] = [];
    const indexSource = data.indexSource.bind(data);
    data.indexSource = async (sourceId, reader) => {
      seen.push(reader.parseDeflines);
      return indexSource(sourceId, reader);
    };
    const run = await coordinator.enqueue({ ...request, extra: ['-parse_deflines'] });
    expect(run.ok).toBe(true);
    expect(seen).toEqual([true, true]);
  });

  const addIndexed = async (data: DataGateway, name: string, text: string) => {
    const source = await data.addSource(new File([text], name));
    return (await data.indexSource(source.sourceId, { program: 'blastn', role: 'query', dataLoaders: true, parseDeflines: false })).revisionId;
  };

  it('shares the bytes of the same revisions across programs of the same reader kind', async () => {
    let builds = 0;
    const { coordinator, data } = setup(new FakeEngine(), (d) => {
      const gateway = Object.create(d) as DataGateway;
      gateway.buildRunInput = (ids) => {
        builds++;
        return d.buildRunInput(ids);
      };
      return gateway;
    });
    const subject = await addIndexed(data, 's.fa', '>s1\nACGT\n>s2\nGGCC\n');
    const query = await addIndexed(data, 'q.fa', '>q\nACGT\n');
    const result = await coordinator.enqueueAll([
      { ...request, query: { dataset: { name: 'q.fa', revisionIds: [query] } }, subject: { dataset: { name: 's.fa', revisionIds: [subject] } } },
      { ...request, program: 'tblastx', query: { dataset: { name: 'q.fa', revisionIds: [query] } }, subject: { dataset: { name: 's.fa', revisionIds: [subject] } } },
    ]);
    expect(result.ok).toBe(true);
    const [a, b] = result.runIds!.map((id) => viewOf(coordinator, id)!.snapshot);
    expect(builds).toBe(2);
    expect(a!.query.bytes).toBe(b!.query.bytes);
    expect(a!.subject.bytes).toBe(b!.subject.bytes);
  });

  it('records engine readRecords on RunRecord when an assembled input reads differently at register (D17)', async () => {
    const engine = new FakeEngine();
    const realRun = engine.run.bind(engine);
    let sawAssembled: boolean | undefined;
    engine.run = async (req, output, onPhase) => {
      sawAssembled = req.query?.assembled;
      const info = await realRun(req, output, onPhase);
      return { ...info, readRecords: { query: recordKeys([{ id: 'q1', length: 120 }]) } };
    };
    const { coordinator, data } = setup(engine);
    const q1 = await addIndexed(data, 'q1.fa', '>q1\nACGTACGT\n');
    const q2 = await addIndexed(data, 'q2.fa', '>q2\nGGCCGGCC\n');
    const s = await addIndexed(data, 's.fa', '>s1\nACGTACGT\n');
    const queued = await coordinator.enqueue({
      ...request,
      query: {
        dataset: {
          revisionIds: [q1, q2],
          from: [
            { name: 'q1.fa', records: 1, leftOut: [], leftOutCount: 0 },
            { name: 'q2.fa', records: 1, leftOut: [], leftOutCount: 0 },
          ],
        },
      },
      subject: { dataset: { name: 's.fa', revisionIds: [s] } },
    });
    expect(queued.ok).toBe(true);
    await waitFor(coordinator, queued.runId!, 'completed');
    expect(sawAssembled).toBe(true);
    const view = viewOf(coordinator, queued.runId!)!;
    expect(recordKeyList(view.snapshot.query.records)).toEqual([
      { id: 'q1', length: 8 },
      { id: 'q2', length: 8 },
    ]);
    expect(recordKeyList(view.record.readRecords!.query!)).toEqual([{ id: 'q1', length: 120 }]);
  });
});

// --- saved counts held by the runs that read them -------------------------------------------------

// A run shows that LOSAT works once the engine has started it: the engine file may still not download for the Engine worker, also
// when the queue took the run (line WPUB's third review of the messages of a press, 2026-12-21). A tool's run said "Running" before.
describe('whether the engine has started the active run', () => {
  class StartingEngine extends ManualEngine {
    /** What a run waits for until the engine is loaded, in the order of the runs: it is loaded, or could not be. */
    readonly loads: Array<{ readonly loaded: () => void; readonly failed: () => void }> = [];
    private load(): Promise<void> {
      return new Promise((resolve, reject) =>
        this.loads.push({ loaded: () => resolve(), failed: () => reject(new UnavailableError('LOSAT could not download its engine file')) }),
      );
    }
    /** Tells the last run how much came of the engine's files. */
    download: ((progress: EngineDownloadProgress | undefined) => void) | undefined;
    override run(...args: Parameters<EngineGateway['run']>): Promise<RuntimeInfo> {
      this.download = args[3];
      return this.load().then(() => super.run(args[0], args[1], args[2]));
    }
    async runTool(_argv: readonly string[], options: ToolRunOptions = {}): Promise<ToolRunResult> {
      this.download = options.onDownload;
      await this.load();
      options.onStart?.();
      return { status: 0, stdout: new Blob(), stderr: new Blob(), files: [] };
    }
    validateTool = () => Promise.resolve({ ok: true } as const);
    describeTool = (tool: string) => new FakeEngine().describeTool(tool);
  }

  for (const [what, enqueue] of [
    ['a search', (coordinator: Coordinator) => coordinator.enqueue(request)],
    ['a run of a tool', (coordinator: Coordinator) => coordinator.enqueueTool({ tool: 'windowmasker', stage: 'mk_counts', argv: ['windowmasker', '-mk_counts', '-in', 'g.fa'], directory: [] })],
  ] as const) {
    it(`shows how much came of the engine's files that ${what} waits for`, async () => {
      const engine = new StartingEngine();
      const { coordinator } = setup(engine);
      const runId = (await enqueue(coordinator)).runId!;
      await vi.waitFor(() => expect(engine.loads).toHaveLength(1));
      const view = () => coordinator.state.get().runs.find((run) => run.snapshot.runId === runId)!;
      const html = () => renderHtml(RunStatusBlock, { coordinator, run: view(), runs: [view()] });
      expect(await html()).not.toContain('run-status-download');
      engine.download!({ bytes: 4_200_000, total: 9_800_000 });
      expect(view()).toMatchObject({ status: 'preparing', engineDownload: { bytes: 4_200_000, total: 9_800_000 } });
      expect(await html()).toContain('Downloading the engine: 4.2\u00A0MB of 9.8\u00A0MB');
      engine.download!(undefined);
      expect(await html()).not.toContain('run-status-download');
      engine.loads[0]!.failed();
      await waitFor(coordinator, runId, 'failed');
    });

    it(`is told of ${what} once the engine is loaded, and never of one whose engine could not be loaded`, async () => {
      const engine = new StartingEngine();
      const { coordinator } = setup(engine);
      const seen: Array<readonly [number, RunStatus, boolean]> = [];
      coordinator.state.subscribe(({ runs }) => {
        const last = runs.at(-1);
        if (last === undefined) return;
        const now = [last.snapshot.number, last.status, coordinator.hasStarted()] as const;
        if (JSON.stringify(seen.at(-1)) !== JSON.stringify(now)) seen.push(now);
      });
      const first = (await enqueue(coordinator)).runId!;
      await vi.waitFor(() => expect(engine.loads).toHaveLength(1));
      expect(coordinator.isBusy()).toBe(true);
      engine.loads[0]!.failed();
      await waitFor(coordinator, first, 'failed');
      const second = (await enqueue(coordinator)).runId!;
      await vi.waitFor(() => expect(engine.loads).toHaveLength(2));
      engine.loads[1]!.loaded();
      if (what === 'a search') {
        await waitFor(coordinator, second, 'running');
        engine.finish(second);
      }
      await waitFor(coordinator, second, 'completed');
      await vi.waitFor(() => expect(coordinator.isBusy()).toBe(false));
      expect(coordinator.hasStarted()).toBe(false);
      expect(seen.filter(([, status]) => status !== 'queued')).toEqual([
        [1, 'preparing', false],
        [1, 'failed', false],
        [2, 'preparing', false],
        [2, 'running', true],
        [2, 'finalizing', true],
        [2, 'completed', true],
      ]);
    });
  }
});

describe('the saved counts of a taxonomy ID, held by the runs that read them', () => {
  const TAXID = 562;
  const origin: CountsOrigin = { kind: 'downloaded', taxid: TAXID, url: countsUrl(TAXID), lastModified: 'Thu, 01 Oct 2026 08:00:00 GMT' };
  const countsFile = () => new File([new Uint8Array([1, 2, 3, 4])], 'wmasker.obinary');
  const counted = (file: File = countsFile()): SearchRequest => ({
    ...request,
    parameters: [['-window_masker_taxid', String(TAXID)]],
    windowMasker: file,
    windowMaskerOrigin: origin,
  });
  const made = { run: 1, argv: ['windowmasker'], inputs: [], engineBuild: 'b', madeAt: 0 };
  /** Lets the lock double's releases (promise callbacks) run. */
  const settle = () => new Promise((resolve) => setTimeout(resolve, 0));

  function lockSetup(engine: EngineGateway) {
    const opfs = new MemoryOpfs();
    const s = setup(engine, undefined, undefined, webCountsLocks(opfs));
    // The counts store of the Data worker, on the same origin's locks.
    const counts = new OpfsCountsStore(opfs.root as unknown as FileSystemDirectoryHandle, opfs, servedHashing);
    const held = async () => {
      await settle();
      return (await opfs.query()).held.filter((entry) => entry.name === countsLockName(TAXID) && entry.mode === 'shared').length;
    };
    return { ...s, counts, held };
  }

  it('holds the ID in shared mode from enqueue to every end of the run, and the store refuses Replace, Delete and a download meanwhile', async () => {
    const engine = new ManualEngine();
    const { coordinator, counts, held } = lockSetup(engine);
    const ids: string[] = [];
    for (let i = 0; i < 5; i++) {
      const queued = await coordinator.enqueue(counted());
      expect(queued.ok).toBe(true);
      ids.push(queued.runId!);
    }
    const [completed, failed, queuedCancel, runningCancel, last] = ids as [string, string, string, string, string];
    expect(await held()).toBe(5);
    await expect(counts.beginCounts(TAXID, { made, size: 4, from: 0, replace: true })).rejects.toMatchObject({ name: COUNTS_IN_USE });
    await expect(counts.beginCounts(TAXID, { url: countsUrl(TAXID), lastModified: 'x', size: 4, from: 0 })).rejects.toMatchObject({ name: COUNTS_IN_USE });
    await expect(counts.deleteCounts(TAXID)).rejects.toMatchObject({ name: COUNTS_IN_USE });

    // Cancelled while queued.
    coordinator.cancel(queuedCancel);
    expect(statusOf(coordinator, queuedCancel)).toBe('cancelled');
    expect(await held()).toBe(4);
    // Completed.
    await waitFor(coordinator, completed, 'running');
    engine.finish(completed);
    await waitFor(coordinator, completed, 'completed');
    expect(await held()).toBe(3);
    // Failed.
    await waitFor(coordinator, failed, 'running');
    engine.fail(failed, 'Error: boom');
    await waitFor(coordinator, failed, 'failed');
    expect(await held()).toBe(2);
    // Cancelled while running.
    await waitFor(coordinator, runningCancel, 'running');
    coordinator.cancel(runningCancel);
    await waitFor(coordinator, runningCancel, 'cancelled');
    expect(await held()).toBe(1);
    // Still refused while the last one runs.
    await expect(counts.deleteCounts(TAXID)).rejects.toMatchObject({ name: COUNTS_IN_USE });
    await waitFor(coordinator, last, 'running');
    engine.fail(last, 'Error: the engine stopped');
    await waitFor(coordinator, last, 'failed');
    expect(await held()).toBe(0);
    await counts.deleteCounts(TAXID);
  });

  it('queues nothing, and holds nothing, while a writing holds the ID or when the chosen file was replaced since', async () => {
    const { coordinator, counts, held } = lockSetup(new ManualEngine());
    const token = await counts.beginCounts(TAXID, { made, size: 4, from: 0, replace: true });
    expect(await coordinator.enqueue(counted())).toEqual({
      ok: false,
      reason: 'counts',
      message: 'The saved counts for 562 are being written or removed. Run again when that ends.',
    });
    expect(coordinator.state.get().runs).toHaveLength(0);
    await counts.closeCounts(token!);

    // A file of the browser's storage that was written since it was opened refuses to be read.
    const stale = countsFile();
    Object.defineProperty(stale, 'slice', { value: () => new Blob([]) });
    expect(await coordinator.enqueue(counted(stale))).toEqual({
      ok: false,
      reason: 'counts',
      message: 'The saved counts for 562 were replaced or removed after they were chosen. Run again.',
    });
    // Or refuses with an error of the browser.
    const gone = countsFile();
    const refused = new Blob([]);
    refused.arrayBuffer = () => Promise.reject(new Error('The requested file could not be read'));
    Object.defineProperty(gone, 'slice', { value: () => refused });
    expect(await coordinator.enqueue(counted(gone))).toEqual({
      ok: false,
      reason: 'counts',
      message: 'The saved counts for 562 were replaced or removed after they were chosen. Run again.',
    });
    expect(await held()).toBe(0);
    expect(coordinator.state.get().runs).toHaveLength(0);

    // A refusal leaves no gap in the numbers.
    const queued = await coordinator.enqueue(counted());
    expect(queued.ok).toBe(true);
    expect(viewOf(coordinator, queued.runId!)?.snapshot.number).toBe(1);
    expect(await held()).toBe(1);
  });

  it('holds nothing for a run whose counts are a chosen file (-window_masker_db) or that has none', async () => {
    const { coordinator, held } = lockSetup(new ManualEngine());
    expect((await coordinator.enqueue({ ...request, parameters: [['-window_masker_db', 'mine.counts']], windowMasker: countsFile() })).ok).toBe(true);
    expect((await coordinator.enqueue(request)).ok).toBe(true);
    expect(await held()).toBe(0);
  });
});

/**
 * A ManualEngine that runs tools as the FakeEngine does (its descriptions; outputs `# FAKE ...` and `# losat <argv>`, the
 * file `results` of `-out results`), and records each run's argv and the names of its directory. A run can be held until
 * the test releases it (an abort rejects it, as the engine's Cancel does), or refused with words on standard error.
 */
class ToolEngine extends ManualEngine {
  private readonly fake = new FakeEngine();
  readonly toolRuns: Array<{ readonly argv: readonly string[]; readonly directory: readonly string[]; readonly blastdb?: string }> = [];
  hold = false;
  refusal?: string;
  /** What a held run rejects with when it is aborted (the engine's Cancel): `RunCancelledError`, or another error. */
  abortError?: Error;
  private readonly held: Array<() => void> = [];

  describeTool(tool: string) {
    return this.fake.describeTool(tool);
  }

  async runTool(argv: readonly string[], options: ToolRunOptions = {}): Promise<ToolRunResult> {
    this.toolRuns.push({ argv, directory: (options.directory ?? []).map((file) => file.name), ...(options.blastdb === undefined ? {} : { blastdb: options.blastdb }) });
    if (this.hold) {
      await new Promise<void>((resolve, reject) => {
        this.held.push(resolve);
        options.signal?.addEventListener('abort', () => reject(this.abortError ?? new RunCancelledError('tool')));
      });
    }
    if (this.refusal !== undefined) {
      await options.sinks?.onStderr?.(new TextEncoder().encode(this.refusal));
      return { status: 1, stdout: new Blob(), stderr: new Blob(), files: [] };
    }
    return this.fake.runTool(argv, options);
  }

  release(): void {
    for (const resolve of this.held.splice(0)) resolve();
  }
}

/**
 * A ToolEngine that checks the words of Tools' runs (`validateTool`) and keeps the names and the files of each one's directory.
 * Its check reads the registry file of `-conffile` as the engine's does: a name that the directory does not hold is refused
 * with the engine's words (tests/unit/run-start.test.ts, the check of a missing registry file).
 */
class FormatArchiveEngine extends ToolEngine {
  readonly validated: Array<readonly string[]> = [];
  readonly toolFiles: Array<readonly DirectoryFile[]> = [];

  validateTool(argv: readonly string[], options: ToolValidateOptions = {}): Promise<ToolValidation> {
    const names = (options.directory ?? []).map((file) => file.name);
    this.validated.push(names);
    const at = argv.indexOf('-conffile');
    const registry = at < 0 ? undefined : argv[at + 1];
    if (registry !== undefined && !names.includes(registry)) {
      return Promise.resolve({ ok: false, message: `Critical: (106.23) Registry file "${registry}" not found, aborting.` });
    }
    return Promise.resolve({ ok: true });
  }

  override async runTool(argv: readonly string[], options: ToolRunOptions = {}): Promise<ToolRunResult> {
    this.toolFiles.push(options.directory ?? []);
    return super.runTool(argv, options);
  }
}

/** A search of the ManualEngine run to its end. */
async function completedSearch(engine: ManualEngine, coordinator: Coordinator, search: SearchRequest = request): Promise<string> {
  const runId = (await coordinator.enqueue(search)).runId!;
  await waitFor(coordinator, runId, 'running');
  engine.finish(runId);
  await waitFor(coordinator, runId, 'completed');
  return runId;
}

// WUX-3 design §5.3-5.4 (W5): an -outfmt value of a completed search is a stored output where the run keeps it, else the
// output that blast_formatter makes from the run's archive, through the queue of the runs and Tools' one tool path.
describe('Coordinator.format: outputs made from the archive of a run', () => {
  // PR #2072 review round 3, D-41-2: the words of a value are read with the columns of the engine's describe of the run's
  // program (`AppState.outfmts`, recorded when the run is queued): an own `6 qseqid foo` is served for `6 qseqid`, as the
  // engine wrote no column foo.
  it("serves a run's own value for the value without its words that name no column (the program's describe)", async () => {
    const engine = new FakeEngine();
    const runTool = vi.spyOn(engine, 'runTool');
    const { coordinator } = setup(engine);
    const own = (await coordinator.enqueue({ ...request, extra: ['-outfmt', '6 qseqid foo'] })).runId!;
    await waitFor(coordinator, own, 'completed');
    const described = await engine.describe('blastn');
    expect(coordinator.state.get().outfmts?.blastn).toEqual({ outfmts: described.outfmts, fields: described.fields, delimiter: described.delimiter });
    expect(await coordinator.programOutfmts('blastn')).toBe(coordinator.state.get().outfmts?.blastn);
    expect(coordinator.formatted(own, '6 qseqid')).toEqual({ kind: 'stored', output: CUSTOM_OUTPUT });
    expect(await coordinator.format(own, '6 qseqid')).toEqual({ kind: 'stored', output: CUSTOM_OUTPUT });
    expect(runTool).not.toHaveBeenCalled();
  });

  // PR #2072 review round 4, R4-1: a Download asked before the program's columns are read (its describe failed when the run
  // was queued) is decided once they are read, so a value served then is not made by blast_formatter (and saved again later).
  it("decides served or made once the program's describe is read, when it was not read at the run's queueing", async () => {
    const engine = new FakeEngine();
    const runTool = vi.spyOn(engine, 'runTool');
    let release!: () => void;
    const held = new Promise<void>((resolve) => (release = resolve));
    // The coordinator's asks of the describe: the first (the run's queueing) fails, the next waits for `release`. The fake's
    // own reading of it in `validate` (called from there before its first wait) is let through.
    const describe = engine.describe.bind(engine);
    const validate = engine.validate.bind(engine);
    let validating = false;
    vi.spyOn(engine, 'validate').mockImplementation((argv: readonly string[]) => {
      validating = true;
      try {
        return validate(argv);
      } finally {
        validating = false;
      }
    });
    let asked = 0;
    vi.spyOn(engine, 'describe').mockImplementation(async (program) => {
      if (validating) return describe(program);
      if (++asked === 1) throw new Error('describe failed');
      await held;
      return describe(program);
    });
    const { coordinator } = setup(engine);
    const own = (await coordinator.enqueue({ ...request, extra: ['-outfmt', '6 qseqid foo'] })).runId!;
    await waitFor(coordinator, own, 'completed');
    expect(coordinator.state.get().outfmts).toBeUndefined();
    expect(coordinator.formatted(own, '6 qseqid')).toBeUndefined();
    const served = coordinator.format(own, '6 qseqid');
    const again = coordinator.format(own, '6 qseqid');
    await tick();
    expect(coordinator.state.get().formats ?? []).toEqual([]);
    release();
    expect(await served).toEqual({ kind: 'stored', output: CUSTOM_OUTPUT });
    expect(await again).toEqual({ kind: 'stored', output: CUSTOM_OUTPUT });
    // The describe asked again once for the two requests (`programOutfmts`), and recorded.
    expect(asked).toBe(2);
    expect(coordinator.state.get().outfmts?.blastn?.fields.length).toBeGreaterThan(0);
    expect(runTool).not.toHaveBeenCalled();
  });

  it('serves 0, 6, 7, the own -outfmt and 11 as stored, and makes the others with the command of the Command: line', async () => {
    const engine = new FakeEngine();
    const runTool = vi.spyOn(engine, 'runTool');
    const { coordinator } = setup(engine);
    // The browser's downloader saves a Blob as it is, with its type (infra/browser/platform.ts).
    const saved: Array<{ fileName: string; text: string; type: string }> = [];
    const blobs: Promise<void>[] = [];
    (coordinator as unknown as { deps: { downloader: Pick<Downloader, 'save' | 'saveBlob'> } }).deps.downloader.saveBlob = (fileName, blob) => {
      blobs.push(blob.text().then((text) => void saved.push({ fileName, text, type: blob.type })));
    };
    const runId = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, runId, 'completed');
    const own = (await coordinator.enqueue({ ...request, extra: ['-outfmt', '6 qseqid sseqid'] })).runId!;
    await waitFor(coordinator, own, 'completed');
    for (const [value, output] of [['0', 0], ['6', 6], [' 7 ', 7], ['11', ARCHIVE_STREAM]] as const) {
      expect(await coordinator.format(runId, value), value).toEqual({ kind: 'stored', output });
    }
    expect(await coordinator.format(own, '6 qseqid sseqid')).toEqual({ kind: 'stored', output: CUSTOM_OUTPUT });
    expect(runTool).not.toHaveBeenCalled();
    const { snapshot } = viewOf(coordinator, runId)!;
    const archive = archiveFileName(snapshot);
    expect(formatCommand(snapshot, { kind: 'stored', output: 6 })).toEqual([['losat', ...snapshot.argv, '-outfmt', '6']]);
    expect(formatCommand(snapshot, { kind: 'stored', output: ARCHIVE_STREAM })).toEqual([['losat', ...snapshot.argv, '-outfmt', '11']]);

    const made = (await coordinator.format(runId, '5')) as MadeOutput;
    expect(made.kind).toBe('made');
    expect(runTool).toHaveBeenCalledTimes(1);
    const formatter = ['blast_formatter', '-archive', archive, '-outfmt', '5'];
    expect(runTool.mock.calls[0]![0]).toEqual(formatter);
    expect(runTool.mock.calls[0]![1]!.directory!.map((file) => file.name)).toEqual([archive]);
    expect(formatCommand(snapshot, made)).toEqual([
      ['losat', ...snapshot.argv, '-outfmt', '11', '-out', archive],
      ['losat', ...formatter],
    ]);
    const text = await coordinator.readFormat(runId, '5');
    expect(text).toBe(`# ${FAKE_MARKER}\n# losat ${formatter.join(' ')}\n`);
    expect(made.stdoutSize).toBe(new TextEncoder().encode(text).length);
    await coordinator.exportFormat(runId, '5');
    await Promise.all(blobs);
    expect(saved).toEqual([{ fileName: formatFileName(snapshot, '5'), text, type: 'application/xml' }]);
    // A stored value is saved as the run stored it; the archive under its name.
    await coordinator.exportFormat(runId, '11');
    await Promise.all(blobs);
    expect(saved[1]).toMatchObject({ fileName: archive, type: archiveMediaType() });
    expect(runTool).toHaveBeenCalledTimes(1);
    // 13 and 14 are written as files (`-out results`), which the engine gives as one ZIP file, `results.zip` (ABI v2 §5 row
    // 12, line WUX's W5-b): saved under the format's name, as the run's own 13 or 14 is.
    for (const [at, value] of [[1, '13'], [2, '14']] as const) {
      const files = (await coordinator.format(runId, value)) as MadeOutput;
      const zipped = ['blast_formatter', '-archive', archive, '-outfmt', value, '-out', 'results'];
      expect(runTool.mock.calls[at]![0]).toEqual(zipped);
      expect(files.files.map((file) => file.name)).toEqual(['results.zip']);
      await coordinator.exportFormat(runId, value);
      await Promise.all(blobs);
      expect(saved[at + 1]).toEqual({ fileName: formatFileName(snapshot, value), text: `# ${FAKE_MARKER}\n# losat ${zipped.join(' ')}\n`, type: 'application/zip' });
      expect(saved[at + 1]!.fileName).toMatch(new RegExp(`\\.outfmt${value}\\.zip$`));
    }
    expect(saved).toHaveLength(4);
  });

  // Line WUX's W5-c: a made format's blast_formatter has the BLASTDB of the search whose archive it reads, the folders that
  // the Command: line shows before blast_formatter (`runCommandEnv`); a search without one gives none.
  it("gives a made format's blast_formatter the BLASTDB of the run's database", async () => {
    const engine = new ToolEngine();
    const { coordinator } = setup(engine);
    const database = { name: 'mydb/db', folder: 'mydb', kind: 'protein', fileCount: 3, totalBytes: 3, files: [], taxdb: true, sqlite: false, blastdbEnv: 'mydb' } as const;
    const withDb = await completedSearch(engine, coordinator, { program: 'blastp', query: { text: '>q\nMKV\n' }, database, parameters: [], requestedThreads: 'auto' });
    const made = (await coordinator.format(withDb, '1')) as MadeOutput;
    expect(engine.toolRuns).toHaveLength(1);
    expect(engine.toolRuns[0]!.blastdb).toBe('mydb');
    expect(made.command[1]![0]).toBe('BLASTDB=mydb');
    const plain = await completedSearch(engine, coordinator);
    await coordinator.format(plain, '1');
    expect(engine.toolRuns).toHaveLength(2);
    expect(engine.toolRuns[1]!.blastdb).toBeUndefined();
  });

  it('joins the requests of one value, and makes it after the run in progress', async () => {
    const engine = new ToolEngine();
    const { coordinator } = setup(engine);
    const runId = await completedSearch(engine, coordinator);
    const running = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, running, 'running');
    const first = coordinator.format(runId, '5');
    const second = coordinator.format(runId, '5');
    await tick();
    expect(engine.toolRuns).toHaveLength(0);
    engine.finish(running);
    const made = await first;
    expect(await second).toBe(made);
    expect(await coordinator.format(runId, '5')).toBe(made);
    expect(engine.toolRuns).toHaveLength(1);
  });

  it('cancels a making that is queued or running; a later request makes the value again', async () => {
    const engine = new ToolEngine();
    const { coordinator } = setup(engine);
    const runId = await completedSearch(engine, coordinator);
    const running = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, running, 'running');
    const queued = coordinator.format(runId, '5');
    // Queued once the program's describe is read (`format` decides then, R4-1).
    while ((coordinator.state.get().formats ?? []).length === 0) await tick();
    coordinator.cancelFormat({ runId, value: '5' });
    await expect(queued).rejects.toBeInstanceOf(RunCancelledError);
    engine.finish(running);
    await waitFor(coordinator, running, 'completed');
    await tick();
    expect(engine.toolRuns).toHaveLength(0);

    engine.hold = true;
    const active = coordinator.format(runId, '5');
    while (engine.toolRuns.length === 0) await tick();
    coordinator.cancelFormat({ runId, value: '5' });
    await expect(active).rejects.toBeInstanceOf(RunCancelledError);
    engine.hold = false;
    expect((await coordinator.format(runId, '5')).kind).toBe('made');
    expect(engine.toolRuns).toHaveLength(2);
    // The queue goes on after the cancel: a search runs.
    expect(statusOf(coordinator, await completedSearch(engine, coordinator))).toBe('completed');
  });

  // PR-2 F1: the engine's run of a tool may stop with an error of its own; the making is still cancelled, and its save
  // says nothing (`outputs.ts`: no "Not saved: run <id> was cancelled").
  it('rejects a cancelled making as cancelled, whatever the tool threw as it stopped', async () => {
    const engine = new ToolEngine();
    const { coordinator } = setup(engine);
    const runId = await completedSearch(engine, coordinator);
    engine.hold = true;
    engine.abortError = new Error('The engine stopped');
    const active = coordinator.format(runId, '5');
    while (engine.toolRuns.length === 0) await tick();
    coordinator.cancelFormat({ runId, value: '5' });
    await expect(active).rejects.toBeInstanceOf(RunCancelledError);
    expect(coordinator.formatted(runId, '5')).toBeUndefined();
  });

  it('refuses a value of a run whose archive is lost, and runs no tool', async () => {
    const engine = new ToolEngine();
    engine.archiveDiscard = 'diagnostics';
    const { coordinator } = setup(engine);
    const lost = await completedSearch(engine, coordinator);
    await expect(coordinator.format(lost, '5')).rejects.toThrow('the archive of run 1 is not stored');
    await expect(coordinator.format(lost, '11')).rejects.toThrow('the archive of run 1 is not stored');
    await expect(coordinator.exportFormat(lost, '5')).rejects.toThrow('the archive of run 1 is not stored');
    // What the run stored is served.
    expect(await coordinator.format(lost, '6')).toEqual({ kind: 'stored', output: 6 });
    expect(engine.toolRuns).toHaveLength(0);
  });

  // Line WUX's D-33-1 (2026-12-09): an archive of no bytes is none. A run whose engine wrote no stream 13 (the engine
  // before WUX-3 W1) offers no made format and no 11, is not in Format Archive, and says nothing of an archive.
  it('offers nothing made from a run whose engine wrote no archive, lists it nowhere, and runs no tool', async () => {
    const engine = new ToolEngine();
    engine.archive = '';
    const { coordinator } = setup(engine);
    const files = [{ name: 'taxdb.bti', file: new Blob(['bti']) }];
    const runId = await completedSearch(engine, coordinator, { ...request, files });
    const view = viewOf(coordinator, runId) as RunView;
    expect(view.result!.archiveByteLength).toBe(0);
    expect(view.result!.archiveLost).toBeUndefined();
    expect(formatChoices(view).map((choice) => choice.key)).toEqual(['0', '6', '7']);
    expect(sessionArchiveOf(view)).toBeUndefined();
    expect(coordinator.sessionArchives()).toEqual([]);
    for (const value of ['5', '11']) {
      await expect(coordinator.format(runId, value)).rejects.toThrow('run 1 keeps no archive');
      expect(coordinator.formatted(runId, value)).toMatchObject({ kind: 'refused' });
    }
    await expect(coordinator.getArchiveFile(runId, 'archive.asn')).rejects.toThrow('run 1 keeps no archive');
    expect(await coordinator.format(runId, '6')).toEqual({ kind: 'stored', output: 6 });
    expect(engine.toolRuns).toHaveLength(0);
    // Nothing is made from the run: its directory goes as it ends.
    expect((coordinator as unknown as { runDirectories: Map<string, unknown> }).runDirectories.has(runId)).toBe(false);
  });

  it("answers blast_formatter's refusal in its words, and does not ask it again", async () => {
    const engine = new ToolEngine();
    const { coordinator } = setup(engine);
    const runId = await completedSearch(engine, coordinator);
    engine.refusal = 'BLAST options error: not formatted\n';
    await expect(coordinator.format(runId, '5')).rejects.toThrow(/^BLAST options error: not formatted$/);
    await expect(coordinator.format(runId, '5')).rejects.toThrow(/^BLAST options error: not formatted$/);
    expect(engine.toolRuns).toHaveLength(1);
  });

  // #2007's case (its registration is the engine's, not on this branch): the files of a run's database stay with the
  // completed run, and blast_formatter is given them beside the archive.
  it("gives blast_formatter the completed run's directory beside its archive; a run that does not complete lets it go", async () => {
    const engine = new ToolEngine();
    const { coordinator } = setup(engine);
    const files = [
      { name: 'taxdb.bti', file: new Blob(['bti']) },
      { name: 'taxdb.btd', file: new Blob(['btd']) },
    ];
    const runId = await completedSearch(engine, coordinator, { ...request, files });
    await coordinator.format(runId, '5');
    expect(engine.toolRuns[0]!.directory).toEqual(['taxdb.bti', 'taxdb.btd', archiveFileName(viewOf(coordinator, runId)!.snapshot)]);
    const held = (coordinator as unknown as { runDirectories: Map<string, unknown> }).runDirectories;
    expect(held.has(runId)).toBe(true);
    const failed = (await coordinator.enqueue({ ...request, files })).runId!;
    await waitFor(coordinator, failed, 'running');
    engine.fail(failed, 'boom');
    await waitFor(coordinator, failed, 'failed');
    expect(held.has(failed)).toBe(false);
  });

  // PR-2 review round 1, A-L2 (WUX-3 design §5.2): the made output reads the run's registry file as the search did.
  it("gives blast_formatter the run's -conffile under its name, its file beside the archive", async () => {
    const engine = new ToolEngine();
    engine.startResult = startOf({ conffile: 'settings.ini' });
    const { coordinator } = setup(engine);
    const chosen = new File(['[BLAST]\n'], 'my settings.ini');
    const runId = await completedSearch(engine, coordinator, { ...request, extra: ['-conffile', 'settings.ini'], conffile: chosen });
    const { snapshot } = viewOf(coordinator, runId)!;
    const before = madeFormat(snapshot, '5', await coordinator.formatterDescription());
    expect(before.argv).toEqual(['blast_formatter', '-archive', archiveFileName(snapshot), '-outfmt', '5', '-conffile', 'settings.ini']);
    await coordinator.format(runId, '5');
    expect(engine.toolRuns[0]!.argv).toEqual(before.argv);
    // The registry, then the archive (`archiveReads`, as Format Archive's archive of this session is read; the order has no effect).
    expect(engine.toolRuns[0]!.directory).toEqual(['settings.ini', archiveFileName(snapshot)]);
  });

  // Line WPUB-COLTITLE, item COLTITLE-FASESSION (2026-12-22): Format Archive's archive of a search of this session is
  // formatted as a format made from it is (`archiveReads`): with the files given to the search, its registry file under its
  // -conffile name and its BLASTDB; a file of the run's own of one of those names is the one that it reads. Review F1 round 1,
  // F-1/F-4: the form's check, the check at the press and the run see one directory, built by the form (`archiveInputs`).
  describe("Format Archive's archive of a search of this session", () => {
    const database = { name: 'mydb/db', folder: 'mydb', kind: 'protein', fileCount: 2, totalBytes: 6, files: [], taxdb: false, sqlite: false, blastdbEnv: 'mydb' } as const;
    const dbFiles = () => [
      { name: 'mydb/db.pin', file: new Blob(['pin']) },
      { name: 'mydb/db.psq', file: new Blob(['psq']) },
    ];
    const dbSearch = (): SearchRequest => ({ program: 'blastp', query: { text: '>q\nMKV\n' }, database, files: dbFiles(), parameters: [], requestedThreads: 'auto' });
    const toolSnapshotOf = (coordinator: Coordinator, runId: string): ToolRunSnapshot =>
      coordinator.state.get().runs.find((run) => run.snapshot.runId === runId)!.snapshot as ToolRunSnapshot;
    /** The Format Archive form of the page, on `coordinator` and its engine's check (as `composition.ts` makes it). */
    const formatArchiveDraft = (coordinator: Coordinator, engine: FormatArchiveEngine): BlastFormatterDraft => {
      const fake = new FakeEngine();
      return new BlastFormatterDraft({
        engine: {
          describeTool: (tool: string) => fake.describeTool(tool),
          validateTool: (argv, options) => engine.validateTool(argv, options),
          start: (argv: readonly string[]) => fake.start(argv),
        },
        enqueueToolAll: (requests) => coordinator.enqueueToolAll(requests),
        getSessionArchiveFile: (id, fileName) => coordinator.getArchiveFile(id, fileName),
        getSessionArchiveReads: (id) => coordinator.archiveReadsOf(id),
        isBusy: () => coordinator.isBusy(),
        debounceMs: 0,
      });
    };
    /** The press of `draft` on the archive of `search`, `-outfmt '6 qseqid sseq'` and the words of Additional options `extra`. */
    const press = async (coordinator: Coordinator, draft: BlastFormatterDraft, search: string, extra = '') => {
      draft.useSessionArchive(sessionArchiveOf(viewOf(coordinator, search)!)!);
      await vi.waitFor(() => expect(draft.state.get().description).toBeDefined());
      draft.setOutfmt('6 qseqid sseq');
      draft.setExtra(extra);
      return draft.submit();
    };
    const queuedOf = (result: Awaited<ReturnType<typeof press>>): string => (result as { readonly runIds: readonly string[] }).runIds[0]!;

    it("is read with the search's database files, registry file and BLASTDB; the run's own file of a name wins", async () => {
      const engine = new FormatArchiveEngine();
      engine.startResult = startOf({ conffile: 'settings.ini' });
      const { coordinator } = setup(engine);
      const search = await completedSearch(engine, coordinator, { ...dbSearch(), extra: ['-conffile', 'settings.ini'], conffile: new File(['[BLAST]\n'], 'my settings.ini') });
      const name = archiveFileName(viewOf(coordinator, search)!.snapshot);
      const draft = formatArchiveDraft(coordinator, engine);
      const mine = new File(['mine'], 'db.psq');
      draft.addRunFiles([mine], ['mydb/db.psq']);
      const pressed = await press(coordinator, draft, search);
      expect(pressed.ok).toBe(true);
      const runId = queuedOf(pressed);
      await waitFor(coordinator, runId, 'completed');
      const names = ['mydb/db.pin', 'settings.ini', name, 'mydb/db.psq'];
      // The form's checks and the check at the press see the run's directory.
      expect(engine.validated.length).toBeGreaterThanOrEqual(2);
      for (const seen of engine.validated) expect(seen).toEqual(names);
      expect(engine.toolRuns[0]).toEqual({ argv: ['blast_formatter', '-archive', name, '-outfmt', '6 qseqid sseq'], directory: names, blastdb: 'mydb' });
      // The run's own file, not the search's of the same name.
      expect(engine.toolFiles[0]!.find((file) => file.name === 'mydb/db.psq')!.file).toBe(mine);
      const snapshot = toolSnapshotOf(coordinator, runId);
      expect(snapshot.directory.map((entry) => [entry.name, entry.origin])).toEqual([
        ['mydb/db.pin', { kind: 'given', runNumber: 1 }],
        ['settings.ini', { kind: 'given', runNumber: 1 }],
        [name, { kind: 'archive', runNumber: 1 }],
        ['mydb/db.psq', { kind: 'picked' }],
      ]);
      expect(snapshot.blastdb).toBe('mydb');
      expect(draft.previewCommandWords().slice(0, 3)).toEqual(['BLASTDB=mydb', 'losat', 'blast_formatter']);

      // The same archive chosen as a file is read with the run's own files only, and no BLASTDB, as before.
      const chosen = formatArchiveDraft(coordinator, engine);
      chosen.ensureLoaded();
      await vi.waitFor(() => expect(chosen.state.get().description).toBeDefined());
      chosen.setArchiveFile(await coordinator.getArchiveFile(search, name));
      chosen.setOutfmt('6 qseqid sseq');
      const chosenRun = await chosen.submit();
      expect(chosenRun.ok).toBe(true);
      await waitFor(coordinator, queuedOf(chosenRun), 'completed');
      expect(engine.toolRuns[1]).toEqual({ argv: ['blast_formatter', '-archive', name, '-outfmt', '6 qseqid sseq'], directory: [name] });
      expect(toolSnapshotOf(coordinator, queuedOf(chosenRun)).blastdb).toBeUndefined();
    });

    // Review F1 round 1, F-1: the registry file that the search kept takes effect only through `-conffile` in Additional
    // options; the form's check refused it ("not found") while the run had it.
    it("is checked by the form with the search's registry file that -conffile in Additional options names", async () => {
      const engine = new FormatArchiveEngine();
      engine.startResult = startOf({ conffile: 'settings.ini' });
      const { coordinator } = setup(engine);
      const search = await completedSearch(engine, coordinator, { ...dbSearch(), extra: ['-conffile', 'settings.ini'], conffile: new File(['[BLAST]\n'], 'settings.ini') });
      const name = archiveFileName(viewOf(coordinator, search)!.snapshot);
      const draft = formatArchiveDraft(coordinator, engine);
      const pressed = await press(coordinator, draft, search, '-conffile settings.ini');
      expect(draft.state.get().validation).toEqual({ state: 'ok' });
      expect(pressed.ok).toBe(true);
      await waitFor(coordinator, queuedOf(pressed), 'completed');
      const names = ['mydb/db.pin', 'mydb/db.psq', 'settings.ini', name];
      for (const seen of engine.validated) expect(seen).toEqual(names);
      expect(engine.toolRuns[0]).toEqual({ argv: ['blast_formatter', '-archive', name, '-outfmt', '6 qseqid sseq', '-conffile', 'settings.ini'], directory: names, blastdb: 'mydb' });
    });

    // Review F1 round 1, F-4: a file of the run named like a folder of the search's files is refused by the form, as the
    // run directory refuses it, not by the check at the press or by the run.
    it("refuses on the form a file of the run named like a folder of the search's files", async () => {
      const engine = new FormatArchiveEngine();
      const { coordinator } = setup(engine);
      const search = await completedSearch(engine, coordinator, dbSearch());
      const draft = formatArchiveDraft(coordinator, engine);
      draft.addRunFiles([new File(['x'], 'mydb')]);
      const pressed = await press(coordinator, draft, search);
      const refusal = 'A file named "mydb" is already in the run directory.';
      expect(draft.state.get().validation).toEqual({ state: 'invalid', message: refusal });
      expect(pressed.ok).toBe(false);
      expect(engine.validated).toEqual([]);
      expect(engine.toolRuns).toEqual([]);
      expect(coordinator.state.get().runs.filter(isToolRun)).toEqual([]);
    });

    it('is read with nothing else, and no BLASTDB, when the search ran with -subject', async () => {
      const engine = new FormatArchiveEngine();
      const { coordinator } = setup(engine);
      const search = await completedSearch(engine, coordinator);
      const name = archiveFileName(viewOf(coordinator, search)!.snapshot);
      const draft = formatArchiveDraft(coordinator, engine);
      const pressed = await press(coordinator, draft, search);
      expect(pressed.ok).toBe(true);
      await waitFor(coordinator, queuedOf(pressed), 'completed');
      expect(engine.toolRuns).toEqual([{ argv: ['blast_formatter', '-archive', name, '-outfmt', '6 qseqid sseq'], directory: [name] }]);
      const snapshot = toolSnapshotOf(coordinator, queuedOf(pressed));
      expect(snapshot.directory.map((entry) => entry.name)).toEqual([name]);
      expect(snapshot.blastdb).toBeUndefined();
      expect(draft.previewCommandWords()[0]).toBe('losat');
    });

    // Review of the merge dc62658c8a (T1): the alignments job of a -db search under a negative list gives its second
    // blast_formatter call (the Seq-ids, `madeSeqIds`) the files, registry file and BLASTDB that its outfmt 0 call gets.
    it('gives both calls of the alignments job of a -db search under a negative list its files, registry file and BLASTDB', async () => {
      const engine = new FormatArchiveEngine();
      engine.startResult = startOf({ conffile: 'settings.ini' });
      const { coordinator } = setup(engine);
      const search = await completedSearch(engine, coordinator, {
        ...dbSearch(),
        extra: ['-negative_taxids', '10090', '-conffile', 'settings.ini'],
        conffile: new File(['[BLAST]\n'], 'settings.ini'),
      });
      const name = archiveFileName(viewOf(coordinator, search)!.snapshot);
      const made = await coordinator.alignments(search, 3);
      expect(made.kind).toBe('made');
      expect(made.seqIds).toBeDefined();
      expect(engine.toolRuns).toHaveLength(2);
      expect(engine.toolRuns[1]!.argv).toEqual(['blast_formatter', '-archive', name, '-outfmt', '6 sseqid sallseqid', '-conffile', 'settings.ini']);
      for (const run of engine.toolRuns) expect(run).toMatchObject({ directory: ['mydb/db.pin', 'mydb/db.psq', 'settings.ini', name], blastdb: 'mydb' });
    });

    it("gives a run queued behind a search the search's files when it starts, and refuses a search not in this session", async () => {
      const engine = new FormatArchiveEngine();
      const { coordinator } = setup(engine);
      const search = await completedSearch(engine, coordinator, dbSearch());
      const name = archiveFileName(viewOf(coordinator, search)!.snapshot);
      const busy = (await coordinator.enqueue(request)).runId!;
      await waitFor(coordinator, busy, 'running');
      const draft = formatArchiveDraft(coordinator, engine);
      const pressed = await press(coordinator, draft, search);
      expect(pressed.ok).toBe(true);
      expect(statusOf(coordinator, queuedOf(pressed))).toBe('queued');
      engine.finish(busy);
      await waitFor(coordinator, queuedOf(pressed), 'completed');
      expect(engine.toolRuns[0]).toMatchObject({ directory: ['mydb/db.pin', 'mydb/db.psq', name], blastdb: 'mydb' });
      const gone = formatArchiveDraft(coordinator, engine);
      gone.useSessionArchive({ ...sessionArchiveOf(viewOf(coordinator, search)!)!, runId: 'no-such-run' });
      await vi.waitFor(() => expect(gone.state.get().description).toBeDefined());
      const refused = await gone.submit();
      expect(refused).toEqual({ ok: false, message: 'The search run of the archive is no longer in this session.' });
    });
  });

  // Line WPUB-SEQDL, item SEQDL-DB (step DB5, 2026-12-23): the Download of a -db search's subjects (`lettersTurn`) reads its
  // database with what blast_formatter reads it with (`archiveReads`, the one source of both): the files given to the search,
  // its registry file under its -conffile name, named by -conffile as the search named it, and its BLASTDB. A registry's
  // `[BLAST] BLASTDB` can name the folder of a volume that the database's alias file lists: NCBI BLAST+ 2.17.0's blastdbcmd
  // refuses that database without the registry ("Could not find volume or alias file (vol) referenced in alias file").
  it("gives the Download's blastdbcmd of a -db search the files, the -conffile registry and the BLASTDB that blast_formatter has", async () => {
    const engine = new FormatArchiveEngine();
    engine.startResult = startOf({ conffile: 'settings.ini' });
    const { coordinator } = setup(engine);
    const database = { name: 'mydb/db', folder: 'mydb', kind: 'protein', fileCount: 2, totalBytes: 6, files: [], taxdb: false, sqlite: false, blastdbEnv: 'mydb' } as const;
    const files = [
      { name: 'mydb/db.pin', file: new Blob(['pin']) },
      { name: 'mydb/db.psq', file: new Blob(['psq']) },
    ];
    const conffile = new File(['[BLAST]\nBLASTDB=mydb/vols\n'], 'my settings.ini');
    const search = await completedSearch(engine, coordinator, {
      program: 'blastp', query: { text: '>q\nMKV\n' }, database, files, parameters: [], requestedThreads: 'auto', extra: ['-conffile', 'settings.ini'], conffile,
    });
    const length = fakeDatabaseLetters(0, true).length;
    /** The Download's letters of the first sequence of the database of `runId`, and the blastdbcmds that read them. */
    const download = async (runId: string) => {
      const before = engine.toolRuns.length;
      const turn = await coordinator.lettersTurn(runId);
      const letters: string[] = [];
      try {
        const runs = [{ sequences: [{ oid: 0, length, id: fakeDatabaseTitle(0).split(' ')[0]! }], wanted: [{ oid: 0, interval: { from: 1, to: length } }] }];
        for await (const read of turn.read(runId, runs)) letters.push(new TextDecoder().decode(read.letters));
      } finally {
        turn.end();
      }
      expect(letters.join('')).toBe(fakeDatabaseLetters(0, true));
      return { blastdbcmds: engine.toolRuns.slice(before).filter(({ argv }) => argv[0] === 'blastdbcmd'), files: engine.toolFiles.slice(before) };
    };
    const { blastdbcmds, files: given } = await download(search);
    const reads = coordinator.archiveReadsOf(search)!;
    expect(reads.files.map(({ name }) => name)).toEqual(['mydb/db.pin', 'mydb/db.psq', 'settings.ini']);
    // The volumes of the database (-info), then its letters and titles by an alias file of the sequence (`databaseFiles`).
    expect(blastdbcmds.map(({ argv }) => argv.includes('-info'))).toEqual([true, false]);
    for (const { argv, directory, blastdb } of blastdbcmds) {
      expect(argv.slice(-2)).toEqual(['-conffile', 'settings.ini']);
      expect(directory.slice(0, reads.files.length)).toEqual(reads.files.map(({ name }) => name));
      expect(blastdb).toBe(reads.blastdb);
    }
    // The registry's bytes are the file chosen for -conffile.
    expect(await given.at(-1)!.find(({ name }) => name === 'settings.ini')!.file.text()).toBe(await conffile.text());

    // A completed search of a database without an archive keeps its registry file with its database's files for the Download.
    engine.archive = '';
    const bare = await completedSearch(engine, coordinator, {
      program: 'blastp', query: { text: '>q\nMKV\n' }, database, files, parameters: [], requestedThreads: 'auto', extra: ['-conffile', 'settings.ini'], conffile,
    });
    expect(archiveOf(viewOf(coordinator, bare)!)).toBeUndefined();
    for (const { argv, directory } of (await download(bare)).blastdbcmds) {
      expect(argv.slice(-2)).toEqual(['-conffile', 'settings.ini']);
      expect(directory.slice(0, 3)).toEqual(['mydb/db.pin', 'mydb/db.psq', 'settings.ini']);
    }

    // So does a PHI-BLAST search of a database, whose archive blast_formatter cannot read (`archiveOf`); one of FASTA subjects lets both go.
    engine.archive = 'Blast4-archive ::= { }';
    const phi = { program: 'psiblast' as const, query: { text: '>q\nMKV\n' }, parameters: [], requestedThreads: 'auto' as const, extra: ['-phi_pattern', 'p.pat', '-conffile', 'settings.ini'], conffile };
    const pattern = { name: 'p.pat', file: new Blob(['PA  M-K\n']) };
    const ofDatabase = await completedSearch(engine, coordinator, { ...phi, database, files: [...files, pattern] });
    expect(archiveOf(viewOf(coordinator, ofDatabase)!)).toHaveProperty('unreadable');
    for (const { directory } of (await download(ofDatabase)).blastdbcmds) expect(directory.slice(0, 4)).toEqual(['mydb/db.pin', 'mydb/db.psq', 'p.pat', 'settings.ini']);
    const ofFasta = await completedSearch(engine, coordinator, { ...phi, subject: { text: '>s\nMKV\n' }, files: [pattern] });
    expect(archiveOf(viewOf(coordinator, ofFasta)!)).toHaveProperty('unreadable');
    expect(coordinator.archiveReadsOf(ofFasta)!.files).toEqual([]);
  });

  // PR-2 review round 1, A-L5: blast_formatter reads the archive from the store's file, not from a copy on the page.
  it("reads the archive as the store's file, not as a copy of its bytes", async () => {
    const engine = new ToolEngine();
    const reads: Array<readonly [string, number]> = [];
    const { coordinator } = setup(engine, (data) => {
      const readOutput = data.readOutput.bind(data);
      const getOutputFile = data.getOutputFile.bind(data);
      data.readOutput = (runId, output) => (reads.push(['readOutput', output]), readOutput(runId, output));
      data.getOutputFile = (runId, output, fileName, type) => (reads.push(['getOutputFile', output]), getOutputFile(runId, output, fileName, type));
      return data;
    });
    const runId = await completedSearch(engine, coordinator);
    const file = await coordinator.getArchiveFile(runId, 'run.asn');
    expect([file.name, await file.text()]).toEqual(['run.asn', engine.archive]);
    await coordinator.format(runId, '5');
    expect(reads).toEqual([
      ['getOutputFile', ARCHIVE_STREAM],
      ['getOutputFile', ARCHIVE_STREAM],
    ]);
  });
});

// Line WPUB's DECISIONS 66 (Owner 2026-12-22): the results screen reads the headings and alignments of the subjects
// that the run's stored outfmt 0 does not show from blast_formatter's outfmt 0 of the run's archive, made once per run
// in the queue of the runs, through the one tool path, kept with the run, and none of its outputs.
describe("Coordinator.alignments: the results screen's outfmt 0 text of every subject, made from a run's archive", () => {
  it('makes it once per run, in the queue, with the hit list of the records; not an output; deleted with the run', async () => {
    const engine = new ToolEngine();
    const { coordinator, data } = setup(engine);
    const runId = await completedSearch(engine, coordinator, { ...request, extra: ['-max_target_seqs', '5', '-num_alignments', '2', '-line_length', '30'] });
    const running = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, running, 'running');
    const first = coordinator.alignments(runId, 7);
    const second = coordinator.alignments(runId, 7);
    while ((coordinator.state.get().formats ?? []).length < 1) await tick();
    // Queued behind the search that has the engine, and shown as made for the results screen, not as an output.
    expect(coordinator.state.get().formats).toEqual([{ runId, runNumber: 1, value: '0', alignments: true }]);
    engine.finish(running);
    const made = await first;
    expect(await second).toBe(made);
    expect(engine.toolRuns).toHaveLength(1);
    const { snapshot } = viewOf(coordinator, runId)!;
    // outfmt 0 is blast_formatter's default: not written.
    expect(engine.toolRuns[0]!.argv).toEqual(['blast_formatter', '-archive', archiveFileName(snapshot), '-num_descriptions', '0', '-num_alignments', '7', '-line_length', '30']);
    expect(engine.toolRuns[0]!.argv).toEqual(madeAlignments(snapshot, 7, await coordinator.formatterDescription()).argv);
    expect(made.kind).toBe('made');
    const text = new TextDecoder().decode(await data.readToolOutputRange(made.id, 'stdout', 0, made.stdoutSize));
    expect(text).toContain('# losat blast_formatter -archive');
    // Asked again once made: the same text, no other tool run; the run's outfmt 0 is still its stored one.
    expect(await coordinator.alignments(runId, 7)).toBe(made);
    expect(engine.toolRuns).toHaveLength(1);
    expect(coordinator.formatted(runId, '0')).toEqual({ kind: 'stored', output: 0 });
    expect(coordinator.formatted(runId, '5')).toBeUndefined();
    expect(coordinator.state.get().formats).toEqual([]);
    // Kept with the run (`openToolRun`'s `madeFrom`): it goes when the run is deleted.
    await data.deleteRun(runId);
    await expect(data.readToolOutputRange(made.id, 'stdout', 0, made.stdoutSize)).rejects.toThrow();
  });

  it("rejects a run without its archive and blast_formatter's refusal as the run's answer (NotMadeError), and asks no tool again", async () => {
    const engine = new ToolEngine();
    const { coordinator } = setup(engine);
    const runId = await completedSearch(engine, coordinator);
    engine.refusal = 'BLAST options error: not formatted\n';
    for (let i = 0; i < 2; i++) {
      const refused = coordinator.alignments(runId, 3);
      await expect(refused).rejects.toThrow(/^BLAST options error: not formatted$/);
      await expect(refused).rejects.toBeInstanceOf(NotMadeError);
    }
    expect(engine.toolRuns).toHaveLength(1);
    delete engine.refusal;
    engine.archiveDiscard = 'diagnostics';
    const lost = await completedSearch(engine, coordinator);
    await expect(coordinator.alignments(lost, 3)).rejects.toThrow('the archive of run 2 is not stored');
    await expect(coordinator.alignments(lost, 3)).rejects.toBeInstanceOf(NotMadeError);
    expect(engine.toolRuns).toHaveLength(1);
  });

  // The fake engine writes the outfmt 0 text that a test gives for blast_formatter (`FakeEngineOptions.formatterText`).
  it("serves blast_formatter's standard output as written, read by range from the run's tool output", async () => {
    const text = 'BLASTN 2.17.0+\n\n\nQuery= q0\n\nLength=100\n\n\n> s1 one\nLength=500\n\n';
    const asked: Array<readonly string[]> = [];
    const engine = new FakeEngine({ formatterText: (argv) => (asked.push(argv), text) });
    const { coordinator, data } = setup(engine);
    const runId = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, runId, 'completed');
    const made = await coordinator.alignments(runId, 4);
    expect(asked).toHaveLength(1);
    // A hit list of 4 is asked as 5, the fewest that blast_formatter takes without a warning (`alignmentsFormatterArgv`).
    expect(asked[0]!.slice(-4)).toEqual(['-num_descriptions', '0', '-num_alignments', '5']);
    expect(made.stdoutSize).toBe(text.length);
    expect(new TextDecoder().decode(await data.readToolOutputRange(made.id, 'stdout', 33, made.stdoutSize))).toBe(text.slice(33));
  });

  // Review MAIN N2: the job is stopped where its progress is shown, through the one stop of the outputs made from a run's
  // archive (`cancelFormat` of the job as `AppState.formats` shows it); a search queued behind it then starts.
  it('cancels it queued or running as an output is cancelled (cancelFormat of its job); a later request makes it again; the queue goes on', async () => {
    const engine = new ToolEngine();
    const { coordinator } = setup(engine);
    const runId = await completedSearch(engine, coordinator);
    const running = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, running, 'running');
    const queued = coordinator.alignments(runId, 3);
    const [waiting] = coordinator.state.get().formats!;
    expect(waiting).toEqual({ runId, runNumber: 1, value: '0', alignments: true });
    // outfmt 0 as an output of the run is another job: its cancel leaves this one.
    coordinator.cancelFormat({ runId, value: '0' });
    expect(coordinator.state.get().formats).toEqual([waiting]);
    coordinator.cancelFormat(waiting!);
    await expect(queued).rejects.toBeInstanceOf(RunCancelledError);
    expect(coordinator.state.get().formats).toEqual([]);
    engine.finish(running);
    await waitFor(coordinator, running, 'completed');
    await tick();
    expect(engine.toolRuns).toHaveLength(0);

    engine.hold = true;
    const active = coordinator.alignments(runId, 3);
    while (engine.toolRuns.length === 0) await tick();
    const behind = (await coordinator.enqueue(request)).runId!;
    expect(statusOf(coordinator, behind)).toBe('queued');
    coordinator.cancelFormat(coordinator.state.get().formats![0]!);
    await expect(active).rejects.toBeInstanceOf(RunCancelledError);
    await waitFor(coordinator, behind, 'running');
    expect(coordinator.state.get().formats).toEqual([]);
    engine.finish(behind);
    await waitFor(coordinator, behind, 'completed');
    engine.hold = false;
    expect((await coordinator.alignments(runId, 3)).kind).toBe('made');
    expect(engine.toolRuns).toHaveLength(2);
  });

  // I3F (DECISIONS 54 form (1)): under a negative list the job also asks blast_formatter for each HSP's subject Seq-ids
  // (`-outfmt "6 sseqid sallseqid"`) on the same archive, after the outfmt 0 text, through the same tool path, kept with
  // the run (domain/made-seqids.ts); a run without one asks nothing more.
  it("asks for each subject's Seq-ids after the text under a negative list only, on the same archive, kept with the run", async () => {
    const engine = new ToolEngine();
    const { coordinator, data } = setup(engine);
    const plain = await completedSearch(engine, coordinator, { ...request, extra: ['-seqidlist', 'list.txt', '-taxids', '9606'] });
    const text = await coordinator.alignments(plain, 3);
    expect(engine.toolRuns.map((run) => run.argv.includes('-outfmt'))).toEqual([false]);
    expect(text.seqIds).toBeUndefined();
    const listed = await completedSearch(engine, coordinator, { ...request, extra: ['-negative_taxids', '10090', '-line_length', '30'] });
    const made = await coordinator.alignments(listed, 3);
    const { snapshot } = viewOf(coordinator, listed)!;
    expect(engine.toolRuns.slice(1).map((run) => run.argv)).toEqual([
      madeAlignments(snapshot, 3, await coordinator.formatterDescription()).argv,
      ['blast_formatter', '-archive', archiveFileName(snapshot), '-outfmt', '6 sseqid sallseqid'],
    ]);
    expect(engine.toolRuns[2]!.directory).toEqual(engine.toolRuns[1]!.directory);
    expect(made.seqIds).toBeDefined();
    const rows = new TextDecoder().decode(await data.readToolOutputRange(made.seqIds!.id, 'stdout', 0, made.seqIds!.stdoutSize));
    expect(rows).toContain(`-outfmt 6 sseqid sallseqid`);
    // Asked again once made: no other tool run.
    expect(await coordinator.alignments(listed, 3)).toBe(made);
    expect(engine.toolRuns).toHaveLength(3);
    await data.deleteRun(listed);
    await expect(data.readToolOutputRange(made.seqIds!.id, 'stdout', 0, made.seqIds!.stdoutSize)).rejects.toThrow();
  });

  it('makes the text without the Seq-ids where blast_formatter refuses them: the headings of several lines are then withheld', async () => {
    const engine = new ToolEngine();
    const { coordinator, data } = setup(engine);
    const listed = await completedSearch(engine, coordinator, { ...request, extra: ['-negative_seqidlist', 'neg.txt'] });
    const runTool = engine.runTool.bind(engine);
    engine.runTool = (argv, options) => {
      if (argv.includes('-outfmt')) engine.refusal = 'BLAST options error: no\n';
      return runTool(argv, options).finally(() => delete engine.refusal);
    };
    const made = await coordinator.alignments(listed, 3);
    expect(engine.toolRuns).toHaveLength(2);
    expect(made.seqIds).toBeUndefined();
    expect(made.stdoutSize).toBeGreaterThan(0);
    await expect(data.readToolOutputRange(made.id, 'stdout', 0, made.stdoutSize)).resolves.toBeDefined();
  });

  // I3K (review MAIN round 2, R2-1): the search of -import_search_strategy applies the negative list that its strategy
  // holds (NegativeTaxidList, NegativeGiList), with no -negative_* word in its argv (made-seqids.test.ts, strategy.ss), so
  // its job asks for the Seq-ids as under a list of the argv; the strategy file itself is not read here.
  it('asks for the Seq-ids of a run of -import_search_strategy, whose strategy may hold a negative list', async () => {
    const engine = new ToolEngine();
    const { coordinator, data } = setup(engine);
    const strategy = await completedSearch(engine, coordinator, { ...request, extra: ['-import_search_strategy', 'strategy.ss', '-num_alignments', '1'] });
    const made = await coordinator.alignments(strategy, 3);
    const { snapshot } = viewOf(coordinator, strategy)!;
    expect(engine.toolRuns.map((run) => run.argv)).toEqual([
      madeAlignments(snapshot, 3, await coordinator.formatterDescription()).argv,
      ['blast_formatter', '-archive', archiveFileName(snapshot), '-outfmt', '6 sseqid sallseqid'],
    ]);
    expect(engine.toolRuns[1]!.directory).toEqual(engine.toolRuns[0]!.directory);
    expect(made.seqIds).toBeDefined();
    await expect(data.readToolOutputRange(made.seqIds!.id, 'stdout', 0, made.seqIds!.stdoutSize)).resolves.toBeDefined();
  });

  // Review MAIN round 2, L4: a cancel while blast_formatter writes the Seq-ids ends the job as a cancel; the outfmt 0 text
  // made before them and their own tool run are both deleted (nobody holds either yet); a search queued behind the job
  // starts, and a later request makes both again.
  it('cancels it during the Seq-ids call: both tool runs are deleted, the queue goes on, a later request makes it again', async () => {
    const engine = new ToolEngine();
    const opened: string[] = [];
    const deleted: string[] = [];
    const { coordinator, data } = setup(engine, (inner) => {
      const openToolRun = inner.openToolRun.bind(inner);
      const deleteRun = inner.deleteRun.bind(inner);
      inner.openToolRun = (id, madeFrom) => (opened.push(id), openToolRun(id, madeFrom));
      inner.deleteRun = (id) => (deleted.push(id), deleteRun(id));
      return inner;
    });
    const listed = await completedSearch(engine, coordinator, { ...request, extra: ['-negative_taxids', '10090'] });
    const runTool = engine.runTool.bind(engine);
    engine.runTool = (argv, options) => ((engine.hold = argv.includes('6 sseqid sallseqid')), runTool(argv, options));
    const asked = coordinator.alignments(listed, 3);
    while (engine.toolRuns.length < 2) await tick();
    const behind = (await coordinator.enqueue(request)).runId!;
    expect(statusOf(coordinator, behind)).toBe('queued');
    expect(opened).toHaveLength(2);
    coordinator.cancelFormat(coordinator.state.get().formats![0]!);
    await expect(asked).rejects.toBeInstanceOf(RunCancelledError);
    await waitFor(coordinator, behind, 'running');
    expect(coordinator.state.get().formats).toEqual([]);
    await tick();
    expect([...deleted].sort()).toEqual([...opened].sort());
    for (const id of opened) await expect(data.readToolOutputRange(id, 'stdout', 0, 1)).rejects.toThrow();
    engine.finish(behind);
    await waitFor(coordinator, behind, 'completed');
    engine.runTool = runTool;
    engine.hold = false;
    const again = await coordinator.alignments(listed, 3);
    expect(again.seqIds).toBeDefined();
    expect(engine.toolRuns).toHaveLength(4);
  });

  // Review DEV round 1, F1: the Seq-ids call stages its outputs under a tool run of its own, while the job keeps the
  // engine (`isBusy`); the engine's start of that call still shows that the job has started (`hasStarted`), as the text's
  // call showed, until the job ends.
  it('has started the job while blast_formatter writes the Seq-ids under a tool run of its own', async () => {
    const engine = new ToolEngine();
    const { coordinator } = setup(engine);
    const listed = await completedSearch(engine, coordinator, { ...request, extra: ['-negative_taxids', '10090'] });
    const runTool = engine.runTool.bind(engine);
    engine.runTool = (argv, options) => {
      engine.hold = argv.includes('6 sseqid sallseqid');
      if (engine.hold) options?.onStart?.();
      return runTool(argv, options);
    };
    const asked = coordinator.alignments(listed, 3);
    while (engine.toolRuns.length < 2) await tick();
    expect([coordinator.isBusy(), coordinator.hasStarted()]).toEqual([true, true]);
    engine.release();
    expect((await asked).seqIds).toBeDefined();
    expect([coordinator.isBusy(), coordinator.hasStarted()]).toEqual([false, false]);
  });

  it("tries a failure of the page's side again at the next request", async () => {
    const engine = new ToolEngine();
    let opened = 0;
    const { coordinator } = setup(engine, (inner) => {
      const openToolRun = inner.openToolRun.bind(inner);
      inner.openToolRun = (id, madeFrom) => (++opened === 1 ? Promise.reject(new Error('Not enough temporary storage')) : openToolRun(id, madeFrom));
      return inner;
    });
    const runId = await completedSearch(engine, coordinator);
    const failed = coordinator.alignments(runId, 3);
    await expect(failed).rejects.toThrow('Not enough temporary storage');
    await expect(failed).rejects.not.toBeInstanceOf(NotMadeError);
    expect((await coordinator.alignments(runId, 3)).kind).toBe('made');
    expect(opened).toBe(2);
  });
});

// WUX-3 design §5.4 (W6): the Outputs and "Download All" show the outputs being made (`AppState.formats`), what is known of
// a value without making it (`formatted`), and the command of a value before it is made (`madeFormat`, the one builder).
describe('Coordinator: the outputs being made, and what is known of a value', () => {
  it('shows an output being made in AppState.formats: queued, then making with its start, then gone', async () => {
    const engine = new ToolEngine();
    const { coordinator } = setup(engine);
    const runId = await completedSearch(engine, coordinator);
    expect(coordinator.state.get().formats ?? []).toEqual([]);
    const running = (await coordinator.enqueue(request)).runId!;
    await waitFor(coordinator, running, 'running');
    const made = coordinator.format(runId, '5');
    const other = coordinator.format(runId, '6 qseqid');
    // Queued in the order asked, once the program's describe is read (`format` decides then, R4-1).
    while ((coordinator.state.get().formats ?? []).length < 2) await tick();
    expect(coordinator.state.get().formats).toEqual([
      { runId, runNumber: 1, value: '5' },
      { runId, runNumber: 1, value: '6 qseqid' },
    ]);
    // A queued one that is cancelled goes at once.
    coordinator.cancelFormat({ runId, value: '6 qseqid' });
    await expect(other).rejects.toBeInstanceOf(RunCancelledError);
    expect(coordinator.state.get().formats).toEqual([{ runId, runNumber: 1, value: '5' }]);
    engine.hold = true;
    engine.finish(running);
    while (engine.toolRuns.length === 0) await tick();
    const making = coordinator.state.get().formats!;
    expect(making).toHaveLength(1);
    // Its start is the coordinator's clock (`deps.now`, PR-2 review round 1, A-L3).
    expect(making[0]).toEqual({ runId, runNumber: 1, value: '5', startedAt: 1000 });
    engine.hold = false;
    engine.release();
    await made;
    expect(coordinator.state.get().formats).toEqual([]);
  });

  it('formatted: stored and 11 at once, nothing before a value is made, then the output made or the refusal', async () => {
    const engine = new ToolEngine();
    const { coordinator } = setup(engine);
    const runId = await completedSearch(engine, coordinator);
    expect(coordinator.formatted(runId, '6')).toEqual({ kind: 'stored', output: 6 });
    expect(coordinator.formatted(runId, '11')).toEqual({ kind: 'stored', output: ARCHIVE_STREAM });
    expect(coordinator.formatted(runId, '5')).toBeUndefined();
    const made = await coordinator.format(runId, '5');
    expect(coordinator.formatted(runId, '5')).toBe(made);
    engine.refusal = 'BLAST options error: not formatted\n';
    await expect(coordinator.format(runId, '10 nosuch')).rejects.toThrow('not formatted');
    const refused = coordinator.formatted(runId, '10 nosuch');
    expect(refused?.kind).toBe('refused');
    expect((refused as { error: Error }).error.message).toBe('BLAST options error: not formatted');
    // A cancelled making leaves nothing known: a later request makes it again.
    delete engine.refusal;
    engine.hold = true;
    const cancelled = coordinator.format(runId, '7 qseqid');
    while (engine.toolRuns.length < 3) await tick();
    expect(coordinator.formatted(runId, '7 qseqid')).toBeUndefined();
    coordinator.cancelFormat({ runId, value: '7 qseqid' });
    await expect(cancelled).rejects.toBeInstanceOf(RunCancelledError);
    expect(coordinator.formatted(runId, '7 qseqid')).toBeUndefined();
    expect(engine.toolRuns).toHaveLength(3);
  });

  // blast_formatter refuses a PHI-BLAST search's -outfmt 11 (`archiveOf`): no tool is asked, and the file itself is served.
  it("refuses a value made from a PHI-BLAST run's archive, offers it nowhere, and saves its -outfmt 11 as written", async () => {
    const engine = new ToolEngine();
    const { coordinator, data, saved } = setup(engine);
    const why = "blast_formatter cannot read a PHI-BLAST search's -outfmt 11";
    const runId = await completedSearch(engine, coordinator, { ...request, program: 'psiblast', extra: ['-phi_pattern', 'p.pat'] });
    for (const refused of [coordinator.format(runId, '5'), coordinator.exportFormat(runId, '5'), coordinator.alignments(runId, 3), coordinator.getArchiveFile(runId, 'a.asn')]) {
      const error: unknown = await refused.then(() => undefined, (reason: unknown) => reason);
      expect(error).toBeInstanceOf(NotMadeError);
      expect((error as Error).message).toContain(why);
    }
    expect(coordinator.formatted(runId, '5')?.kind).toBe('refused');
    expect(sessionArchiveOf(viewOf(coordinator, runId)!)).toBeUndefined();
    expect(coordinator.sessionArchives()).toEqual([]);
    expect(coordinator.formatted(runId, '11')).toEqual({ kind: 'stored', output: ARCHIVE_STREAM });
    await coordinator.exportFormat(runId, '11');
    expect(saved.map((file) => [file.fileName, file.text])).toEqual([
      [archiveFileName(viewOf(coordinator, runId)!.snapshot), new TextDecoder().decode(await data.readOutput(runId, ARCHIVE_STREAM))],
    ]);
    expect(engine.toolRuns).toHaveLength(0);
  });

  it('formatted: a value of a lost archive is refused at once, its stored outputs served, and no tool runs', async () => {
    const engine = new ToolEngine();
    engine.archiveDiscard = 'diagnostics';
    const { coordinator } = setup(engine);
    const lost = await completedSearch(engine, coordinator);
    for (const value of ['5', '11']) {
      const known = coordinator.formatted(lost, value);
      expect(known?.kind, value).toBe('refused');
      expect((known as { error: Error }).error.message).toBe('the archive of run 1 is not stored');
    }
    expect(coordinator.formatted(lost, '0')).toEqual({ kind: 'stored', output: 0 });
    expect(coordinator.formatted('nosuchrun', '0')).toMatchObject({ kind: 'refused' });
    expect(engine.toolRuns).toHaveLength(0);
  });

  it('madeFormat gives the argv that the make runs and the command of the output made, before it is made', async () => {
    const engine = new ToolEngine();
    const { coordinator } = setup(engine);
    const runId = await completedSearch(engine, coordinator, { ...request, extra: ['-max_target_seqs', '3', '-outfmt', '6 qseqid'] });
    const { snapshot } = viewOf(coordinator, runId)!;
    const before = madeFormat(snapshot, '10 delim=; qseqid evalue', await coordinator.formatterDescription());
    const made = (await coordinator.format(runId, '10 delim=; qseqid evalue')) as MadeOutput;
    expect(engine.toolRuns[0]!.argv).toEqual(before.argv);
    expect(before.argv).toEqual(['blast_formatter', '-archive', archiveFileName(snapshot), '-outfmt', '10 delim=; qseqid evalue', '-max_target_seqs', '3']);
    expect(made.command).toEqual(before.command);
    expect(formatCommand(snapshot, made)).toEqual(before.command);
  });

  it("madeAlignments names the run's inputs in its command as madeFormat does (`runCommandInputs`): of two files of one name, the subject is x_1.fa", async () => {
    const engine = new ToolEngine();
    const { coordinator } = setup(engine);
    const two = { ...request, query: { file: new File(['>q\nACGT\n'], 'x.fa') }, subject: { file: new File(['>s\nAAAA\n'], 'x.fa') } };
    const runId = await completedSearch(engine, coordinator, two);
    const { snapshot } = viewOf(coordinator, runId)!;
    const description = await coordinator.formatterDescription();
    const step = madeAlignments(snapshot, 7, description).command[0]!;
    expect(step.slice(0, 6)).toEqual(['losat', 'blastn', '-query', 'x.fa', '-subject', 'x_1.fa']);
    expect(step).toEqual(madeFormat(snapshot, '0', description).command[0]);
    expect((await coordinator.alignments(runId, 7)).command[0]).toEqual(step);
  });
});

// Make database follows its run from the step that queues it (subject-database.ts), so the page never takes that run, once it
// has started, for one that the job waits for.
describe('Coordinator.enqueueTool: onQueued', () => {
  it('gives the run its id in the step that puts it into the state, before it starts and before the result', async () => {
    const { coordinator } = setup();
    let settled = false;
    const seen: Array<{ readonly runId: string; readonly status: RunStatus | undefined; readonly settled: boolean }> = [];
    const queued = coordinator.enqueueTool(toolRequest, (runId) =>
      seen.push({ runId, status: coordinator.state.get().runs.find((run) => run.snapshot.runId === runId)?.status, settled }),
    );
    void queued.then(() => (settled = true));
    const runId = (await queued).runId!;
    expect(settled).toBe(true);
    expect(seen).toEqual([{ runId, status: 'queued', settled: false }]);
    await waitFor(coordinator, runId, 'completed');
    expect(seen).toHaveLength(1);
  });

  it('a callback that throws does not leave its run queued with nothing to start it: the enqueue rejects, the run runs', async () => {
    const { coordinator } = setup(new FakeEngine({ phaseDelayMs: 20 }));
    let runId: string | undefined;
    await expect(
      coordinator.enqueueTool(toolRequest, (id) => {
        runId = id;
        throw new Error('boom');
      }),
    ).rejects.toThrow('boom');
    expect(statusOf(coordinator, runId!)).toBeDefined();
    expect(coordinator.isBusy()).toBe(true);
    await waitFor(coordinator, runId!, 'completed');
    expect(coordinator.isBusy()).toBe(false);
  });
});

describe('a search of a file whose run input the page holds', () => {
  const TEXT = '>s\nACGT\n';
  const CHANGED = `Subject FASTA: ${changedFileMessage('s.fa', 'card')}`;
  const CHECKING = 'Checking the files for changes';

  /** A subject file that a run has searched, and `press`: "Run LOSAT" with it again, whose reading of the file waits for `read`. */
  async function searched() {
    const engine = new ManualEngine();
    const deleted: string[] = [];
    const { coordinator, data } = setup(engine, (inner) =>
      Object.assign(Object.create(inner) as DataService, {
        discardRun: (runId: string) => (deleted.push(runId), inner.discardRun(runId)),
      }),
    );
    const file = new DiskFile(TEXT, 's.fa');
    const { sourceId } = await data.addSource(file);
    const { revisionId } = await data.indexSource(sourceId, { program: 'blastn', role: 'subject', dataLoaders: true, parseDeflines: false });
    const of = (text: string): SearchRequest => ({ ...request, query: { text }, subject: { dataset: { revisionIds: [revisionId], plainName: 's.fa', from: [] } } });
    const first = (await coordinator.enqueue(of('>q\nACGT\n'))).runId!;
    await waitFor(coordinator, first, 'running');
    engine.finish(first);
    await waitFor(coordinator, first, 'completed');
    // The first search read the file whole for its input.
    expect(file.streams).toBe(0);
    let read = () => {};
    const hold = () => (file.hold = new Promise((resolve) => (read = resolve)));
    hold();
    const press = async (...queries: string[]) => {
      const { ok, runIds } = await coordinator.enqueueAll((queries.length === 0 ? ['>q\nACGT\n'] : queries).map(of));
      expect(ok).toBe(true);
      return runIds!;
    };
    const view = (runId: string) => viewOf(coordinator, runId)!;
    const words = async (runId: string) => renderHtml(RunStatusBlock, { coordinator, run: view(runId), runs: coordinator.state.get().runs });
    /** A press with the file as the query and a subject that is not there. */
    const refused = () => coordinator.enqueue({ ...request, query: of('').subject!, subject: { dataset: { revisionIds: ['none'], from: [] } } });
    return { engine, coordinator, file, deleted, press, refused, view, words, hold, read: () => read() };
  }

  it('starts at once, and has its results only when the file was read and is the same', async () => {
    const { engine, coordinator, file, press, view, words, read } = await searched();
    const [runId] = await press();
    await waitFor(coordinator, runId!, 'running');
    expect(await words(runId!)).not.toContain(CHECKING);
    engine.finish(runId!);
    await tick();
    expect(view(runId!).status).toBe('running');
    expect(view(runId!).result).toBeUndefined();
    expect(await words(runId!)).toContain(CHECKING);
    read();
    await waitFor(coordinator, runId!, 'completed');
    expect(view(runId!).result).toBeDefined();
    expect(file.streams).toBe(1);
  });

  it('leaves the wait for the reading out of its time, and says no more of it once it has ended', async () => {
    const { engine, coordinator, press, view, read } = await searched();
    const [runId] = await press();
    await waitFor(coordinator, runId!, 'running');
    engine.finish(runId!);
    await vi.waitFor(() => expect(filesWaiting(view(runId!))).toBeDefined());
    const states: string[] = [];
    coordinator.state.subscribe(() => view(runId!).status === 'finalizing' && states.push(String(filesWaiting(view(runId!)))));
    read();
    await waitFor(coordinator, runId!, 'completed');
    expect(states.at(-1)).toBe('undefined');
    expect(view(runId!).record.fileWait).toMatchObject({ from: expect.any(Number), to: expect.any(Number) });
    expect(runTime({ startedAt: 10, endedAt: 100, fileWait: { from: 20, to: 90 } })).toBe(20);
    // The clock stands still meanwhile.
    expect(runTime({ startedAt: 10, fileWait: { from: 20 } }, 70)).toBe(10);
  });

  it('is not ended by the stopped reading of a cancelled run', async () => {
    const { engine, coordinator, press, view, read } = await searched();
    const [first, second] = await press('>q\nACGT\n', '>q2\nACGA\n');
    await waitFor(coordinator, first!, 'running');
    (coordinator as unknown as { failActive(runId: string, error: Error): void }).failActive(second!, new Error('of another run'));
    await tick();
    await tick();
    expect(view(first!).status).toBe('running');
    coordinator.cancel(first!);
    await waitFor(coordinator, second!, 'running');
    engine.finish(second!);
    read();
    await waitFor(coordinator, second!, 'completed');
  });

  it('says nothing of the reading where that ends first', async () => {
    const { engine, coordinator, file, press, view, read } = await searched();
    const said: unknown[] = [];
    coordinator.state.subscribe(() => said.push(...coordinator.state.get().runs.map((run) => filesWaiting(run) !== undefined)));
    const [runId] = await press();
    await waitFor(coordinator, runId!, 'running');
    read();
    await vi.waitFor(() => expect(file.streams).toBe(1));
    await tick();
    engine.finish(runId!);
    await waitFor(coordinator, runId!, 'completed');
    expect(said).not.toContain(true);
    expect(view(runId!).result).toBeDefined();
  });

  it('ends at once, with its engine, when the file is found changed', async () => {
    const { engine, coordinator, file, deleted, press, view, read } = await searched();
    file.now = '>s\nTTTT\n';
    const [runId] = await press();
    await waitFor(coordinator, runId!, 'running');
    read();
    await waitFor(coordinator, runId!, 'failed');
    expect(view(runId!).record.error).toBe(CHANGED);
    expect(engine.cancelled).toEqual([runId]);
    expect(deleted).toEqual([runId]);
    expect(view(runId!).result).toBeUndefined();
  });

  it.each(['finish', 'fail'] as const)('keeps nothing when the file is found changed after the engine has ended (%s)', async (end) => {
    const { engine, coordinator, file, deleted, press, view, read } = await searched();
    file.now = `${TEXT}>t\nACGT\n`;
    const [runId] = await press();
    await waitFor(coordinator, runId!, 'running');
    const files: RunFile[] = [{ name: 'log.txt', bytes: new Uint8Array([1]) } as unknown as RunFile];
    if (end === 'finish') engine.finish(runId!, files);
    else engine.fail(runId!, 'the search failed', files, 'Warning: w\n', false, { output: 6, text: 'partial\n' });
    await tick();
    expect(view(runId!).status).toBe('running');
    read();
    await waitFor(coordinator, runId!, 'failed');
    expect(view(runId!).record).toMatchObject({ error: CHANGED });
    expect(view(runId!).record.runFiles).toBeUndefined();
    expect(view(runId!).record.diagnostics).toBeUndefined();
    expect(view(runId!).result).toBeUndefined();
    expect(deleted).toEqual([runId]);
  });

  it("gives the engine's error, and what it left, where the file is the same", async () => {
    const { engine, coordinator, press, view, read } = await searched();
    const [runId] = await press();
    await waitFor(coordinator, runId!, 'running');
    engine.fail(runId!, 'the search failed', undefined, 'Warning: w\n', false, { output: 6, text: 'partial\n' });
    read();
    await waitFor(coordinator, runId!, 'failed');
    expect(view(runId!).record).toMatchObject({ error: 'the search failed', diagnostics: 'Warning: w\n' });
    expect(view(runId!).result).toBeDefined();
  });

  it('ends at once by Cancel while it waits for the reading, which stops, and the next run starts', async () => {
    const { engine, coordinator, file, press, view, hold, read } = await searched();
    const [runId] = await press();
    await waitFor(coordinator, runId!, 'running');
    engine.finish(runId!);
    await tick();
    const reads = read;
    coordinator.cancel(runId!);
    await waitFor(coordinator, runId!, 'cancelled');
    expect(view(runId!).result).toBeUndefined();
    reads();
    await vi.waitFor(() => expect(file.stopped).toBe(1));
    hold();
    const [next] = await press();
    await waitFor(coordinator, next!, 'running');
    engine.finish(next!);
    read();
    await waitFor(coordinator, next!, 'completed');
    expect(statusOf(coordinator, runId!)).toBe('cancelled');
  });

  it('ends each of two runs in the queue that its own reading finds changed, also the one that waits', async () => {
    const { engine, coordinator, file, press, view, read } = await searched();
    const [one] = await press();
    const [two] = await press();
    await waitFor(coordinator, one!, 'running');
    expect(view(two!).status).toBe('queued');
    file.now = '>s\nTTTT\n';
    read();
    await waitFor(coordinator, one!, 'failed');
    await waitFor(coordinator, two!, 'failed');
    expect([view(one!), view(two!)].map(({ record }) => record.error)).toEqual([CHANGED, CHANGED]);
    expect(file.streams).toBe(2);
    // The engine is free for the next search.
    file.now = TEXT;
    const [three] = await press();
    await waitFor(coordinator, three!, 'running');
    engine.finish(three!);
    await waitFor(coordinator, three!, 'completed');
  });

  it('keeps the results of a run whose reading ended before the edit, and not those of the run pressed after it', async () => {
    const { engine, coordinator, file, press, read } = await searched();
    const [one] = await press();
    await waitFor(coordinator, one!, 'running');
    read();
    await vi.waitFor(() => expect(file.streams).toBe(1));
    await tick();
    file.now = '>s\nTTTT\n';
    const [two] = await press();
    await waitFor(coordinator, two!, 'failed');
    // It never had the engine.
    expect(engine.started).not.toContain(two);
    engine.finish(one!);
    await waitFor(coordinator, one!, 'completed');
  });

  it('does not read on for a press that is refused', async () => {
    const { coordinator, file, refused, read } = await searched();
    expect(await refused()).toMatchObject({ ok: false, message: 'Subject FASTA: unknown dataset revision none' });
    read();
    await vi.waitFor(() => expect([file.streams, file.stopped]).toEqual([1, 1]));
    expect(coordinator.state.get().runs).toHaveLength(1);
  });

  it('reads the file once for the searches of a press, until the last of them is cancelled', async () => {
    const { engine, coordinator, file, press, read } = await searched();
    const [one, two] = await press('>a\nACGT\n', '>b\nACGT\n');
    await waitFor(coordinator, one!, 'running');
    coordinator.cancel(one!);
    await waitFor(coordinator, two!, 'running');
    engine.finish(two!);
    read();
    await waitFor(coordinator, two!, 'completed');
    expect([file.streams, file.stopped]).toEqual([1, 0]);
  });
});
