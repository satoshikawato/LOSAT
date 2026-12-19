// The words of the watch of the engine harness's calls (tests/e2e/support/harness-watch.ts, line WQA's D38): for every
// step that a run can be at, by every way the harness runs a search, and for each kind of stall, the failure says where
// the search stopped. A wrong one would send the next stall on CI to the wrong worker.
import { describe, expect, it } from 'vitest';
import type { HarnessProgress, RunProgress } from '../e2e/harness/watch';
import { stalled, whereRun } from '../e2e/support/harness-watch';

const application = (fields: Omit<Extract<RunProgress, { via: 'application' }>, 'via' | 'steps'> & { steps?: Extract<RunProgress, { via: 'application' }>['steps'] }): RunProgress => ({
  via: 'application',
  steps: {},
  ...fields,
});
const engine = (stage: Extract<RunProgress, { via: 'engine' }>['stage'], phases: Extract<RunProgress, { via: 'engine' }>['phases'] = {}): RunProgress => ({
  via: 'engine',
  stage,
  stageMs: 121_000,
  phases,
});

describe('whereRun: the step of a run', () => {
  it.each<[string, RunProgress, string]>([
    ['fetching its files', application({}), 'not queued yet: the harness was fetching its input files'],
    [
      'stored by the application',
      application({ fetchedMs: 12.4 }),
      'not queued yet: the harness had fetched its input files at +12 ms, and the application was checking and storing them (the Data worker: start, validate, import, SHA-256)',
    ],
    ['queued', application({ status: 'queued', fetchedMs: 12 }), 'queued: the application had not started it'],
    [
      'started, not yet taken by the Engine worker',
      application({ status: 'preparing', sinceStartMs: 120_500, fetchedMs: 12 }),
      'preparing: started, not yet taken by the Engine worker (the Data worker opening its outputs, or the EngineGateway loading the modules, starting the worker or posting the run) (it started 120.5 s ago)',
    ],
    [
      'taken by the Engine worker',
      application({ status: 'preparing', steps: { engine: 3 }, sinceStartMs: 120_500 }),
      "preparing: the Engine worker took it at +3 ms and had not started the engine's search (module, instance, inputs) (it started 120.5 s ago)",
    ],
    [
      "inside the engine's search",
      application({ status: 'running', steps: { engine: 3, search: 40 }, sinceStartMs: 120_500 }),
      "running: inside the engine's search since +40 ms (it started 120.5 s ago)",
    ],
    [
      'not stored yet',
      application({ status: 'finalizing', steps: { engine: 3, search: 40, commit: 90 }, sinceStartMs: 120_500 }),
      "finalizing: the engine's search ended at +90 ms, and its outputs were not stored yet (the Engine worker's end of them, or the Data worker's commit) (it started 120.5 s ago)",
    ],
    [
      'ended, not yet gone on',
      application({ status: 'cancelled', steps: { engine: 3, search: 40, ended: 300 }, sinceStartMs: 120_500 }),
      'cancelled at +300 ms; the harness had not gone on (it started 120.5 s ago)',
    ],
    [
      'read by the harness',
      application({ status: 'read', steps: { engine: 3, search: 40, commit: 90, ended: 95 }, sinceStartMs: 120_500 }),
      'ended at +95 ms; the harness was reading its stored outputs (it started 120.5 s ago)',
    ],
    [
      'makeblastdb',
      engine('tool'),
      "through the package's WasmEngine: the harness fetching the input files of makeblastdb, makeblastdb running (WasmEngine.runTool), or the harness reading the files that it made (this step for 121.0 s; times from its post to the EngineGateway)",
    ],
    [
      'inputs',
      engine('inputs'),
      "through the package's WasmEngine: its inputs: the harness fetching them, or the Data worker storing them (addSource, indexSource, buildRunInput) (this step for 121.0 s; times from its post to the EngineGateway)",
    ],
    [
      'outputs',
      engine('outputs'),
      "through the package's WasmEngine: the Data worker opening its outputs (openRun) (this step for 121.0 s; times from its post to the EngineGateway)",
    ],
    [
      'posted',
      engine('engine'),
      "through the package's WasmEngine: posted to the EngineGateway, not yet taken by the Engine worker (the EngineGateway loading the modules, a worker starting, or the message to it) (this step for 121.0 s; times from its post to the EngineGateway)",
    ],
    [
      'taken',
      engine('engine', { preparing: 2 }),
      "through the package's WasmEngine: the Engine worker took it at +2 ms and had not started the engine's search (module, instance, inputs) (this step for 121.0 s; times from its post to the EngineGateway)",
    ],
    [
      'searching',
      engine('engine', { preparing: 2, running: 30 }),
      "through the package's WasmEngine: inside the engine's search since +30 ms (this step for 121.0 s; times from its post to the EngineGateway)",
    ],
    [
      'search ended',
      engine('engine', { preparing: 2, running: 30, finalizing: 80 }),
      "through the package's WasmEngine: the engine's search ended at +80 ms, and the Engine worker had not ended the run (its outputs' end, done) (this step for 121.0 s; times from its post to the EngineGateway)",
    ],
    [
      'commit',
      engine('commit', { preparing: 2, running: 30, finalizing: 80 }),
      "through the package's WasmEngine: the run ended; the Data worker committing its outputs (commitRun) (this step for 121.0 s; times from its post to the EngineGateway)",
    ],
    [
      'read',
      engine('read', { preparing: 2, running: 30, finalizing: 80 }),
      "through the package's WasmEngine: committed; the harness reading its stored outputs (this step for 121.0 s; times from its post to the EngineGateway)",
    ],
    ['a worker of its own', { via: 'worker', worker: 'strategy-worker.ts' }, 'inside strategy-worker.ts, which runs the whole search and tells no steps'],
  ])('%s', (_, run, expected) => {
    expect(whereRun(run)).toBe(expected);
  });
});

describe('stalled: the failure of a call', () => {
  const workers = ['losat-data #1: started 130.0 s ago; last sent validate 125.0 s ago; last received answer 125.1 s ago', 'losat-engine #2: started 121.0 s ago; sent nothing; received nothing'];
  const progress = (running?: HarnessProgress['running']): HarnessProgress => ({
    searches: 7,
    changes: 20,
    sinceChangeMs: 121_000,
    ...(running === undefined ? {} : { running }),
    workers,
  });
  const threads = "The browser's 40 threads over 2 s used 0.00 CPUs. Main thread of each process: none. Other busy threads: none.";

  it('a search: which one of the list, its run, the workers and the threads', () => {
    const running = { id: 'width.blastp n=1', search: true, elapsedMs: 121_000, run: application({ status: 'preparing', sinceStartMs: 120_500 }) };
    expect(stalled({ total: 32, before: 5, progress: progress(running), silent: false, waitedMs: 121_000, threads })).toBe(
      [
        'Search 2 of 32, width.blastp n=1, did not end in 121.0 s',
        'Its run: preparing: started, not yet taken by the Engine worker (the Data worker opening its outputs, or the EngineGateway loading the modules, starting the worker or posting the run) (it started 120.5 s ago).',
        "The page's workers:",
        `  ${workers[0]}`,
        `  ${workers[1]}`,
        threads,
      ].join('\n'),
    );
  });

  it('a search of a call that is not a list, whose page did not answer the last read', () => {
    const running = { id: 'blastp x.ss', search: true, elapsedMs: 121_000, run: { via: 'worker', worker: 'strategy-worker.ts' } as const };
    expect(stalled({ before: 6, progress: progress(running), silent: true, waitedMs: 125_000 })).toBe(
      [
        'Search 1, blastp x.ss, did not end in 125.0 s',
        'Its run: inside strategy-worker.ts, which runs the whole search and tells no steps.',
        "The page's workers:",
        `  ${workers[0]}`,
        `  ${workers[1]}`,
        'The page did not answer the last read of the progress within 5.0 s.',
      ].join('\n'),
    );
  });

  it('a wait of the harness', () => {
    const running = { id: "the end of the cancelled search's runtime (onRuntimeEnd)", search: false, elapsedMs: 121_000 };
    expect(stalled({ before: 5, progress: progress(running), silent: false, waitedMs: 121_000 }).split('\n')[0]).toBe(
      "Waited 121.0 s for the end of the cancelled search's runtime (onRuntimeEnd)",
    );
  });

  it('nothing marked: the searches of the call so far', () => {
    expect(stalled({ total: 4, before: 5, progress: progress(), silent: false, waitedMs: 121_000 }).split('\n').slice(0, 2)).toEqual([
      'The call ran no search or wait for 121.0 s, after 2 searches',
      "The page's workers:",
    ]);
  });

  it('a page that did not answer during the call', () => {
    expect(stalled({ total: 4, before: 5, silent: true, waitedMs: 130_000, threads })).toBe(
      ['No search or wait of the call ended or answered for 130.0 s', 'The page did not answer the last read of the progress within 5.0 s.', threads].join('\n'),
    );
  });
});
