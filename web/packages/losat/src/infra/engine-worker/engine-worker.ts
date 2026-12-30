// The Engine worker (plan §3.1): it runs the searches of one runtime generation. The main
// thread ends it to cancel a search or to renew the instance; it keeps no working state
// that cannot be rebuilt from the Data worker (design D01). This module is the worker's
// composition root.
import { failureText } from '../../domain/failure.js';
import { isUnread } from '../../domain/unread.js';
import { InputMismatchError, RunFileChangedError, runFilesOf, runOutputFailedOf } from '../../ports/engine.js';
import type { OutputStream, RunOutputMessage, RunOutputSink } from '../../ports/run-output.js';
import { EngineStoppedError } from '../reactor/abi.js';
import { loadReactor } from '../reactor/instance.js';
import { RunOutputWriter } from '../run-output/writer.js';
import { holdLife, webLocks } from '../worker-life.js';
import { InstanceUse } from './instance-use.js';
import {
  HOLD_USE_CHANNEL,
  STOP_AT_OUTPUT_CHANNEL,
  type EngineCommand,
  type EngineEvent,
  type EngineInit,
  type ModuleSource,
  type WorkerError,
  type WorkerPrepare,
  type WorkerRun,
  type WorkerTestCommand,
  type WorkerTool,
  type WorkerToolValidate,
} from './protocol.js';
import { EngineRuntime } from './runtime.js';
import { toolPosts } from './tool-posts.js';

const scope = self as unknown as {
  onmessage: ((event: MessageEvent<EngineCommand>) => void) | null;
  onmessageerror: (() => void) | null;
  postMessage(message: EngineEvent, transfer?: Transferable[]): void;
};

let generation = 0;
let runtime: EngineRuntime | undefined;
// Preparations and searches use the runtime one after another, in the order they came, after the worker took its lock (init).
let previous: Promise<unknown> = Promise.resolve();
// The latest preparation that waits for its turn: newer ones replace it, and a search drops
// it (the search prepares for itself).
let pending: WorkerPrepare | undefined;
// The threaded module, once the Gateway gave it (`threads`, before the first search or preparation of more than one thread).
let threadsSource: ModuleSource | undefined;

function inTurn(work: () => Promise<unknown>): void {
  const turn = previous.then(work);
  previous = turn.catch(() => undefined);
}

function queuePrepare(command: WorkerPrepare): void {
  const queued = pending !== undefined;
  pending = command;
  if (queued) return;
  inTurn(async () => {
    const latest = pending;
    pending = undefined;
    if (latest !== undefined) await prepare(latest.threads, latest.argv);
  });
}

/** Why a threaded instance cannot start in a worker that the Gateway gave no threaded module (it always gives one first). */
const NO_THREADED_MODULE = 'the Engine worker was not given the threaded module';

async function moduleOf(source: ModuleSource) {
  return 'module' in source ? source : loadReactor(source.asset);
}

/** Gives the module of `source`, loaded once; after a load that failed, the next call loads it again. */
function keptModule(source: ModuleSource): () => ReturnType<typeof moduleOf> {
  let kept: ReturnType<typeof moduleOf> | undefined;
  return () => {
    if (kept !== undefined) return kept;
    const loading = moduleOf(source);
    kept = loading;
    loading.catch(() => (kept = undefined));
    return loading;
  };
}

// Test builds: a page arms the next search of this worker to stop its instance at its first
// output, as a trap in the engine would (web/app/tests/e2e/harness/engine.ts, stopDuringSearch).
let stopAtOutput = false;
if (__LOSAT_TEST_HOOKS__) {
  const arming = new BroadcastChannel(STOP_AT_OUTPUT_CHANNEL);
  arming.onmessage = (event: MessageEvent<{ type?: string }>) => {
    if (event.data?.type !== 'arm') return;
    stopAtOutput = true;
    arming.postMessage({ type: 'armed' });
  };
}

function stopIfArmed(): void {
  if (!stopAtOutput) return;
  stopAtOutput = false;
  throw new Error('a test stopped the engine at its first output');
}

// Test builds: a page arms the next use of the threaded instance to hold at its start until the
// Gateway ends the runtime, so that a test ends it during the use (web/app/tests/e2e/harness/engine.ts,
// cancelDuringWarmUp). The worker cannot take a message while it holds; the mark of the use
// count can be read (instance-use.ts).
let holdUse = false;
let prepareFailure: string | undefined;
const holding = __LOSAT_TEST_HOOKS__ ? new BroadcastChannel(HOLD_USE_CHANNEL) : undefined;
if (holding !== undefined) {
  holding.onmessage = (event: MessageEvent<{ type?: string }>) => {
    if (event.data?.type !== 'arm') return;
    holdUse = true;
    holding.postMessage({ type: 'armed' });
  };
}

function holdIfArmed(use: InstanceUse | undefined): void {
  if (!holdUse || use === undefined) return;
  holdUse = false;
  holding?.postMessage({ type: 'holding' });
  const pause = new Int32Array(new SharedArrayBuffer(4));
  // A test that does not end the runtime fails on its own timeout; the use then goes on.
  const until = performance.now() + 120_000;
  while (!use.retiring() && performance.now() < until) Atomics.wait(pause, 0, 0, 10);
}

function init(command: EngineInit): void {
  generation = command.generation;
  // Tells the Gateway at once that this worker started: an error from now on is a worker that stopped (line WQA's sweep, D1).
  scope.postMessage({ type: 'started', generation });
  // Holds the worker's lock until it ends (worker-life.ts), and tells the Gateway so before any preparation or search of
  // the worker takes its turn: the Gateway can wait for the lock only once the worker holds it. A search posted with
  // `init` (the first search of a new worker: after a cancel, before the warm-up, after a renewal) reached its
  // synchronous call into the engine before the lock was granted, so the Gateway did not wait for the lock during that
  // search, and a worker ended then left it "Searching" for good (line WQA's sweep, D2; its review, H1, 2026-11-19).
  previous = holdLife(webLocks(), command.lifeLock).then((held) => scope.postMessage({ type: 'life', generation: command.generation, held }));
  const serial = keptModule(command.serial);
  let threads: ReturnType<typeof keptModule> | undefined;
  const use = command.use === undefined ? undefined : new InstanceUse(command.use);
  runtime = new EngineRuntime({
    serial: async () => (await serial()).module,
    // The Gateway posts the threaded module before any command that needs it; without it the runtime runs serially and says why.
    threads: () => (threadsSource === undefined ? Promise.reject(new Error(NO_THREADED_MODULE)) : (threads ??= keptModule(threadsSource))()),
    builds: command.builds,
    use,
    ...(__LOSAT_TEST_HOOKS__ ? { beforeOutput: stopIfArmed, onUse: () => holdIfArmed(use) } : {}),
  });
}

/** The failure a worker posts for `error`: total for any reason (a revoked Proxy, a throwing getter, no prototype). */
function toWorkerError(error: unknown): WorkerError {
  try {
    return typedWorkerError(error);
  } catch {
    // A reason whose `instanceof` or fields throw: its plain words (failureText never throws), nothing typed.
    const { name, message } = failureText(error);
    return { name, message };
  }
}

function typedWorkerError(error: unknown): WorkerError {
  if (error instanceof InputMismatchError) {
    const prefix = `The ${error.role} records that the engine read differ from the record table: `;
    return { name: error.name, message: error.message, role: error.role, detail: error.message.slice(prefix.length) };
  }
  if (error instanceof RunFileChangedError) {
    const stopped = error.cause instanceof EngineStoppedError;
    return { name: error.name, message: error.message, fileName: error.fileName, ...(error.cause === undefined ? {} : { reason: failureText(error.cause) }), ...(stopped ? { stopped } : {}) };
  }
  if (error instanceof Error) {
    const runFiles = runFilesOf(error);
    return {
      name: error.name,
      message: error.message,
      ...(error instanceof EngineStoppedError ? { stopped: true } : {}),
      ...(runFiles === undefined ? {} : { runFiles }),
      ...(runOutputFailedOf(error) ? { outputFailed: true } : {}),
    };
  }
  return { name: 'Error', message: failureText(error).message };
}

async function prepare(threads: number, argv: readonly string[] | undefined): Promise<void> {
  try {
    await runtime?.prepare(threads, argv);
  } catch (error) {
    // The search that follows starts the runtime again and reports what fails.
    if (__LOSAT_TEST_HOOKS__) prepareFailure = String(error);
  }
  // Test builds: a warm-up armed to hold that did not use the threaded instance says why, so
  // that its test fails with the reason rather than waiting for the hold (cancelDuringWarmUp).
  if (__LOSAT_TEST_HOOKS__ && holdUse && argv !== undefined) {
    holding?.postMessage({ type: 'not-held', reason: prepareFailure ?? 'the warm-up made no use of the threaded instance' });
  }
}

async function run(command: WorkerRun): Promise<void> {
  const { runId } = command;
  try {
    if (runtime === undefined) throw new Error('the Engine worker was not initialized');
    // The page gives each message to the run's sink (gateway.ts, Engine.run's `output`).
    const output: RunOutputSink = {
      postMessage: (message, transfer) => scope.postMessage({ type: 'output', generation, runId, message }, transfer),
    };
    const result = await runtime.run(command, output, (phase) => scope.postMessage({ type: 'phase', generation, runId, phase }));
    scope.postMessage({ type: 'done', generation, runId, ok: true, result });
  } catch (error) {
    // A run that fails sends no `end`; the data layer discards what arrived.
    scope.postMessage({ type: 'done', generation, runId, ok: false, error: toWorkerError(error) });
  }
}

/**
 * A tool run: its standard output, standard error and file frames are posted to the main thread as the engine emits them,
 * each buffer transferred (D-WW3-6: nothing of them is held here), with the frames of the files that it writes in its
 * directory (run-directory.ts says what of those is held), and the exit status last. Runs in its turn, as a search does.
 */
async function tool(command: WorkerTool): Promise<void> {
  const { runId } = command;
  try {
    if (runtime === undefined) throw new Error('the Engine worker was not initialized');
    // Each post counts its bytes in the run's credit and waits while the page has not taken enough (tool-credit.ts).
    const result = await runtime.tool(
      command,
      toolPosts(command, generation, (event, transfer) => scope.postMessage(event, transfer)),
      (phase) => scope.postMessage({ type: 'phase', generation, runId, phase }),
    );
    scope.postMessage({ type: 'tool-done', generation, runId, result });
  } catch (error) {
    scope.postMessage({ type: 'done', generation, runId, ok: false, error: toWorkerError(error) });
  }
}

/**
 * The check of a tool's words (`ToolEngine.validateTool`): on the instance that is loaded (the serial one when none is), in its turn after the run
 * in progress, with the run's files opened for it. The answer is the verdict, or the error of an engine that stopped.
 */
async function validateTool(command: WorkerToolValidate): Promise<void> {
  const { id } = command;
  try {
    if (runtime === undefined) throw new Error('the Engine worker was not initialized');
    const verdict = await runtime.validateTool(command);
    scope.postMessage({ type: 'tool-validated', generation, id, verdict });
  } catch (error) {
    scope.postMessage({ type: 'tool-validate-failed', generation, id, error: toWorkerError(error) });
  }
}

// Test builds drive the worker's run output writer directly, so that the run output
// contract (web/app/tests/contract/run-output.contract.ts) runs with the writer in this worker.
const testWriters = new Map<number, { readonly writer: RunOutputWriter; readonly output: RunOutputSink }>();

function test(command: WorkerTestCommand): void {
  try {
    if (command.type === 'test-open') {
      const id = testWriters.size + 1;
      const output: RunOutputSink = {
        postMessage: (message, transfer) => scope.postMessage({ type: 'test-output', writer: id, message }, transfer),
      };
      testWriters.set(id, { writer: new RunOutputWriter(output), output });
      scope.postMessage({ type: 'test-reply', id: command.id, ok: true, value: id });
      return;
    }
    const entry = testWriters.get(command.writer);
    if (entry === undefined) throw new Error(`unknown writer ${command.writer}`);
    if (command.type === 'test-write') entry.writer.write(command.stream as OutputStream, command.bytes);
    else if (command.type === 'test-end') entry.writer.end();
    else entry.output.postMessage(command.message as RunOutputMessage, []);
    scope.postMessage({ type: 'test-reply', id: command.id, ok: true });
  } catch (error) {
    scope.postMessage({ type: 'test-reply', id: command.id, ok: false, error: toWorkerError(error) });
  }
}

// A command that this worker cannot read (no memory for its copy, for one) is never answered: the Gateway ends the generation.
const unread = (): void => scope.postMessage({ type: 'unread' });
scope.onmessageerror = unread;

scope.onmessage = (event) => {
  const command = event.data;
  if (isUnread(command)) unread();
  else if (command.type === 'init') init(command);
  else if (command.type === 'threads') threadsSource ??= command.module;
  else if (command.type === 'run') {
    pending = undefined;
    inTurn(() => run(command));
  } else if (command.type === 'tool') {
    pending = undefined;
    inTurn(() => tool(command));
  } else if (command.type === 'tool-validate') inTurn(() => validateTool(command));
  else if (command.type === 'prepare') queuePrepare(command);
  else if (__LOSAT_TEST_HOOKS__) test(command);
};
