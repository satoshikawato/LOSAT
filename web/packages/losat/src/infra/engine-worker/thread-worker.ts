// A thread worker of the ThreadHost (thread-host.ts): it instantiates the threaded module
// on the shared memory, waits until the host starts a thread in it, runs that thread
// (`wasi_thread_start`), counts it off the instance's use count (instance-use.ts), and then
// prepares itself again for the next thread. A thread that stops is reported to the main thread on the generation's
// shared buffer (signals.ts).
import { UNREADABLE_FAILURE } from '../../domain/failure.js';
import { stopMessage } from '../reactor/abi.js';
import { instantiateThread } from '../reactor/instance.js';
import { RunDirectory } from '../reactor/run-directory.js';
import { createWasi, type WasiContext } from '../reactor/wasi.js';
import { InstanceUse } from './instance-use.js';
import { EngineSignals } from './signals.js';
import {
  SLOT_FAILED,
  SLOT_PREPARING,
  SLOT_READY,
  START_ABANDONED,
  START_PENDING,
  START_TAKEN,
  type ThreadCommand,
  type ThreadFault,
  type ThreadPrepare,
  type ThreadStart,
} from './protocol.js';

const scope = self as unknown as {
  onmessage: ((event: MessageEvent<ThreadCommand>) => void) | null;
  postMessage(message: unknown): void;
};

let config: ThreadPrepare | undefined;
let state: Int32Array | undefined;
let signals: EngineSignals | undefined;
let use: InstanceUse | undefined;
/** The run's working directory, on the table that the instance's threads share (run-directory.ts). */
let directory: RunDirectory | undefined;
let prepared: { readonly start: (tid: number, startArg: number) => void; readonly wasi: WasiContext } | undefined;

function setState(value: number): void {
  if (state === undefined) return;
  Atomics.store(state, 0, value);
  Atomics.notify(state, 0);
}

/**
 * The thread returned or stopped: the slot goes to `next` and the thread is counted off
 * (InstanceUse.endThread); false if the ThreadHost did so first, and this worker is ending.
 */
function finish(next: number): boolean {
  if (state === undefined || use === undefined || !use.endThread(state, next)) return false;
  Atomics.notify(state, 0);
  return true;
}

/** `String(error)` ("Name: message" for an Error), which must not throw in the path that reports it. */
function readable(error: unknown): string {
  try {
    return String(error);
  } catch {
    return UNREADABLE_FAILURE;
  }
}

async function prepare(): Promise<void> {
  if (config === undefined) return;
  try {
    const wasi = createWasi(directory);
    const thread = await instantiateThread(config.module, config.memory, wasi);
    prepared = { start: thread.start, wasi };
    setState(SLOT_READY);
  } catch (error) {
    scope.postMessage({ type: 'failed', message: `a thread worker could not be prepared: ${readable(error)}` });
    setState(SLOT_FAILED);
  }
}

function start(command: ThreadStart): void {
  const started = new Int32Array(command.started);
  const thread = prepared;
  prepared = undefined;
  // Take the start unless the host already stopped waiting (it then counts this worker failed).
  const outcome =
    thread === undefined
      ? Atomics.compareExchange(started, 0, START_PENDING, START_ABANDONED)
      : Atomics.compareExchange(started, 0, START_PENDING, START_TAKEN);
  Atomics.notify(started, 0);
  if (thread === undefined || outcome !== START_PENDING) return;
  try {
    // The files of the run that spawned the thread and the run's kept bytes; the descriptors that its threads opened are in
    // the shared table.
    directory?.take(command.files, command.kept);
    thread.start(command.tid, command.startArg);
  } catch (error) {
    // The search cannot finish: the Engine worker may wait for this thread for ever, and
    // its own thread is inside the engine, so the main thread ends the runtime.
    const fault: ThreadFault = { type: 'fault', tid: command.tid, message: stopMessage(error, thread.wasi.output()) };
    signals?.fault(fault);
    // Its files and its place in the run's kept bytes go back, as when a thread returns (review of R3, nit 5).
    try {
      directory?.take([], undefined);
    } finally {
      finish(SLOT_FAILED);
    }
    return;
  }
  // The thread has returned: the worker keeps no File of the run, nor its kept bytes, while it waits for the next (review of
  // D12a, low 6).
  directory?.take([], undefined);
  if (finish(SLOT_PREPARING)) void prepare();
}

scope.onmessage = (event) => {
  const command = event.data;
  if (command.type === 'prepare') {
    config = command;
    state = new Int32Array(command.slot);
    signals = new EngineSignals(command.use);
    use = new InstanceUse(command.use);
    directory = new RunDirectory(command.directory);
    void prepare();
    return;
  }
  start(command);
};
