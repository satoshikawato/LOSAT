"use strict";
const { createThreadHost } = require("./wasi_thread_host");
const { endOnAbortTrap } = require("./wasi_artifact");
// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:172-176
(async () => {
  const wasm = process.argv[2];
  if (!wasm) throw new Error("usage: node run_losat_wasi_threads.js <threaded-command.wasm> [args...]");
  const host = await createThreadHost(wasm, "threaded-command", process.argv.slice(3));
  // The run's status (main's return or proc_exit), or 1 after a trap or an error of the host.
  let status;
  try {
    status = host.start();
    // The run has ended: its threads end, except one that waits in a read of an input that stays
    // open (blastx's query reader at -num_threads 2 and more, on a pipe), with which the process
    // ends now with the run's status, as the native one does (wasi_thread_host.js waitForWorkers).
    await host.waitForWorkers(undefined, { exitCode: status });
  } catch (err) {
    // The module's abort on the main thread ends the process at once by SIGABRT, as the native
    // command's abort ends every thread (wasi_artifact.js); the workers are not waited for.
    endOnAbortTrap(err);
    console.error(err);
    status = 1;
  }
  await host.close({ exitCode: status });
  process.exitCode = status;
  // The process ends when its event loop is empty, with process.exitCode, and never with
  // process.exit(): Node's exit handler shuts down V8's worker threads before it frees the main
  // isolate, and a background compile there that waits for a garbage collection on this thread
  // then waits forever (one 4-thread tblastn command of a local gate, 2026-10-29: the main
  // thread joined a node-V8Worker in ConcurrentBaselineCompiler -> CollectionBarrier::
  // AwaitCollectionBackground for 3 hours). Freeing the isolate first ends such a wait.
  // Only a run that ended while a thread waits in a read (waitForWorkers and close above) ends
  // otherwise, by WASI's proc_exit (C's exit()) once every other worker has ended
  // (wasi_thread_host.js leaveReads): process.exit() and the end of the event loop would both join
  // that thread, which ends only when its read returns.
})().catch(err => { console.error(err); process.exitCode = 1; });
