"use strict";

const assert = require("node:assert/strict");
const { spawnSync } = require("node:child_process");
const fs = require("node:fs");
const os = require("node:os");
const path = require("node:path");
const { test } = require("node:test");

// The runs of this file keep guarded bytes in a cache of their own, not in the user's cache
// directory (the host's default); the tests of the default name its environment themselves.
const GUARD_CACHE = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-guard-tests-"));
process.env.LOSAT_WASI_GUARD_CACHE = GUARD_CACHE;
process.on("exit", () => fs.rmSync(GUARD_CACHE, { recursive: true, force: true }));

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:172-176
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:260-266
// Exercise the host failure boundary with tiny real Wasm commands, including
// a worker trap while its parent waits in Wasm. No BLAST behavior is simulated.
// Encode fixtures directly so this test needs only Node, not a Wasm compiler.
function uleb(value) {
  const bytes = [];
  do {
    const byte = value & 127;
    value >>>= 7;
    bytes.push(byte | (value ? 128 : 0));
  } while (value);
  return bytes;
}

function i32(value) {
  const bytes = [0x41];
  while (true) {
    const byte = value & 127;
    value >>= 7;
    const done = (value === 0 && !(byte & 64)) || (value === -1 && (byte & 64));
    bytes.push(byte | (done ? 0 : 128));
    if (done) return bytes;
  }
}

const vector = (items) => [...uleb(items.length), ...items.flat()];
const name = (value) => [...uleb(Buffer.byteLength(value)), ...Buffer.from(value)];
const section = (id, bytes) => [id, ...uleb(bytes.length), ...bytes];
const body = (instructions, locals = 0) => {
  const bytes = [...(locals ? [1, locals, 0x7f] : [0]), ...instructions, 0x0b];
  return [...uleb(bytes.length), ...bytes];
};

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:172-176
// Entry/export/memory variations exercise Wasm ABI inspection only. `writes` appends that many
// fd_write calls of 4,096 bytes to descriptor `fd` (standard output, or 2 for standard error)
// after the worker part, exiting with the first nonzero WASI errno; a command that writes ends
// with exit 0 after its writes (`status` is not used). `abort`: the command ends with the trap of
// `unreachable` (the module's abort, wasi_artifact.js `endOnAbortTrap`) after its writes; a
// `worker` "abort" is a guest thread whose body is that trap.
function command({ threaded, status = 0, worker = null, entry = "_start",
  aliases = [], exportMemory = true, memoryLimits = [1, 0, 1], writes = 0, fd = 1, abort = false }) {
  const types = vector([
    [0x60, 1, 0x7f, 0],                 // proc_exit(i32)
    [0x60, 0, 0],                       // _start()
    [0x60, 1, 0x7f, 1, 0x7f],          // thread-spawn(i32) -> i32
    [0x60, 2, 0x7f, 0x7f, 0],          // wasi_thread_start(i32, i32)
    [0x60, 4, 0x7f, 0x7f, 0x7f, 0x7f, 1, 0x7f], // fd_write(fd, iovs, iovs_len, nwritten) -> errno
  ]);
  const imports = [[...name("wasi_snapshot_preview1"), ...name("proc_exit"), 0, 0]];
  if (threaded) {
    imports.push([...name("env"), ...name("memory"), 2, 3, 21, ...uleb(16384)]);
    imports.push([...name("wasi"), ...name("thread-spawn"), 0, 2]);
  }
  if (writes) imports.push([...name("wasi_snapshot_preview1"), ...name("fd_write"), 0, 4]);
  // Imported functions come first in the function index space (the memory is not one).
  const imported = (threaded ? 2 : 1) + (writes ? 1 : 0);
  const exports = exportMemory ? [[...name("memory"), 2, 0]] : [];
  for (const exported of [entry, ...aliases].filter(Boolean)) {
    exports.push([...name(exported), 0, imported]);
  }
  const functions = [1];
  let main = writes ? [] : [...i32(status), 0x10, 0];
  const bodies = [];
  if (worker) {
    // Spawn, then block in memory.atomic.wait32. A trapped worker cannot
    // release this wait, so a callback-only error handler hangs this command.
    main = [...i32(0), 0x10, 1, 0x1a,
      ...i32(0), ...i32(0), 0x42, 0x7f, 0xfe, 1, 2, 0, 0x1a];
    functions.push(3);
    if (worker !== "missing-export") exports.push([...name("wasi_thread_start"), 0, imported + 1]);
    bodies.push(body(worker === "trap"
      ? [...i32(-1), ...i32(0), ...i32(1), 0xfc, 11, 0] // OOB memory.fill
      : worker === "abort" ? [0x00]                     // unreachable
      : [...i32(0), ...i32(1), 0xfe, 0x17, 2, 0,      // atomic store + notify
        ...i32(0), ...i32(1), 0xfe, 0, 2, 0, 0x1a]));
  }
  if (threaded && !worker) {
    functions.push(3);
    exports.push([...name("wasi_thread_start"), 0, imported + 1]);
    bodies.push(body([]));
  }
  if (writes) {
    // The iovec at 16 names the 4,096 bytes at 4,096; nwritten goes to 24. Local 0 holds
    // the errno, local 1 counts the writes.
    main = [...main, ...i32(16), ...i32(4096), 0x36, 2, 0, ...i32(20), ...i32(4096), 0x36, 2, 0,
      0x03, 0x40,
      ...i32(fd), ...i32(16), ...i32(1), ...i32(24), 0x10, imported - 1, 0x22, 0,
      0x04, 0x40, 0x20, 0, 0x10, 0, 0x0b,
      0x20, 1, ...i32(1), 0x6a, 0x22, 1, ...i32(writes), 0x49, 0x0d, 0,
      0x0b];
  }
  if (abort) main = [...(writes ? main : []), 0x00];
  return Buffer.from([
    0, 97, 115, 109, 1, 0, 0, 0,
    ...section(1, types),
    ...section(2, vector(imports)),
    ...section(3, vector(functions.map((type) => [type]))),
    ...(threaded ? [] : section(5, memoryLimits)),
    ...section(7, vector(exports)),
    ...section(10, vector([body(main, writes ? 2 : 0), ...bodies])),
  ]);
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:172-176
// Host memory boundary only: one WASI call whose pointer argument is above 2 GiB.
// clock_time_get writes the time to 0x80000008; the command exits with the call's
// errno, or with 99 if no time arrived there. The serial memory starts at 2 GiB and
// one page; the threaded one declares LOSAT's 65,535 pages and grows to that size.
function highPointerCommand(threaded) {
  const pages = 32769;
  const types = vector([
    [0x60, 1, 0x7f, 0],                    // proc_exit(i32)
    [0x60, 0, 0],                          // _start()
    [0x60, 1, 0x7f, 1, 0x7f],              // thread-spawn(i32) -> i32
    [0x60, 2, 0x7f, 0x7f, 0],              // wasi_thread_start(i32, i32)
    [0x60, 3, 0x7f, 0x7e, 0x7f, 1, 0x7f],  // clock_time_get(i32, i64, i32) -> i32
  ]);
  const imports = [
    [...name("wasi_snapshot_preview1"), ...name("proc_exit"), 0, 0],
    [...name("wasi_snapshot_preview1"), ...name("clock_time_get"), 0, 4],
  ];
  if (threaded) {
    imports.push([...name("env"), ...name("memory"), 2, 3, 1, ...uleb(65535)]);
    imports.push([...name("wasi"), ...name("thread-spawn"), 0, 2]);
  }
  const entry = imports.length - (threaded ? 1 : 0);
  const address = i32(0x80000008 | 0);
  const start = [1, 1, 0x7f,                                  // (local i32)
    ...(threaded ? [...i32(pages - 1), 0x40, 0, 0x1a] : []),  // memory.grow; drop
    ...i32(1), 0x42, 1, ...address, 0x10, 1, 0x22, 0,         // errno = clock_time_get(monotonic, 1, address)
    0x04, 0x40, 0x20, 0, 0x10, 0, 0x0b,                       // if (errno) proc_exit(errno)
    ...address, 0x29, 3, 0, 0x50,                             // i64.load(address) == 0
    0x04, 0x40, ...i32(99), 0x10, 0, 0x0b,                    // if so: proc_exit(99)
    0x0b];
  const exports = [[...name("memory"), 2, 0], [...name("_start"), 0, entry]];
  if (threaded) exports.push([...name("wasi_thread_start"), 0, entry + 1]);
  return Buffer.from([
    0, 97, 115, 109, 1, 0, 0, 0,
    ...section(1, types),
    ...section(2, vector(imports)),
    ...section(3, vector(threaded ? [[1], [3]] : [[1]])),
    ...(threaded ? [] : section(5, [1, 0, ...uleb(pages)])),
    ...section(7, vector(exports)),
    ...section(10, vector([[...uleb(start.length), ...start], ...(threaded ? [body([])] : [])])),
  ]);
}

function run(options) {
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-runner-"));
  try {
    const fixture = path.join(directory, "command.wasm");
    const bytes = options.bytes || command(options);
    assert.ok(WebAssembly.validate(bytes));
    fs.writeFileSync(fixture, bytes);
    const runner = options.threaded ? "run_losat_wasi_threads.js" : "run_losat_wasi.js";
    const result = spawnSync(process.execPath, [path.join(__dirname, runner), fixture], {
      env: hostEnv(), encoding: "utf8", timeout: options.timeout || 10000, killSignal: "SIGKILL",
    });
    assert.ifError(result.error);
    return result;
  } finally {
    fs.rmSync(directory, { recursive: true, force: true });
  }
}

for (const threaded of [false, true]) {
  for (const status of [0, 23, 70]) {
    test(`${threaded ? "threaded" : "serial"} preserves WASI exit ${status}`, () => {
      const result = run({ threaded, status });
      assert.equal(result.signal, null, result.stderr);
      assert.equal(result.status, status, result.stderr);
    });
  }
}

test("worker memory trap terminates the command while its main thread waits", () => {
  const result = run({ threaded: true, worker: "trap" });
  assert.equal(result.signal, "SIGTERM", result.stderr);
  assert.match(result.stderr, /RuntimeError: memory access out of bounds/);
});

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:160-163
// The module's abort, a trap of `unreachable` (wasi_artifact.js `endOnAbortTrap`), ends the command
// as the native command's abort ends: by SIGABRT, with the module's text on standard error and none
// of the host's, on the main thread of either runner and on a guest thread. Another trap keeps its
// report (the worker's memory trap above). The abort may dump core first, where the system takes
// its time (WSL's crash capture: 4-10 s for each under load, 2026-11-23), so these runs get a
// longer limit than the others.
const ABORT_TIMEOUT_MS = 120000;
for (const threaded of [false, true]) {
  test(`${threaded ? "threaded" : "serial"} runner ends the module's abort by SIGABRT`, () => {
    const result = run({ threaded, writes: 1, fd: 2, abort: true, timeout: ABORT_TIMEOUT_MS });
    assert.equal(result.signal, "SIGABRT", result.stderr);
    assert.equal(result.stderr, "\0".repeat(4096));
  });
}

test("a guest thread's abort ends the command by SIGABRT while its main thread waits", () => {
  const result = run({ threaded: true, worker: "abort", timeout: ABORT_TIMEOUT_MS });
  assert.equal(result.signal, "SIGABRT", result.stderr);
  assert.equal(result.stderr, "");
});

test("serial runner reports a rejected artifact and exits 1", () => {
  const result = run({ threaded: false, bytes: command({ threaded: true }) });
  assert.equal(result.signal, null, result.stderr);
  assert.equal(result.status, 1, result.stderr);
  assert.match(result.stderr, /expected serial-command, got threaded-command/);
});

test("missing thread entry is rejected before starting the command", () => {
  const result = run({ threaded: true, worker: "missing-export" });
  assert.equal(result.signal, null, result.stderr);
  assert.equal(result.status, 1);
  assert.match(result.stderr, /requires wasi_thread_start/);
});

test("successful worker releases its parent and exits successfully", () => {
  const result = run({ threaded: true, worker: "success" });
  assert.equal(result.signal, null, result.stderr);
  assert.equal(result.status, 0, result.stderr);
});

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:68-93
// CBlastFormat::CBlastFormat(..., CNcbiOstream& outfile, ...) : ..., m_Outfile(outfile),
// The native command's write to standard output or error blocks while a slow reader drains a full
// pipe. Node can leave a piped descriptor 1 or 2 non-blocking (wasi_artifact.js, the comment above
// blockingStdioWrite: the serial runner's ExperimentalWarning, a thread worker's stdio), and the
// guest's fd_write to a full pipe returned EAGAIN (WASI errno 6): LOSAT stopped with "Resource
// temporarily unavailable (os error 6)". Python sets the pipe non-blocking here before the host
// starts (O_NONBLOCK belongs to the open file description that the host inherits), so the test
// does not depend on what Node prints. 64 writes of 4,096 bytes overfill the 64 KiB pipe of a
// reader that waits a second; every byte must arrive and the exit be 0.
const NONBLOCK = "import fcntl, os, sys; fd = int(sys.argv[1]); "
  + "fcntl.fcntl(fd, fcntl.F_SETFL, fcntl.fcntl(fd, fcntl.F_GETFL) | os.O_NONBLOCK)";
for (const threaded of [false, true]) {
  for (const fd of [1, 2]) {
    test(`${threaded ? "threaded" : "serial"} command output to ${fd === 1 ? "stdout" : "stderr"} waits for a slow reader of a full pipe`,
      { skip: process.platform === "win32" && "needs sh" }, () => {
        const directory = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-runner-"));
        try {
          const fixture = path.join(directory, "command.wasm");
          const bytes = command({ threaded, worker: threaded ? "success" : null, writes: 64, fd });
          assert.ok(WebAssembly.validate(bytes));
          fs.writeFileSync(fixture, bytes);
          // Descriptor 4 keeps the test's stderr for the exit line; for fd 2 the host's standard
          // error is the slow pipe and its standard output /dev/null. The pipeline is a script file
          // run by `sh`, not a `sh -c` string: the paths reach it only as its arguments, and CodeQL
          // (js/shell-command-injection-from-environment, alerts #41 and #45) reads every argument
          // of `sh -c` as part of the command.
          const redirect = fd === 1 ? "4>&2" : "4>&2 2>&1 >/dev/null";
          const pipeline = path.join(directory, "slow-reader.sh");
          fs.writeFileSync(pipeline,
            `{ python3 -c "$4" "$5" && "$1" "$2" "$3"; echo "exit $?" >&4; } ${redirect} | { sleep 1; wc -c; }\n`);
          const result = spawnSync("sh", [pipeline,
            process.execPath, path.join(__dirname, threaded ? "run_losat_wasi_threads.js" : "run_losat_wasi.js"),
            fixture, NONBLOCK, String(fd)], {
            env: hostEnv(), encoding: "utf8", timeout: 20000, killSignal: "SIGKILL",
          });
          assert.ifError(result.error);
          assert.match(result.stderr, /^exit 0$/m, result.stderr);
          assert.equal(Number(result.stdout.trim()), 64 * 4096, result.stderr);
        } finally {
          fs.rmSync(directory, { recursive: true, force: true });
        }
      });
  }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:172-176
// node:wasi answers EINVAL (28) to a pointer argument that JavaScript sees as negative;
// both runners pass WASI arguments as unsigned values (wasi_artifact.js).
for (const threaded of [false, true]) {
  test(`${threaded ? "threaded" : "serial"} WASI call with a pointer above 2 GiB succeeds`, () => {
    const result = run({ threaded, bytes: highPointerCommand(threaded) });
    assert.equal(result.signal, null, result.stderr);
    assert.equal(result.status, 0, result.stderr);
  });
}

test("WASI imports receive i32 arguments as unsigned values", () => {
  const { unsignedWasiImports } = require("./wasi_artifact");
  const seen = [];
  const imports = unsignedWasiImports({
    clock_time_get: (...args) => { seen.push(args); return 0; },
    proc_exit: (...args) => { seen.push(args); },
  });
  assert.deepEqual(Object.keys(imports), ["clock_time_get", "proc_exit"]);
  assert.equal(imports.clock_time_get(1, 1n, -2147483640), 0);
  imports.proc_exit(-1);
  assert.deepEqual(seen, [[1, 1n, 2147483656], [4294967295]]);
});

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3205-3222
// Host memory only: when the declared maximum cannot be reserved, the host provides a
// shared memory with a smaller one. An engine either refuses to create the memory or
// creates one that cannot grow; an explicit maximum is never replaced.
test("shared memory steps down when the declared maximum cannot be reserved", () => {
  const { createSharedMemory } = require("./wasi_artifact");
  const tried = [];
  // `refuses`: the constructor throws above the limit. Otherwise the memory is created
  // with its initial pages only and cannot grow.
  const engine = (limit, refuses) => descriptor => {
    tried.push(descriptor.maximum);
    if (descriptor.maximum > limit && refuses) throw new RangeError("could not allocate memory");
    let pages = descriptor.initial;
    return { descriptor, pages: () => pages, grow(delta) {
      if (descriptor.maximum > limit) throw new RangeError("Unable to grow instance memory");
      pages += delta;
    } };
  };
  for (const refuses of [true, false]) {
    tried.length = 0;
    const whole = createSharedMemory(23, 65535, true, engine(65535, refuses));
    assert.deepEqual(whole.memory.descriptor, { initial: 22, maximum: 65535, shared: true });
    assert.deepEqual([whole.maximum, whole.memory.pages()], [65535, 23]);
    const less = createSharedMemory(23, 65535, true, engine(20000, refuses));
    assert.deepEqual([less.maximum, less.memory.pages()], [16384, 23]);
    assert.deepEqual(tried, [65535, 65535, 49152, 32768, 24576, 16384]);
    // Never below the 1 GiB of the earlier modules, nor below the initial size.
    assert.throws(() => createSharedMemory(23, 65535, true, engine(16383, refuses)), RangeError);
    assert.throws(() => createSharedMemory(23, 16384, true, engine(16383, refuses)), RangeError);
    tried.length = 0;
    assert.throws(() => createSharedMemory(30000, 65535, true, engine(20000, refuses)), RangeError);
    assert.deepEqual(tried, [65535, 49152, 32768]);
    // An explicit maximum is used as it is.
    tried.length = 0;
    assert.throws(() => createSharedMemory(23, 65535, false, engine(20000, refuses)), RangeError);
    assert.deepEqual(tried, [65535]);
  }
  assert.throws(() => createSharedMemory(23, 65535, true, () => { throw new TypeError("other"); }), TypeError);
  const real = createSharedMemory(3, 4, true);
  assert.equal(real.maximum, 4);
  assert.equal(real.memory.buffer.byteLength, 3 * 65536);
  assert.ok(real.memory.buffer instanceof SharedArrayBuffer);
});

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:172-176
// Check the Wasm-host preparation boundary independently from search behavior:
// metadata stays serializable and the returned module executes with the same status.
test("prepared serial module preserves metadata and executes the inspected bytes", async () => {
  const { prepareArtifact, inspectArtifact } = require("./wasi_artifact");
  const { WASI } = require("node:wasi");
  const bytes = command({ threaded: false, status: 23 });
  const prepared = prepareArtifact(bytes, "serial-command");
  assert.ok(prepared.module instanceof WebAssembly.Module);
  assert.deepEqual(prepared.identity, inspectArtifact(bytes, "serial-command"));
  assert.deepEqual(Object.keys(JSON.parse(JSON.stringify(prepared.identity))),
    ["kind", "sha256", "imports", "exports", "memory"]);
  const wasi = new WASI({ version: "preview1", returnOnExit: true });
  const instance = await WebAssembly.instantiate(prepared.module, {
    wasi_snapshot_preview1: wasi.wasiImport,
  });
  assert.equal(wasi.start(instance), 23);
  const secondWasi = new WASI({ version: "preview1", returnOnExit: true });
  const second = await WebAssembly.instantiate(prepared.module, {
    wasi_snapshot_preview1: secondWasi.wasiImport,
  });
  assert.notEqual(second.exports.memory, instance.exports.memory);
  new Uint8Array(instance.exports.memory.buffer)[0] = 99;
  assert.equal(new Uint8Array(second.exports.memory.buffer)[0], 0);
  assert.equal(secondWasi.start(second), 23);
});

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:172-176
// Wasm validation and ABI errors remain errors in both public entry points.
test("artifact preparation preserves validation and ABI rejection", () => {
  const { prepareArtifact, inspectArtifact } = require("./wasi_artifact");
  for (const inspect of [prepareArtifact, inspectArtifact]) {
    const api = ["losat_web_run_pair", "losat_web_alloc", "losat_web_dealloc",
      "losat_web_result_ptr", "losat_web_result_len", "losat_web_error_ptr", "losat_web_error_len"];
    for (const threaded of [false, true]) {
      const result = inspect(command({ threaded, entry: "_initialize", aliases: api }),
        `${threaded ? "threaded" : "serial"}-reactor`);
      assert.equal((result.identity || result).kind, `${threaded ? "threaded" : "serial"}-reactor`);
    }
    assert.throws(() => inspect(command({ threaded: false, entry: "_initialize", aliases: api.slice(1) })),
      /reactor is missing direct API exports/);
    assert.throws(() => inspect(command({ threaded: false, entry: null })),
      /exactly one of _start or _initialize/);
    assert.throws(() => inspect(command({ threaded: false, aliases: ["_initialize", ...api] })),
      /exactly one of _start or _initialize/);
    assert.throws(() => inspect(command({ threaded: false, exportMemory: false })),
      /must export its single memory/);
    assert.throws(() => inspect(command({ threaded: false, memoryLimits: [1, 1, 2, 1] })),
      WebAssembly.CompileError);
    assert.throws(() => inspect(command({ threaded: false, memoryLimits: [1, 3, 1, 2] })),
      /inconsistent serial artifact thread interface/);
    assert.throws(() => inspect(Buffer.from([0, 97, 115])), WebAssembly.CompileError);
    assert.throws(() => inspect(command({ threaded: false }), "serial-reactor"),
      /expected serial-reactor, got serial-command/);
    assert.throws(() => inspect(command({ threaded: true }), "serial-command"),
      /expected serial-command, got threaded-command/);
    assert.throws(() => inspect(command({ threaded: true, worker: "missing-export" })),
      /requires wasi_thread_start/);
  }
});

// A command that LOSAT builds carries no Web ABI (feature `no-web-abi-v1`, line RG item K4i-3d):
// the check of the artifacts LOSAT records refuses one that does; the runners still run it (a
// command built before the feature), and reactors keep their exports.
test("a recorded command with Web ABI exports is refused; the runners still prepare it", () => {
  const { prepareArtifact, inspectArtifact, refuseWebAbiInCommand } = require("./wasi_artifact");
  for (const threaded of [false, true]) {
    const kind = `${threaded ? "threaded" : "serial"}-command`;
    for (const name of ["losat_web_run_pair", "losat_web2_tool"]) {
      const bytes = command({ threaded, aliases: [name] });
      assert.equal(prepareArtifact(bytes, kind).identity.kind, kind);
      assert.throws(() => refuseWebAbiInCommand(inspectArtifact(bytes, kind)),
        new RegExp(`command exports the Web ABI: ${name}`));
    }
    assert.equal(refuseWebAbiInCommand(inspectArtifact(command({ threaded }), kind)).kind, kind);
  }
  const api = ["losat_web_run_pair", "losat_web_alloc", "losat_web_dealloc",
    "losat_web_result_ptr", "losat_web_result_len", "losat_web_error_ptr", "losat_web_error_len"];
  const reactor = inspectArtifact(command({ threaded: false, entry: "_initialize", aliases: api }), "serial-reactor");
  assert.equal(refuseWebAbiInCommand(reactor).kind, "serial-reactor");
  // The command line that LOSAT's build and release scripts call (`node wasi_artifact.js FILE KIND`).
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-artifact-cli-"));
  try {
    const script = path.join(__dirname, "wasi_artifact.js");
    const web = path.join(dir, "web.wasm"), plain = path.join(dir, "plain.wasm");
    fs.writeFileSync(web, command({ threaded: false, aliases: ["losat_web_run_pair"] }));
    fs.writeFileSync(plain, command({ threaded: false }));
    const refused = spawnSync(process.execPath, [script, web, "serial-command"], { encoding: "utf8" });
    assert.equal(refused.status, 1);
    assert.match(refused.stderr, /command exports the Web ABI: losat_web_run_pair/);
    const passed = spawnSync(process.execPath, [script, plain, "serial-command"], { encoding: "utf8" });
    assert.equal(passed.status, 0, passed.stderr);
    assert.equal(JSON.parse(passed.stdout).kind, "serial-command");
  } finally {
    fs.rmSync(dir, { recursive: true, force: true });
  }
});

// Unset, the guard cache is in the user's cache directory; 0 turns it off; a default
// directory that cannot be used only means that the guard is computed again.
test("LOSAT_WASI_GUARD_CACHE is on by default in the user's cache directory, and 0 turns it off", () => {
  const { defaultGuardCacheDir } = require("./wasi_thread_host");
  const home = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-guard-home-"));
  try {
    const bytes = spawner(2, { bulk: true });
    const reference = runThreaded(bytes, [], { LOSAT_WASI_GUARD_CACHE: "0" });
    assert.equal(reference.status, 3, reference.stderr);
    const user = { HOME: home, USERPROFILE: home, XDG_CACHE_HOME: path.join(home, "xdg"), LOCALAPPDATA: path.join(home, "local") };
    const dir = defaultGuardCacheDir(user, process.platform, home);
    assert.ok(dir.startsWith(home), dir);
    for (const state of ["miss", "hit"]) {
      const result = runThreaded(bytes, [], { ...user, LOSAT_WASI_GUARD_CACHE: undefined, LOSAT_WASI_THREADS_DEBUG: "1" });
      assert.equal(result.status, 3, result.stderr);
      assert.equal(result.stdout, reference.stdout);
      assert.ok(result.stderr.includes(`guard cache ${state}: ${dir}${path.sep}guarded-`), result.stderr);
    }
    const off = runThreaded(bytes, [], { ...user, LOSAT_WASI_GUARD_CACHE: "0", LOSAT_WASI_THREADS_DEBUG: "1" });
    assert.equal(off.stdout, reference.stdout);
    assert.doesNotMatch(off.stderr, /guard cache/);
    // A default directory under a file cannot be created: the run computes the guard.
    const file = path.join(home, "file");
    fs.writeFileSync(file, "");
    const blocked = { ...user, XDG_CACHE_HOME: file, LOCALAPPDATA: file };
    if (process.platform === "darwin") {
      fs.rmSync(path.join(home, "Library"), { recursive: true, force: true });
      fs.writeFileSync(path.join(home, "Library"), "");
    }
    const fallback = runThreaded(bytes, [], { ...blocked, LOSAT_WASI_GUARD_CACHE: undefined, LOSAT_WASI_THREADS_DEBUG: "1" });
    assert.equal(fallback.status, 3, fallback.stderr);
    assert.equal(fallback.stdout, reference.stdout);
    assert.match(fallback.stderr, /guard cache unusable/);
  } finally {
    fs.rmSync(home, { recursive: true, force: true });
  }
});

test("the default guard cache directory follows each platform's convention", () => {
  const { defaultGuardCacheDir } = require("./wasi_thread_host");
  const home = os.homedir();
  assert.equal(defaultGuardCacheDir({ XDG_CACHE_HOME: "/x/cache" }, "linux"), path.join("/x/cache", "losat", "wasi-guard"));
  assert.equal(defaultGuardCacheDir({ XDG_CACHE_HOME: "relative" }, "linux"), path.join(home, ".cache", "losat", "wasi-guard"));
  assert.equal(defaultGuardCacheDir({}, "linux"), path.join(home, ".cache", "losat", "wasi-guard"));
  assert.equal(defaultGuardCacheDir({ XDG_CACHE_HOME: "/x/cache" }, "darwin"), path.join(home, "Library", "Caches", "losat", "wasi-guard"));
  assert.equal(defaultGuardCacheDir({ LOCALAPPDATA: "C:\\L" }, "win32"), path.join("C:\\L", "losat", "wasi-guard"));
  assert.equal(defaultGuardCacheDir({}, "win32"), path.join(home, "AppData", "Local", "losat", "wasi-guard"));
});

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3205-3222
// An artifact guarded at build time (`wasi_shared_memory.js guard`) runs as it is: the host
// does not guard it again and writes nothing to the guard cache.
test("the host runs an artifact guarded at build time as it is, without a guard cache entry", () => {
  const { guardSharedMemory } = require("./wasi_shared_memory");
  const { guardSharedMemoryCached } = require("./wasi_thread_host");
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-guard-built-"));
  try {
    const bytes = spawner(2, { bulk: true });
    const built = guardSharedMemory(bytes).bytes;
    const reference = runThreaded(bytes, [], { LOSAT_WASI_GUARD_CACHE: "0" });
    assert.equal(reference.status, 3, reference.stderr);
    const cache = path.join(directory, "cache");
    const result = runThreaded(built, [], { LOSAT_WASI_GUARD_CACHE: cache, LOSAT_WASI_THREADS_DEBUG: "1" });
    assert.equal(result.status, 3, result.stderr);
    assert.equal(result.stdout, reference.stdout);
    assert.match(result.stderr, /shared-memory guards: 1 fills, 1 copies, \d+ grows, \d+ atomics \(guarded at build time\)/);
    assert.doesNotMatch(result.stderr, /guard cache (miss|hit|invalid)/);
    assert.equal(fs.existsSync(cache), false);
    // A second run finds no index either (none was written).
    const second = runThreaded(built, [], { LOSAT_WASI_GUARD_CACHE: cache, LOSAT_WASI_THREADS_DEBUG: "1" });
    assert.equal(second.stdout, reference.stdout);
    assert.doesNotMatch(second.stderr, /guard cache index hit/);
    assert.equal(fs.existsSync(cache), false);
    const cached = guardSharedMemoryCached(built);
    assert.deepEqual([cached.cache, cached.bytes, cached.fill, cached.copy], ["guarded", built, 0, 0]);
    // The variable is checked as for any other module.
    const invalid = runThreaded(built, [], { LOSAT_WASI_GUARD_CACHE: "" });
    assert.notEqual(invalid.status, 3);
    assert.match(invalid.stderr, /LOSAT_WASI_GUARD_CACHE must name a directory or be 0/);
  } finally {
    fs.rmSync(directory, { recursive: true, force: true });
  }
});

// prepareThreadHost frees the module's bytes once the compile has copied them (freeBytes): a view
// of a whole ArrayBuffer is detached at once; a part of Node's Buffer pool or of a larger buffer
// is left as it is.
test("prepareThreadHost frees the buffer of a module guarded at build time", async () => {
  const { prepareThreadHost } = require("./wasi_thread_host");
  const { guardSharedMemory } = require("./wasi_shared_memory");
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-guard-free-"));
  const { transfer } = ArrayBuffer.prototype;
  const saved = process.env.LOSAT_WASI_GUARD_CACHE;
  const freed = [];
  try {
    process.env.LOSAT_WASI_GUARD_CACHE = "0";
    ArrayBuffer.prototype.transfer = function (...args) { freed.push(this.byteLength); return transfer.apply(this, args); };
    const file = path.join(directory, "command.wasm");
    fs.writeFileSync(file, guardSharedMemory(spawner(2, { bulk: true })).bytes);
    await prepareThreadHost(file, "threaded-command");
    assert.deepEqual(freed, [33 << 20]);
  } finally {
    ArrayBuffer.prototype.transfer = transfer;
    if (saved === undefined) delete process.env.LOSAT_WASI_GUARD_CACHE; else process.env.LOSAT_WASI_GUARD_CACHE = saved;
    fs.rmSync(directory, { recursive: true, force: true });
  }
});

test("freeBytes frees only a view of a whole ArrayBuffer", () => {
  const { freeBytes } = require("./wasi_thread_host");
  const whole = Buffer.allocUnsafeSlow(1 << 20).fill(1);
  freeBytes(whole);
  assert.equal(whole.length, 0);
  assert.equal(whole.buffer.byteLength, 0);
  freeBytes(whole);
  const pooled = Buffer.from("abc");
  assert.ok(pooled.buffer.byteLength > pooled.length);
  freeBytes(pooled);
  assert.equal(pooled.toString(), "abc");
  const part = Buffer.allocUnsafeSlow(4096).fill(2).subarray(0, 100);
  freeBytes(part);
  assert.equal(part.length, 100);
  assert.equal(part.buffer.byteLength, 4096);
});

test("the guard cache keeps the entries used last", () => {
  const { guardSharedMemoryCached } = require("./wasi_thread_host");
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-guard-keep-"));
  const saved = process.env.LOSAT_WASI_GUARD_CACHE;
  try {
    process.env.LOSAT_WASI_GUARD_CACHE = directory;
    const modules = Array.from({ length: 10 }, (_, i) => spawner(i + 1, { bulk: true }));
    const sidecars = () => fs.readdirSync(directory).filter((file) => file.endsWith(".json"));
    const stamp = (bytes, seconds) => {
      const sha = require("node:crypto").createHash("sha256").update(bytes).digest("hex");
      const file = sidecars().find((name) => name.includes(sha));
      fs.utimesSync(path.join(directory, file), seconds, seconds);
    };
    modules.slice(0, 8).forEach((bytes, i) => {
      assert.equal(guardSharedMemoryCached(bytes).cache, "miss");
      stamp(bytes, 1000 + i);
    });
    // The oldest entry is used again (a hit), so the next two misses remove entries 1 and 2.
    assert.equal(guardSharedMemoryCached(modules[0]).cache, "hit");
    for (const bytes of modules.slice(8)) assert.equal(guardSharedMemoryCached(bytes).cache, "miss");
    assert.equal(sidecars().length, 8);
    assert.equal(fs.readdirSync(directory).filter((file) => file.endsWith(".wasm")).length, 8);
    assert.equal(guardSharedMemoryCached(modules[0]).cache, "hit");
    // Bytes without a sidecar and temporary files go once they are an hour old.
    const old = Date.now() / 1000 - 7200;
    const leftovers = [`guarded-${"a".repeat(64)}-${"b".repeat(64)}.wasm`, `guarded-${"c".repeat(64)}-${"d".repeat(64)}.json.1.ab.tmp`];
    for (const [i, name] of leftovers.entries()) {
      fs.writeFileSync(path.join(directory, name), "x");
      if (i === 0) fs.utimesSync(path.join(directory, name), old, old);
    }
    assert.equal(guardSharedMemoryCached(modules[1]).cache, "miss");
    const left = fs.readdirSync(directory);
    assert.equal(left.includes(leftovers[0]), false);
    assert.equal(left.includes(leftovers[1]), true);
  } finally {
    if (saved === undefined) delete process.env.LOSAT_WASI_GUARD_CACHE;
    else process.env.LOSAT_WASI_GUARD_CACHE = saved;
    fs.rmSync(directory, { recursive: true, force: true });
  }
});

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3205-3222
// The guard cache's index: a run compiles the cached bytes that the input file's index names at
// once, and the checks that fail (cached bytes changed, another input's entry under this file's
// index, an index that is not JSON) send it the way without the index, to its own input's output.
// A file rewritten in place has another index name. At most GUARD_CACHE_KEEP index files stay.
test("LOSAT_WASI_GUARD_CACHE's index compiles the cached bytes at once and keeps every check", () => {
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-guard-index-"));
  try {
    // Two modules of the same length (a custom section pads each), with different outputs.
    const pad = (bytes, length) => {
      const payload = length - bytes.length - 4;
      assert.ok(payload >= 0 && payload + 2 < 128);
      return Buffer.concat([bytes, Buffer.from([0, payload + 2, 1, 112, ...new Array(payload).fill(0)])]);
    };
    const [rawA, rawB] = [spawner(2, { bulk: true }), spawner(3, { bulk: true })];
    const length = Math.max(rawA.length, rawB.length) + 8;
    const [a, b] = [pad(rawA, length), pad(rawB, length)];
    const [refA, refB] = [runThreaded(a, []), runThreaded(b, [])];
    assert.notEqual(refA.stdout, refB.stdout);
    const cache = path.join(directory, "cache"), fixture = path.join(directory, "command.wasm");
    const env = { LOSAT_WASI_GUARD_CACHE: cache, LOSAT_WASI_PRESPAWN: "2", LOSAT_WASI_THREADS_DEBUG: "1" };
    const run = (file, expected, patterns, label) => {
      const result = runFixture(file, [], env);
      assert.equal(result.status, expected.status, `${label}\n${result.stderr}`);
      assert.equal(result.stdout, expected.stdout, label);
      for (const pattern of patterns) assert.match(result.stderr, pattern, label);
      assert.match(result.stderr, /shared-memory guards: 1 fills, 1 copies/, label);
      return result;
    };
    const indexOf = (file) => {
      const stat = fs.statSync(file, { bigint: true });
      return path.join(cache, `index-${stat.dev}-${stat.ino}-${stat.size}-${stat.mtimeNs}-${stat.ctimeNs}.json`);
    };
    const indexes = () => fs.readdirSync(cache).filter((name) => /^index-.*\.json$/.test(name));
    fs.writeFileSync(fixture, a);
    run(fixture, refA, [/guard cache miss: /], "cold");
    assert.deepEqual(indexes(), [path.basename(indexOf(fixture))]);
    run(fixture, refA, [/guard cache index hit: /], "indexed");
    for (const file of fs.readdirSync(cache).filter((name) => name.endsWith(".wasm"))) {
      const data = fs.readFileSync(path.join(cache, file));
      data[data.length - 1] ^= 1;
      fs.writeFileSync(path.join(cache, file), data);
    }
    run(fixture, refA, [/guard cache index stale: /, /guard cache invalid: /], "cached bytes changed");
    run(fixture, refA, [/guard cache index hit: /], "rebuilt");
    const other = path.join(directory, "other.wasm");
    fs.writeFileSync(other, b);
    run(other, refB, [/guard cache miss: /], "other input");
    fs.copyFileSync(indexOf(other), indexOf(fixture));
    run(fixture, refA, [/guard cache index stale: /, /guard cache hit: /], "another input's entry");
    run(fixture, refA, [/guard cache index hit: /], "index written again");
    const { atime, mtime } = fs.statSync(fixture);
    fs.writeFileSync(fixture, b);
    fs.utimesSync(fixture, atime, mtime);
    // The old index (or, where the timestamps are coarse, the same name with the old input's
    // SHA-256) does not serve the new input: this run takes the entry without the index and then
    // writes the index of the file as it is now.
    const rewritten = run(fixture, refB, [/guard cache hit: /], "rewritten in place");
    assert.doesNotMatch(rewritten.stderr, /guard cache index hit: /, "rewritten in place");
    assert.ok(fs.existsSync(indexOf(fixture)), "index of the rewritten file");
    run(fixture, refB, [/guard cache index hit: /], "rewritten in place, indexed");
    fs.writeFileSync(indexOf(fixture), "{");
    run(fixture, refB, [/guard cache index not used /, /guard cache hit: /], "index not JSON");
    const old = new Date(Date.now() - 86_400_000);
    for (let i = 0; i < 10; i++) {
      const file = path.join(cache, `index-1-${i}-1-1-1.json`);
      fs.writeFileSync(file, "{}");
      fs.utimesSync(file, old, old);
    }
    fs.writeFileSync(fixture, a);
    run(fixture, refA, [/guard cache hit: /], "pruned");
    assert.equal(indexes().length, 8);
    assert.ok(indexes().includes(path.basename(indexOf(fixture))));
  } finally {
    fs.rmSync(directory, { recursive: true, force: true });
  }
});

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:176-181
// The join of the test modules (spawner, reactorSpawner): wait until the thread count at address
// 0 is `spawns` (the instructions that push it), keeping the count it compares in the i32 local
// `counted`:
//   block { loop { counted = count; if (counted == spawns) break; memory.atomic.wait32(0, counted, -1) } }
// The wait expects the count that was compared, not a second load of it. With a second load, a
// thread that adds the last count between the two loads and notifies before the wait starts left
// the wait on a count that no thread changes again, with no notify to come: 20 of 22,000 runs of
// the guard cache index test's 2-thread command with 2 standby workers hung so until killed, and
// 0 of 22,000 with this form (2026-11-19, Node 24.21.0).
// `late` puts the compare and the wait apart until every thread has added its count, as when
// the threads end in that gap (spawner's `late`).
function awaitCount(spawns, counted, late = false) {
  const load = [...i32(0), 0xfe, 0x10, 2, 0];                                   // i32.atomic.load(0)
  const apart = late ? [0x03, 0x40, ...load, ...spawns, 0x47, 0x0d, 0, 0x0b] : []; // loop { if (count != spawns) again }
  return [0x02, 0x40, 0x03, 0x40, ...load, 0x22, counted, ...spawns, 0x46, 0x0d, 1, ...apart,
    ...i32(0), 0x20, counted, 0x42, 0x7f, 0xfe, 0x01, 2, 0, 0x1a, 0x0c, 0, 0x0b, 0x0b];
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:156-180
// A command that starts `spawns` threads (start_arg 1, 2, 4, ...; exit 90 when a spawn
// fails) and waits until every thread has added its start_arg and tid (awaitCount). It prints
// the thread count and 'a' + the tid sum and exits with the start_arg sum, so a lost,
// repeated or misdirected start changes stdout or the status. `bulk` adds a memory.fill
// and a memory.copy for the shared-memory guard. `late`: the threads do not notify, and the
// command waits only after every thread has added (awaitCount's `late`), so a join that waits
// for a count already reached never returns. The host options under test change when workers
// boot, never this output.
// A module on the shared memory with no instruction for the shared-memory guard.
function nothingToGuard() {
  return Buffer.from([
    0, 97, 115, 109, 1, 0, 0, 0,
    ...section(1, [1, 0x60, 0, 0]),
    ...section(2, vector([[...name("env"), ...name("memory"), 2, 3, 1, 4]])),
    ...section(3, [1, 0]),
    ...section(10, vector([body([])])),
  ]);
}

function spawner(spawns, { bulk = false, late = false } = {}) {
  const types = vector([
    [0x60, 1, 0x7f, 0],                          // proc_exit(i32)
    [0x60, 0, 0],                                // _start()
    [0x60, 1, 0x7f, 1, 0x7f],                    // thread-spawn(i32) -> i32
    [0x60, 2, 0x7f, 0x7f, 0],                    // wasi_thread_start(i32, i32)
    [0x60, 4, 0x7f, 0x7f, 0x7f, 0x7f, 1, 0x7f],  // fd_write(i32, i32, i32, i32) -> i32
  ]);
  const imports = [
    [...name("wasi_snapshot_preview1"), ...name("proc_exit"), 0, 0],
    [...name("env"), ...name("memory"), 2, 3, 1, ...uleb(16384)],
    [...name("wasi"), ...name("thread-spawn"), 0, 2],
    [...name("wasi_snapshot_preview1"), ...name("fd_write"), 0, 4],
  ];
  const load = (address) => [...i32(address), 0xfe, 0x10, 2, 0];                   // i32.atomic.load
  const add = (address, value) => [...i32(address), ...value, 0xfe, 0x1e, 2, 0, 0x1a]; // atomic add; drop
  const byte = (address, value) => [...i32(address), ...value, 0x3a, 0, 0];          // i32.store8
  const main = [];
  for (let i = 0; i < spawns; i++) {
    // if (thread-spawn(1 << i) < 1) proc_exit(90)
    main.push(...i32(1 << i), 0x10, 1, ...i32(1), 0x48, 0x04, 0x40, ...i32(90), 0x10, 0, 0x0b);
  }
  main.push(
    ...awaitCount(i32(spawns), 0, late),                                       // local 0 = counted
    ...byte(32, [...load(0), ...i32(48), 0x6a]), ...byte(33, [...load(8), ...i32(97), 0x6a]),
    ...byte(34, i32(10)),
    ...i32(16), ...i32(32), 0x36, 2, 0, ...i32(20), ...i32(3), 0x36, 2, 0,  // iovec {32, 3}
    ...i32(1), ...i32(16), ...i32(1), ...i32(24), 0x10, 2, 0x1a,              // fd_write(1, ...)
    ...(bulk ? [...i32(64), ...i32(0), ...i32(0), 0xfc, 11, 0,                // memory.fill
      ...i32(64), ...i32(72), ...i32(0), 0xfc, 10, 0, 0] : []),               // memory.copy
    ...load(4), 0x10, 0,                                                       // proc_exit(sum)
  );
  const thread = [...add(4, [0x20, 1]), ...add(8, [0x20, 0]), ...add(0, i32(1)),
    ...(late ? [] : [...i32(0), ...i32(1), 0xfe, 0x00, 2, 0, 0x1a])];           // notify(0, 1)
  return Buffer.from([
    0, 97, 115, 109, 1, 0, 0, 0,
    ...section(1, types),
    ...section(2, vector(imports)),
    ...section(3, vector([[1], [3]])),
    ...section(7, vector([[...name("memory"), 2, 0], [...name("_start"), 0, 3],
      [...name("wasi_thread_start"), 0, 4]])),
    ...section(10, vector([body(main, 1), body(thread)])),
  ]);
}

// The host's environment: no LOSAT_WASI_* of the caller, this file's guard cache, then
// `extra`, where `undefined` leaves a variable out.
function hostEnv(extra = {}) {
  const env = { ...process.env, NODE_NO_WARNINGS: "1" };
  for (const key of Object.keys(env)) {
    if (key.startsWith("LOSAT_WASI_") || key.startsWith("LOSAT_WASM_MEMORY_")) delete env[key];
  }
  const merged = { ...env, LOSAT_WASI_GUARD_CACHE: GUARD_CACHE, ...extra };
  return Object.fromEntries(Object.entries(merged).filter(([, value]) => value !== undefined));
}

// The command runner, or with `options` a driver that passes the test-only host options
// (fault, startTimeoutMs, rejectAt) through createThreadHost as check_wasi_fault.js does.
// `startDelayMs` waits that long between the host's creation and _start (its standby workers
// have booted and wait for their threads by then).
const DRIVER = `"use strict";
const { createThreadHost } = require(${JSON.stringify(path.join(__dirname, "wasi_thread_host.js"))});
(async () => {
  const [wasm, json, ...argv] = process.argv.slice(2);
  const { rejectAt, startDelayMs, ...options } = JSON.parse(json);
  if (rejectAt) options.rejectSpawn = attempt => attempt === rejectAt;
  const host = await createThreadHost(wasm, "threaded-command", argv, options);
  try {
    if (startDelayMs) await new Promise(resolve => setTimeout(resolve, startDelayMs));
    process.exitCode = host.start();
    await host.waitForWorkers();
  } finally { await host.close(); }
})().catch(err => { console.error(err); process.exitCode = 1; });
`;
function runThreaded(bytes, argv, env = {}, options = null) {
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-host-"));
  try {
    const fixture = path.join(directory, "command.wasm");
    assert.ok(WebAssembly.validate(bytes));
    fs.writeFileSync(fixture, bytes);
    return runFixture(fixture, argv, env, options, directory);
  } finally {
    fs.rmSync(directory, { recursive: true, force: true });
  }
}

// runThreaded for a module file that the caller keeps (`directory` receives the driver).
function runFixture(fixture, argv, env = {}, options = null, directory = path.dirname(fixture)) {
  let script = path.join(__dirname, "run_losat_wasi_threads.js");
  if (options) fs.writeFileSync(script = path.join(directory, "driver.js"), DRIVER);
  const result = spawnSync(process.execPath, [script, fixture, ...(options ? [JSON.stringify(options)] : []), ...argv], {
    env: hostEnv(env), encoding: "utf8", timeout: 20000, killSignal: "SIGKILL",
  });
  assert.ifError(result.error);
  return result;
}

const hostEvents = (stderr) => [...stderr.matchAll(/^\[losat-wasi-event\] (.+)$/gm)].map((m) => JSON.parse(m[1]));
const tidsOf = (events, type) => events.filter((e) => e.event === type).map((e) => e.tid).sort((a, b) => a - b);
const countOf = (events, type) => events.filter((e) => e.event === type).length;
const outcome = (result) => ({ status: result.status, signal: result.signal, stdout: result.stdout, stderr: result.stderr });

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-188
// The lifecycle events keep their meaning for the guest's threads; standby workers have
// their own events, and the unused ones are terminated at close.
function checkLifecycle(events, spawned, standby, label) {
  const tids = Array.from({ length: spawned }, (_, i) => i + 1);
  for (const type of ["spawn_attempt", "spawned", "ready", "exited"]) {
    assert.deepEqual(tidsOf(events, type), tids, `${label} ${type}`);
  }
  assert.ok(events.filter((e) => e.event === "exited").every((e) => e.code === 0), label);
  assert.equal(countOf(events, "spawn_rejected"), 0, label);
  assert.equal(countOf(events, "standby_spawned"), standby, label);
  assert.deepEqual(events.filter((e) => e.event === "spawned" && e.standby !== undefined).map((e) => e.tid),
    tids.slice(0, standby), label);
  assert.equal(countOf(events, "standby_unused"), Math.max(0, standby - spawned), label);
  assert.equal(countOf(events, "standby_exited"), Math.max(0, standby - spawned), label);
  if (standby && spawned) {
    assert.ok(events.findIndex((e) => e.event === "standby_spawned")
      < events.findIndex((e) => e.event === "spawn_attempt"), `${label}: standby boots before _start`);
  }
}

test("LOSAT_WASI_PRESPAWN keeps output and status with auto, fewer and more workers", () => {
  const bytes = spawner(3);
  const argv = ["-num_threads", "4"];
  const reference = runThreaded(bytes, argv, { LOSAT_WASI_PRESPAWN: "0" });
  assert.deepEqual(outcome(reference), { status: 7, signal: null, stdout: "3g\n", stderr: "" });
  for (const [prespawn, standby] of [["auto", 4], ["1", 1], ["5", 5], ["0", 0]]) {
    assert.deepEqual(outcome(runThreaded(bytes, argv, { LOSAT_WASI_PRESPAWN: prespawn })), outcome(reference), prespawn);
    const debugged = runThreaded(bytes, argv, { LOSAT_WASI_PRESPAWN: prespawn, LOSAT_WASI_THREADS_DEBUG: "1" });
    assert.equal(debugged.status, 7, debugged.stderr);
    assert.equal(debugged.stdout, reference.stdout);
    checkLifecycle(hostEvents(debugged.stderr), 3, standby, `PRESPAWN=${prespawn}`);
  }
});

test("LOSAT_WASI_PRESPAWN=auto reads -num_threads, and unused standby workers are reaped", () => {
  const bytes = spawner(0);
  for (const [argv, standby] of [[["-num_threads", "3"], 3], [["-num_threads=5"], 5], [["--num_threads", "2"], 2],
    [[], 0], [["-num_threads", "1"], 0], [["-num_threads", "2147483647"], 0], [["-num_threads", "x"], 0]]) {
    const result = runThreaded(bytes, argv, { LOSAT_WASI_PRESPAWN: "auto", LOSAT_WASI_THREADS_DEBUG: "1" });
    assert.equal(result.signal, null, result.stderr);
    assert.equal(result.status, 0, result.stderr);
    assert.equal(result.stdout, "0a\n");
    checkLifecycle(hostEvents(result.stderr), 0, standby, argv.join(" "));
  }
});

// A spawn that finds no standby worker left boots the next set of -num_threads workers together
// with `auto`, and takes its first; a number of workers still boots one new worker per spawn after them.
// N spawns at -num_threads N (the pool's N-1 and blastx's query reader) take the N booted ahead: no refill.
test("LOSAT_WASI_PRESPAWN=auto boots the next set together when its standby workers run out", () => {
  const argv = ["-num_threads", "3"];
  for (const [spawns, prespawn, standby, refills] of [[3, "auto", 3, []], [5, "auto", 6, [4]], [4, "auto", 6, [4]],
    [7, "auto", 9, [4, 7]], [5, "2", 2, []]]) {
    const label = `${spawns} spawns PRESPAWN=${prespawn}`;
    const reference = runThreaded(spawner(spawns), argv, { LOSAT_WASI_PRESPAWN: "0" });
    const result = runThreaded(spawner(spawns), argv, { LOSAT_WASI_PRESPAWN: prespawn, LOSAT_WASI_THREADS_DEBUG: "1" });
    assert.equal(result.status, reference.status, `${label}\n${result.stderr}`);
    assert.equal(result.stdout, reference.stdout, label);
    const events = hostEvents(result.stderr);
    checkLifecycle(events, spawns, standby, label);
    assert.deepEqual(events.filter((e) => e.event === "standby_refill").map((e) => [e.tid, e.count]),
      refills.map((tid) => [tid, 3]), label);
  }
});

test("invalid LOSAT_WASI_PRESPAWN values fail before the command starts", () => {
  for (const value of ["", "-1", "255", "two", "1.5"]) {
    const result = runThreaded(spawner(1), [], { LOSAT_WASI_PRESPAWN: value });
    assert.equal(result.status, 1, value);
    assert.equal(result.stdout, "", value);
    assert.match(result.stderr, /LOSAT_WASI_PRESPAWN must be auto or an integer from 0 to 254/, value);
  }
});

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:260-266
// Each test-only fault ends the command the same way with and without standby workers.
for (const [fault, message] of [
  ["startup-timeout", /timed out waiting for WASI thread 1 to start/],
  ["startup-error", /injected worker startup error/],
  ["trap", /injected worker trap/],
  ["abnormal-exit", /WASI worker 1 exited unexpectedly with code 23/],
]) {
  test(`fault ${fault} has the same result with LOSAT_WASI_PRESPAWN`, () => {
    // The last run starts the guest after its standby worker waits, so its spawn returns without
    // the start confirmation (startStandby): a `ready` event with `waiting: true` shows that path.
    for (const [env, startDelayMs] of [[{ LOSAT_WASI_PRESPAWN: "0" }], [{}], [{ LOSAT_WASI_PRESPAWN: "auto" }],
      [{ LOSAT_WASI_PRESPAWN: "3" }], [{}, 1500]]) {
      const noWait = startDelayMs && (fault === "trap" || fault === "abnormal-exit");
      const result = runThreaded(spawner(1), ["-num_threads", "2"], noWait ? { ...env, LOSAT_WASI_THREADS_DEBUG: "1" } : env,
        { fault, startTimeoutMs: 1000, startDelayMs });
      const label = `${fault} ${JSON.stringify(env)} ${startDelayMs ?? 0}`;
      assert.equal(result.signal, "SIGTERM", `${label}\n${result.stderr}`);
      assert.equal(result.stdout, "", label);
      assert.match(result.stderr, message, label);
      if (noWait) {
        assert.ok(hostEvents(result.stderr).some((e) => e.event === "ready" && e.waiting && e.tid === 1), label);
      }
    }
  });
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:171-174
// A spawn that takes a standby worker which already waits for its thread returns the tid without
// waiting for the start confirmation; the threads, the output and the lifecycle are the same.
test("a spawn returns at once when its standby worker waits, with the same threads and output", () => {
  const bytes = spawner(3);
  const argv = ["-num_threads", "4"];
  const reference = runThreaded(bytes, argv, { LOSAT_WASI_PRESPAWN: "0" });
  for (const startDelayMs of [3000, 0]) {
    const result = runThreaded(bytes, argv, { LOSAT_WASI_THREADS_DEBUG: "1" }, { startDelayMs });
    assert.equal(result.status, reference.status, result.stderr);
    assert.equal(result.stdout, reference.stdout);
    const events = hostEvents(result.stderr);
    checkLifecycle(events, 3, 4, `delay ${startDelayMs}`);
    // After 3 s the four standby workers wait, and the three spawns take three of them without a wait;
    // without the delay a spawn may still wait for one.
    if (startDelayMs) assert.deepEqual(events.filter((e) => e.event === "ready" && e.waiting).map((e) => e.tid), [1, 2, 3]);
  }
});

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:176-181
// The test modules' join (awaitCount) when every thread adds its count between the join's compare
// and its wait and notifies nobody (spawner's `late`): the wait sees a count other than the one
// compared and the join compares again. A wait that expected a second load of the count slept on
// the reached count until spawnSync's timeout. Both standby workers wait for their threads, so
// each spawn returns before its thread runs and the first compare comes before the threads' counts.
test("the test modules' join ends when the threads add their counts between its compare and its wait", () => {
  const result = runThreaded(spawner(2, { late: true }), ["-num_threads", "3"], { LOSAT_WASI_THREADS_DEBUG: "1" },
    { startDelayMs: 3000 });
  // 2 threads, tid sum 3 ('a' + 3), start_arg sum 1 + 2.
  assert.equal(result.status, 3, result.stderr);
  assert.equal(result.stdout, "2d\n");
  assert.deepEqual(hostEvents(result.stderr).filter((e) => e.event === "ready" && e.waiting).map((e) => e.tid), [1, 2]);
});

test("a rejected spawn has the same result with LOSAT_WASI_PRESPAWN", () => {
  const bytes = spawner(3);
  const argv = ["-num_threads", "4"];
  const reference = runThreaded(bytes, argv, { LOSAT_WASI_PRESPAWN: "0" }, { rejectAt: 2 });
  assert.deepEqual(outcome(reference), { status: 90, signal: null, stdout: "", stderr: "" });
  for (const [prespawn, standby] of [["auto", 4], ["1", 1]]) {
    assert.deepEqual(outcome(runThreaded(bytes, argv, { LOSAT_WASI_PRESPAWN: prespawn }, { rejectAt: 2 })),
      outcome(reference), prespawn);
    const result = runThreaded(bytes, argv, { LOSAT_WASI_PRESPAWN: prespawn, LOSAT_WASI_THREADS_DEBUG: "1" },
      { rejectAt: 2 });
    assert.equal(result.status, 90, result.stderr);
    const events = hostEvents(result.stderr);
    assert.deepEqual(tidsOf(events, "spawn_attempt"), [1, 2], prespawn);
    assert.deepEqual(tidsOf(events, "spawn_rejected"), [2], prespawn);
    for (const type of ["spawned", "ready", "exited"]) assert.deepEqual(tidsOf(events, type), [1], `${prespawn} ${type}`);
    assert.equal(countOf(events, "standby_spawned"), standby, prespawn);
    assert.equal(countOf(events, "standby_unused"), standby - 1, prespawn);
    assert.equal(countOf(events, "standby_exited"), standby - 1, prespawn);
  }
});

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3205-3222
// The guard cache returns exactly the guard's bytes, cold or warm, and rebuilds an entry
// whose bytes or sidecar do not check out.
test("LOSAT_WASI_GUARD_CACHE returns the guard's bytes and rebuilds a bad entry", () => {
  const { guardSharedMemory } = require("./wasi_shared_memory");
  const { guardSharedMemoryCached } = require("./wasi_thread_host");
  const sha256 = (data) => require("node:crypto").createHash("sha256").update(data).digest("hex");
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-guard-cache-"));
  const saved = process.env.LOSAT_WASI_GUARD_CACHE;
  try {
    const cache = process.env.LOSAT_WASI_GUARD_CACHE = path.join(directory, "cache");
    // Bulk and atomic instructions; atomic instructions only; nothing to guard.
    for (const [bytes, bulk] of [[spawner(1, { bulk: true }), [1, 1]], [spawner(1), [0, 0]], [nothingToGuard(), [0, 0]]]) {
      const expected = guardSharedMemory(bytes);
      assert.deepEqual([expected.fill, expected.copy], bulk);
      const guards = expected.fill + expected.copy + expected.grow + expected.atomic;
      assert.equal(expected.bytes.equals(bytes), guards === 0);
      const check = (state) => {
        const result = guardSharedMemoryCached(bytes);
        assert.equal(result.cache, state);
        assert.ok(result.bytes.equals(expected.bytes), state);
        assert.deepEqual([result.fill, result.copy, result.grow, result.atomic], [expected.fill, expected.copy, expected.grow, expected.atomic], state);
      };
      check("miss");
      check("hit");
      const files = fs.readdirSync(cache).filter((file) => file.includes(sha256(bytes))).sort();
      assert.equal(files.length, 2);
      const [sidecar, guarded] = files.map((file) => path.join(cache, file));
      assert.ok(fs.readFileSync(guarded).equals(expected.bytes));
      const record = JSON.parse(fs.readFileSync(sidecar, "utf8"));
      // A sidecar whose own SHA-256 matches its fields, so only the field checks reject it.
      const resealed = (changes) => {
        const { record_sha256: _, ...fields } = { ...record, ...changes };
        fs.writeFileSync(sidecar, JSON.stringify({ ...fields, record_sha256: sha256(JSON.stringify(fields)) }));
      };
      const corruptions = [
        () => { const data = fs.readFileSync(guarded); data[data.length - 1] ^= 1; fs.writeFileSync(guarded, data); },
        () => fs.truncateSync(guarded, 10),
        () => fs.writeFileSync(sidecar, "{"),
        () => fs.writeFileSync(sidecar, "null"),
        () => fs.writeFileSync(sidecar, JSON.stringify({ ...record, fill: record.fill + 1 })),
        () => fs.writeFileSync(sidecar, JSON.stringify({ ...record, copy: record.copy + 1 })),
        () => resealed({ fill: guards === 0 ? 1 : 0, copy: 0, atomic: 0 }),
        () => resealed({ atomic: -1 }),
        () => resealed({ fill: -1 }),
        () => resealed({ output_bytes: record.output_bytes + 1 }),
        () => resealed({ input_sha256: "0".repeat(64) }),
        () => resealed({ guard_version: "0".repeat(64) }),
        () => resealed({ format: 2 }),
      ];
      for (const corrupt of corruptions) {
        corrupt();
        check("invalid");
        check("hit");
      }
      fs.rmSync(guarded);
      check("miss");
      check("hit");
    }
    assert.deepEqual(fs.readdirSync(cache).filter((file) => file.endsWith(".tmp")), []);
  } finally {
    if (saved === undefined) delete process.env.LOSAT_WASI_GUARD_CACHE;
    else process.env.LOSAT_WASI_GUARD_CACHE = saved;
    fs.rmSync(directory, { recursive: true, force: true });
  }
});

test("LOSAT_WASI_GUARD_CACHE runs give the default host's output, cold and warm", () => {
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-guard-run-"));
  try {
    const bytes = spawner(2, { bulk: true });
    const reference = runThreaded(bytes, []);
    assert.deepEqual(outcome(reference), { status: 3, signal: null, stdout: "2d\n", stderr: "" });
    const env = (cache) => ({ LOSAT_WASI_GUARD_CACHE: path.join(directory, cache), LOSAT_WASI_PRESPAWN: "2" });
    assert.deepEqual(outcome(runThreaded(bytes, [], env("a"))), outcome(reference), "cold");
    assert.deepEqual(outcome(runThreaded(bytes, [], env("a"))), outcome(reference), "warm");
    for (const [cache, state] of [["b", "miss"], ["b", "hit"]]) {
      const result = runThreaded(bytes, [], { ...env(cache), LOSAT_WASI_THREADS_DEBUG: "1" });
      assert.equal(result.status, 3, result.stderr);
      assert.equal(result.stdout, reference.stdout);
      assert.match(result.stderr, new RegExp(`guard cache ${state}: `));
      assert.match(result.stderr, /shared-memory guards: 1 fills, 1 copies/);
    }
  } finally {
    fs.rmSync(directory, { recursive: true, force: true });
  }
});

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:156-180
// A threaded reactor whose `run(spawns)` export clears its counters, starts `spawns` threads
// (start_arg 1, 2, 4, ...; -1 when a spawn fails), waits until every thread has added its
// start_arg and tid, releases them, and returns the start_arg sum (the tid sum stays at
// address 8). The threads wait for the release, so the threads of one call run at the same
// time. Each call is one search of `spawns` + 1 threads; the API exports that the artifact
// check asks for are aliases of `_initialize` and are never called.
function reactorSpawner() {
  const types = vector([
    [0x60, 0, 0],                                // _initialize()
    [0x60, 1, 0x7f, 1, 0x7f],                    // thread-spawn(i32) -> i32
    [0x60, 2, 0x7f, 0x7f, 0],                    // wasi_thread_start(i32, i32)
  ]);
  const imports = [
    [...name("env"), ...name("memory"), 2, 3, 1, ...uleb(16384)],
    [...name("wasi"), ...name("thread-spawn"), 0, 1],
  ];
  const load = (address) => [...i32(address), 0xfe, 0x10, 2, 0];                   // i32.atomic.load
  const store = (address, value) => [...i32(address), ...value, 0xfe, 0x17, 2, 0];  // i32.atomic.store
  const add = (address, value) => [...i32(address), ...value, 0xfe, 0x1e, 2, 0, 0x1a]; // atomic add; drop
  const spawns = [0x20, 0], i = 1;                                 // locals: 0 spawns, 1 i, 2 counted
  const run = [...store(0, i32(0)), ...store(4, i32(0)), ...store(8, i32(0)), ...store(12, i32(0)),
    // block { loop { if (i >= spawns) break; if (thread-spawn(1 << i) < 1) return -1; i += 1 } }
    0x02, 0x40, 0x03, 0x40, 0x20, i, ...spawns, 0x4e, 0x0d, 1,
    ...i32(1), 0x20, i, 0x74, 0x10, 0, ...i32(1), 0x48, 0x04, 0x40, ...i32(-1), 0x0f, 0x0b,
    0x20, i, ...i32(1), 0x6a, 0x21, i, 0x0c, 0, 0x0b, 0x0b,
    ...awaitCount(spawns, 2),
    ...store(12, i32(1)), ...i32(12), ...spawns, 0xfe, 0x00, 2, 0, 0x1a,          // release; notify(12, spawns)
    ...load(4),
  ];
  const thread = [...add(4, [0x20, 1]), ...add(8, [0x20, 0]), ...add(0, i32(1)),
    ...i32(0), ...i32(1), 0xfe, 0x00, 2, 0, 0x1a,                              // notify(0, 1)
    // block { loop { if (released) break; memory.atomic.wait32(12, 0, -1) } }
    0x02, 0x40, 0x03, 0x40, ...load(12), ...i32(1), 0x46, 0x0d, 1,
    ...i32(12), ...i32(0), 0x42, 0x7f, 0xfe, 0x01, 2, 0, 0x1a, 0x0c, 0, 0x0b, 0x0b];
  const api = ["losat_web_run_pair", "losat_web_alloc", "losat_web_dealloc",
    "losat_web_result_ptr", "losat_web_result_len", "losat_web_error_ptr", "losat_web_error_len"];
  return Buffer.from([
    0, 97, 115, 109, 1, 0, 0, 0,
    ...section(1, types),
    ...section(2, vector(imports)),
    ...section(3, vector([[0], [1], [2]])),
    ...section(7, vector([[...name("memory"), 2, 0], [...name("_initialize"), 0, 1],
      ...api.map((alias) => [...name(alias), 0, 1]), [...name("run"), 0, 2],
      [...name("wasi_thread_start"), 0, 3]])),
    ...section(10, vector([body([]), body(run, 2), body(thread)])),
  ]);
}

// A reactor's calls get the same threads, in the same order, with recycled workers
// (LOSAT_WASI_RECYCLE, on by default) and without them. Recycled workers run the threads of
// later calls; a call that needs more threads than there are idle workers boots new ones
// instead of waiting for a worker whose thread runs (the threads of a call wait for each other).
test("a reactor's thread workers outlive their threads (LOSAT_WASI_RECYCLE)", async () => {
  const { createThreadHost } = require("./wasi_thread_host");
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-recycle-"));
  const saved = Object.fromEntries(["LOSAT_WASI_RECYCLE", "LOSAT_WASI_PRESPAWN"].map((key) => [key, process.env[key]]));
  try {
    const fixture = path.join(directory, "reactor.wasm");
    const bytes = reactorSpawner();
    assert.ok(WebAssembly.validate(bytes));
    fs.writeFileSync(fixture, bytes);
    delete process.env.LOSAT_WASI_PRESPAWN;
    for (const recycle of [undefined, "1", "0"]) {
      if (recycle === undefined) delete process.env.LOSAT_WASI_RECYCLE;
      else process.env.LOSAT_WASI_RECYCLE = recycle;
      const label = `LOSAT_WASI_RECYCLE=${recycle}`;
      const host = await createThreadHost(fixture, "threaded-reactor");
      try {
        // Threads per call, and the recycled workers each call takes: none in the first call, the
        // three of the first call (plus two new ones) for five threads, then two of the five.
        let next = 1;
        for (const [call, spawns, reusedCount] of [[0, 3, 0], [1, 5, 3], [2, 2, 2], [3, 5, 5]]) {
          assert.equal(host.instance.exports.run(spawns), 2 ** spawns - 1, `${label} call ${call}`);
          const events = await host.waitForWorkers();
          const tids = Array.from({ length: spawns }, (_, k) => next + k);
          next += spawns;
          assert.equal(new Int32Array(host.memory.buffer, 8, 1)[0], tids.reduce((a, b) => a + b), `${label} call ${call}`);
          for (const type of ["spawn_attempt", "spawned", "ready", "exited"]) {
            assert.deepEqual(tidsOf(events, type), tids, `${label} call ${call} ${type}`);
          }
          assert.ok(events.filter((e) => e.event === "exited").every((e) => e.code === 0), label);
          const reused = events.filter((e) => e.event === "spawned" && e.recycled !== undefined).length;
          assert.equal(reused, recycle === "0" ? 0 : reusedCount, `${label} call ${call} recycled`);
        }
      } finally { await host.close(); }
    }
    process.env.LOSAT_WASI_RECYCLE = "yes";
    await assert.rejects(createThreadHost(fixture, "threaded-reactor"), /LOSAT_WASI_RECYCLE must be 0 or 1/);
  } finally {
    for (const [key, value] of Object.entries(saved)) {
      if (value === undefined) delete process.env[key];
      else process.env[key] = value;
    }
    fs.rmSync(directory, { recursive: true, force: true });
  }
});

test("LOSAT_WASI_PRESPAWN is auto when unset and 0 boots no worker", () => {
  const bytes = spawner(3);
  const argv = ["-num_threads", "4"];
  for (const [env, standby] of [[{}, 4], [{ LOSAT_WASI_PRESPAWN: "0" }, 0]]) {
    const result = runThreaded(bytes, argv, { ...env, LOSAT_WASI_THREADS_DEBUG: "1" });
    assert.equal(result.status, 7, result.stderr);
    assert.equal(result.stdout, "3g\n");
    checkLifecycle(hostEvents(result.stderr), 3, standby, JSON.stringify(env));
  }
});

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbatlas.cpp:114-127
// A command whose main thread opens `file` (path_open on the preopened "/") and whose one
// thread reads up to 64 bytes of it with that descriptor (fd_read); the main thread waits,
// writes what the thread read to standard output and exits with the thread's errno.
function descriptorReader(file) {
  const types = vector([
    [0x60, 1, 0x7f, 0],                          // proc_exit(i32)
    [0x60, 0, 0],                                // _start()
    [0x60, 1, 0x7f, 1, 0x7f],                    // thread-spawn(i32) -> i32
    [0x60, 2, 0x7f, 0x7f, 0],                    // wasi_thread_start(i32, i32)
    [0x60, 4, 0x7f, 0x7f, 0x7f, 0x7f, 1, 0x7f],  // fd_write / fd_read(i32, i32, i32, i32) -> i32
    // path_open(fd, dirflags, path, path_len, oflags, rights_base, rights_inheriting, fdflags, fd_out) -> i32
    [0x60, 9, 0x7f, 0x7f, 0x7f, 0x7f, 0x7f, 0x7e, 0x7e, 0x7f, 0x7f, 1, 0x7f],
  ]);
  const imports = [
    [...name("wasi_snapshot_preview1"), ...name("proc_exit"), 0, 0],
    [...name("env"), ...name("memory"), 2, 3, 1, ...uleb(16384)],
    [...name("wasi"), ...name("thread-spawn"), 0, 2],
    [...name("wasi_snapshot_preview1"), ...name("fd_write"), 0, 4],
    [...name("wasi_snapshot_preview1"), ...name("path_open"), 0, 5],
    [...name("wasi_snapshot_preview1"), ...name("fd_read"), 0, 4],
  ];
  const load = (address) => [...i32(address), 0x28, 2, 0];                          // i32.load
  const store = (address, value) => [...i32(address), ...value, 0x36, 2, 0];         // i32.store
  const pathBytes = Buffer.from(file);
  // 0: thread done, 4: its errno, 8: the descriptor, 16: read iovec, 24: bytes read,
  // 32: write iovec, 40: bytes written, 64: the path, 256: the bytes.
  const main = [...pathBytes].flatMap((value, i) => [...i32(64 + i), ...i32(value), 0x3a, 0, 0]);
  main.push(
    // if (path_open(3, 0, 64, len, 0, FD_READ, 0, 0, 8) != 0) proc_exit(100)
    ...i32(3), ...i32(0), ...i32(64), ...i32(pathBytes.length), ...i32(0), 0x42, 2, 0x42, 0, ...i32(0), ...i32(8),
    0x10, 3, 0x04, 0x40, ...i32(100), 0x10, 0, 0x0b,
    // if (thread-spawn(0) < 1) proc_exit(90)
    ...i32(0), 0x10, 1, ...i32(1), 0x48, 0x04, 0x40, ...i32(90), 0x10, 0, 0x0b,
    // block { loop { if (done) break; memory.atomic.wait32(0, 0, -1) } }
    0x02, 0x40, 0x03, 0x40, ...i32(0), 0xfe, 0x10, 2, 0, 0x0d, 1,
    ...i32(0), ...i32(0), 0x42, 0x7f, 0xfe, 0x01, 2, 0, 0x1a, 0x0c, 0, 0x0b, 0x0b,
    ...store(32, i32(256)), ...store(36, load(24)),
    ...i32(1), ...i32(32), ...i32(1), ...i32(40), 0x10, 2, 0x1a,               // fd_write(1, ...)
    ...load(4), 0x10, 0,                                                         // proc_exit(errno)
  );
  const thread = [...store(16, i32(256)), ...store(20, i32(64)),
    ...i32(4), ...load(8), ...i32(16), ...i32(1), ...i32(24), 0x10, 4, 0x36, 2, 0, // errno = fd_read(fd, ...)
    ...i32(0), ...i32(1), 0xfe, 0x17, 2, 0,                                       // done (atomic store)
    ...i32(0), ...i32(1), 0xfe, 0x00, 2, 0, 0x1a];                               // notify(0, 1)
  return Buffer.from([
    0, 97, 115, 109, 1, 0, 0, 0,
    ...section(1, types),
    ...section(2, vector(imports)),
    ...section(3, vector([[1], [3]])),
    ...section(7, vector([[...name("memory"), 2, 0], [...name("_start"), 0, 5],
      [...name("wasi_thread_start"), 0, 6]])),
    ...section(10, vector([body(main), body(thread)])),
  ]);
}

// The table's descriptors belong to the table (threadWorkerOptions in wasi_thread_host.js): a thread
// worker's exit leaves alone a descriptor that the worker opened and another thread closed, whose
// number the process has given out again (2026-11-22: Node aborted when a worker's exit closed the
// event loop of another worker under that number).
test("a thread worker's exit leaves the number of a descriptor that it opened and another thread closed", async () => {
  const { Worker } = require("node:worker_threads");
  const { once } = require("node:events");
  const { threadWorkerOptions } = require("./wasi_thread_host");
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-worker-fds-"));
  try {
    const first = path.join(directory, "first.txt"), second = path.join(directory, "second.txt");
    fs.writeFileSync(first, "first");
    fs.writeFileSync(second, "second");
    const worker = new Worker(`
      const { parentPort, workerData } = require("node:worker_threads");
      parentPort.postMessage(require("node:fs").openSync(workerData, "r"));
      parentPort.once("message", () => parentPort.close());`, { ...threadWorkerOptions(first), eval: true });
    const [opened] = await once(worker, "message");
    fs.closeSync(opened);
    // The process gives out the lowest free number: open until it gives this one again.
    const held = [];
    while (held.length < 64 && held.at(-1) !== opened) held.push(fs.openSync(second, "r"));
    for (const descriptor of held.slice(0, -1)) fs.closeSync(descriptor);
    assert.equal(held.at(-1), opened, "the number came back");
    const exited = once(worker, "exit");
    worker.postMessage("exit");
    await exited;
    const read = Buffer.alloc(16);
    assert.equal(read.toString("latin1", 0, fs.readSync(opened, read, 0, 16, 0)), "second");
    fs.closeSync(opened);
  } finally {
    fs.rmSync(directory, { recursive: true, force: true });
  }
});

test("a descriptor that the main thread opened reads on a thread worker (-num_threads 2)", () => {
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-descriptor-"));
  try {
    const file = path.join(directory, "data.txt");
    fs.writeFileSync(file, "read on another thread\n");
    const bytes = descriptorReader(path.relative("/", file));
    for (const env of [{}, { LOSAT_WASI_PRESPAWN: "0" }]) {
      const result = runThreaded(bytes, ["-num_threads", "2"], env);
      assert.deepEqual(outcome(result), { status: 0, signal: null, stdout: "read on another thread\n", stderr: "" },
        JSON.stringify(env));
    }
  } finally {
    fs.rmSync(directory, { recursive: true, force: true });
  }
});

// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:259-261
// A command whose one thread reads its input (fd_read of standard input, or with `file` of that
// name opened on the preopened "/", such as "dev/stdin") and is not joined, as blastx's query
// reader at -num_threads 2 and more (LOSAT/src/algorithm/blastx/read_ahead.rs), and whose main
// thread, once the thread says it reads, writes `text` and exits with `status` (proc_exit): the
// run ends while the thread may wait in its read.
function endWhileReading(text, status, file = null) {
  const types = vector([
    [0x60, 1, 0x7f, 0],                          // proc_exit(i32)
    [0x60, 0, 0],                                // _start()
    [0x60, 1, 0x7f, 1, 0x7f],                    // thread-spawn(i32) -> i32
    [0x60, 2, 0x7f, 0x7f, 0],                    // wasi_thread_start(i32, i32)
    [0x60, 4, 0x7f, 0x7f, 0x7f, 0x7f, 1, 0x7f],  // fd_write / fd_read(i32, i32, i32, i32) -> i32
    // path_open(fd, dirflags, path, path_len, oflags, rights_base, rights_inheriting, fdflags, fd_out) -> i32
    [0x60, 9, 0x7f, 0x7f, 0x7f, 0x7f, 0x7f, 0x7e, 0x7e, 0x7f, 0x7f, 1, 0x7f],
  ]);
  const imports = [
    [...name("wasi_snapshot_preview1"), ...name("proc_exit"), 0, 0],
    [...name("env"), ...name("memory"), 2, 3, 1, ...uleb(16384)],
    [...name("wasi"), ...name("thread-spawn"), 0, 2],
    [...name("wasi_snapshot_preview1"), ...name("fd_write"), 0, 4],
    [...name("wasi_snapshot_preview1"), ...name("path_open"), 0, 5],
    [...name("wasi_snapshot_preview1"), ...name("fd_read"), 0, 4],
  ];
  const load = (address) => [...i32(address), 0x28, 2, 0];                          // i32.load
  const store = (address, value) => [...i32(address), ...value, 0x36, 2, 0];         // i32.store
  const bytesAt = (address, bytes) => [...bytes].flatMap((value, i) => [...i32(address + i), ...i32(value), 0x3a, 0, 0]);
  const pathBytes = Buffer.from(file ?? ""), textBytes = Buffer.from(text);
  // 0: the thread reads, 8: the descriptor (0: standard input), 16: read iovec, 24: bytes read,
  // 32: write iovec, 40: bytes written, 64: the path, 256: the text, 512: the bytes read.
  const main = file === null ? [] : [...bytesAt(64, pathBytes),
    // if (path_open(3, SYMLINK_FOLLOW, 64, len, 0, FD_READ, 0, 0, 8) != 0) proc_exit(100), as Rust's
    // std opens a file (/dev/stdin is a link)
    ...i32(3), ...i32(1), ...i32(64), ...i32(pathBytes.length), ...i32(0), 0x42, 2, 0x42, 0, ...i32(0), ...i32(8),
    0x10, 3, 0x04, 0x40, ...i32(100), 0x10, 0, 0x0b];
  main.push(
    // if (thread-spawn(0) < 1) proc_exit(90)
    ...i32(0), 0x10, 1, ...i32(1), 0x48, 0x04, 0x40, ...i32(90), 0x10, 0, 0x0b,
    // block { loop { if (reads) break; memory.atomic.wait32(0, 0, -1) } }
    0x02, 0x40, 0x03, 0x40, ...i32(0), 0xfe, 0x10, 2, 0, 0x0d, 1,
    ...i32(0), ...i32(0), 0x42, 0x7f, 0xfe, 0x01, 2, 0, 0x1a, 0x0c, 0, 0x0b, 0x0b,
    ...bytesAt(256, textBytes), ...store(32, i32(256)), ...store(36, i32(textBytes.length)),
    ...i32(1), ...i32(32), ...i32(1), ...i32(40), 0x10, 2, 0x1a,               // fd_write(1, ...)
    ...i32(status), 0x10, 0,                                                     // proc_exit(status)
  );
  const thread = [
    ...i32(0), ...i32(1), 0xfe, 0x17, 2, 0,                                       // reads (atomic store)
    ...i32(0), ...i32(1), 0xfe, 0x00, 2, 0, 0x1a,                                // notify(0, 1)
    ...store(16, i32(512)), ...store(20, i32(64)),
    ...load(8), ...i32(16), ...i32(1), ...i32(24), 0x10, 4, 0x1a];             // fd_read(fd, ...)
  return Buffer.from([
    0, 97, 115, 109, 1, 0, 0, 0,
    ...section(1, types),
    ...section(2, vector(imports)),
    ...section(3, vector([[1], [3]])),
    ...section(7, vector([[...name("memory"), 2, 0], [...name("_start"), 0, 5],
      [...name("wasi_thread_start"), 0, 6]])),
    ...section(10, vector([body(main), body(thread)])),
  ]);
}

// The threaded command with a standard input that stays open (a FIFO that this test holds open for
// reading and writing and never writes: a read of it waits, as of a pipe whose writer waits), until
// it exits or `limitMs` passes (then killed); the seconds to its exit. (A spawn's "pipe" is a socket
// on Unix, which /dev/stdin cannot open.)
async function runWithStdinOpen(bytes, argv, env, limitMs) {
  const { spawn } = require("node:child_process");
  const { once } = require("node:events");
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-stdin-"));
  let input = -1;
  try {
    const fixture = path.join(directory, "command.wasm"), fifo = path.join(directory, "stdin");
    assert.ok(WebAssembly.validate(bytes));
    fs.writeFileSync(fixture, bytes);
    const made = spawnSync("mkfifo", [fifo], { encoding: "utf8" });
    assert.ifError(made.error);
    assert.equal(made.status, 0, made.stderr);
    input = fs.openSync(fifo, fs.constants.O_RDWR);
    const started = process.hrtime.bigint();
    const child = spawn(process.execPath, [path.join(__dirname, "run_losat_wasi_threads.js"), fixture, ...argv], {
      env: hostEnv(env), stdio: [input, "pipe", "pipe"],
    });
    let stdout = "", stderr = "";
    child.stdout.setEncoding("utf8").on("data", (chunk) => { stdout += chunk; });
    child.stderr.setEncoding("utf8").on("data", (chunk) => { stderr += chunk; });
    // Taken before the exit: either may close first.
    const read = Promise.all([once(child.stdout, "close"), once(child.stderr, "close")]);
    const timer = setTimeout(() => child.kill("SIGKILL"), limitMs);
    const [status, signal] = await once(child, "exit");
    const seconds = Number(process.hrtime.bigint() - started) / 1e9;
    clearTimeout(timer);
    await read;
    return { status, signal, stdout, stderr, seconds };
  } finally {
    if (input >= 0) fs.closeSync(input);
    fs.rmSync(directory, { recursive: true, force: true });
  }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:259-261
// The native process's exit ends a thread that waits in read() on an open pipe; so does the
// threaded command's end (wasi_thread_host.js waitForWorkers): the run's status and bytes at once,
// not after the host's 30 s wait for its workers (exit 1), with the read's thread not waited for
// (an `in_read` record in place of its `exited` one).
test("a run that ends while its thread waits in a read of an open standard input exits with its status (-num_threads 2)",
  { skip: process.platform === "win32" && "needs a FIFO" }, async () => {
  for (const file of [null, "dev/stdin"]) {
    const bytes = endWhileReading("the run ends\n", 6, file);
    for (const env of [{}, { LOSAT_WASI_PRESPAWN: "0" }, { LOSAT_WASI_THREADS_DEBUG: "1" }]) {
      const label = `${file ?? "fd 0"} ${JSON.stringify(env)}`;
      const result = await runWithStdinOpen(bytes, ["-num_threads", "2"], env, 40000);
      assert.equal(result.signal, null, `${label}: ${result.stderr}`);
      assert.equal(result.status, 6, `${label}: ${result.stderr}`);
      assert.equal(result.stdout, "the run ends\n", label);
      // Below the old host's 30 s wait for its workers, with room for a loaded machine.
      assert.ok(result.seconds < 25, `${label}: ${result.seconds} s`);
      if (env.LOSAT_WASI_THREADS_DEBUG) {
        const events = hostEvents(result.stderr);
        assert.deepEqual(tidsOf(events, "in_read"), [1], label);
        assert.deepEqual(tidsOf(events, "exited"), [], label);
      } else {
        assert.equal(result.stderr, "", label);
      }
    }
  }
});

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:225-228
// A command whose main thread creates `file` (path_open on the preopened "/" with create and
// truncate, for writing) and writes "main\n" to it, whose one thread writes "thread\n" with that
// descriptor (fd_write), and whose main thread then writes "main again\n", closes it and exits with
// the thread's errno: a write from a thread other than the one that opened -out.
function descriptorWriter(file) {
  const types = vector([
    [0x60, 1, 0x7f, 0],                          // proc_exit(i32)
    [0x60, 0, 0],                                // _start()
    [0x60, 1, 0x7f, 1, 0x7f],                    // thread-spawn(i32) -> i32, fd_close(i32) -> i32
    [0x60, 2, 0x7f, 0x7f, 0],                    // wasi_thread_start(i32, i32)
    [0x60, 4, 0x7f, 0x7f, 0x7f, 0x7f, 1, 0x7f],  // fd_write(i32, i32, i32, i32) -> i32
    // path_open(fd, dirflags, path, path_len, oflags, rights_base, rights_inheriting, fdflags, fd_out) -> i32
    [0x60, 9, 0x7f, 0x7f, 0x7f, 0x7f, 0x7f, 0x7e, 0x7e, 0x7f, 0x7f, 1, 0x7f],
  ]);
  const imports = [
    [...name("wasi_snapshot_preview1"), ...name("proc_exit"), 0, 0],
    [...name("env"), ...name("memory"), 2, 3, 1, ...uleb(16384)],
    [...name("wasi"), ...name("thread-spawn"), 0, 2],
    [...name("wasi_snapshot_preview1"), ...name("fd_write"), 0, 4],
    [...name("wasi_snapshot_preview1"), ...name("path_open"), 0, 5],
    [...name("wasi_snapshot_preview1"), ...name("fd_close"), 0, 2],
  ];
  const load = (address) => [...i32(address), 0x28, 2, 0];                          // i32.load
  const store = (address, value) => [...i32(address), ...value, 0x36, 2, 0];         // i32.store
  const bytes = (address, text) => [...Buffer.from(text)].flatMap((value, i) => [...i32(address + i), ...i32(value), 0x3a, 0, 0]);
  // fd_write(fd, iovec, 1, nwritten) of `length` bytes at `address` -> errno
  const write = (iovec, address, length, nwritten) => [...store(iovec, i32(address)), ...store(iovec + 4, i32(length)),
    ...load(8), ...i32(iovec), ...i32(1), ...i32(nwritten), 0x10, 2];
  const exitIf = (code) => [0x04, 0x40, ...i32(code), 0x10, 0, 0x0b];             // if (errno) proc_exit(code)
  const pathBytes = Buffer.from(file);
  // 0: thread done, 4: its errno, 8: the descriptor, 16/32/48: iovecs, 24/40: bytes written,
  // 64: the path, 256/272/288: the texts.
  const main = [...bytes(64, file), ...bytes(256, "main\n"), ...bytes(272, "thread\n"), ...bytes(288, "main again\n")];
  main.push(
    // if (path_open(3, 0, 64, len, CREAT | TRUNC, FD_WRITE, 0, 0, 8) != 0) proc_exit(100)
    ...i32(3), ...i32(0), ...i32(64), ...i32(pathBytes.length), ...i32(9), 0x42, 0xc0, 0, 0x42, 0, ...i32(0), ...i32(8),
    0x10, 3, ...exitIf(100),
    ...write(16, 256, 5, 24), ...exitIf(101),
    // if (thread-spawn(0) < 1) proc_exit(90)
    ...i32(0), 0x10, 1, ...i32(1), 0x48, 0x04, 0x40, ...i32(90), 0x10, 0, 0x0b,
    // block { loop { if (done) break; memory.atomic.wait32(0, 0, -1) } }
    0x02, 0x40, 0x03, 0x40, ...i32(0), 0xfe, 0x10, 2, 0, 0x0d, 1,
    ...i32(0), ...i32(0), 0x42, 0x7f, 0xfe, 0x01, 2, 0, 0x1a, 0x0c, 0, 0x0b, 0x0b,
    ...write(48, 288, 11, 24), ...exitIf(102),
    ...load(8), 0x10, 4, ...exitIf(103),                                         // if (fd_close(fd)) proc_exit(103)
    ...load(4), 0x10, 0,                                                         // proc_exit(errno)
  );
  const thread = [...i32(4), ...write(32, 272, 7, 40), 0x36, 2, 0,              // errno = fd_write(fd, ...)
    ...i32(0), ...i32(1), 0xfe, 0x17, 2, 0,                                       // done (atomic store)
    ...i32(0), ...i32(1), 0xfe, 0x00, 2, 0, 0x1a];                               // notify(0, 1)
  return Buffer.from([
    0, 97, 115, 109, 1, 0, 0, 0,
    ...section(1, types),
    ...section(2, vector(imports)),
    ...section(3, vector([[1], [3]])),
    ...section(7, vector([[...name("memory"), 2, 0], [...name("_start"), 0, 5],
      [...name("wasi_thread_start"), 0, 6]])),
    ...section(10, vector([body(main), body(thread)])),
  ]);
}

test("a file that the main thread created is written on a thread worker (-num_threads 2)", () => {
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-writer-"));
  try {
    for (const env of [{}, { LOSAT_WASI_PRESPAWN: "0" }]) {
      const file = path.join(directory, `out-${Object.keys(env).length}.txt`);
      const result = runThreaded(descriptorWriter(path.relative("/", file)), ["-num_threads", "2"], env);
      assert.deepEqual(outcome(result), { status: 0, signal: null, stdout: "", stderr: "" }, JSON.stringify(env));
      assert.equal(fs.readFileSync(file, "utf8"), "main\nthread\nmain again\n", JSON.stringify(env));
    }
  } finally {
    fs.rmSync(directory, { recursive: true, force: true });
  }
});

// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:727-729
// The hosts' table of files (wasi_files.js, the comment above SHARED_FD_BASE) writes a
// regular file at the OS's offset, as native write() does, until the guest seeks or reads it, and
// at the table's position from then on. Another write to the same open file (as the descriptor 1
// that macOS's /dev/stdout duplicates) moves the OS's offset, here through the table's descriptor.
test("the table of files writes at the OS's offset until a seek or a read, then at its own position", () => {
  const { sharedFileTable, sharedFileImports } = require("./wasi_files");
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-table-"));
  try {
    const file = path.join(directory, "out.txt");
    const memory = new WebAssembly.Memory({ initial: 1 });
    const local = Object.fromEntries(["path_open", "fd_write", "fd_read", "fd_seek", "fd_close"].map(name => [name, () => 52]));
    const table = sharedFileTable(), wasi = sharedFileImports(table, memory, local), bytes = new Uint8Array(memory.buffer);
    const name = Buffer.from(path.relative("/", file));
    bytes.set(name, 64);
    // path_open(3, follow, 64, len, CREAT | TRUNC, FD_READ | FD_SEEK | FD_WRITE, 0, 0, 8)
    assert.equal(wasi.path_open(3, 1, 64, name.length, 9, (1n << 1n) | (1n << 2n) | (1n << 6n), 0n, 0, 8), 0);
    const fd = new DataView(memory.buffer).getUint32(8, true), descriptor = new Int32Array(table, 0, 1024).find(d => d >= 0);
    const write = (text) => {
      bytes.set(Buffer.from(text), 256);
      new DataView(memory.buffer).setUint32(16, 256, true);
      new DataView(memory.buffer).setUint32(20, text.length, true);
      assert.equal(wasi.fd_write(fd, 16, 1, 24), 0);
    };
    write("abc");
    fs.writeSync(descriptor, "zz");                        // the OS's offset moves to 5
    write("Q");                                            // at the OS's offset
    assert.equal(fs.readFileSync(file, "utf8"), "abczzQ");
    assert.equal(wasi.fd_seek(fd, 1n, 0, 32), 0);         // from here on at the table's position
    write("X");
    assert.equal(wasi.fd_seek(fd, 0n, 2, 32), 0);
    write("d");
    assert.equal(fs.readFileSync(file, "utf8"), "aXczzQd");
    assert.equal(wasi.fd_seek(fd, 0n, 0, 32), 0);
    new DataView(memory.buffer).setUint32(16, 512, true);
    new DataView(memory.buffer).setUint32(20, 2, true);
    assert.equal(wasi.fd_read(fd, 16, 1, 24), 0);
    assert.equal(Buffer.from(bytes.subarray(512, 514)).toString(), "aX");
    write("Y");
    assert.equal(wasi.fd_close(fd), 0);
    assert.equal(fs.readFileSync(file, "utf8"), "aXYzzQd");
  } finally {
    fs.rmSync(directory, { recursive: true, force: true });
  }
});

// A LOSAT Web reactor's run directory, preopened as "." (wasi_thread_worker.js createWasi; line WQA
// D12a, 2026-11-20): the table opens a name in that directory, and leaves a path out of it (`..`)
// to the thread's own uvwasi, which refuses it.
test("the table of files opens names in the run directory of a reactor and leaves `..` to uvwasi", () => {
  const { sharedFileTable, sharedFileImports } = require("./wasi_files");
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), "losat-wasi-run-"));
  try {
    fs.writeFileSync(path.join(directory, "db.pin"), "pin");
    const memory = new WebAssembly.Memory({ initial: 1 });
    const local = Object.fromEntries(["path_open", "fd_read", "fd_close"].map(name => [name, () => 76]));
    const wasi = sharedFileImports(sharedFileTable(), memory, local, directory), bytes = new Uint8Array(memory.buffer);
    const open = (name) => {
      bytes.set(Buffer.from(name), 64);
      // path_open(3, follow, 64, len, 0, FD_READ, 0, 0, 8)
      return wasi.path_open(3, 1, 64, name.length, 0, 1n << 1n, 0n, 0, 8);
    };
    assert.equal(open("db.pin"), 0);
    const fd = new DataView(memory.buffer).getUint32(8, true);
    new DataView(memory.buffer).setUint32(16, 512, true);
    new DataView(memory.buffer).setUint32(20, 3, true);
    assert.equal(wasi.fd_read(fd, 16, 1, 24), 0);
    assert.equal(Buffer.from(bytes.subarray(512, 515)).toString(), "pin");
    assert.equal(wasi.fd_close(fd), 0);
    assert.equal(open(`../${path.basename(directory)}/db.pin`), 76);
  } finally {
    fs.rmSync(directory, { recursive: true, force: true });
  }
});
