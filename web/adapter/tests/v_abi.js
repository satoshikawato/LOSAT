"use strict";
// V-ABI (plan §6.2): runs the two adapter reactors under Node through ABI v2
// (docs/web/abi_v2.md) and compares every output format with the native CLI of the same
// commit run for that format alone, by SHA-256. The standard error of the CLI is
// compared with stream 3, and the HSP records (stream 1) are checked against the
// outfmt 6 rows and outfmt 0 sections they point to.
//
// One subject is registered once per program and reused by consecutive runs with other
// queries and options (plan §4.6). The serial reactor runs with 1 thread, the threaded
// reactor with 1, 2 and 4 (the host appends -num_threads, docs/web/abi_v2.md §7). A search whose
// *start* JSON says `register_inputs` (-parse_deflines) reads its query and subject together for
// each run's argv (`losat_web2_register_inputs`, abi_v2.md §4; line WQA's sweep, D7, 2026-11-19),
// and the IDs that its *inputs* answer shows for the records (stream 16, `recordAnswer`) are the first two columns of
// outfmt 6.
//
// The searches come from web/adapter/tools/v_abi_cases.py; where a frozen SHA-256
// exists (Gate A, the Stage G matrix, NCBI's fixtures) the output must match it as well, for a
// search with `"frozen_prefix"` after the frozen path prefix is put back (`toFrozen`): every search
// runs, the results are written (`--out`), and one that differs then ends the process with status 1. A
// search marked `"expect": "failure"` must fail in the CLI's run of the argv's own -outfmt (its
// `"outfmt"`, else outfmt 0) and in the ABI with the same error, and stream 3 then the error must
// be that run's standard error, byte for byte (abi_v2.md §5, §7; line WQA's sweep, D3 review,
// 2026-11-19). The CLI's runs of the other formats may complete: in a run of two searches
// (`-num_descriptions`, `-num_alignments`) the outcome is that of the argv's own search, and the
// other writes formats that the argv does not ask for (§7). A search that completes completes in
// the CLI's run of its own -outfmt, and the CLI's runs of its other formats may fail, whose streams
// are then empty (the run discards them, stream 9); its stream 3 is the CLI's standard error for
// the argv followed by what the other formats' standard error adds (§5, `nativeOutputs`; line
// WQA's sweep, D3 review r2, 2026-11-19). A search with `"outfmt"` 0, 6 or 7 alone runs with that
// -outfmt, which is one of the program's formats; one with another `"outfmt"` (a format besides
// 0, 6 and 7, or 6 or 7 with fields) runs
// with that -outfmt: its output, stream 4, is compared with the CLI's run of the same argv,
// whose standard error then starts stream 3 (abi_v2.md §5, §7); SAM's (`"sam": true`) without the
// CL tag of its @PG line, where each writes its own command line. The output of outfmt 13 and 14
// (`"files": true`) is a ZIP archive, whose entries are compared with the files of the CLI's run
// with `-out results`: the side files `results_<n>.json|xml`, and the master file as
// `results.json|xml`.
//
// A format whose CLI run fails in a run that completes (a format that fails alone, abi_v2.md §7)
// gets no stream, stream 3 adds its error after the warnings (`nativeOutputs`; the adapter writes a
// refusal of a format that failed alone), and the run's signals of stream 9 name it, with the place
// of its error, which holds it (abi_v2.md §5). A search's `"outfmt"` may be 6 or 7 (the argv's own
// format then is that stream, and no stream 4 is written). Every run that succeeds says once where its messages go
// (stream 10): stream 3 without -logfile (line WQA's sweep, D7, 2026-11-20).
//
// A BLASTN search with `-window_masker_db` names a counts file: the host registers that file under
// the argv's value (`file_begin`, `file_chunk`, `file_end`; abi_v2.md §4) before the run, and keeps
// it for the next searches that name it, as the application keeps one (abi_v2.md §6); a value that
// is not a regular file is not registered, which the run reports as the CLI reports a file it
// cannot open. A search with `"window_masker_path"` (BLASTN `-window_masker_taxid`) runs the CLI
// with that WINDOW_MASKER_PATH, and the host registers the directory's counts files under LOSAT
// Web's directory (`registerTaxidCounts`).
//
// A search with `"database"` (`-db`) has no subject: the run takes subject handle 0 and the engine opens
// the database and the lists of its filters by the argv's names in the run's working directory, which
// the host preopens as `/work`, the reactor's current directory (abi_v2.md §3): the search's directory, as
// the CLI runs there (line WQA D12a, 2026-11-20). Each engine runs it on an instance whose `/work` is that
// directory; the threaded engine's
// threads share the table of the files it opens (LOSAT/tests/wasi_files.js), as the browser host's
// threads share theirs (web/packages/losat/src/infra/reactor/run-directory.ts). A search with `"run_directory"`
// (BLASTN `-filtering_db` with `-subject`, line RG item D4) has a subject as every search has and runs on the
// instance of its directory too, where the engine opens the repeat database by the option's name; its subject
// handle is held and released on that instance.
//
// The words with which the command line prints its help or its version (`checkPrints`; line WQA's D14, 2026-11-20) run
// for every program and word with the host's -num_threads: *start* says what the run prints, `validate` accepts the argv,
// and `run`, given no inputs (handles 0), writes the CLI's standard output on stream 11 and its standard error on stream
// 3, and no output format; the words around them, the registry file and the file of -logfile as the CLI reads them.
//
// A search with `"tool"` is a run of a tool of the command line (`losat windowmasker <argv>`; line NP WW3a, 2026-11-22):
// `"run"` calls `losat_web2_tool` on an instance whose `/work` is a folder of the search's `"files"`, and runs the
// native CLI in another folder of the same files with the standard input at the null device; the exit status
// (stream 2, `status`), the standard output (stream 11), the standard error (stream 3) and every file the run wrote
// (the frames of stream 12, abi_v2.md §5, by name) are compared with the CLI's, and the folder of the CLI's run has no
// file besides those that the frames name; a run of `"expect": "refusal"` is LOSAT's refusal of an output name that LOSAT
// Web does not write (exit status 1, the refusal on stream 3, no output, no file), which the CLI writes. `"validate"`
// calls `losat_web2_validate` on the argv: valid -> 0 and nothing emitted, else -1 and the CLI's standard error then the
// file of -logfile without the last line end (abi_v2.md §4); `"expect": "late_failure"` is an argv that the CLI's run
// refuses after it opened a file, which validate accepts (its checks stop before the files, D-WW3-10);
// `"expect": "run_refusal"` is an argv whose -out LOSAT Web's run refuses only once it has read its input's contents
// (blast_formatter's archive, windowmasker's -convert counts), which validate leaves to the run (review of WW4c, F1).
//
// A `makeblastdb` row (line NP WW4b1, 2026-11-27) writes its database into the run's directory with the CLI's file
// calls (abi_v2.md §3: a tool run's `/work` is writable), so each row runs on an instance of its own, whose `/work` is a
// folder of the row's files, with the row's `TZ` in the module's environment (the host's, §3), and the CLI runs with
// the same `TZ` in another folder of the same files: the exit status, the standard output and error and every file and
// folder of the two folders afterwards are compared (`checkMakeblastdb`). The threaded module's `losat_web2_tool` runs
// the rows marked `"threaded"`. A `-logfile` outside the run's folder (`/tmp/<id>.log`, `<id>` a name of the harness's
// run) is the file of stream 12 that the CLI writes there (abi_v2.md §4; line NP WW4b1 R2, 2026-11-28).
//
// Usage: node v_abi.js --native losat --serial losat-web-serial.wasm
//          --threads losat-web-threads.wasm --cases CASES.json [--engines serial,threads]
//          [--out DIR] [--native-outputs DIR]
// Several processes may run parts of the case list (for example one engine or one
// program each); each writes its own results. Processes that run the same searches (one engine each) can share the
// CLI's outputs of them: `--native-outputs` names one folder for them all, new for each suite (`suiteNativeOutputs`).
const assert = require("node:assert/strict");
const { execFileSync } = require("node:child_process");
const crypto = require("node:crypto");
const fs = require("node:fs");
const os = require("node:os");
const path = require("node:path");
const v8 = require("node:v8");
const { WASI } = require("node:wasi");

// V8 of Node 24 can free one compiled import wrapper twice when its collector of WebAssembly code runs while
// instances of a shared memory come and go on worker threads, and then ends the process: "Check failed:
// jit_page_->allocations_.erase(addr) == 1" (https://github.com/nodejs/node/issues/66366; two runs of the CI job
// v-abi, 2026-12-28 and 12-29; one of 2026-11-27 ended on the same path with "Check failed: jit_page.has_value()").
// So this process, its workers included, keeps its compiled code. Node 22 and 26 do not have the error: remove this
// line once CI runs V-ABI on Node 26, or on a Node 24 with V8's fix (9b8ca54d5a).
v8.setFlagsFromString("--no-wasm-code-gc");

const ROOT = path.resolve(__dirname, "../../..");
const { createThreadHost } = require(path.join(ROOT, "LOSAT/tests/wasi_thread_host"));
const { unsignedWasiImports, environImports } = require(path.join(ROOT, "LOSAT/tests/wasi_artifact"));
const { directoryReads } = require(path.join(ROOT, "LOSAT/tests/wasi_files"));

const FORMATS = { blastp: [0, 6, 7], psiblast: [0, 6, 7], tblastn: [0, 6, 7], blastn: [0, 6, 7], tblastx: [0, 6, 7], blastx: [0, 6, 7] };
// The stream of the output of the argv's -outfmt.
const CUSTOM_STREAM = 4;
// The signals that discard what the host received of an output stream (abi_v2.md §5).
const DISCARD_STREAM = 9;
// The BLAST archive (outfmt 11) that a run of a search writes besides its outputs (abi_v2.md §5, version 19).
const ARCHIVE_STREAM = 13;
const ARCHIVE_FORMAT = 11;
// The records of the *scan*, *register* and *inputs* answers, as columns (abi_v2.md §5, §9, version 23).
const RECORD_COLUMNS_STREAM = 16;
const WITH_HITS = new Set(["blastp", "psiblast", "tblastn", "blastn", "tblastx", "blastx"]);

function sha256(bytes) {
  return crypto.createHash("sha256").update(bytes).digest("hex");
}

// The checks of LOSAT's outputs, read back in NCBI's words, against the frozen hashes of NCBI's bytes:
// LOSAT states its own version and error prefixes (AGENTS.md rule 8), which LOSAT/tests/losat_wording.py
// `hash-forms` (`ncbi_words_sha256`) reads back exactly. An output that still writes NCBI's words has no
// such form and matches no frozen hash. One process reads many outputs, each different one once (a run at
// another thread count mostly writes the same bytes), so a check's result is there after `settle` only.
const frozenChecks = {
  checks: [],
  hashes: new Map(), // the SHA-256 of an output -> that of its form in NCBI's words, null until it is read
  waiting: [],
  waitingBytes: 0,

  // `frozen[key]`: whether the hashes of `outputs`, joined by commas, are `want`.
  add(frozen, key, outputs, want) {
    frozen[key] = null;
    const names = outputs.map((bytes) => {
      const name = sha256(bytes);
      if (!this.hashes.has(name)) {
        this.hashes.set(name, null);
        this.waiting.push([name, bytes]);
        this.waitingBytes += bytes.length;
      }
      return name;
    });
    this.checks.push({ frozen, key, names, want });
    if (this.waitingBytes > 1 << 26) this.read();
  },

  read() {
    if (this.waiting.length === 0) return;
    const input = Buffer.concat(this.waiting.flatMap(([, bytes]) => [Buffer.from(`${bytes.length}\n`), bytes]));
    const run = require("node:child_process").spawnSync("python3", ["-I", path.join(ROOT, "LOSAT/tests/losat_wording.py"), "hash-forms", "-"],
                                                         { input, maxBuffer: 1 << 30 });
    if (run.error) throw run.error;
    assert.equal(run.status, 0, `losat_wording.py hash-forms: ${run.stderr}`);
    const lines = run.stdout.toString().split("\n").slice(0, -1);
    assert.equal(lines.length, this.waiting.length, "losat_wording.py hash-forms: one line per output");
    this.waiting.forEach(([name], i) => this.hashes.set(name, lines[i]));
    this.waiting = [];
    this.waitingBytes = 0;
  },

  settle() {
    this.read();
    for (const { frozen, key, names, want } of this.checks) frozen[key] = names.map((name) => this.hashes.get(name)).join(",") === want;
    this.checks = [];
  },
};

// A SAM document without the CL tag of its @PG line (LOSAT/tests/db_search_fixtures.py
// `strip_sam_cl`: from the `\tCL:` after the version of `\n@PG\tID:0\tVN:<version>` up to the
// next `\tPN:blastn\n`).
function withoutCl(document) {
  const head = Buffer.from("\n@PG\tID:0\tVN:");
  const at = document.indexOf(head);
  if (at < 0) return document;
  const tab = document.indexOf(Buffer.from("\t"), at + head.length);
  if (tab < 0 || !document.subarray(tab, tab + 4).equals(Buffer.from("\tCL:"))) return document;
  const start = tab;
  const end = document.indexOf(Buffer.from("\tPN:blastn\n"), start);
  if (end < 0) return document;
  return Buffer.concat([document.subarray(0, start), document.subarray(end)]);
}

// The bytes of a run as the frozen run wrote them, before their frozen hash is compared: every
// `prefix.run` that does not follow a character of `prefix.not_after` is `prefix.frozen` (the
// search's `"frozen_prefix"`, LOSAT/tests/frozen_paths.py `to_frozen`). Without one, the bytes.
function toFrozen(bytes, prefix) {
  if (!prefix) return bytes;
  const [run, frozen, notAfter] = [Buffer.from(prefix.run), Buffer.from(prefix.frozen), Buffer.from(prefix.not_after)];
  const parts = [];
  let from = 0, at = bytes.indexOf(run);
  while (at >= 0) {
    if (at === 0 || !notAfter.includes(bytes[at - 1])) {
      parts.push(bytes.subarray(from, at), frozen);
      from = at + run.length;
      at = bytes.indexOf(run, from);
    } else {
      at = bytes.indexOf(run, at + 1);
    }
  }
  parts.push(bytes.subarray(from));
  return Buffer.concat(parts);
}

// The CRC-32 of ZIP (ISO-HDLC).
function crc32(bytes) {
  let crc = ~0;
  for (const byte of bytes) {
    crc ^= byte;
    for (let k = 0; k < 8; k++) crc = crc & 1 ? 0xedb88320 ^ (crc >>> 1) : crc >>> 1;
  }
  return ~crc >>> 0;
}

// The entries of a ZIP archive of stored files (the adapter's archive of outfmt 13 and 14), as
// [name, bytes] in the order of its central directory, read as a ZIP reader reads them: the end
// record (or the ZIP64 end record), each central header, its local header with the same CRC-32 and
// sizes, and the bytes, whose CRC-32 is checked.
function storedZipEntries(archive) {
  const end = archive.length - 22;
  assert.equal(archive.readUInt32LE(end), 0x06054b50, "the end of central directory record");
  let count = archive.readUInt16LE(end + 10);
  let at = archive.readUInt32LE(end + 16);
  if (count === 0xffff) {
    const record = Number(archive.readBigUInt64LE(end - 20 + 8));
    assert.equal(archive.readUInt32LE(record), 0x06064b50, "the ZIP64 end of central directory record");
    count = Number(archive.readBigUInt64LE(record + 32));
    at = Number(archive.readBigUInt64LE(record + 48));
  }
  const entries = [];
  for (let i = 0; i < count; i++) {
    assert.equal(archive.readUInt32LE(at), 0x02014b50, "a central header");
    const [crc, size, nameLength, extraLength] = [archive.readUInt32LE(at + 16), archive.readUInt32LE(at + 24),
                                                  archive.readUInt16LE(at + 28), archive.readUInt16LE(at + 30)];
    assert.equal(archive.readUInt16LE(at + 10), 0, "a stored entry");
    assert.equal(archive.readUInt32LE(at + 20), size, "stored: the compressed size is the size");
    const name = archive.subarray(at + 46, at + 46 + nameLength).toString("utf8");
    let local = archive.readUInt32LE(at + 42);
    if (local === 0xffffffff) local = Number(archive.readBigUInt64LE(at + 46 + nameLength + 4));
    assert.equal(archive.readUInt32LE(local), 0x04034b50, `${name}: a local header`);
    assert.equal(archive.readUInt32LE(local + 14), crc, `${name}: the local CRC-32`);
    assert.equal(archive.readUInt32LE(local + 22), size, `${name}: the local size`);
    const data = local + 30 + archive.readUInt16LE(local + 26) + archive.readUInt16LE(local + 28);
    const bytes = archive.subarray(data, data + size);
    assert.equal(crc32(bytes), crc, `${name}: the CRC-32 of its bytes`);
    // The comment: the option whose file the entry is, in the engine's archive of a run's files (stream 8).
    const commentLength = archive.readUInt16LE(at + 32);
    const comment = archive.subarray(at + 46 + nameLength + extraLength, at + 46 + nameLength + extraLength + commentLength).toString("utf8");
    entries.push([name, bytes, comment]);
    at += 46 + nameLength + extraLength + commentLength;
  }
  return entries;
}

// The files of the CLI's run of outfmt 13 or 14 with `-out <dir>/results`, as the adapter's archive
// names them: the side files in order, then the master file as results.json or results.xml.
function nativeFiles(directory, outfmt) {
  const extension = outfmt.trim().startsWith("13") ? "json" : "xml";
  const files = [];
  for (let n = 1; fs.existsSync(path.join(directory, `results_${n}.${extension}`)); n++) {
    files.push([`results_${n}.${extension}`, fs.readFileSync(path.join(directory, `results_${n}.${extension}`))]);
  }
  // A run that failed leaves the master file (`results`) empty, after the side files written before the error.
  if (fs.existsSync(path.join(directory, "results"))) files.push([`results.${extension}`, fs.readFileSync(path.join(directory, "results"))]);
  return files;
}


function parseArgs(argv) {
  const options = {};
  for (let i = 0; i < argv.length; i += 2) options[argv[i].replace(/^--/, "")] = argv[i + 1];
  for (const required of ["native", "serial", "threads", "cases"]) {
    if (!options[required]) throw new Error(`--${required} is required`);
  }
  // Searches run from their own working directory (the repository or LOSAT/), so a relative
  // CLI path is resolved against the directory v_abi.js was started from.
  options.native = path.resolve(options.native);
  if (options["native-outputs"]) fs.mkdirSync(options["native-outputs"], { recursive: true });
  return options;
}

// ---------------------------------------------------------------------------
// The ABI, over one reactor instance.

// The exports whose Buffer arguments are inputs that the module asks the host for (abi_v2.md §3): by
// the position of the argument, the input's number.
const HOST_INPUTS = {
  losat_web2_register: new Map([[4, 0]]),
  losat_web2_register_inputs: new Map([[1, 0], [2, 1]]),
};

class Reactor {
  constructor(exports, memory) {
    this.exports = exports;
    this.memory = memory;
    // The inputs of the call that runs, by number, and the number of its reads that are answered
    // before one fails (every read, unless a check sets it), and of the bytes that its reads gave.
    this.inputs = new Map();
    this.reads = 0;
    this.given = 0;
    this.answers = Infinity;
    this.streams = new Map();
    this.chunks = new Map();
  }

  // Pointers and lengths are unsigned; JavaScript receives an i32 as a signed number
  // (docs/web/abi_v2.md §6), so a pointer of 2 GiB or more arrives negative.
  // A signal of stream 9 discards what the host received of the stream that it names (§5), as the
  // application discards it: the stream of a run is then empty. The signals are kept on stream 9.
  emit(stream, ptr, len) {
    const chunk = Buffer.from(new Uint8Array(this.memory().buffer, ptr >>> 0, len >>> 0));
    if (stream === DISCARD_STREAM) this.streams.delete(chunk.readUInt32LE(0));
    if (!this.streams.has(stream)) this.streams.set(stream, []);
    this.streams.get(stream).push(chunk);
  }

  // `losat_host.input_read` (§3): the bytes of an input of this call, which the module asks for inside it.
  inputRead(input, offset, ptr, len) {
    const bytes = this.inputs.get(input >>> 0);
    [offset, ptr, len] = [offset >>> 0, ptr >>> 0, len >>> 0];
    assert.ok(bytes !== undefined && len > 0 && offset + len <= bytes.length, `input_read(${input}, ${offset}, ${len}) is in no input`);
    if (this.reads++ >= this.answers) return 1;
    new Uint8Array(this.memory().buffer, ptr, len).set(bytes.subarray(offset, offset + len));
    this.given += len;
    return 0;
  }

  take() {
    const result = new Map();
    for (const [stream, chunks] of this.streams) result.set(stream, Buffer.concat(chunks));
    this.chunks = new Map(this.streams); // the emits of the last call, one entry each (the frames of streams 12 and 14)
    this.streams.clear();
    return result;
  }

  error() {
    const e = this.exports;
    return Buffer.from(new Uint8Array(this.memory().buffer, e.losat_web2_last_error_ptr() >>> 0, e.losat_web2_last_error_len() >>> 0)).toString();
  }

  // Calls an export; Buffer and string arguments become (ptr, len) pairs, and an input that stays
  // with the host its length (HOST_INPUTS): a Buffer, or what has its `length` and `subarray`.
  call(name, ...args) {
    const e = this.exports, allocations = [], flat = [];
    this.inputs.clear();
    this.reads = 0;
    this.given = 0;
    for (const [position, arg] of args.entries()) {
      if (typeof arg === "number") { flat.push(arg); continue; }
      const input = HOST_INPUTS[name]?.get(position);
      if (input !== undefined) {
        this.inputs.set(input, arg);
        flat.push(arg.length);
        continue;
      }
      const bytes = Buffer.isBuffer(arg) ? arg : Buffer.from(arg);
      const ptr = e.losat_web2_alloc(bytes.length) >>> 0;
      new Uint8Array(this.memory().buffer, ptr, bytes.length).set(bytes);
      allocations.push([ptr, bytes.length]);
      flat.push(ptr, bytes.length);
    }
    try {
      const status = e[name](...flat);
      const error = status < 0 ? this.error() : "", streams = this.take();
      // The frames of stream 16, one emit each, which `streams` joins.
      return { status, error, streams, frames: this.chunks.get(RECORD_COLUMNS_STREAM) ?? [] };
    } finally {
      for (const [ptr, len] of allocations) e.losat_web2_dealloc(ptr, len);
    }
  }
}

// The argv of a losat_web2_* call (abi_v2.md §7), as the application's host encodes it (encodeArgv,
// web/packages/losat/src/infra/reactor/abi.ts): each word ends with NUL, so a last empty word is kept.
function argvOf(words) {
  return words.map((word) => `${word}\0`).join("");
}

// The columns of stream 16 (abi_v2.md §5; version 23; line WPUB-DB-READ, item WPUB-DBREAD-COLS, 2026-12-22): column
// `c` of input `n` is field `16 n + c`. Each frame is checked: a field of input 0 or 1 and a known column, values in it,
// at most 1 MiB (but for an ID frame of one ID alone), ID frames of whole UTF-8 IDs that end with LF, numeric frames of
// whole float64 values. Returns the bytes of each field, its frames joined in order.
const ID_COLUMNS = new Set([0, 8]), NUMBER_COLUMNS = new Set([1, 2, 3, 4, 5, 7]), LETTER_COLUMN = 6;
const FRAME_LIMIT = 1 << 20;
function recordFields(frames, label) {
  const parts = new Map();
  for (const frame of frames) {
    assert.ok(frame.length > 4, `${label}: a frame of stream 16 holds values`);
    const field = frame.readUInt32LE(0), column = field % 16, values = frame.subarray(4);
    assert.ok(field < 32, `${label}: field ${field} is of input 0 or 1`);
    if (ID_COLUMNS.has(column)) {
      assert.equal(values[values.length - 1], 0x0a, `${label}: field ${field}: a frame of whole IDs ends with LF`);
      assert.ok(frame.length <= FRAME_LIMIT || values.indexOf(0x0a) === values.length - 1,
                `${label}: field ${field}: a frame over 1 MiB holds one ID`);
      assert.doesNotThrow(() => new TextDecoder("utf-8", { fatal: true }).decode(values), `${label}: field ${field}: UTF-8`);
    } else {
      assert.ok(NUMBER_COLUMNS.has(column) || column === LETTER_COLUMN, `${label}: field ${field}: a known column`);
      assert.ok(frame.length <= FRAME_LIMIT, `${label}: field ${field}: a frame of at most 1 MiB`);
      if (column !== LETTER_COLUMN) assert.equal(values.length % 8, 0, `${label}: field ${field}: whole float64 values`);
    }
    if (!parts.has(field)) parts.set(field, []);
    parts.get(field).push(values);
  }
  return new Map([...parts].map(([field, list]) => [field, Buffer.concat(list)]));
}

// The answer of `scan_end`, `register` or `register_inputs` (`kind` "scan", "register" or "inputs", abi_v2.md §9) in
// the form of versions up to 22: its JSON of stream 2 with each input's `records` made from the columns of stream 16, after the
// host's checks (a value of each column per record, as many letter counts as the last count end, at most a shown ID
// per record, no field of another input or column) and the scan's own (a record's letters in byte order, no count 0).
// A letter is its own key in `residue_counts` from 0x21 to 0x7e, another byte `0xNN`, as version 20 wrote them.
function recordAnswer(result, kind, label) {
  assert.ok(result.status >= 0, `${label}: ${result.error}`);
  const answer = JSON.parse(result.streams.get(2).toString());
  const fields = recordFields(result.frames, label), read = new Set();
  const column = (input, number) => {
    read.add(16 * input + number);
    return fields.get(16 * input + number) ?? Buffer.alloc(0);
  };
  const ids = (input, number) => {
    const text = column(input, number).toString("utf8");
    return text === "" ? [] : text.slice(0, -1).split("\n");
  };
  const numbers = (input, number) => {
    const bytes = column(input, number), values = [];
    for (let at = 0; at < bytes.length; at += 8) {
      const value = bytes.readDoubleLE(at);
      assert.ok(Number.isSafeInteger(value) && value >= 0, `${label}: field ${16 * input + number}: ${value} is an integer below 2^53`);
      values.push(value);
    }
    return values;
  };
  const parts = kind === "inputs" ? [[answer.query, 0], [answer.subject, 1]] : [[answer, 0]];
  for (const [part, input] of parts) {
    if (part === null) continue;
    const count = part.record_count;
    assert.ok(Number.isSafeInteger(count) && count >= 0, `${label}: record_count of input ${input}`);
    assert.ok(!("records" in part), `${label}: no records in the JSON`);
    const recordIds = ids(input, 0), lengths = numbers(input, 1);
    const [headers, sequences, ends, countEnds] = kind === "scan" ? [2, 3, 4, 5].map((number) => numbers(input, number)) : [];
    for (const [number, values] of [recordIds, lengths, headers, sequences, ends, countEnds].entries()) {
      if (values !== undefined) assert.equal(values.length, count, `${label}: column ${number} of input ${input}: a value per record`);
    }
    let records = recordIds.map((id, index) => ({ index, id, length: lengths[index] }));
    if (kind === "scan") {
      const letters = column(input, LETTER_COLUMN), values = numbers(input, 7), total = count === 0 ? 0 : countEnds[count - 1];
      assert.equal(letters.length, total, `${label}: a letter per count`);
      assert.equal(values.length, total, `${label}: a value per count`);
      records = records.map(({ index, id, length }) => {
        const from = index === 0 ? 0 : countEnds[index - 1], to = countEnds[index], residue_counts = {};
        assert.ok(from <= to, `${label}: count ends rise at record ${index}`);
        for (let at = from; at < to; at++) {
          if (at > from) assert.ok(letters[at - 1] < letters[at], `${label}: the letters of record ${index} in byte order`);
          assert.ok(values[at] > 0, `${label}: a count of record ${index} is not 0`);
          const letter = letters[at];
          residue_counts[letter >= 0x21 && letter <= 0x7e ? String.fromCharCode(letter) : `0x${letter.toString(16).padStart(2, "0")}`] = values[at];
        }
        return { index, id, header_offset: headers[index], sequence_offset: sequences[index], end_offset: ends[index], length, residue_counts };
      });
    }
    if (kind === "inputs") {
      const shown = ids(input, 8);
      assert.ok(shown.length <= count, `${label}: at most a shown ID per record of input ${input}`);
      records = records.map((record, index) => ({ ...record, shown_id: index < shown.length ? shown[index] : null }));
    }
    part.records = records;
  }
  for (const field of fields.keys()) assert.ok(read.has(field), `${label}: field ${field} is no column of the ${kind} answer`);
  return answer;
}

// Registers the file at `file` under `name` in chunks of `chunkSize` bytes through one buffer of
// the reactor (abi_v2.md §4 `file_begin`); returns the handle and the *file* JSON.
function registerFile(reactor, name, file, chunkSize = 1 << 20) {
  const e = reactor.exports, bytes = fs.readFileSync(file);
  const begun = reactor.call("losat_web2_file_begin", 1, name, bytes.length);
  assert.ok(begun.status > 0, `file_begin ${name}: ${begun.error}`);
  const size = Math.max(1, Math.min(chunkSize, bytes.length));
  const ptr = e.losat_web2_alloc(size) >>> 0;
  try {
    for (let at = 0; at < bytes.length; at += size) {
      const part = bytes.subarray(at, at + size);
      new Uint8Array(reactor.memory().buffer, ptr, part.length).set(part);
      const status = e.losat_web2_file_chunk(begun.status, ptr, part.length);
      assert.equal(status, 0, `file_chunk ${name}: ${status < 0 ? reactor.error() : ""}`);
    }
  } finally {
    e.losat_web2_dealloc(ptr, size);
  }
  const ended = reactor.call("losat_web2_file_end", begun.status);
  assert.equal(ended.status, 0, `file_end ${name}: ${ended.error}`);
  const response = JSON.parse(ended.streams.get(2).toString());
  assert.equal(response.handle, begun.status);
  assert.equal(response.name, name);
  assert.equal(response.kind, "windowmasker_counts");
  assert.equal(response.size, bytes.length);
  assert.equal(response.sha256, sha256(bytes), `${name}: the SHA-256 of the bytes given`);
  return { handle: begun.status, response };
}

// The registry file of a search's -conffile (`start`'s `conffile`), which the host registers as kind 2
// before it validates and registers the inputs (abi_v2.md §4): the file of that name in the search's
// directory, read as the CLI reads it; none where there is no such file, whose run fails as the CLI's
// (`Registry file "x.ini" not found`). Returns its handle, or null.
function registerRegistry(reactor, search, name) {
  const file = path.resolve(search.cwd, name);
  if (!fs.statSync(file, { throwIfNoEntry: false })?.isFile()) return null;
  const bytes = fs.readFileSync(file);
  const begun = reactor.call("losat_web2_file_begin", 2, name, bytes.length);
  assert.ok(begun.status > 0, `file_begin ${name}: ${begun.error}`);
  assert.equal(reactor.call("losat_web2_file_chunk", begun.status, bytes).status, 0);
  const ended = reactor.call("losat_web2_file_end", begun.status);
  assert.equal(ended.status, 0, `file_end ${name}: ${ended.error}`);
  assert.equal(JSON.parse(ended.streams.get(2).toString()).kind, "registry");
  return begun.status;
}

// The counts files of the searches: the argv's `-window_masker_db` value -> its handle and path.
// A search that names a registered value with another file releases it first.
function registerCounts(reactor, counts, search) {
  const at = search.argv.indexOf("-window_masker_db");
  if (at < 0) return null;
  const name = search.argv[at + 1];
  const file = path.resolve(search.cwd, name);
  const known = counts.get(name);
  if (known && known.file === file) return { name, held: "kept" };
  if (known) {
    assert.equal(reactor.call("losat_web2_file_release", known.handle).status, 0);
    counts.delete(name);
  }
  if (name === "" || !fs.existsSync(file) || !fs.statSync(file).isFile()) return { name, held: "absent" };
  const { handle } = registerFile(reactor, name, file);
  counts.set(name, { handle, file });
  return { name, held: "registered" };
}

// LOSAT Web's directory of -window_masker_taxid (web/adapter/src/files.rs WINDOW_MASKER_PATH).
const WEB_WINDOW_MASKER_PATH = "windowmasker";

// The counts files of a search's -window_masker_taxid directory (`"window_masker_path"`, the CLI's
// WINDOW_MASKER_PATH): every readable regular file <path>/<n>/wmasker.obinary, registered as
// windowmasker/<n>/wmasker.obinary and kept across runs (a file the CLI cannot read, or a directory
// of that name, is not registered: LOSAT Web has neither). Returns null without the directory.
function registerTaxidCounts(reactor, counts, search) {
  if (search.window_masker_path === undefined) return null;
  const root = path.resolve(search.cwd, search.window_masker_path);
  let registered = 0, kept = 0;
  for (const entry of fs.readdirSync(root, { withFileTypes: true })) {
    if (!entry.isDirectory()) continue;
    const file = path.join(root, entry.name, "wmasker.obinary");
    try {
      if (!fs.statSync(file).isFile()) continue;
      fs.accessSync(file, fs.constants.R_OK);
    } catch {
      continue;
    }
    const name = `${WEB_WINDOW_MASKER_PATH}/${entry.name}/wmasker.obinary`;
    const known = counts.get(name);
    if (known && known.file === file) {
      kept++;
      continue;
    }
    if (known) {
      assert.equal(reactor.call("losat_web2_file_release", known.handle).status, 0);
      counts.delete(name);
    }
    const { handle } = registerFile(reactor, name, file);
    counts.set(name, { handle, file });
    registered++;
  }
  return { name: WEB_WINDOW_MASKER_PATH, held: registered ? "registered" : "kept" };
}

// The module's own imports (abi_v2.md §3); `reactor` gives the instance's `Reactor`.
function hostImports(reactor) {
  return {
    emit: (stream, ptr, len) => reactor().emit(stream, ptr, len),
    input_read: (input, offset, ptr, len) => reactor().inputRead(input, offset, ptr, len),
  };
}

// The serial reactor; `directory`, the run's working directory that it preopens as `/work` (a search of -db, a tool's
// run); `env`, its environment (LOSAT Web's host gives `TZ` alone: abi_v2.md §3; none here unless a row needs it), or
// `environment`, a function that gives it each time the module reads it (`environImports`: a host whose `TZ` changes
// between runs); `outside`, an empty folder that it preopens as `/outside`, where a tool run makes the files that the
// engine puts outside its run directory and hands back on stream 12 (abi_v2.md §3; line NP WW4i, 2026-11-28).
async function openSerial(wasmPath, directory, env = {}, environment = undefined, outside = undefined) {
  const preopens = { ...(directory === undefined ? {} : { "/work": directory }), ...(outside === undefined ? {} : { "/outside": outside }) };
  const wasi = new WASI({ version: "preview1", returnOnExit: true, args: [], env, ...(directory === undefined ? {} : { preopens }) });
  let reactor, memory;
  // A folder of the run's directory opened for reading fails its reads with EISDIR, as on Linux and in the browser
  // host (directoryReads, LOSAT/tests/wasi_files.js).
  const guestMemory = { get buffer() { return memory.buffer; }, grow: (pages) => memory.grow(pages) };
  const imports = {
    wasi_snapshot_preview1: {
      ...directoryReads(unsignedWasiImports(wasi.wasiImport), guestMemory, directory ?? "/"),
      ...(environment === undefined ? {} : environImports(environment, () => memory)),
    },
    losat_host: hostImports(() => reactor),
  };
  const { instance } = await WebAssembly.instantiate(fs.readFileSync(wasmPath), imports);
  memory = instance.exports.memory;
  wasi.initialize(instance);
  reactor = new Reactor(instance.exports, () => instance.exports.memory);
  return { reactor, close: async () => {} };
}

// The threaded reactor; `directory`, `environment` and `outside` as openSerial's.
async function openThreads(wasmPath, directory, environment = undefined, outside = undefined) {
  let reactor;
  const host = await createThreadHost(wasmPath, "threaded-reactor", [], {
    directory,
    environment,
    outside,
    imports: { losat_host: hostImports(() => reactor) },
  });
  reactor = new Reactor(host.instance.exports, () => host.memory);
  return { reactor, close: () => host.close(), waitForWorkers: () => host.waitForWorkers() };
}

// ---------------------------------------------------------------------------

function inputPath(search, option) {
  return path.resolve(search.cwd, search.argv[search.argv.indexOf(option) + 1]);
}

// The CLI's environment of a search: the harness's, with the search's directory of
// -window_masker_taxid as NCBI's WINDOW_MASKER_PATH (and without one inherited otherwise).
function nativeEnv(search) {
  const env = { ...process.env };
  delete env.WINDOW_MASKER_PATH;
  if (search.window_masker_path !== undefined) env.WINDOW_MASKER_PATH = search.window_masker_path;
  return env;
}

// The hit list size that the CLI derives for the output format `number` from the options of `argv`
// (`report_counts`, NCBI blast_args.cpp:2894-2973): the formats of a run with the same size are one
// search (abi_v2.md §7).
function hitListSize(argv, number) {
  const value = (flag) => {
    const at = argv.lastIndexOf(flag);
    return at < 0 ? undefined : Number(argv[at + 1]);
  };
  const [max, descriptions, alignments] = ["-max_target_seqs", "-num_descriptions", "-num_alignments"].map(value);
  if (max !== undefined) return max;
  if (number > 4) return alignments ?? 500;
  return descriptions === undefined && alignments === undefined ? 500 : Math.max(descriptions ?? 500, alignments ?? 250);
}

// The lines of `text` (each with its line end) that it has more times than `held` (line -> copies),
// in order; `held` then holds them (as the adapter's `Diagnostics`, but for a line that
// both a format's own reports and every format's run write: the adapter counts the format's copies on
// top of the others, so it can hold more, and leaves out first the copies of every format's run,
// this the first ones. A row of psiblast with -out_pssm, at any number of rounds, whose query title
// is not ASCII would need that rule here). The adapter compares the error
// of a format that failed alone as one text (`Diagnostics::error`), and this compares its lines
// too: the two agree while no line of an error is a line that stream 3 already holds from another
// text. NCBI's exception reports and posts end with an empty line, so a case where two such texts
// meet (BLASTX's HSPs of length 0 with -outfmt 5: the post of the XML and the refusals of 6, 7 and
// 0, the adapter's test `formats_that_stop_after_a_query_warning_add_it_once`) is not one for this
// harness (reviews r2 L2 and r3 L5 of 2026-11-20).
function linesAfter(held, text) {
  const copies = new Map();
  let added = "";
  for (const line of text.split(/(?<=\n)/)) {
    if (line === "") continue;
    const copy = (copies.get(line) || 0) + 1;
    copies.set(line, copy);
    if (copy > (held.get(line) || 0)) added += line;
  }
  for (const [line, copy] of copies) held.set(line, Math.max(held.get(line) || 0, copy));
  return added;
}

// The formats `formats` in the order of a search's formats after its first: the tabular ones, then
// those up to 4 (abi_v2.md §7).
function searchOrder(formats) {
  return [...formats.filter((format) => format > 4), ...formats.filter((format) => format <= 4)];
}

// The CLI's outputs of a search, one run per format with -out. A search with `"expect": "failure"`
// fails in the CLI's run of the argv's own -outfmt (exit 3 or 1), whose files keep what was
// written before the failure (the outfmt 0 prolog before a first query batch fails); the runs of
// its other formats may complete (a run of two searches, abi_v2.md §7). A search that completes
// completes in the CLI's run of its own -outfmt, and the runs of its other formats may fail (the
// other search of a run of two searches, a format that fails alone, §7), whose outputs the run
// then discards: they are empty (line WQA's sweep, D3 review r2, 2026-11-19). `own` is the CLI's
// standard error for the run's argv: that of the search's -outfmt, else that of outfmt 0.
// `stderr` is stream 3 of a run that completes (§5): `own`, then the lines of the other formats'
// standard error that it does not hold, each line as many times as one of them has it more often
// than stream 3 holds it, the formats of the argv's own search first (the tabular ones, then those
// up to 4). A structured -outfmt's run does not write the queries' warnings, which the other
// formats' runs add (line WQA's sweep, D3 review r3 M2, 2026-11-19: this harness kept only the
// formatting handler's lines of the other formats there, and so took their loss), as they add the
// error of a format that fails alone (§7). The run's archive (stream 13, version 19; line WUX's WUX-3 W1) is one of
// the other formats, the CLI's run of the argv with -outfmt 11 (`nativeArchive`): its text has its place among them,
// and where that run fails, the archive fails alone as they do.
function nativeOutputs(native, search, scratch) {
  const outputs = new Map();
  const stderrs = new Map(), failed = new Map();
  const failure = search.expect === "failure";
  // The argv's own format: 0, 6 or 7 alone is one of the program's formats, any other -outfmt is
  // the output of its own (`null`).
  const outfmt = search.outfmt === undefined ? "0" : search.outfmt.trim();
  const ownFormat = /^[067]$/.test(outfmt) ? Number(outfmt) : null;
  let status = null;
  for (const format of FORMATS[search.program]) {
    const out = path.join(scratch, `native.${format}.out`);
    const argv = [...search.argv, "-outfmt", String(format), "-num_threads", "1", "-out", out];
    const result = require("node:child_process").spawnSync(native, argv, { cwd: search.cwd, env: nativeEnv(search), maxBuffer: 1 << 30 });
    const fails = result.status !== 0;
    if (format === ownFormat) {
      if (fails !== failure) {
        throw new Error(`native ${argv.join(" ")} ${fails ? "failed" : "succeeded"} (exit ${result.status}): ${result.error ?? result.stderr}`);
      }
      status = result.status;
    }
    const file = fs.existsSync(out) ? fs.readFileSync(out) : Buffer.alloc(0);
    outputs.set(format, fails && !failure ? Buffer.alloc(0) : file);
    fs.rmSync(out, { force: true });
    stderrs.set(format, result.stderr);
    failed.set(format, fails);
  }
  let own = ownFormat === null ? null : stderrs.get(ownFormat);
  if (ownFormat === null) {
    const directory = fs.mkdtempSync(path.join(scratch, "native.custom."));
    const out = path.join(directory, search.files ? "results" : "native.custom.out");
    const argv = [...search.argv, "-outfmt", search.outfmt, "-num_threads", "1", "-out", out];
    const result = require("node:child_process").spawnSync(native, argv, { cwd: search.cwd, env: nativeEnv(search), maxBuffer: 1 << 30 });
    if ((result.status !== 0) !== failure) {
      throw new Error(`native ${argv.join(" ")} ${failure ? "succeeded" : "failed"} (exit ${result.status}): ${result.error ?? result.stderr}`);
    }
    // The file of a CLI run that failed holds what it wrote before the error (line WQA's sweep, D15, 2026-11-20).
    if (!failure || fs.existsSync(out) || search.files) {
      outputs.set(CUSTOM_STREAM, search.files ? nativeFiles(directory, search.outfmt) : (fs.existsSync(out) ? fs.readFileSync(out) : Buffer.alloc(0)));
    }
    fs.rmSync(directory, { recursive: true, force: true });
    [own, status] = [result.stderr, result.status];
  }
  let stderr = null;
  // The streams of the formats whose CLI run fails while the run completes, which the run's signals
  // of stream 9 name (abi_v2.md §5): the other search's, or a format's that fails alone (§7).
  let failedStreams = [];
  if (!failure) {
    const number = parseInt(outfmt, 10);
    const size = hitListSize(search.argv, number);
    const others = FORMATS[search.program].filter((format) => format !== ownFormat);
    // An argv whose own -outfmt is 11 writes the archive on stream 4, and no stream 13.
    if (number !== ARCHIVE_FORMAT) {
      const archive = nativeArchive(native, search.argv, scratch, { cwd: search.cwd, env: nativeEnv(search) });
      outputs.set(ARCHIVE_STREAM, archive.bytes);
      stderrs.set(ARCHIVE_FORMAT, archive.stderr);
      failed.set(ARCHIVE_FORMAT, archive.bytes === null);
      others.push(ARCHIVE_FORMAT);
    }
    const same = searchOrder(others.filter((format) => hitListSize(search.argv, format) === size));
    const other = searchOrder(others.filter((format) => hitListSize(search.argv, format) !== size));
    const held = new Map();
    // The CLI's standard error as bytes (latin1 keeps each byte): a reader warning may hold bytes that are not
    // UTF-8 (`Unknown gap-type: caf\xe9`, a `>?` gap line's mods; line WQA's D13, 2026-11-20).
    let text = linesAfter(held, own.toString("latin1"));
    for (const format of [...same, ...other]) text += linesAfter(held, stderrs.get(format).toString("latin1"));
    stderr = Buffer.from(text, "latin1");
    failedStreams = others.filter((format) => failed.get(format)).map((format) => (format === ARCHIVE_FORMAT ? ARCHIVE_STREAM : format)).sort((a, b) => a - b);
  }
  return { outputs, stderr, status, own, failedStreams };
}

// `nativeOutputs` for the processes of one suite (`--native-outputs DIR`, one process per reactor): a process writes what
// the CLI gave for a search into the folder, and one that comes to the search later reads it there instead of running
// the CLI again. Processes that come to it at the same time each run the CLI, as each does for the runs of a tool. In
// one order, that is so at each long run of the CLI, during which the other process catches up; so the threaded engine
// takes the searches from the last to the first (`main`), and the two processes meet once.
// The folder is the suite's own: a name in it stands for the CLI's file and the search, not for the files that it reads.
function suiteNativeOutputs(native, search, scratch, directory) {
  if (directory === undefined) return nativeOutputs(native, search, scratch);
  suiteNativeOutputs.cli ??= sha256(fs.readFileSync(native));
  const file = path.join(directory, sha256(JSON.stringify([suiteNativeOutputs.cli, search])));
  if (fs.existsSync(file)) return v8.deserialize(fs.readFileSync(file));
  const expected = nativeOutputs(native, search, scratch);
  // Written whole under a name of this process first: another process never reads a part of it.
  const part = `${file}.${process.pid}`;
  fs.writeFileSync(part, v8.serialize(expected));
  fs.renameSync(part, file);
  return expected;
}

// The CLI's run of `argv` with -outfmt 11, whose file is the run's archive (stream 13, abi_v2.md §5): its bytes, or
// null where that run fails (LOSAT's refusals of the archive; NCBI's error of a -subject PSSM search and of psiblast's
// rounds after the first), the archive that fails alone: it is discarded, and its error is on stream 3.
function nativeArchive(native, argv, scratch, options) {
  const out = path.join(scratch, "native.archive.out");
  const result = require("node:child_process").spawnSync(native, [...argv, "-outfmt", String(ARCHIVE_FORMAT), "-num_threads", "1", "-out", out], { ...options, maxBuffer: 1 << 30 });
  const bytes = result.status === 0 ? fs.readFileSync(out) : null;
  fs.rmSync(out, { force: true });
  // A failed run writes its error on standard error, or in the file of -logfile where the argv names one
  // (`logfile.tblastx.na0.devnull`: the archive's "No hits are being saved" goes to /dev/null).
  assert.ok(bytes !== null || result.stderr.length > 0 || argv.includes("-logfile"), `native ${argv.join(" ")} -outfmt ${ARCHIVE_FORMAT}: exit ${result.status} without an error: ${result.error ?? ""}`);
  return { bytes, stderr: result.stderr };
}

// The run's archive is the CLI's (`nativeArchive`), or is not sent where it failed alone.
function checkArchive(run, archive, label) {
  if (archive === null) assert.ok(!run.streams.has(ARCHIVE_STREAM), `${label}: the archive that failed alone is discarded`);
  else assert.equal(sha256(run.streams.get(ARCHIVE_STREAM) || Buffer.alloc(0)), sha256(archive), `${label}: the archive (stream ${ARCHIVE_STREAM}) is the CLI's -outfmt ${ARCHIVE_FORMAT}`);
}

// Whether the search's `"outfmt"` writes stream 4: a format besides 0, 6 and 7, or 6 or 7 with
// fields (an argv's own plain 0, 6 or 7 is that stream).
function customStream(search) {
  return search.outfmt !== undefined && !/^\s*[067]\s*$/.test(search.outfmt);
}

// An error of `run` or `validate` as the CLI writes it (abi_v2.md §4, §5): NCBI's messages as they
// are (with their line end), but for those of the application start, which come without their
// last line end, and which begin with NCBI's severity and error code (`Critical: (106.23)`,
// `Error: (CRegistryException::eSection)`); LOSAT's own errors after `Error: ` and with a line end
// (line WQA's sweep, D3 review r2 L2, 2026-11-19).
function cliError(error) {
  if (error.endsWith("\n")) return error;
  if (/^(Critical|Error): \(/.test(error)) return `${error}\n`;
  return `Error: ${error}\n`;
}

// A run that fails as the CLI fails: the CLI's error is the last message of its standard
// error, and the warnings that the CLI writes before it are stream 3, which a failed run sends
// (abi_v2.md §5): stream 3 then the error are the CLI's standard error for the run's argv, byte
// for byte (line WQA's sweep, D3, 2026-11-19), also in a run of two searches, whose outcome is
// that of the argv's own search (§7). The output of the argv's own -outfmt (stream 4 for one of its
// own, else the stream of its format, 0 without one) is exactly the CLI's file for the argv: what
// it wrote before the error (version 7; line WQA's sweep, D15, 2026-11-20). Every other output of
// the run is dropped, each with a signal of stream 9 whose place is 0xFFFFFFFE, the error that ended
// the run (the run failed before its search made them: none, and then they are empty). A search with
// `"prolog": false` fails before any output (an error of the options or of their files), so the CLI's
// outfmt 0 file is empty; the others fail after the CLI wrote the outfmt 0 prolog, or the CLI's
// outfmt 0 completes (the other search of a run whose own -outfmt is a tabular one).
function checkFailure(run, expected, search, label) {
  const program = search.program;
  assert.equal(run.status, -1, `${label}: the run fails as the CLI (exit ${expected.status})`);
  assert.ok(run.error.length > 0 && expected.own.toString().endsWith(cliError(run.error)), `${label}: the CLI's error (${run.error})`);
  const diagnostics = run.streams.get(3) || Buffer.alloc(0);
  assert.equal(diagnostics.toString() + cliError(run.error), expected.own.toString(),
               `${label}: stream 3 and the error are the CLI's standard error`);
  const outfmt = search.outfmt === undefined ? "0" : search.outfmt.trim();
  const own = customStream(search) ? CUSTOM_STREAM : Number(outfmt);
  const sent = run.streams.get(own) || Buffer.alloc(0);
  const cli = expected.outputs.get(own);
  if (search.files) {
    // The side files written before the error and the master file as the CLI leaves it (empty), with a
    // central directory (D15 review round 2, 2026-11-21).
    const entries = sent.length === 0 ? [] : storedZipEntries(sent);
    assert.deepEqual(entries.map(([name]) => name), cli.map(([name]) => name), `${label}: -outfmt ${search.outfmt} files before the failure`);
    for (const [index, [name, bytes]] of entries.entries()) assert.equal(sha256(bytes), sha256(cli[index][1]), `${label}: ${name}`);
  } else if (search.sam) {
    assert.equal(sha256(withoutCl(sent)), sha256(withoutCl(cli)), `${label}: -outfmt ${search.outfmt} before the failure`);
  } else {
    assert.equal(sha256(sent), sha256(cli), `${label}: the bytes of ${customStream(search) ? `-outfmt ${search.outfmt}` : `outfmt ${own}`} are the CLI's file (${sent.length} of ${cli.length} bytes)`);
  }
  const signals = run.streams.get(9) || Buffer.alloc(0);
  assert.equal(signals.length % 8, 0, `${label}: signals of 8 bytes (stream 9)`);
  const dropped = Array.from({ length: signals.length / 8 }, (_, i) => {
    assert.equal(signals.readUInt32LE(8 * i + 4), 0xfffffffe, `${label}: the place of the error of a dropped output is the run's`);
    return signals.readUInt32LE(8 * i);
  }).sort((a, b) => a - b);
  // The run's archive (stream 13, version 19; line WUX's WUX-3 W1) is dropped with them, unless the argv's own
  // -outfmt is 11, whose output is the archive.
  const others = FORMATS[program].filter((format) => format !== own);
  if (parseInt(outfmt, 10) !== 11) others.push(ARCHIVE_STREAM);
  if (dropped.length > 0) assert.deepEqual(dropped, others, `${label}: the outputs that the failed run drops (stream 9)`);
  for (const format of others) assert.ok(!run.streams.has(format), `${label}: nothing of the dropped outfmt ${format}`);
  assert.ok(!run.streams.has(1), `${label}: no HSP records`);
  // `"sends"`: the formats whose report of the batches before the failure is over the adapter's chunk (1 MiB), which the
  // run sends before it fails (review L3, 2026-11-20).
  for (const format of search.sends || []) {
    assert.ok((run.streams.get(format) || Buffer.alloc(0)).length > 0, `${label}: outfmt ${format} sent before the failure`);
  }
  if (search.prolog === false) {
    assert.equal(expected.outputs.get(0).length, 0, `${label}: the CLI writes no outfmt 0 before the failure`);
  } else {
    assert.ok(expected.outputs.get(0).length > 0, `${label}: the CLI's outfmt 0 file has the prolog`);
  }
}

// The IDs that the outputs of `run` show for its records: those that register_inputs read (`shownIds`), each subject that
// the run found as a query (`-parse_deflines`) with the found query's ID, which every row of the run shows for it, and
// its letters (`subjectLengths`), which every output shows for it (the run's *found* response on stream 2, abi_v2.md §9;
// decisions D-53-1 and D-53-2). Only a run that read its inputs with their IDs finds one. A run of -db (`database`) ends
// with the *database* response instead: whether its list restricted the database (abi_v2.md §9).
function withFound(shownIds, run, label, database) {
  if (!run.streams.has(2)) return shownIds;
  const response = JSON.parse(run.streams.get(2).toString());
  if (database) {
    assert.deepEqual(Object.keys(response), ["list_applied"], `${label}: a run of -db ends with the database response`);
    assert.equal(typeof response.list_applied, "boolean", `${label}: the database response says whether a list was applied`);
    return shownIds;
  }
  assert.ok(shownIds, `${label}: a found response from a run that read no IDs of its inputs`);
  const { subjects } = response;
  const subject = [...shownIds.subject];
  const subjectLengths = new Map();
  for (const { index, shown_id, length } of subjects) {
    assert.ok(Number.isInteger(index) && index >= 0 && index < subject.length, `${label}: the found subject ${index} is a record of the subject`);
    assert.equal(typeof shown_id, "string", `${label}: the found subject ${index} has its shown ID`);
    assert.ok(Number.isInteger(length) && length >= 0, `${label}: the found subject ${index} has its letters`);
    subject[index] = shown_id;
    subjectLengths.set(index, length);
  }
  return { query: shownIds.query, subject, subjectLengths };
}

// The PHI-BLAST tables compared with the CLI's, and the occurrences with subjects that outfmt 0 shows in no table, those of a
// query whose first occurrence has none (`checkPhiTables`).
let phiTablesCompared = 0;
let phiOccurrencesUntabled = 0;

// Stream 15 in psiblast's PHI-BLAST round (`objects`, abi_v2.md §8): each occurrence's table has the five columns of every
// other description table from the one producer of their values, run on the occurrence's HSPs. Every subject of an
// occurrence's table has its row, and Max Score and E value of the objects of each occurrence are those of that occurrence's
// table in outfmt 0 (`out0`, the run's stream 0, which the case compares with the CLI's), `Score (Bits)` and `E Value`, row by
// row: the k-th table with rows of the reports' first rounds is the k-th occurrence with subjects of a query whose first
// occurrence has subjects, its rows the first `-num_descriptions` rows, each of one object or of the objects of one `joined` list. A query whose first occurrence
// has none has `No hits found` there and no table, whatever its other occurrences found (NCBI's blast_format.cpp:2110-2116,
// LOSAT's `write_phi_round_report`), so its occurrences' objects have no rows in outfmt 0 to compare. Not compared under
// -html, without outfmt 0, or where outfmt 0 is another search than outfmt 6 (abi_v2.md §7: its hit list can be another).
// `joined`: the case's lists of the subjects (`s_idx`) that are one hit, in the order of their objects.
function checkPhiTables(objects, out0, argv, html, label, joined) {
  for (const object of objects) {
    assert.ok(Number.isInteger(object.occurrence) && object.occurrence >= 1 && object.text !== null, `${label}: the PHI round's subject ${object.s_idx} has its row in an occurrence's table`);
  }
  if (out0 === undefined || out0.length === 0 || html || hitListSize(argv, 0) !== hitListSize(argv, 6)) return;
  const tables = [];
  const lines = out0.toString().split("\n");
  let round = 0;
  for (let at = 0; at < lines.length; at++) {
    const heading = /^Results from round (\d+)\s*$/.exec(lines[at]);
    if (heading) round = Number(heading[1]);
    else if (round === 1 && lines[at].startsWith("Sequences producing significant alignments:")) {
      const rows = [];
      for (at += 2; at < lines.length && lines[at] !== ""; at++) rows.push(lines[at].trim().split(/\s+/).slice(-2));
      if (rows.length > 0) tables.push(rows);
    }
  }
  const at = argv.lastIndexOf("-num_descriptions");
  const shown = at < 0 ? 500 : Number(argv[at + 1]);
  const groups = [];
  for (const object of objects) {
    const last = groups[groups.length - 1];
    if (last !== undefined && last.q_idx === object.q_idx && last.occurrence === object.occurrence) last.objects.push(object);
    else groups.push({ q_idx: object.q_idx, occurrence: object.occurrence, objects: [object] });
  }
  const tabled = new Set(groups.filter(({ occurrence }) => occurrence === 1).map(({ q_idx }) => q_idx));
  const described = shown > 0 ? groups.filter(({ q_idx }) => tabled.has(q_idx)) : [];
  assert.equal(tables.length, described.length, `${label}: a table with rows in outfmt 0 for each occurrence with subjects`);
  described.forEach((group, i) => {
    const where = `${label}: query ${group.q_idx}, occurrence ${group.occurrence}`;
    // Subjects that are one hit share one table row, and each has its object with that row's values (abi_v2.md §8).
    // The case names them (`joined`); the join ends with v0.3.0, where each subject has a row of its own.
    const rows = [];
    for (const object of group.objects) {
      const hit = joined.find((subjects) => subjects.includes(object.s_idx));
      const last = rows[rows.length - 1];
      if (hit !== undefined && last !== undefined && last.hit === hit) last.objects.push(object);
      else rows.push({ hit, objects: [object] });
    }
    for (const { hit, objects: [first, ...others] } of rows.filter((row) => row.hit !== undefined)) {
      assert.deepEqual([first, ...others].map(({ s_idx }) => s_idx), hit, `${where}: one object for each subject of a joined row`);
      for (const other of others) assert.deepEqual({ ...other, s_idx: first.s_idx }, first, `${where}: subject ${other.s_idx} has the values of its joined row`);
    }
    const values = rows.slice(0, shown).map(({ objects: [{ text }] }) => [text.max_score.trim(), text.e_value]);
    assert.deepEqual(tables[i], values, `${where}: Max Score and E value of stream 15 are the CLI's table`);
  });
  phiTablesCompared += described.length;
  if (shown > 0) phiOccurrencesUntabled += groups.length - described.length;
}

function checkHits(streams, program, label, queryIds, shownIds, database = false, html = false, phi = false, argv = [], joined = []) {
  const objects = (stream) => (streams.get(stream) || Buffer.alloc(0)).toString().split("\n").filter(Boolean).map((line) => JSON.parse(line));
  const records = objects(1);
  // Stream 15 (ABI version 21): the values of NCBI's description table, one object for each query, subject and round of the
  // records, in the order of their first records. In psiblast's PHI-BLAST search (`phi`, the argv's `-phi_pattern`), the
  // records of its first round, PHI-BLAST's (round 1, or no `round` in a search of one round), name the pattern occurrence
  // of their HSP (`occurrence`), and the objects are one for each occurrence and subject, with the occurrence
  // (`checkPhiTables`); the records of the later rounds, and of every other search, name none (abi_v2.md §8). A PHI-BLAST
  // batch's records name the query that its reports name, the batch's first (decision D-78-Q1); `argv`, the run's words.
  const phiRound = ({ round }) => Boolean(phi) && (round === undefined || round === 1);
  for (const record of records) {
    if (phiRound(record)) {
      assert.ok(Number.isInteger(record.occurrence) && record.occurrence >= 1, `${label}: a record of the PHI round names its occurrence`);
    } else {
      assert.equal(record.occurrence, undefined, `${label}: a record outside a PHI round names no occurrence`);
    }
  }
  const pairOf = ({ q_idx, s_idx, round = 0, occurrence = 0 }) => `${q_idx}:${s_idx}:${round}:${occurrence}`;
  const scores = objects(15);
  assert.deepEqual(scores.map(pairOf), [...new Set(records.map(pairOf))], `${label}: the pairs of stream 15`);
  if (phi) checkPhiTables(scores.filter(phiRound), streams.get(0), argv, html, label, joined);
  // A stream without bytes (a search without hits) is never emitted. A PHI-BLAST search writes a query's messages in its
  // report, each after an empty line, where the other searches write them to the standard error: a query without letters
  // ("Query_1 e1 empty: Sequence contains no data "), or every query where NCBI's PHI-BLAST table has no Karlin block for
  // the matrix and gap costs ("Query_1 <title> : Matrix PAM250 not allowed in PHI-BLAST", then a line of one space;
  // `PhiCall::no_statistics`); a query's further message follows on a line that starts with a space (" Sequence contains
  // no data " after the matrix's message of a query without letters), as no row of outfmt 6 does.
  const out6 = streams.get(6) || Buffer.alloc(0), out0 = streams.get(0) || Buffer.alloc(0);
  const lines = out6.toString().split("\n");
  const rows = lines.filter((line, at) => line.length > 0 && !(program === "psiblast" && line === "Search has CONVERGED!")
    && !(Boolean(phi) && (line.startsWith(" ") || (at > 0 && lines[at - 1] === ""))));
  assert.equal(records.length, rows.length, `${label}: one record per outfmt 6 row`);
  const ranks = new Map(), subjectOf = new Map();
  // BLASTN's matrix-only scoring (`-task rmblastn`, reward 0 and penalty 0) opens its report with
  // RMBLASTN and shows the raw score alone (` Score = 27204`; blast_format.cpp:168-177,
  // showalign.cpp:3586-3591,3605); the other searches show `<bits> bits (<raw>),`.
  const rawScoreOnly = out0.subarray(0, 9).toString() === "RMBLASTN ";
  records.forEach((record, index) => {
    assert.equal(record.index, index, `${label}: index`);
    const rankKey = `${record.q_idx}:${record.round ?? 0}`;
    const rank = ranks.get(rankKey) || 0;
    assert.equal(record.rank, rank, `${label}: rank`);
    ranks.set(rankKey, rank + 1);
    const row = out6.subarray(record.out6[0], record.out6[1]).toString();
    assert.equal(row.trimEnd(), rows[index], `${label}: out6 of HSP ${index}`);
    const fields = row.trimEnd().split("\t");
    assert.deepEqual(fields.slice(6, 10).map(Number), [record.q_start, record.q_end, record.s_start, record.s_end], `${label}: coordinates of HSP ${index}`);
    // The records come in query order, each with the index of its query among the registered
    // records (a block search numbers a block's queries from the block's first query); where the
    // query's id (`register`'s response) is an accession-like word, it is the row's qseqid.
    if (queryIds) {
      assert.ok(record.q_idx < queryIds.length, `${label}: q_idx of HSP ${index} within the registered queries`);
      if (index > 0) assert.ok(record.q_idx >= records[index - 1].q_idx, `${label}: q_idx order at HSP ${index}`);
      const id = queryIds[record.q_idx];
      if (/^[A-Za-z_]+[0-9]+(\.[0-9]+)?$/.test(id)) assert.equal(fields[0], id, `${label}: q_idx of HSP ${index}`);
      if (shownIds) assert.equal(fields[0], shownIds.query[record.q_idx], `${label}: the shown query ID of HSP ${index}`);
    } else {
      assert.ok(record.query_length > 0, `${label}: query_length of file-query HSP ${index}`);
    }
    if (database) {
      // A subject of a database is no registered record: `s_idx` is its OID in the database (abi_v2.md §8),
      // and every row of one OID shows that subject's ID.
      const shown = subjectOf.get(record.s_idx) ?? fields[1];
      assert.equal(fields[1], shown, `${label}: the subject ID of OID ${record.s_idx} at HSP ${index}`);
      subjectOf.set(record.s_idx, shown);
    } else if (shownIds) {
      // Every row of a subject record shows the run's one ID for it (`withFound`; decision D-53-1).
      assert.equal(fields[1], shownIds.subject[record.s_idx], `${label}: the shown subject ID of HSP ${index}`);
    }
    // A subject beyond the alignments that outfmt 0 shows (for example BLASTN's 250) has
    // no section and no heading.
    if (record.out0 === null) {
      assert.equal(record.out0_subject, null, `${label}: out0_subject of HSP ${index} without a section`);
      return;
    }
    const section = out0.subarray(record.out0[0], record.out0[1]).toString();
    // A subject whose title NCBI cannot decode (pd.undec.*, under -parse_deflines) has an empty
    // heading, and NCBI's line stands in place of each alignment (showalign.cpp:1976-1981;
    // LOSAT's report/pairwise.rs write_skipped_alignment; line WQA's sweep, D7, 2026-11-19).
    if (/^Sequence with id \S+ no longer exists in database\.\.\.alignment skipped\n$/.test(section)) {
      assert.equal(record.out0_subject[0], record.out0_subject[1], `${label}: the empty heading of HSP ${index}`);
      assert.ok(record.out0_subject[1] <= record.out0[0], `${label}: out0_subject of HSP ${index}`);
      return;
    }
    assert.ok(section.startsWith(" Score ="), `${label}: out0 of HSP ${index}`);
    const score = rawScoreOnly ? section.startsWith(` Score = ${record.raw_score}\n`) : section.includes(`bits (${record.raw_score}),`);
    assert.ok(score, `${label}: raw score in out0 of HSP ${index}`);
    const heading = out0.subarray(record.out0_subject[0], record.out0_subject[1]).toString();
    // A local id that is not shown leaves "> " before the title; under -parse_deflines the
    // heading starts with the subject's id (`>BK000001.1 TPA: third party`; line WQA's sweep, D7, 2026-11-19),
    // as it does for a subject of a database, whose ids the database holds (line WQA D12a, 2026-11-20).
    // Under -html NCBI writes an anchor first in a heading whose id is not shown (`><a name=Subject_1></a> s1`,
    // the bytes of html.bp.s.f0): the raw prefix is "><a ", not "> " (line RG T4a2, 2026-11-23).
    const prefix = shownIds || database ? ">" : html ? "><a " : "> ";
    assert.ok(heading.startsWith(prefix) && record.out0_subject[1] <= record.out0[0], `${label}: out0_subject of HSP ${index}`);
    // A subject that the run found as a query has the found query's letters in its heading (`Length=`), those that its
    // *found* response gives (`withFound`; decision D-53-2).
    const foundLength = database ? undefined : shownIds?.subjectLengths?.get(record.s_idx);
    if (foundLength !== undefined) {
      assert.equal(heading.match(/\nLength=(\d+)\n/)?.[1], String(foundLength), `${label}: the found subject's Length= of HSP ${index}`);
    }
  });
  return records.length;
}

// An input of several windows is read once. A read that the host fails (abi_v2.md §3, §4), at any window: the call fails
// with the engine's words, whatever it read before, emits nothing, takes no handle, and the next call works.
function checkHostReadFailure(reactor) {
  const contig = `${"ACGTTGCA".repeat(10)}\n`.repeat(40000);
  const query = Buffer.from(`>a one\n${contig}>b \n${contig}`), subject = Buffer.from(`>s\n${contig}>t\n${contig}`);
  const argv = "blastn\0-query\0q\0-subject\0s\0-parse_deflines";
  for (const [name, args, statusOf] of [
    ["losat_web2_register", ["blastn", 0, 1, 0, query], (call) => call.status > 0],
    ["losat_web2_register", ["blastn", 1, 1, 0, subject], (call) => call.status > 0],
    ["losat_web2_register_inputs", [argv, query, subject], (call) => call.status === 0],
  ]) {
    const whole = reactor.call(name, ...args), { reads, given } = reactor;
    assert.ok(statusOf(whole), whole.error);
    assert.ok(reads >= 4, `${name}: ${reads} reads`);
    assert.equal(given, args.reduce((sum, arg) => sum + (Buffer.isBuffer(arg) ? arg.length : 0), 0), `${name}: every byte once`);
    const handles = () => whole.streams.get(2).toString().match(/"handle":\d+/g).map((handle) => Number(handle.slice(9)));
    for (const handle of handles()) assert.equal(reactor.call("losat_web2_release", handle).status, 0);
    const next = Math.max(...handles()) + 1;
    for (let answered = 0; answered < reads; answered++) {
      reactor.answers = answered;
      const failed = reactor.call(name, ...args);
      reactor.answers = Infinity;
      assert.deepEqual([failed.status, failed.error, failed.streams.size], [-1, "the host could not read the input", 0], `${name}, read ${answered}`);
      assert.equal(reactor.reads, answered + 1, "the module asks for no more after a failure");
    }
    const again = reactor.call(name, ...args);
    assert.ok(statusOf(again), again.error);
    const taken = again.streams.get(2).toString().match(/"handle":\d+/g).map((handle) => Number(handle.slice(9)));
    assert.equal(Math.min(...taken), next, "a call that failed took no handle");
    assert.deepEqual(again.frames, whole.frames, `${name} after a failure`);
    for (const handle of taken) assert.equal(reactor.call("losat_web2_release", handle).status, 0);
  }
}

// A record longer than LOSAT reads is refused before the reader takes memory for its letters, which the
// module could not get. The host makes the input's bytes as they are asked for.
function checkLongRecord(reactor) {
  const line = 1 << 20, letters = 2 ** 31;
  const input = {
    length: line + letters + Math.ceil(letters / (line - 1)),
    subarray(from, to) {
      const bytes = Buffer.alloc(to - from, "A");
      if (from === 0) bytes.write(">");
      for (let end = Math.ceil((from + 1) / line) * line - 1; end < to; end += line) bytes[end - from] = 10;
      return bytes;
    },
  };
  const before = reactor.memory().buffer.byteLength;
  const refused = reactor.call("losat_web2_register", "blastn", 1, 1, 0, input);
  assert.deepEqual([refused.status, refused.error], [-1, "a subject record longer than 2147483647 letters is not supported by LOSAT's BLASTN"]);
  const grown = reactor.memory().buffer.byteLength - before;
  assert.ok(grown < 64 * 2 ** 20, `the refusal took ${grown} bytes`);
}

// The memory of many long records is about the input's length (abi_v2.md §3), each input in an instance of its own: records on
// one line each, in both cases, and long records in lines of 80 with short ones between, which must not take the place of the
// next long record's letters. The allocator's holes show only here (record_memory.rs counts blocks).
async function checkManyLongRecords(engine) {
  const lines = (letters) => `${"ACGTTGCAAC".repeat(8)}\n`.repeat(letters / 80);
  const line = `${`${"ACGTTGCAAC".repeat(30)}${"acgttgcaac".repeat(20)}`.repeat(3000)}\n`;
  const inputs = {
    "one line each": Array(40).fill(line),
    "short ones between": Array(30).fill([lines(1_500_000), ...Array(120).fill(lines(2_000))]).flat(),
  };
  for (const [name, records] of Object.entries(inputs)) {
    const text = Buffer.from(records.map((letters, record) => `>c${record}\n${letters}`).join(""));
    const { reactor, close } = await engine.open();
    const before = reactor.memory().buffer.byteLength;
    const registered = reactor.call("losat_web2_register", "blastn", 1, 1, 0, text);
    assert.ok(registered.status > 0, registered.error);
    const grown = reactor.memory().buffer.byteLength - before;
    assert.ok(grown < text.length + 16 * 2 ** 20, `${name}: ${text.length} bytes of long records took ${grown} bytes`);
    await close();
  }
  return Object.keys(inputs).length;
}

// describe, validate, register and scan: the responses and errors the application sees.
function checkSurface(reactor, native) {
  for (const program of Object.keys(FORMATS)) {
    const described = reactor.call("losat_web2_describe", program);
    assert.equal(described.status, 0, described.error);
    const description = JSON.parse(described.streams.get(2).toString());
    assert.deepEqual(description.formats, FORMATS[program], `${program}: formats`);
    const flags = description.parameters.map((parameter) => parameter.flag);
    assert.ok(flags.includes("-evalue") && flags.includes("-query"), `${program}: parameters`);
    assert.ok(!flags.includes("-outfmt") && !flags.includes("-out") && !flags.includes("-num_threads"), `${program}: adapter-owned options`);
    assert.ok(flags.includes("-num_descriptions") && flags.includes("-num_alignments"), `${program}: hit list options`);
    if (program === "tblastn") {
      assert.ok(description.subject_gencodes.includes(32), "tblastn: genetic code 32");
      assert.ok(flags.includes("-in_pssm"), "tblastn: -in_pssm");
    }
    if (program === "psiblast") {
      for (const flag of ["-in_msa", "-in_pssm", "-num_iterations", "-out_pssm", "-out_ascii_pssm", "-save_pssm_after_last_round", "-save_each_pssm"]) {
        assert.ok(flags.includes(flag), `psiblast: ${flag}`);
      }
    }
    if (program === "blastx") assert.ok(description.query_gencodes.includes(11) && !("subject_gencodes" in description), "blastx: the query's genetic codes");
    if (program === "blastn") {
      assert.ok(flags.includes("-template_type") && flags.includes("-template_length"), "blastn: dc-megablast templates");
      assert.ok(flags.includes("-window_masker_db"), "blastn: -window_masker_db");
      const task = description.parameters.find((parameter) => parameter.flag === "-task");
      // The help is NCBI's comment of -task; the tasks are its choices (NCBI's set, in the order of NCBI's Web page).
      assert.equal(task.help, "Task to execute", "blastn: NCBI's help of -task");
      assert.deepEqual(task.choices, ["megablast", "dc-megablast", "blastn", "blastn-short", "rmblastn"], "blastn: tasks in -task's choices");
    }
  }
  // validate: accepted argv, and CLI errors with the CLI's words. An accepted argv says whether its run reads the inputs
  // with NCBI's data loaders on and with -parse_deflines on (the *validation* JSON, abi_v2.md §9; D16 and X7-5).
  const accepted = reactor.call("losat_web2_validate", argvOf(["blastp", "-query", "q", "-subject", "s"]));
  assert.equal(accepted.status, 0);
  assert.deepEqual(JSON.parse(accepted.streams.get(2).toString()), { data_loaders: true, parse_deflines: false });
  const acceptedPd = reactor.call("losat_web2_validate", argvOf(["blastp", "-query", "q", "-subject", "s", "-parse_deflines"]));
  assert.equal(acceptedPd.status, 0);
  assert.deepEqual(JSON.parse(acceptedPd.streams.get(2).toString()), { data_loaders: true, parse_deflines: true });
  const acceptedPdDry = reactor.call("losat_web2_validate", argvOf(["blastp", "-query", "q", "-subject", "s", "-parse_deflines", "-dryrun"]));
  assert.equal(acceptedPdDry.status, 0);
  assert.deepEqual(JSON.parse(acceptedPdDry.streams.get(2).toString()), { data_loaders: true, parse_deflines: false });
  // NCBI's application start (abi_v2.md §4 `losat_web2_start`, line RG E1w-3a): the *start* JSON, the
  // file of -conffile as a registry file (kind 2), and -dryrun.
  const started = reactor.call("losat_web2_start", argvOf(["tblastx", "-query", "q", "-subject", "s", "-conffile", "e1w3a.ini", "-logfile", "run.log", "-dryrun"]));
  assert.equal(started.status, 0, started.error);
  assert.deepEqual(JSON.parse(started.streams.get(2).toString()), {
    conffile: "e1w3a.ini",
    log_file: "run.log",
    log_file_name: "run.log",
    strategy_file: null,
    dry_run: true,
    register_inputs: false,
    prints: null,
    database: false,
    query_file: null,
    out_pssm: null,
    out_ascii_pssm: null,
    save_each_pssm: false,
  });
  const normalizedLog = reactor.call("losat_web2_start", argvOf(["tblastx", "-query", "q", "-subject", "s", "-logfile", "logs/"]));
  assert.equal(normalizedLog.status, 0, normalizedLog.error);
  assert.equal(JSON.parse(normalizedLog.streams.get(2).toString()).log_file, "logs/");
  assert.equal(JSON.parse(normalizedLog.streams.get(2).toString()).log_file_name, "logs");
  // The strategy file's name is the command line's file, as a run names it on stream 8 (line RG item F1w-r2).
  const normalizedStrategy = reactor.call("losat_web2_start", argvOf(["blastp", "-query", "q", "-subject", "s", "-export_search_strategy", "./out/../s.asn"]));
  assert.equal(normalizedStrategy.status, 0, normalizedStrategy.error);
  assert.equal(JSON.parse(normalizedStrategy.streams.get(2).toString()).strategy_file, "s.asn");
  const parsed = reactor.call("losat_web2_start", argvOf(["blastn", "-query", "q", "-subject", "s", "-parse_deflines"]));
  assert.equal(JSON.parse(parsed.streams.get(2).toString()).register_inputs, true, "-parse_deflines reads the inputs together");
  const conffile = argvOf(["blastp", "-query", "q", "-subject", "s", "-conffile", "e1w3a.ini", "-outfmt", "x", "-dryrun"]);
  assert.equal(reactor.call("losat_web2_validate", conffile).error, 'Critical: (106.23) Registry file "e1w3a.ini" not found, aborting.');
  const registry = Buffer.from("[BLAST]\n");
  const begunRegistry = reactor.call("losat_web2_file_begin", 2, "e1w3a.ini", registry.length);
  assert.ok(begunRegistry.status > 0, begunRegistry.error);
  assert.equal(reactor.call("losat_web2_file_chunk", begunRegistry.status, registry).status, 0);
  const endedRegistry = reactor.call("losat_web2_file_end", begunRegistry.status);
  assert.equal(JSON.parse(endedRegistry.streams.get(2).toString()).kind, "registry");
  assert.equal(reactor.call("losat_web2_validate", conffile).status, 0, "a dry run reads no -outfmt");
  assert.equal(reactor.call("losat_web2_file_release", begunRegistry.status).status, 0);
  // `[BLAST] DATA_LOADERS=none` of the registry turns the data loaders off (blast_scope_src.cpp:78-80).
  const noLoaders = Buffer.from("[BLAST]\nDATA_LOADERS=none\n");
  const begunNoLoaders = reactor.call("losat_web2_file_begin", 2, "nol.ini", noLoaders.length);
  assert.equal(reactor.call("losat_web2_file_chunk", begunNoLoaders.status, noLoaders).status, 0);
  assert.equal(reactor.call("losat_web2_file_end", begunNoLoaders.status).status, 0);
  const off = reactor.call("losat_web2_validate", argvOf(["blastp", "-query", "q", "-subject", "s", "-conffile", "nol.ini"]));
  assert.equal(off.status, 0, off.error);
  assert.deepEqual(JSON.parse(off.streams.get(2).toString()), { data_loaders: false, parse_deflines: false });
  const offPd = reactor.call("losat_web2_validate", argvOf(["blastp", "-query", "q", "-subject", "s", "-conffile", "nol.ini", "-parse_deflines"]));
  assert.equal(offPd.status, 0, offPd.error);
  assert.deepEqual(JSON.parse(offPd.streams.get(2).toString()), { data_loaders: false, parse_deflines: true });
  assert.equal(reactor.call("losat_web2_file_release", begunNoLoaders.status).status, 0);
  for (const argv of [["blastp", "-query", "q", "-subject", "s", "-evalue", "abc"],
                      ["tblastn", "-query", "q", "-subject", "s", "-db_gencode", "7"],
                      ["blastn", "-query", "q", "-subject", "s", "-nosuchoption", "1"],
                      ["blastn", "-query", "q", "-subject", "s", "-task", "dc-megablast", "-template_type", "coding"],
                      ["blastn", "-query", "q", "-subject", "s", "-task", "dc-megablast", "-template_type", "coding",
                       "-template_length", "17"]]) {
    const validated = reactor.call("losat_web2_validate", argvOf(argv));
    assert.equal(validated.status, -1, argv.join(" "));
    const cli = require("node:child_process").spawnSync(native, argv);
    assert.equal(validated.error, cli.stderr.toString(), `${argv.join(" ")}: the CLI's message`);
  }
  // BLASTX's ranges (line SX, DW-39): validate reads their syntax, the subject range first.
  const blastx = ["blastx", "-query", "q", "-subject", "s"];
  assert.equal(reactor.call("losat_web2_validate", argvOf([...blastx, "-query_loc", "1-9", "-subject_loc", "2-5"])).status, 0);
  assert.match(reactor.call("losat_web2_validate", argvOf([...blastx, "-query_loc", "9-1", "-subject_loc", "5-2"])).error,
               /^LOSAT engine error: Invalid specification of subject location/);
  assert.match(reactor.call("losat_web2_validate", argvOf([...blastx, "-query_loc", "9-1"])).error,
               /^LOSAT engine error: Invalid specification of query location/);
  // The host validates the argv that it runs, with its -num_threads, so a -num_threads in
  // the user's words is a repeated option (abi_v2.md §7). The adapter parses the argv as the
  // CLI does, so the whole message (its usage line too) and an unknown program's are the CLI's.
  for (const argv of [["blastn", "-query", "q", "-subject", "s", "-num_threads", "2", "-num_threads", "1"],
                      ["nosuch", "-query", "q", "-subject", "s"]]) {
    const validated = reactor.call("losat_web2_validate", argvOf(argv));
    assert.equal(validated.status, -1, argv.join(" "));
    const cli = require("node:child_process").spawnSync(native, argv);
    assert.equal(validated.error, cli.stderr.toString(), `${argv.join(" ")}: the CLI's error`);
  }
  // -outfmt (WA2-OP-03, W11): the formats that the CLI writes and 6 and 7 with fields are valid (13 and 14 without
  // the CLI's -out), and the CLI's errors have the CLI's words.
  for (const outfmt of ["6", "0", "6 qseqid sseqid pident", "7 std qcovs", "5", "9", "10 qseqid", "11", "13", "14", "16", "17 SQ", "20"]) {
    assert.equal(reactor.call("losat_web2_validate", argvOf(["blastn", "-query", "q", "-subject", "s", "-outfmt", outfmt])).status, 0, outfmt);
  }
  for (const [program, outfmt] of [["blastp", "13"], ["blastx", "11"], ["blastx", "14"]]) {
    assert.equal(reactor.call("losat_web2_validate", argvOf([program, "-query", "q", "-subject", "s", "-outfmt", outfmt])).status, 0, `${program} ${outfmt}`);
  }
  // The CLI reads the files before its formatting handler checks the delimiter: real files.
  const files = ["-query", path.join(ROOT, "LOSAT/tests/fasta/outfmt0/mask_query.fasta"),
                 "-subject", path.join(ROOT, "LOSAT/tests/fasta/outfmt0/mask_subject.fasta")];
  for (const outfmt of ["abc", "99", "6 delim=; qseqid staxids"]) {
    const argv = ["blastn", ...files, "-outfmt", outfmt];
    const validated = reactor.call("losat_web2_validate", argvOf(argv));
    assert.equal(validated.status, -1, outfmt);
    const cli = require("node:child_process").spawnSync(native, argv);
    assert.equal(validated.error, cli.stderr.toString(), `-outfmt ${outfmt}: the CLI's message`);
  }
  assert.match(reactor.call("losat_web2_validate", argvOf(["blastp", "-query", "q", "-subject", "s", "-out", "x"])).error, /not accepted/);
  // The tasks of Session SD and line RG X6, and NCBI's option check of a template
  // (blast_options.c:1247-1261).
  for (const task of ["dc-megablast", "blastn-short", "rmblastn"]) {
    assert.equal(reactor.call("losat_web2_validate", argvOf(["blastn", "-query", "q", "-subject", "s", "-task", task])).status, 0, task);
  }
  assert.match(reactor.call("losat_web2_validate", argvOf(["blastn", "-query", "q", "-subject", "s", "-task", "dc-megablast",
                                                    "-word_size", "13"])).error,
               /^LOSAT query\/options error: Invalid discontiguous template parameters: word size must be either 11 or 12/);
  // BLASTN scores without a Karlin-Altschul table row (WA-FM-01). The CLI meets the tables only
  // when some query context has an ungapped Karlin-Altschul block, which depends on the query's
  // letters (a query of N only has none: a warning and rc 0). `validate` has no query, so it
  // accepts these scores and `run` rejects them; whatever `validate` rejects, the CLI rejects
  // with the same message.
  {
    const dir = fs.mkdtempSync(path.join(os.tmpdir(), "losat-v-abi-scores-"));
    const acgt = "ACGTACGTAGCTAGCTAGGATCGATCGATCGTAGCTAGCTAGCTAGGCTAGCATCGATCGA";
    fs.writeFileSync(path.join(dir, "acgt.fa"), `>mq1 query\n${acgt}\n`);
    fs.writeFileSync(path.join(dir, "n.fa"), `>mq1 query\n${"N".repeat(60)}\n`);
    fs.writeFileSync(path.join(dir, "b.fa"), `>mq1 query\n${acgt}B\n`);
    fs.writeFileSync(path.join(dir, "s.fa"), `>ms1\n${acgt}\n`);
    const env = Object.fromEntries(Object.entries(process.env).filter(([name]) => !name.startsWith("LOSAT_")));
    const cases = [
      // [query, extra options, the CLI's exit status]
      ["acgt.fa", ["-reward", "7"], 0], ["acgt.fa", ["-reward", "3", "-penalty", "-1"], 0],
      ["acgt.fa", ["-task", "blastn", "-reward", "5", "-penalty", "-1"], 0],
      ["acgt.fa", ["-task", "blastn", "-reward", "7"], 3], ["n.fa", ["-task", "blastn", "-reward", "7"], 0],
      ["b.fa", ["-reward", "3", "-penalty", "-1"], null], ["acgt.fa", ["-reward", "2", "-penalty", "-1"], 3],
    ];
    for (const [query, extra, status] of cases) {
      const label = `${query} ${extra.join(" ")}`;
      const argv = ["blastn", "-query", path.join(dir, query), "-subject", path.join(dir, "s.fa"), ...extra];
      const cli = require("node:child_process").spawnSync(native, [...argv, "-outfmt", "6"], { env });
      if (status === null) assert.notEqual(cli.status, 0, label);
      else assert.equal(cli.status, status, label);
      if (cli.status === 0) assert.match(cli.stderr.toString(), /^Warning: \[blastn\] Query_1 mq1 query: Could not calculate ungapped Karlin-Altschul/, label);
      const validated = reactor.call("losat_web2_validate", argvOf(argv));
      assert.equal(validated.status, 0, `${label}: validate leaves the tables to run`);
    }
    // What validate rejects (the options' checks), the CLI rejects with the same message.
    const options = ["blastn", "-query", path.join(dir, "acgt.fa"), "-subject", path.join(dir, "s.fa"), "-reward", "7", "-evalue", "0"];
    const validated = reactor.call("losat_web2_validate", argvOf(options));
    assert.equal(validated.status, -1);
    const cli = require("node:child_process").spawnSync(native, options, { env });
    assert.equal(validated.error, cli.stderr.toString(), "the CLI's message");
    fs.rmSync(dir, { recursive: true });
  }
  // register and the scan of the program's input (the TBLASTN query, NCBI's protein reader) agree on a
  // multi-record input, in chunks of any size.
  const input = fs.readFileSync(path.join(ROOT, "docs/evidence/tlosan_stage_c/multi_query_20260924/query.faa"));
  const registered = reactor.call("losat_web2_register", "tblastn", 0, 1, 0, input);
  assert.ok(registered.status > 0, registered.error);
  const records = recordAnswer(registered, "register", "register of a TBLASTN query").records;
  const scanner = reactor.call("losat_web2_scan_begin", "tblastn", 0, 1, 0).status;
  assert.ok(scanner > 0);
  for (let at = 0; at < input.length; at += 37) {
    assert.equal(reactor.call("losat_web2_scan_chunk", scanner, input.subarray(at, at + 37)).status, 0);
  }
  const scanned = reactor.call("losat_web2_scan_end", scanner);
  assert.equal(scanned.status, 0, scanned.error);
  const index = recordAnswer(scanned, "scan", "scan of a TBLASTN query").records;
  assert.deepEqual(index.map((r) => [r.id, r.length]), records.map((r) => [r.id, r.length]), "scan and register agree");
  assert.equal(reactor.call("losat_web2_release", registered.status).status, 0);
  assert.equal(reactor.call("losat_web2_release", registered.status).status, -1, "a released handle is gone");
  // The columns of stream 16 (abi_v2.md §5; version 23; line WPUB-DB-READ, item WPUB-DBREAD-COLS, 2026-12-22). Many
  // records: their IDs (1.4 MB) and letter counts (2.8 MB of float64) span several frames, and each record keeps its
  // ID, offsets, letters and counts. IDs with a byte-order mark, bytes that are not UTF-8, other letters, and none.
  // An input without records: none, and no frame.
  const scanOf = (program, bytes, label) => {
    const scanner = reactor.call("losat_web2_scan_begin", program, 0, 1, 0).status;
    if (bytes.length > 0) assert.equal(reactor.call("losat_web2_scan_chunk", scanner, bytes).status, 0, label);
    const ended = reactor.call("losat_web2_scan_end", scanner);
    return { ended, records: recordAnswer(ended, "scan", label).records };
  };
  const recordText = (at) => `>record-${String(at).padStart(12, "0")} x\nACGTN\n`, step = recordText(0).length;
  const many = Buffer.from(Array.from({ length: 70000 }, (_, at) => recordText(at)).join(""));
  const manyScan = scanOf("blastn", many, "many records");
  const framesOf = (field) => manyScan.ended.frames.filter((frame) => frame.readUInt32LE(0) === field).length;
  assert.ok(framesOf(0) >= 2 && framesOf(7) >= 3, `many records: the IDs in ${framesOf(0)} frames, the counts in ${framesOf(7)}`);
  assert.deepEqual(manyScan.records, Array.from({ length: 70000 }, (_, index) => ({
    index, id: `record-${String(index).padStart(12, "0")}`, header_offset: step * index, sequence_offset: step * index + step - 6,
    end_offset: step * (index + 1), length: 5, residue_counts: { A: 1, C: 1, G: 1, N: 1, T: 1 },
  })), "many records: the scan");
  const manyRegistered = reactor.call("losat_web2_register", "blastn", 0, 1, 0, many);
  assert.deepEqual(recordAnswer(manyRegistered, "register", "many records: register").records.map(({ id, length }) => [id, length]),
                   manyScan.records.map(({ id, length }) => [id, length]), "many records: scan and register agree");
  assert.equal(reactor.call("losat_web2_release", manyRegistered.status).status, 0);
  const odd = Buffer.concat([Buffer.from(">\xef\xbb\xbfbom x\nAC\n>\xff\xfe y\nGT\n>", "latin1"), Buffer.from("é\nAA\n>\nCC\n")]);
  const oddScan = scanOf("blastn", odd, "odd IDs");
  assert.deepEqual(oddScan.records.map(({ id, length }) => [id, length]), [["\ufeffbom", 2], ["\ufffd\ufffd", 2], ["é", 2], ["", 2]], "odd IDs: the scan");
  const oddRegistered = reactor.call("losat_web2_register", "blastn", 0, 1, 0, odd);
  assert.deepEqual(recordAnswer(oddRegistered, "register", "odd IDs: register").records.map(({ id, length }) => [id, length]),
                   oddScan.records.map(({ id, length }) => [id, length]), "odd IDs: scan and register agree");
  assert.equal(reactor.call("losat_web2_release", oddRegistered.status).status, 0);
  const none = scanOf("blastn", Buffer.alloc(0), "no records");
  assert.deepEqual([none.records, none.ended.frames.length], [[], 0], "no records: none, and no frame");
  const blank = reactor.call("losat_web2_register", "blastn", 0, 1, 0, Buffer.from(" \n\t\n"));
  assert.deepEqual([recordAnswer(blank, "register", "white space").records, blank.frames.length], [[], 0], "white space: no records, and no frame");
  assert.equal(reactor.call("losat_web2_release", blank.status).status, 0);
  // NCBI's protein reader reads a first record without a defline (its ID is empty), and a gap line's letters
  // are its record's, as the CLI reads them (abi_v2.md §4, §9; line WQA's D13, 2026-11-20).
  const headless = reactor.call("losat_web2_register", "blastp", 0, 1, 0, Buffer.from("ACGT\n>x\nAC\n"));
  assert.ok(headless.status > 0, headless.error);
  assert.deepEqual(recordAnswer(headless, "register", "a first record without a defline").records.map((r) => [r.id, r.length]),
                   [["", 4], ["x", 2]]);
  assert.equal(reactor.call("losat_web2_release", headless.status).status, 0);
  const gap = reactor.call("losat_web2_register", "blastn", 1, 1, 0, Buffer.from(">s\nACGT\n>?10\nACGT\n"));
  assert.ok(gap.status > 0, gap.error);
  assert.deepEqual(recordAnswer(gap, "register", "a gap line").records.map((r) => [r.id, r.length]), [["s", 18]]);
  assert.equal(reactor.call("losat_web2_release", gap.status).status, 0);
  // A first line that may be a Seq-id: the CLI's refusal with the data loaders on, data with them off (D13 (c), D16).
  const seqId = Buffer.from("2HHB\nMKTAYIAKQR\n");
  const refused = reactor.call("losat_web2_register", "blastp", 0, 1, 0, seqId);
  assert.equal(refused.status, -1);
  assert.match(refused.error, /^the first line of the query \("2HHB"\) is not a defline and may be a sequence identifier .* LOSAT's BLASTP /);
  const scanRefused = reactor.call("losat_web2_scan_begin", "blastp", 0, 1, 0).status;
  assert.equal(reactor.call("losat_web2_scan_chunk", scanRefused, seqId).status, 0);
  assert.equal(reactor.call("losat_web2_scan_end", scanRefused).error, refused.error, "the scan refuses in the same words");
  const data = reactor.call("losat_web2_register", "blastp", 0, 0, 0, seqId);
  assert.ok(data.status > 0, data.error);
  assert.deepEqual(recordAnswer(data, "register", "a first line read as data").records.map((r) => [r.id, r.length]), [["", 13]]);
  assert.equal(reactor.call("losat_web2_release", data.status).status, 0);
  checkHostReadFailure(reactor);
  checkLongRecord(reactor);
  // scan_begin and register with parse_deflines=1 read other-molecule Seq-id records with NCBI's alphabet and
  // encoding, matching register_inputs (line RG-XT item X7-5, ABI version 15).
  for (const [program, file, plainLens, pdLens] of [
    ["blastn", "LOSAT/tests/fasta/outfmt0/pd_mol/s_sp_nucx_bn.fa", [287], [300]],
    ["blastp", "LOSAT/tests/fasta/outfmt0/pd_mol/s_ti_prot.fa", [150, 110], [107, 110]],
  ]) {
    const bytes = fs.readFileSync(path.join(ROOT, file));
    for (const [pd, want] of [[0, plainLens], [1, pdLens]]) {
      const s = reactor.call("losat_web2_scan_begin", program, 1, 1, pd).status;
      assert.ok(s > 0, `${program} pd=${pd}`);
      assert.equal(reactor.call("losat_web2_scan_chunk", s, bytes).status, 0);
      const done = reactor.call("losat_web2_scan_end", s);
      assert.equal(done.status, 0, done.error);
      assert.deepEqual(recordAnswer(done, "scan", `${file} scan pd=${pd}`).records.map((r) => r.length), want, `${file} scan pd=${pd}`);
      const reg = reactor.call("losat_web2_register", program, 1, 1, pd, bytes);
      assert.ok(reg.status > 0, `${file} register pd=${pd}: ${reg.error}`);
      assert.deepEqual(recordAnswer(reg, "register", `${file} register pd=${pd}`).records.map((r) => r.length), want, `${file} register pd=${pd}`);
      assert.equal(reactor.call("losat_web2_release", reg.status).status, 0);
    }
  }
  checkLetters(reactor);
  // register with parse_deflines=1 matches register_inputs on CheckDataLine boundary inputs (Finding 2).
  const spJunk = Buffer.from(">sp|P99987.1|NAME_J\nEEEEEE\n%%%%%%\n");
  const tiJunk = Buffer.from(">gnl|TI|12400\nEEEEEE\n%%%%%%\n");
  assert.equal(reactor.call("losat_web2_register", "blastn", 1, 1, 0, spJunk).status, -1);
  const spJunkPd = reactor.call("losat_web2_register", "blastn", 1, 1, 1, spJunk);
  assert.ok(spJunkPd.status > 0, spJunkPd.error);
  assert.deepEqual(recordAnswer(spJunkPd, "register", "sp junk, parse_deflines").records.map((r) => r.length), [6]);
  assert.equal(reactor.call("losat_web2_release", spJunkPd.status).status, 0);
  const tiJunkPlain = reactor.call("losat_web2_register", "blastp", 1, 1, 0, tiJunk);
  assert.ok(tiJunkPlain.status > 0, tiJunkPlain.error);
  assert.deepEqual(recordAnswer(tiJunkPlain, "register", "ti junk").records.map((r) => r.length), [6]);
  assert.equal(reactor.call("losat_web2_release", tiJunkPlain.status).status, 0);
  assert.equal(reactor.call("losat_web2_register", "blastp", 1, 1, 1, tiJunk).status, -1);
  assert.match(reactor.call("losat_web2_register", "blastp", 1, 1, 2, tiJunk).error, /^parse_deflines must be 0 or 1, not 2$/);
  // validate omits parse_deflines when an argv fails to parse (Finding 3).
  const unparsedVal = reactor.call("losat_web2_validate", argvOf(["blastp", "-query", "q", "-subject", "s", "-parse_deflines", "-evalue"]));
  assert.equal(unparsedVal.status, -1);
  assert.deepEqual(JSON.parse(unparsedVal.streams.get(2).toString()), { data_loaders: true });
  for (const [args, error] of [[["blastp", 2, 1, 0], /^unknown input role 2$/], [["blastp", 0, 2, 0], /^data_loaders must be 0 or 1, not 2$/],
                               [["blastp", 0, 1, 2], /^parse_deflines must be 0 or 1, not 2$/], [["nosuch", 0, 1, 0], /./]]) {
    const begun = reactor.call("losat_web2_scan_begin", ...args);
    assert.equal(begun.status, -1, args.join(" "));
    assert.match(begun.error, error);
  }
  checkFiles(reactor);
}

// The letters of records (`losat_web2_letters_begin` / `_chunk` / `_end`, ABI version 20; line WPUB item S14,
// 2026-12-21) against letters written out here, read from a record's own bytes or, where the input has both a CR
// without its LF and an LF, from one reading of the whole input; their number is the scan's `length`.
function checkLetters(reactor) {
  // The letters of the records `wanted` of `input`, in the order of `wanted`, or the error of the reading.
  const read = (reader, input, wanted, size) => {
    const numbers = Buffer.alloc(4 * wanted.length);
    wanted.forEach((record, at) => numbers.writeUInt32LE(record, 4 * at));
    const handle = reactor.call("losat_web2_letters_begin", ...reader, numbers).status;
    assert.ok(handle > 0);
    const texts = wanted.map(() => "");
    // Every emit of the last call is one frame: the record's number, then letters of it, at most 1 MiB in all.
    const take = () => {
      let last = 0;
      for (const frame of reactor.chunks.get(14) ?? []) {
        const at = wanted.indexOf(frame.readUInt32LE(0));
        assert.ok(at >= last && frame.length > 4 && frame.length <= 1048576, "a frame of a wanted record, in order");
        last = at;
        texts[at] += frame.toString("latin1", 4);
      }
    };
    for (let at = 0; at < input.length; at += size) {
      const chunk = reactor.call("losat_web2_letters_chunk", handle, input.subarray(at, at + size));
      if (chunk.status < 0) return chunk.error;
      take();
      if (chunk.status !== 0) break;
    }
    const end = reactor.call("losat_web2_letters_end", handle);
    if (end.status !== 0) return end.error;
    take();
    return texts;
  };
  const nucleotide = ["blastn", 1, 1, 0], protein = ["blastp", 0, 1, 0];
  for (const [label, reader, input, want, whole] of [
    ["LF, lower case, U", nucleotide, ">a\nacgu\nRYN\n\n>b x\n;c\nGG\n", ["ACGTRYN", "GG"]],
    ["CRLF", nucleotide, ">a\r\nAC\r\nGT\r\n>b\r\nTT", ["ACGT", "TT"]],
    ["a gap line", nucleotide, ">a\nAC\n>?5\nGT\n>b\n>?unk100\nA\n", ["ACNNNNNGT", "N".repeat(100) + "A"]],
    ["a gap line, protein", protein, ">a\nMK\n>?3\nLV*\n>b\nUOJ\n", ["MKXXXLV*", "UOJ"]],
    ["a file of CR joined with a file of LF", nucleotide, ">a\rAC\rGT\r>b\rGG\r>c x\nTT\nCC\n>d\nA\n", ["ACGT", "GG", "TTCC", "A"], "whole"],
    ["lines that end in CR CR LF", nucleotide, ">a\r\r\nAC\r\r\nGT\r\r\n>b\r\r\nGG\r\r\n>c\r\r\n>d\r\r\nTT\r\r\n", ["ACGT", "GG", "", "TT"], "whole"],
  ]) {
    const bytes = Buffer.from(input);
    const begun = reactor.call("losat_web2_scan_begin", ...reader).status;
    assert.equal(reactor.call("losat_web2_scan_chunk", begun, bytes).status, 0);
    const { records } = recordAnswer(reactor.call("losat_web2_scan_end", begun), "scan", `letters, ${label}`);
    assert.deepEqual(records.map((record) => record.length), want.map((letters) => letters.length), `letters, ${label}: the scan`);
    for (const size of [1, 7, bytes.length]) {
      want.forEach((letters, record) => {
        const { header_offset: from, end_offset: to } = records[record];
        if (whole === undefined) assert.deepEqual(read(reader, bytes.subarray(from, to), [0], size), [letters], `letters, ${label}, record ${record}, its bytes`);
        assert.deepEqual(read(reader, bytes, [record], size), [letters], `letters, ${label}, record ${record}, the input`);
      });
      assert.deepEqual(read(reader, bytes, [...want.keys()], size), want, `letters, ${label}, the records of one reading`);
      const last = want.length - 1;
      assert.deepEqual(read(reader, bytes, [0, last], size), [want[0], want[last]], `letters, ${label}, the first record and the last`);
      assert.equal(read(reader, bytes, [0, last + 1], size), `record ${last + 1} is not in the input, which has ${last + 1} records`);
    }
  }
  // Molecules of -parse_deflines: the letters are as many as the scan with the same reader counts.
  for (const [program, file, lengths] of [["blastn", "s_sp_nucx_bn.fa", [300]], ["blastp", "s_ti_prot.fa", [107, 110]]]) {
    const bytes = fs.readFileSync(path.join(ROOT, "LOSAT/tests/fasta/outfmt0/pd_mol", file));
    lengths.forEach((length, record) => assert.equal(read([program, 1, 1, 1], bytes, [record], 64)[0].length, length, `letters, ${file}`));
  }
  // More than one frame of 1 MiB from one call.
  assert.deepEqual(read(nucleotide, Buffer.from(">a\n>?3000000\nAC\n"), [0], 64), ["N".repeat(3000000) + "AC"]);
  // The reader's words, the arguments, and a handle that is not open.
  assert.match(read(protein, Buffer.from("2HHB\nMK\n"), [0], 64), /^the first line of the query \("2HHB"\) is not a defline /);
  assert.match(reactor.call("losat_web2_letters_begin", "blastp", 2, 1, 0, Buffer.alloc(4)).error, /^unknown input role 2$/);
  assert.match(reactor.call("losat_web2_letters_begin", ...protein, Buffer.alloc(8)).error, /^the records to read are not in rising order: 0 comes after 0$/);
  assert.match(reactor.call("losat_web2_letters_chunk", 999999, Buffer.from("A")).error, /^unknown letter reading 999999$/);
  assert.match(reactor.call("losat_web2_letters_end", 999999).error, /^unknown letter reading 999999$/);
}

// The words with which the command line prints its help or its version (line WQA's D14, 2026-11-20; abi_v2.md §5 stream
// 11, §9 `prints`), for every program and word, and the words, registry file and file of -logfile around them, each
// compared with the native CLI's run of the same argv from an empty directory.
// `--help` is no word of NCBI's reader (`Unknown argument: "-help"`, line RG item K4i-2b, 2026-11-23).
const HELP_WORDS = ["-h", "-help", "-help-full", "-xmlhelp"];
const VERSION_WORDS = ["-version", "-version-full", "-version-full-xml", "-version-full-json"];

async function checkPrints(engine, reactor, native) {
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), "losat-v-abi-prints-"));
  const env = Object.fromEntries(Object.entries(process.env).filter(([name]) => !name.startsWith("LOSAT_")));
  const cli = (argv) => require("node:child_process").spawnSync(native, argv, { cwd: dir, env, maxBuffer: 1 << 26 });
  const start = (r, argv) => {
    const started = r.call("losat_web2_start", argvOf(argv));
    assert.equal(started.status, 0, `${argv.join(" ")}: start: ${started.error}`);
    return JSON.parse(started.streams.get(2).toString());
  };
  const inputs = ["-query", "q.fa", "-subject", "s.fa"];
  // A run that prints `kind`: the CLI's standard output on stream 11, its standard error on stream 3, nothing else.
  const printsOn = (r, argv, kind) => {
    const label = argv.join(" ");
    const json = start(r, argv);
    assert.equal(json.prints, kind, `${label}: what start says the run prints`);
    assert.equal(json.dry_run, false, `${label}: a run that prints is not a dry run`);
    const validated = r.call("losat_web2_validate", argvOf(argv));
    assert.equal(validated.status, 0, `${label}: validate: ${validated.error}`);
    const run = r.call("losat_web2_run", argvOf(argv), 0, 0);
    assert.equal(run.status, 0, `${label}: run: ${run.error}`);
    const expected = cli(argv);
    assert.equal(expected.status, 0, `${label}: the CLI's exit status`);
    assert.ok(expected.stdout.length > 0, `${label}: the CLI prints`);
    const printed = run.streams.get(11) || Buffer.alloc(0);
    assert.equal(sha256(printed), sha256(expected.stdout), `${label}: stream 11 is the CLI's standard output`);
    assert.equal((run.streams.get(3) || Buffer.alloc(0)).toString(), expected.stderr.toString(), `${label}: stream 3 is the CLI's standard error`);
    for (const stream of [0, 1, 4, 5, 6, 7, 9, ARCHIVE_STREAM]) assert.ok(!(run.streams.get(stream)?.length), `${label}: nothing on stream ${stream}`);
    assert.equal((run.streams.get(10) || Buffer.alloc(0)).length, 4, `${label}: one signal of where the messages go (stream 10)`);
    return { json, run };
  };
  const prints = (argv, kind) => printsOn(reactor, argv, kind);
  let count = 0;
  for (const program of Object.keys(FORMATS)) {
    for (const [kind, words] of [["help", HELP_WORDS], ["version", VERSION_WORDS]]) {
      for (const word of words) {
        prints([program, ...inputs, word, "-num_threads", "1"], kind);
        count++;
      }
    }
  }
  // After a help word the CLI reads no value; a version word comes before -dryrun, the registry file (none is read) and
  // the file of -logfile, which the CLI makes empty.
  prints(["blastn", ...inputs, "-h", "-evalue", "abc", "-num_threads", "1"], "help");
  // `-out`, which a run refuses, does not stop the help (line WQA's D14 review, 2026-11-20).
  prints(["blastp", ...inputs, "-h", "-out", "x", "-num_threads", "1"], "help");
  prints(["blastn", ...inputs, "-out", "x", "-xmlhelp", "-num_threads", "1"], "help");
  prints(["blastx", ...inputs, "-dryrun", "-help", "-num_threads", "1"], "help");
  assert.equal(prints(["blastp", ...inputs, "-version", "-conffile", "missing.ini", "-num_threads", "1"], "version").json.conffile, null);
  const logged = prints(["tblastx", ...inputs, "-version", "-logfile", "v.log", "-num_threads", "1"], "version");
  assert.equal(logged.json.log_file, "v.log");
  const made = fs.readFileSync(path.join(dir, "v.log"));
  assert.deepEqual(storedZipEntries(logged.run.streams.get(8)).map(([name, bytes, option]) => [name, sha256(bytes), option]),
                   [["v.log", sha256(made), "logfile"]],
                   "the file of -logfile (stream 8) is the CLI's");
  fs.rmSync(path.join(dir, "v.log"));
  // A -logfile name with a directory: the CLI opens the file of -logfile before it prints its help and its version;
  // with `a/` in `/work` both sides make `a/b.log` empty, and without `a/` neither makes a file (D14 and D19).
  const dirInst = await engine.open(dir);
  try {
    for (const [word, kind] of [["-h", "help"], ["-version", "version"]]) {
      fs.mkdirSync(path.join(dir, "a"));
      const run = printsOn(dirInst.reactor, ["blastp", ...inputs, word, "-logfile", "a/b.log", "-num_threads", "1"], kind).run;
      const file = fs.readFileSync(path.join(dir, "a", "b.log"));
      assert.deepEqual(storedZipEntries(run.streams.get(8)).map(([name, bytes]) => [name, sha256(bytes)]), [["a/b.log", sha256(file)]],
                       `${word} -logfile a/b.log: the file of -logfile (stream 8) is the CLI's`);
      fs.rmSync(path.join(dir, "a"), { recursive: true });
      const noDir = printsOn(dirInst.reactor, ["blastp", ...inputs, word, "-logfile", "a/b.log", "-num_threads", "1"], kind).run;
      assert.ok(!noDir.streams.has(8), `${word} -logfile a/b.log without a/: no file`);
    }
  } finally {
    await dirInst.close();
  }
  // A help or version word as the value of an option that takes one is that value, as the CLI's parser reads it; only
  // NCBI's scan of the versions before the arguments reads every word (`-subject -version`).
  prints(["blastp", "-query", "q.fa", "-subject", "-version", "-num_threads", "1"], "version");
  prints(["tblastn", ...inputs, "-outfmt", "-version-full", "-num_threads", "1"], "version");
  count += 12;
  // What stops the CLI before its help: a value before the help word, and the registry file of -conffile, which the
  // command line reads before it reads its arguments.
  for (const argv of [["blastn", ...inputs, "-evalue", "abc", "-h", "-num_threads", "1"],
                      ["blastp", ...inputs, "-h", "-conffile", "missing.ini", "-num_threads", "1"]]) {
    const label = argv.join(" ");
    start(reactor, argv);
    const validated = reactor.call("losat_web2_validate", argvOf(argv));
    const expected = cli(argv);
    assert.notEqual(expected.status, 0, `${label}: the CLI fails`);
    assert.equal(validated.status, -1, `${label}: validate fails`);
    assert.equal(validated.error.trimEnd(), expected.stderr.toString().trimEnd(), `${label}: the CLI's message`);
    count++;
  }
  // The help words that are an option's value (line WQA's D14, 2026-11-21): the run is the CLI's, which fails, given the
  // registered inputs: `-query -h` names no subject (NCBI's error before the query is read), `-outfmt -h` and
  // `-evalue -h` are values that the CLI rejects.
  const sequences = { blastp: ["MKVLAAGIVG", "MKVLAAGIVG"], psiblast: ["MKVLAAGIVG", "MKVLAAGIVG"], blastx: ["ACGTACGTAC", "MKVLAAGIVG"], tblastn: ["MKVLAAGIVG", "ACGTACGTAC"],
                      tblastx: ["ACGTACGTAC", "ACGTACGTAC"], blastn: ["ACGTACGTAC", "ACGTACGTAC"] };
  const fails = (argv) => {
    const label = argv.join(" ");
    assert.equal(start(reactor, argv).prints, null, `${label}: not a run that prints`);
    const expected = cli(argv);
    assert.notEqual(expected.status, 0, `${label}: the CLI fails`);
    const message = expected.stderr.toString().trimEnd();
    const validated = reactor.call("losat_web2_validate", argvOf(argv));
    assert.equal(validated.status, -1, `${label}: validate fails`);
    assert.equal(validated.error.trimEnd(), message, `${label}: validate gives the CLI's message`);
    const [query, subject] = sequences[argv[0]].map((residues, kind) =>
      reactor.call("losat_web2_register", argv[0], kind, 1, 0, Buffer.from(`>r${kind}\n${residues}\n`)).status);
    assert.ok(query > 0 && subject > 0, `${label}: the inputs are registered`);
    const run = reactor.call("losat_web2_run", argvOf(argv), query, subject);
    for (const handle of [query, subject]) assert.equal(reactor.call("losat_web2_release", handle).status, 0);
    assert.equal(run.status, -1, `${label}: run fails`);
    assert.equal(run.error.trimEnd(), message, `${label}: run gives the CLI's message`);
    assert.ok(!run.streams.get(3)?.length && !run.streams.get(11)?.length, `${label}: nothing on streams 3 and 11`);
    count++;
  };
  for (const program of Object.keys(FORMATS)) fails([program, "-query", "-h", "-num_threads", "1"]);
  fails(["blastp", ...inputs, "-outfmt", "-h", "-num_threads", "1"]);
  fails(["blastn", ...inputs, "-evalue", "-xmlhelp", "-num_threads", "1"]);
  // `-out -h` is the file `-h` of -out, which a run refuses whatever its name (abi_v2.md §4): not the help.
  const out = ["blastp", ...inputs, "-out", "-h", "-num_threads", "1"];
  assert.equal(start(reactor, out).prints, null, "-out -h: not a run that prints");
  assert.equal(reactor.call("losat_web2_validate", argvOf(out)).error.trimEnd(), "-out is not accepted: a run writes every output format of the program");
  count++;
  fs.rmSync(dir, { recursive: true });
  return count;
}

// The named input files (abi_v2.md §4 `file_begin`): the same *file* JSON whatever the chunks, the
// sizes kept, one registration per name, and the errors of the file's contents in the JSON.
function checkFiles(reactor) {
  const counts = path.join(ROOT, "LOSAT/tests/winmask/counts");
  const whole = registerFile(reactor, "u9.obinary", path.join(counts, "mg1655_u9.obinary"));
  assert.equal(whole.response.stat_type, "obinary");
  assert.equal(whole.response.unit_size, 9);
  assert.equal(whole.response.error, null);
  const twice = reactor.call("losat_web2_file_begin", 1, "u9.obinary", 1);
  assert.equal(twice.status, -1, "a registered name is not registered again");
  assert.match(twice.error, /^an input file named u9\.obinary is registered/);
  assert.equal(reactor.call("losat_web2_file_release", whole.handle).status, 0);
  assert.equal(reactor.call("losat_web2_file_release", whole.handle).status, -1, "a released file is gone");
  const small = registerFile(reactor, "u9.obinary", path.join(counts, "mg1655_u9.obinary"), 4093);
  const { handle, ...same } = small.response;
  const { handle: first, ...expected } = whole.response;
  assert.deepEqual(same, expected, "chunks of 4093 bytes: the same file");
  assert.equal(reactor.call("losat_web2_file_release", small.handle).status, 0);
  const binary = registerFile(reactor, "u9.binary", path.join(counts, "dm2L_u9.binary"));
  assert.equal(binary.response.stat_type, "binary");
  assert.equal(reactor.call("losat_web2_file_release", binary.handle).status, 0);
  for (const [kind, name, error] of [[4, "x", /^unknown input file kind 4$/], [1, "", /^an input file needs a name$/]]) {
    const refused = reactor.call("losat_web2_file_begin", kind, name, 1);
    assert.equal(refused.status, -1);
    assert.match(refused.error, error);
  }
  const over = reactor.call("losat_web2_file_begin", 1, "over", 2);
  assert.equal(reactor.call("losat_web2_file_chunk", over.status, Buffer.from("abc")).status, -1, "past the size");
  assert.equal(reactor.call("losat_web2_file_end", over.status).status, -1, "a file past its size is dropped");
  const short = reactor.call("losat_web2_file_begin", 1, "short", 2);
  assert.equal(reactor.call("losat_web2_file_chunk", short.status, Buffer.from("a")).status, 0);
  const ended = reactor.call("losat_web2_file_end", short.status);
  assert.equal(ended.status, -1);
  assert.equal(ended.error, "the input file short ended after 1 of its 2 bytes");
  const cut = fs.readFileSync(path.join(counts, "mg1655_u9.obinary"));
  const begun = reactor.call("losat_web2_file_begin", 1, "cut", cut.length >> 1);
  assert.equal(reactor.call("losat_web2_file_chunk", begun.status, cut.subarray(0, cut.length >> 1)).status, 0);
  const content = reactor.call("losat_web2_file_end", begun.status);
  assert.equal(content.status, 0, "an error of the contents comes with the run");
  assert.match(JSON.parse(content.streams.get(2).toString()).error, /^not enough data/);
  assert.equal(reactor.call("losat_web2_file_release", begun.status).status, 0);
}

// -logfile names (abi_v2.md §4 *start*; line WQA's sweep, D11, 2026-11-20): a name is read as the CLI on Linux reads it
// in a working directory where the name's directories exist. BLASTN and TBLASTX with -max_target_seqs 1 (TBLASTX
// writes the warning where -logfile sends the diagnostics) on the outfmt11 inputs, without and with a `.ncbirc` that
// NCBI cannot read (the one byte 0xEF: the configuration-load error posted once to the diagnostic target,
// standard error or a -logfile file), each against the CLI run in a new directory that has the name's directories, one
// run per format with -out: outfmt 0, 6 and 7; stream 3 is the CLI's standard error of outfmt 6; stream 8 holds the file
// that the name makes, under the name, or, for the names of the standard output, what the CLI writes there (its whole
// standard output, the reports being in -out); stream 10 says where the warning went. `<dir>` is the run's directory.
const LOG_NAMES = ["run.log", "logs/run.log", "a/b/run.log", "./run.log", "<dir>/abs/run.log", "/dev/stdout", "/dev/fd/1",
  "-", "/dev/stderr", "/dev/fd/2", "/proc/self/fd/2", "//dev/stderr", ".", "..", "logs/", "logs/.", "", "/dev/null", "//dev/null",
  // Line WQA's D11 round 2 (2026-11-20): names that NCBI reads otherwise than the system: a trailing '/' names the file
  // without it, the spaces at the ends of a relative name are cut, and a file system that reports no free space
  // (procfs: /dev/fd, /proc) gets no message; and devices whose writes are lost (/dev/zero) or fail (/dev/full:
  // FAILING_LOG_NAMES).
  "run.log/", "logs//", "a/b/", "<dir>/abs/run.log/", " run.log", "run.log ", " logs/run.log", "  ", "/proc/thread-self/fd/2",
  "/dev/fd/../stderr", "/dev/full", "/dev/zero",
  // What the system does not open (a file descriptor that the run has not opened, a file that the user may not write, a
  // name in a device), and what it opens otherwise than by the name: the standard input (the null device), a file of
  // procfs (no free space) and a file of the working directory through procfs.
  "/dev/fd/3", "/proc/self/status", "/dev/null/x", "/dev/stdout/../stderr", "/dev/stdin", "/dev/fd/0", "/proc/self/comm",
  "/proc/self/cwd/run.log",
  // Round 3: a directory of '/'s only is none (`CDirEntry::Reset` empties `//`), a user makes no file in a directory of
  // root's and opens none of its devices but those whose writes are lost (a new terminal's master).
  "//run.log", "/run.log", "/etc/run.log", "/var/log/run.log", "/home/run.log", "/dev/run.log", "/dev/kmsg", "/dev/console",
  "/dev/ptmx",
  // Round 4: one rule of owners (a user makes files in the working directory, a home and the directories where every user
  // does; every other directory is root's, where only root makes one), the links of Linux (`/var/lock` is `/run/lock`,
  // `/bin` is `/usr/bin`), and the system's limits of a path (a component of 255 bytes). `<id>` is a name of this run's
  // own, for the files that the CLI makes outside the run's directory.
  "/var/lock/<id>.log", "/var/run/../tmp/<id>.log", "/data/run.log", "/lost+found/run.log", "/snap/run.log",
  "/bin/../tmp/<id>.log", "/var/lock/../tmp/<id>.log", "/dev/fd/../../tmp/<id>.log", "a".repeat(256),
  `logs/${"b".repeat(256)}`,
  // Round 5: a name climbs out of directories of root's that the model does not list, as the CLI passes them.
  "/etc/default/../../tmp/<id>.log", "/usr/share/doc/../../../tmp/<id>.log",
  // Round 6: a name looks nothing up in a directory that a user cannot search (mode 0700, root's), as the CLI's EACCES.
  "/root/../tmp/<id>.log", "/var/cache/ldconfig/../../../tmp/<id>.log",
  // Round 7: the system follows 40 links in a lookup (`/var/lock` is one) and refuses the 41st, as the CLI's ELOOP.
  `${"/var/lock/../..".repeat(40)}/tmp/<id>.log`, `${"/var/lock/../..".repeat(41)}/tmp/<id>.log`];

// The names of LOG_NAMES whose file fails its writes (Owner decision RGCUT-1, 2026-12-04 Q-RGCUT=A; line RG-T item W2i):
// a run that posts there (TBLASTX its warning; either program with the `.ncbirc` the load's error) ends as the CLI's,
// with "BLAST failed to write output", exit status 6, after its outputs; the Web's run then fails with that error and
// keeps its outputs and stream 3 (the CLI's standard error before the error). TBLASTX's messages go to that file (stream
// 10 is 8), of which stream 8 has none. A run that posts nothing there completes as before.
const FAILING_LOG_NAMES = new Set(["/dev/full"]);
const FAILED_WRITE = "BLAST failed to write output\n";

// The rows of `/`-names (LOG_NAMES) compare the Web with the CLI of the host, which must be a Linux like LOSAT Web's
// (Ubuntu 24.04, as CI's runner): a user that is not root, `/var/lock` and `/var/run` links to `/run/lock` and `/run`,
// `/run/lock` and `/tmp` where every user makes files (mode 1777), `/etc/default` and `/usr/share/doc`, and `/root` and
// `/var/cache/ldconfig` that the user cannot search. Returns why this host differs, or undefined.
function hostDiffers() {
  const sticky = (directory) => {
    try {
      return (fs.statSync(directory).mode & 0o1777) === 0o1777;
    } catch {
      return false;
    }
  };
  const resolves = (link, target) => {
    try {
      return fs.realpathSync(link) === target;
    } catch {
      return false;
    }
  };
  const isDirectory = (directory) => {
    try {
      return fs.statSync(directory).isDirectory();
    } catch {
      return false;
    }
  };
  const closed = (directory) => {
    if (!isDirectory(directory)) return false;
    try {
      fs.accessSync(directory, fs.constants.X_OK);
      return false;
    } catch {
      return true;
    }
  };
  const differences = [
    [process.getuid?.() === 0, "the run is root's"],
    [!resolves("/var/lock", "/run/lock"), "/var/lock is not /run/lock"],
    [!resolves("/var/run", "/run"), "/var/run is not /run"],
    [!sticky("/run/lock"), "/run/lock is not mode 1777"],
    [!sticky("/tmp"), "/tmp is not mode 1777"],
    [!isDirectory("/etc/default"), "no /etc/default"],
    [!isDirectory("/usr/share/doc"), "no /usr/share/doc"],
    [!closed("/root"), "the user searches /root, or it is not there"],
    [!closed("/var/cache/ldconfig"), "the user searches /var/cache/ldconfig, or it is not there"],
  ].filter(([differs]) => differs).map(([, why]) => why);
  return differences.length > 0 ? differences.join(", ") : undefined;
}

// The CLI's run with its standard output and error on pipes, as a shell's `|` or a terminal gives them: node's child
// processes get sockets, which `/dev/stdout` and `/dev/stderr` cannot open (ENXIO), so that NCBI and the CLI send the
// log to `cerr` (python's subprocess makes pipes). Its standard input is the null device, as LOSAT Web's run has none.
function nativeOnPipes(native, argv, directory, env = {}) {
  const outFile = path.join(directory, ".stdout"), errFile = path.join(directory, ".stderr");
  const script = "import subprocess, sys\n" +
    "p = subprocess.run(sys.argv[3:], capture_output=True, stdin=subprocess.DEVNULL)\n" +
    "open(sys.argv[1], 'wb').write(p.stdout); open(sys.argv[2], 'wb').write(p.stderr); sys.exit(p.returncode)\n";
  const result = require("node:child_process").spawnSync("python3", ["-I", "-c", script, outFile, errFile, native, ...argv],
                                                         { cwd: directory, env: { PATH: process.env.PATH, HOME: directory, ...env } });
  assert.equal(result.stderr.length, 0, `python3: ${result.stderr}`);
  const stdout = fs.readFileSync(outFile), stderr = fs.readFileSync(errFile);
  fs.rmSync(outFile);
  fs.rmSync(errFile);
  return { status: result.status, stdout, stderr };
}

// The regular files under `directory`, as paths.
function filesIn(directory) {
  return fs.readdirSync(directory, { recursive: true, withFileTypes: true })
    .filter((entry) => entry.isFile())
    .map((entry) => path.join(entry.parentPath ?? entry.path, entry.name));
}

function clearDirectory(directory) {
  for (const entry of fs.readdirSync(directory)) {
    fs.rmSync(path.join(directory, entry), { recursive: true, force: true });
  }
}

/**
 * Whether LOSAT Web's model of a user's Linux has its user make files in `folder`: in a home (`HOMES`, then a user's name)
 * or in one of the directories of `USER_DIRECTORIES` in LOSAT/src/report/run_files.rs (`user_makes`), both read from there
 * so that the model has one owner (reviews R0 and R1 of WW4f, N5).
 */
function userMakes(folder) {
  const source = fs.readFileSync(path.join(ROOT, "LOSAT/src/report/run_files.rs"), "utf8");
  const homes = /\bconst HOMES: &\[u8\] = b"([^"]+)";/.exec(source);
  assert.ok(homes, "HOMES of LOSAT/src/report/run_files.rs: not found");
  const list = /\bconst USER_DIRECTORIES: \[&\[u8\]; \d+\] = \[([^\]]*)\];/.exec(source);
  assert.ok(list, "USER_DIRECTORIES of LOSAT/src/report/run_files.rs: not found");
  const directories = [...list[1].matchAll(/b"([^"]+)"/g)].map((match) => match[1]);
  assert.ok(directories.length > 0, "USER_DIRECTORIES of LOSAT/src/report/run_files.rs: no directory read");
  return (folder.startsWith(homes[1]) && folder.length > homes[1].length) ||
    directories.some((directory) => `${folder}/`.startsWith(`${directory}/`));
}

async function checkLogfileNames(engine, native, scratch) {
  const differs = hostDiffers();
  assert.ok(differs === undefined, `-logfile names: this host is not a Linux like LOSAT Web's (${differs}); ` +
            "run V-ABI as a user on Ubuntu 24.04 or a Linux like it");
  // The rows' `<dir>` names are in the scratch folder: one where the model's user makes files (`userMakes`), not under
  // /dev, whose names the rows read as devices (line NP WW4f, 2026-11-28: TMPDIR=/dev/shm/... and /run/user/1006/...
  // failed here far from the cause).
  assert.ok(userMakes(scratch) && !`${scratch}/`.startsWith("/dev/"),
            `-logfile names: V-ABI's scratch folder ${scratch} (TMPDIR) is not one where LOSAT Web's user makes files ` +
            "outside /dev: use /tmp or the home");
  const inputs = path.join(ROOT, "LOSAT/tests/fasta/outfmt11");
  const query = path.join(inputs, "arch_tbx_q.fna"), subject = path.join(inputs, "arch_tbx_s.fna");
  const standardOutput = new Set(["/dev/stdout"]);
  const device = (name) => name === "-" || name === "" || /^\/+(dev|proc|sys)\//.test(name);
  // One instance over one fixed folder whose subdirectories each row makes and removes, so that both sides see the
  // same folders (D19).
  const directory = fs.mkdtempSync(path.join(scratch, "logfile-work."));
  const { reactor, close, waitForWorkers } = await engine.open(directory);
  let rows = 0;
  try {
    for (const program of ["blastn", "tblastx"]) {
      const handles = [0, 1].map((role) => {
        const registered = reactor.call("losat_web2_register", program, role, 1, 0, fs.readFileSync(role === 0 ? query : subject));
        assert.ok(registered.status > 0, registered.error);
        return registered.status;
      });
      for (const ncbirc of [false, true]) {
        let registry;
        if (ncbirc) {
          const begun = reactor.call("losat_web2_file_begin", 2, ".ncbirc", 1);
          assert.ok(begun.status > 0, begun.error);
          assert.equal(reactor.call("losat_web2_file_chunk", begun.status, Buffer.from([0xef])).status, 0);
          assert.equal(reactor.call("losat_web2_file_end", begun.status).status, 0);
          registry = begun.status;
        }
        for (const template of LOG_NAMES) {
          clearDirectory(directory);
          const name = template.replace("<dir>", directory).replace("<id>", `losat-v-abi-${process.pid}-${engine.name}-${rows}`);
          // The file that the CLI makes outside the run's directory: the path that NCBI opens, the name read lexically.
          const outside = template.includes("<id>") ? path.posix.normalize(name) : undefined;
          const label = `${engine.name} ${program}${ncbirc ? " .ncbirc 0xEF" : ""} -logfile ${JSON.stringify(name)}`;
          // The directories that the name gives: the one that NCBI checks (the name's, without its trailing '/'s) and that
          // of the file it opens (the name without the spaces at its ends).
          // Not outside it: a user makes no directory of root's (`/data`), which the CLI then does not find.
          if (!device(name) && (!name.trim().startsWith("/") || name.startsWith(directory))) {
            for (const given of [name.replace(/\/+$/, ""), name.trim().replace(/\/+$/, "")]) {
              const slash = given.lastIndexOf("/");
              if (slash > 0) fs.mkdirSync(path.resolve(directory, given.slice(0, slash)), { recursive: true });
            }
          }
          if (ncbirc) fs.writeFileSync(path.join(directory, ".ncbirc"), Buffer.from([0xef]));
          const before = new Set(filesIn(directory));
          const words = [program, "-query", query, "-subject", subject, "-max_target_seqs", "1"];
          const outputs = new Map();
          const isInWork = !name.startsWith("/") || name.startsWith("/proc/self/cwd/");
          const failing = FAILING_LOG_NAMES.has(name);
          const fails = failing && (program === "tblastx" || ncbirc);
          let cli;
          for (const format of FORMATS[program]) {
            const out = path.join(directory, `native.${format}.out`);
            const result = nativeOnPipes(native, [...words, "-outfmt", String(format), "-num_threads", "1", "-out", out, "-logfile", name], directory);
            assert.equal(result.status, fails ? 6 : 0, `${label}: native outfmt ${format}: ${result.stderr}`);
            if (fails) {
              assert.ok(result.stderr.toString().endsWith(FAILED_WRITE), `${label}: native outfmt ${format} ends with a failed write: ${result.stderr}`);
            }
            outputs.set(format, fs.readFileSync(out));
            fs.rmSync(out);
            // The file that the run made (NCBI's name for it: `logs` for `logs/`, `run.log` for ` run.log`).
            const madeFiles = filesIn(directory).filter((file) => !before.has(file));
            if (outside !== undefined && fs.existsSync(outside)) madeFiles.push(outside);
            assert.ok(madeFiles.length <= 1, `${label}: native outfmt ${format} made ${madeFiles}`);
            const madePath = madeFiles.length === 1 ? madeFiles[0] : undefined;
            const madeName = madePath === undefined ? undefined : (isInWork ? path.relative(directory, madePath) : madePath);
            const made = madePath === undefined ? undefined : fs.readFileSync(madePath);
            // The next format's run appends to the file: each run starts without it.
            if (madePath !== undefined) fs.rmSync(madePath);
            if (format === 6) cli = { stderr: result.stderr, stdout: result.stdout, made, madeName };
          }
          const files = standardOutput.has(name) ? [[name, cli.stdout]] : cli.made === undefined ? [] : [[cli.madeName, cli.made]];
          if (!standardOutput.has(name)) assert.equal(cli.stdout.length, 0, `${label}: the CLI's standard output with -out`);
          const run = reactor.call("losat_web2_run", argvOf([...words, "-logfile", name, "-num_threads", "1"]), ...handles);
          if (waitForWorkers) await waitForWorkers();
          if (fails) {
            assert.equal(run.status, -1, `${label}: the run fails as the CLI (exit 6)`);
            assert.equal(cliError(run.error), FAILED_WRITE, `${label}: the CLI's error`);
          } else {
            assert.equal(run.status, 0, `${label}: ${run.error}`);
          }
          for (const [format, expected] of outputs) {
            assert.equal(sha256(run.streams.get(format) || Buffer.alloc(0)), sha256(expected), `${label}: outfmt ${format}`);
          }
          // The CLI's standard error: stream 3, then the run's error where it failed.
          const ended = fails ? cliError(run.error) : "";
          assert.equal((run.streams.get(3) || Buffer.alloc(0)).toString() + ended, cli.stderr.toString(),
                       `${label}: stream 3${fails ? " and the error" : ""} are the CLI's standard error`);
          const sent = run.streams.has(8) ? storedZipEntries(run.streams.get(8)).map(([entry, bytes]) => [entry, bytes.toString()]) : [];
          assert.deepEqual(sent, files.map(([entry, bytes]) => [entry, bytes.toString()]), `${label}: the files of the run (stream 8)`);
          const warning = `Warning: [${program}] Examining 5 or more matches is recommended\n`;
          const place = run.streams.get(10).readUInt32LE(0);
          // A file that fails its writes is where TBLASTX's messages go, though the CLI makes none (FAILING_LOG_NAMES).
          const where = cli.stderr.toString().includes(warning) ? 3
            : failing || files.some(([, bytes]) => bytes.toString().includes(warning)) ? 8 : 0xffffffff;
          assert.equal(place, where, `${label}: where the run's messages go (stream 10)`);
          rows++;
        }
        if (registry !== undefined) assert.equal(reactor.call("losat_web2_file_release", registry).status, 0);
      }
      for (const handle of handles) assert.equal(reactor.call("losat_web2_release", handle).status, 0);
    }
  } finally {
    await close();
    fs.rmSync(directory, { recursive: true, force: true });
  }
  return rows;
}

// -export_search_strategy (line RG item F1w, review 1 S3): the file of a run of two or more query batches at NCBI's
// default batch sizes (the browser gives no BATCH_SIZE), for each program, on each engine and its thread counts (the
// threaded engine's parallel search, -num_threads 4 too), against the CLI's file of the same argv: stream 8 holds the
// CLI's file under the CLI's name of it (`./s.asn` is `s.asn`, `/var/run/../tmp/<id>.asn` is `/tmp/<id>.asn`, as the
// *start* names it; line RG item F1w-r2), and the argv's output (outfmt 6, and outfmt 11's archive, whose options
// handle the strategy shares) is the CLI's. The queries and subjects are seeded letters, written once into `scratch`;
// each subject is pieces of the queries, so that the searches find hits.
function seededFasta(seed, records, length, letters, prefix) {
  let state = seed >>> 0;
  const next = () => {
    state = (state + 0x6d2b79f5) >>> 0;
    let t = state;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  const sequences = [];
  for (let record = 0; record < records; record++) {
    let sequence = "";
    for (let at = 0; at < length; at++) sequence += letters[Math.floor(next() * letters.length)];
    sequences.push(sequence);
  }
  const text = sequences.map((sequence, record) => `>${prefix}${record} record ${record}\n${sequence.match(/.{1,60}/g).join("\n")}\n`).join("");
  return { text, sequences };
}

const STRATEGY_BATCHES = [
  // [program, words, query: [records, length, alphabet], subject alphabet]: query letters past the program's batch size
  // (blastp 10000, tblastn 20000 residues, blastx and tblastx 10002, BLASTN's -task blastn 100000 bases).
  ["blastp", [], [30, 400, "protein"], "protein"],
  ["tblastn", [], [60, 400, "protein"], "nucleotide"],
  ["blastx", [], [30, 400, "nucleotide"], "protein"],
  ["tblastx", [], [30, 400, "nucleotide"], "nucleotide"],
  ["blastn", ["-task", "blastn"], [260, 400, "nucleotide"], "nucleotide"],
];
const ALPHABETS = { protein: "ACDEFGHIKLMNPQRSTVWY", nucleotide: "ACGT" };
// The CLI's translation of a piece of a nucleotide query, for a protein subject (the standard code).
function translated(bases) {
  const code = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
  const index = { T: 0, C: 1, A: 2, G: 3 };
  let protein = "";
  for (let at = 0; at + 3 <= bases.length; at += 3) {
    protein += code[index[bases[at]] * 16 + index[bases[at + 1]] * 4 + index[bases[at + 2]]];
  }
  return protein.replaceAll("*", "W");
}

async function checkStrategyFiles(reactor, native, scratch, engine, waitForWorkers) {
  let rows = 0;
  for (const [index, [program, words, [records, length, queryAlphabet], subjectAlphabet]] of STRATEGY_BATCHES.entries()) {
    const query = seededFasta(0xf1 + index, records, length, ALPHABETS[queryAlphabet], "q");
    // Three subjects, each of pieces of three queries: a protein subject of a nucleotide query takes their translation,
    // a nucleotide subject of a protein query takes seeded bases.
    const pieces = (from) => [0, 1, 2].map((shift) => {
      const sequence = query.sequences[(from + shift * 7) % records].slice(60, 360);
      if (subjectAlphabet === queryAlphabet) return sequence;
      return subjectAlphabet === "protein" ? translated(sequence) : seededFasta(0x5e + from + shift, 1, 900, ALPHABETS.nucleotide, "x").sequences[0];
    }).join("");
    const subjectText = [0, 1, 2].map((record) => `>s${record} subject ${record}\n${pieces(record * 3).match(/.{1,60}/g).join("\n")}\n`).join("");
    const directory = fs.mkdtempSync(path.join(scratch, "strategy."));
    fs.writeFileSync(path.join(directory, "q.fa"), query.text);
    fs.writeFileSync(path.join(directory, "s.fa"), subjectText);
    const handles = [query.text, subjectText].map((text, role) => {
      const registered = reactor.call("losat_web2_register", program, role, 1, 0, Buffer.from(text));
      assert.ok(registered.status > 0, registered.error);
      return registered.status;
    });
    for (const format of program === "blastp" || program === "blastx" ? [6, 11] : [6]) {
      // [the name typed, the CLI's file, the Web's name of it, more words]. A `..` after a link (`/var/run` is `/run` on
      // the host that checkLogfileNames requires): the CLI makes `/tmp/<id>.asn`, not the name read lexically
      // (`/var/tmp/<id>.asn`), and the Web names that file (line RG item F1w-r2's second fix round, 2026-11-28). A
      // `-logfile` name whose folder as written is missing (`sub/..`) and that is the strategy file's: the run makes
      // only the strategy file, and the engine labels its entry so (the third fix round's S1).
      const id = `losat-v-abi-${process.pid}-${engine.name}-strategy`;
      const names = [[index % 2 === 0 ? "s.asn" : "./s.asn", path.join(directory, "s.asn"), "s.asn", []]];
      if (index === 0 && format === 6) {
        names.push([`/var/run/../tmp/${id}.asn`, `/tmp/${id}.asn`, `/tmp/${id}.asn`, []]);
        names.push(["x.asn", path.join(directory, "x.asn"), "x.asn", ["-logfile", "sub/../x.asn"]]);
      }
      for (const [typed, madePath, named, more] of names) {
        const argv = [program, "-query", "q.fa", "-subject", "s.fa", ...words, "-outfmt", String(format), "-export_search_strategy", typed, ...more];
        const cli = nativeOnPipes(native, [...argv, "-num_threads", "1", "-out", "o.out"], directory);
        const label = `${engine.name} ${program} outfmt ${format} ${typed}${more.length > 0 ? ` ${more.join(" ")}` : ""}`;
        const lexical = typed.startsWith("/") ? path.posix.normalize(typed) : undefined;
        const lexicalMade = lexical !== undefined && lexical !== madePath && fs.existsSync(lexical);
        if (lexicalMade) fs.rmSync(lexical);
        assert.ok(!lexicalMade, `${label}: the CLI made ${lexical}`);
        const started = reactor.call("losat_web2_start", argvOf(argv));
        assert.equal(started.status, 0, `${label}: start: ${started.error}`);
        assert.equal(JSON.parse(started.streams.get(2).toString()).strategy_file, named, `${label}: the start names the CLI's file`);
        assert.equal(cli.status, 0, `${label}: native: ${cli.stderr}`);
        const file = fs.readFileSync(madePath), out = fs.readFileSync(path.join(directory, "o.out"));
        fs.rmSync(madePath);
        fs.rmSync(path.join(directory, "o.out"));
        const requests = file.toString().split("Blast4-request ::=").length - 1;
        assert.ok(requests >= 2, `${label}: the CLI wrote ${requests} request(s), not a run of two or more batches`);
        for (const threads of engine.threads) {
          const run = reactor.call("losat_web2_run", argvOf([...argv, "-num_threads", String(threads)]), ...handles);
          if (waitForWorkers) await waitForWorkers();
          assert.equal(run.status, 0, `${label} threads ${threads}: ${run.error}`);
          const sent = run.streams.has(8) ? storedZipEntries(run.streams.get(8)) : [];
          assert.deepEqual(sent.map(([name, bytes, option]) => [name, sha256(bytes), option]), [[named, sha256(file), "export_search_strategy"]],
                           `${label} threads ${threads}: the file of the run (stream 8) is the CLI's (${requests} requests)`);
          const stream = format === 6 ? 6 : CUSTOM_STREAM;
          assert.equal(sha256(run.streams.get(stream) || Buffer.alloc(0)), sha256(out), `${label} threads ${threads}: outfmt ${format}`);
          rows++;
        }
      }
    }
    for (const handle of handles) assert.equal(reactor.call("losat_web2_release", handle).status, 0);
    fs.rmSync(directory, { recursive: true, force: true });
  }
  return rows;
}

// -import_search_strategy with inputs of the argv's own over the strategy's (NCBI's `Overriding database/subject in saved
// strategy`, `Overriding query in saved strategy`): the rows I.<program>.sub.own.f11 and I.<program>.db.own.f11 of
// LOSAT/tests/fixtures/strategy/import, each with its -outfmt 11 (the archive is stream 4) and without it (stream 13).
// Each stream is the CLI's, so the archive holds the warnings as the CLI's does (line WPUB, 2026-12-21). The instance's
// `/work` is `LOSAT/`, where the strategies of a database name theirs.
async function checkStrategyImports(engine, native, scratch) {
  const cwd = path.join(ROOT, "LOSAT"), fixtures = "tests/fixtures/strategy/import";
  const table = fs.readFileSync(path.join(cwd, fixtures, "import_cases.tsv"), "utf8").split("\n").map((line) => line.split("\t"));
  const cases = table.filter(([name]) => name.endsWith(".own.f11"));
  assert.equal(cases.length, 10, "the rows I.<program>.<sub or db>.own.f11");
  const { reactor, close, waitForWorkers } = await engine.open(cwd);
  let rows = 0;
  try {
    for (const [name, program, args] of cases) {
      const words = args.replace("{ss}", `${fixtures}/ss`).split(" ");
      assert.deepEqual(words.slice(-2), ["-outfmt", "11"], name);
      const argv = [program, ...words.slice(0, -2)];
      const strategy = words[words.indexOf("-import_search_strategy") + 1];
      const input = (option) => (words.includes(option) ? fs.readFileSync(path.join(cwd, words[words.indexOf(option) + 1])) : Buffer.alloc(0));
      const bytes = fs.readFileSync(path.join(cwd, strategy));
      const file = registerStrategy(reactor, strategy, bytes);
      for (const outfmt of [undefined, "11"]) {
        const expected = nativeOutputs(native, { program, argv, outfmt, cwd }, scratch);
        const warnings = expected.own.toString().split("\n").filter((line) => line.includes(" Overriding ")).map((line) => line.split("] ")[1]);
        assert.equal(warnings.length, name.includes(".sub.") ? 2 : 1, `${name}: the CLI's warnings: ${expected.own}`);
        const place = outfmt === undefined ? ARCHIVE_STREAM : CUSTOM_STREAM;
        for (const threads of engine.threads) {
          const label = `${engine.name} n${threads} ${name}${outfmt === undefined ? " without -outfmt 11" : ""}`;
          const words = argvOf([...argv, ...(outfmt === undefined ? [] : ["-outfmt", outfmt]), "-num_threads", String(threads)]);
          const inputs = reactor.call("losat_web2_register_inputs", words, input("-query"), input("-subject"));
          assert.equal(inputs.status, 0, `${label}: register_inputs: ${inputs.error}`);
          const { query, subject } = recordAnswer(inputs, "inputs", label);
          const handles = [query.handle, subject === null ? 0 : subject.handle];
          const run = reactor.call("losat_web2_run", words, ...handles);
          if (waitForWorkers) await waitForWorkers();
          assert.equal(run.status, 0, `${label}: ${run.error}`);
          const archive = run.streams.get(place) || Buffer.alloc(0);
          assert.equal(sha256(archive), sha256(expected.outputs.get(place)), `${label}: the archive is the CLI's`);
          for (const warning of warnings) assert.ok(archive.toString().replaceAll("\n", "").includes(warning), `${label}: the archive holds: ${warning}`);
          assert.equal((run.streams.get(3) || "").toString(), expected.stderr.toString(), `${label}: stream 3`);
          for (const format of FORMATS[program]) {
            assert.equal(sha256(run.streams.get(format) || Buffer.alloc(0)), sha256(expected.outputs.get(format)), `${label}: outfmt ${format}`);
          }
          for (const handle of handles) if (handle !== 0) assert.equal(reactor.call("losat_web2_release", handle).status, 0);
          rows++;
        }
      }
      assert.equal(reactor.call("losat_web2_file_release", file).status, 0);
    }
  } finally {
    await close();
  }
  return rows;
}

// losat_web2_strategy (version 25): the sequences that a strategy file gives (stream 17) are those that the CLI's run of the
// same argv searches: the CLI with them as its -query and -subject, and the range as its -query_loc, writes the same outfmt 0, 6
// and 7 but for the name of the -subject file, which the reports of a strategy lack as NCBI's do. A strategy of a database
// gives its name, and a file cut short the CLI's error.
function checkStrategyInputs(reactor, native, scratch) {
  const folder = path.join(ROOT, "LOSAT/tests/fixtures/strategy/import/ss"), directory = fs.mkdtempSync(path.join(scratch, "given."));
  const cli = (argv) => require("node:child_process").spawnSync(native, argv, { cwd: directory, maxBuffer: 1 << 30 });
  const read = (program, bytes, more = []) => {
    fs.writeFileSync(path.join(directory, "s.ss"), bytes);
    const file = registerStrategy(reactor, "s.ss", bytes);
    const argv = [program, "-import_search_strategy", "s.ss", ...more];
    const given = reactor.call("losat_web2_strategy", argvOf(argv)), frames = reactor.chunks.get(17) ?? [];
    assert.equal(reactor.call("losat_web2_file_release", file).status, 0);
    const texts = [0, 1].map((role) => Buffer.concat(frames.filter((frame) => frame.readUInt32LE(0) === role).map((frame) => frame.subarray(4))));
    assert.ok(frames.every((frame) => frame.length > 4 && frame.length <= 1048576), "frames of at most 1 MiB");
    return { argv, given, texts };
  };
  let rows = 0;
  for (const name of ["blastn.sub", "blastn.sub_qloc", "blastn.sub_strand", "blastn.subown", "blastp.sub_range", "blastx.sub", "tblastn.sub", "tblastx.sub"]) {
    const program = name.split(".")[0];
    for (const more of [[], ["-parse_deflines"]]) {
      const { argv, given, texts } = read(program, fs.readFileSync(path.join(folder, `${name}.ss`)), more);
      assert.equal(given.status, 0, `${name}: ${given.error}`);
      const range = name === "blastn.sub_qloc" ? [10, 100] : null;
      assert.deepEqual(JSON.parse(given.streams.get(2).toString()), { program, query: true, query_range: range, subject: "sequences", database: null }, name);
      ["q.fa", "s.fa"].forEach((file, role) => fs.writeFileSync(path.join(directory, file), texts[role]));
      for (const format of ["0", "6", "7"]) {
        const inputs = ["-query", "q.fa", "-subject", "s.fa", ...(range === null ? [] : ["-query_loc", range.join("-")])];
        const [own, over] = [argv, [...argv, ...inputs]].map((words) => cli([...words, "-outfmt", format]));
        assert.equal(own.status, 0, `${name}: ${own.stderr}`);
        assert.ok(own.stdout.length > 0 && own.stdout.toString("latin1") === over.stdout.toString("latin1").replaceAll(" (Input: s.fa).", ".").replaceAll("(Input: s.fa)", "(Input: )"), `${name} ${more} -outfmt ${format}: the CLI's output with the sequences given`);
        rows++;
      }
    }
  }
  const database = read("blastn", fs.readFileSync(path.join(folder, "blastn.db.ss")), ["-query", "q.fa"]);
  assert.deepEqual(JSON.parse(database.given.streams.get(2).toString()), { program: "blastn", query: false, query_range: null, subject: "database", database: "tests/db_search/arch_snucl" });
  const whole = fs.readFileSync(path.join(folder, "blastp.sub.ss")), cut = read("blastp", whole.subarray(0, whole.length >> 1));
  assert.equal(cut.given.status, -1);
  assert.equal(cut.given.streams.size, 0, "a file that is refused gives nothing");
  assert.equal(cut.given.error, cli(cut.argv).stderr.toString(), "the CLI's error of a file cut short");
  fs.rmSync(directory, { recursive: true });
  return rows + 2;
}

// Registers `bytes` as the search strategy file `name` (kind 3) and returns its handle.
function registerStrategy(reactor, name, bytes) {
  const file = reactor.call("losat_web2_file_begin", 3, name, bytes.length);
  assert.ok(file.status > 0, `${name}: file_begin: ${file.error}`);
  assert.equal(reactor.call("losat_web2_file_chunk", file.status, bytes).status, 0);
  assert.equal(reactor.call("losat_web2_file_end", file.status).status, 0);
  return file.status;
}

// -logfile against the run's real files (D19, probe cases s0-* through s4-* plus registered -conffile and
// -window_masker_db): each row gives the Web reactor the exact `/work` files plus registered inputs, and compares
// against the CLI in a folder holding all of those files (`s2-*` assert LOSAT Web's refusal at validate and run).
async function checkLogfileRunFiles(engine, native, scratch) {
  const inputs = path.join(ROOT, "LOSAT/tests/fasta/outfmt11");
  const Q = fs.readFileSync(path.join(inputs, "arch_tbx_q.fna"));
  const S = fs.readFileSync(path.join(inputs, "arch_tbx_s.fna"));
  const B = fs.readFileSync(path.join(inputs, "arch_tbx_batches.fna"));
  const COUNTS = fs.readFileSync(path.join(ROOT, "LOSAT/tests/winmask/counts/mg1655_u9.obinary"));
  const EF = Buffer.from([0xef]);
  const CONF = Buffer.from("[BLAST]\n");
  const T = ["-max_target_seqs", "1", "-outfmt", "6", "-num_threads", "1"];
  // A one-volume nucleotide database `db/x` (line WQA D26: the files of a `-db` that the CLI and LOSAT Web refuse alike).
  const DBX = Object.fromEntries(["nhr", "nin", "nsq"].map((ext) =>
    [`db/x.${ext}`, fs.readFileSync(path.join(ROOT, `LOSAT/tests/db_search/arch_tbx_snucl.${ext}`))]));
  const workDir = fs.mkdtempSync(path.join(scratch, "d19-work."));
  const cliDir = fs.mkdtempSync(path.join(scratch, "d19-cli."));
  const absDir = fs.mkdtempSync(path.join(scratch, "d19-abs."));
  const absQuery = path.join(absDir, "q.fa");
  const cases = [
    // (0) missing folder, `/work` folder, registered `-query` folder, missing folder with `.ncbirc`
    { id: "s0-nofolder", program: "tblastx", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, logfile: "logs/run.log" },
    { id: "s0-folder", program: "tblastx", query: ["q.fa", Q], subject: ["s.fa", S], work: { "logs/keep": Buffer.from("k\n") }, logfile: "logs/run.log" },
    { id: "s0-inputfolder", program: "tblastx", query: ["in/q.fa", Q], subject: ["s.fa", S], work: {}, logfile: "in/run.log" },
    { id: "s0-nofolder-ncbirc", program: "blastn", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, registry: { ".ncbirc": EF }, logfile: "logs/run.log" },
    // (1) `/work` folder, `/work` folder with trailing slash, registered `-query` folder
    { id: "s1-folder", program: "tblastx", query: ["q.fa", Q], subject: ["s.fa", S], work: { "db/keep": Buffer.from("k\n") }, logfile: "db" },
    { id: "s1-folder-slash", program: "tblastx", query: ["q.fa", Q], subject: ["s.fa", S], work: { "db/keep": Buffer.from("k\n") }, logfile: "db/" },
    { id: "s1-inputfolder", program: "tblastx", query: ["in/q.fa", Q], subject: ["s.fa", S], work: {}, logfile: "in" },
    // (2) existing files of the run's directory (and registered files outside `/work`): refused at validate and run
    { id: "s2-query", program: "tblastx", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, logfile: "q.fa", expect: "refusal", cliRefuses: "q.fa" },
    { id: "s2-abs-query", program: "tblastx", query: [absQuery, Q], subject: ["s.fa", S], work: {}, logfile: absQuery, expect: "refusal", cliRefuses: absQuery },
    { id: "s2-subject", program: "tblastx", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, logfile: "s.fa", expect: "refusal", cliRefuses: "s.fa" },
    { id: "s2-other", program: "tblastx", query: ["q.fa", Q], subject: ["s.fa", S], work: { "db/keep": Buffer.from("k\n") }, logfile: "db/keep", expect: "refusal", cliAppends: "db/keep" },
    { id: "s2-query-ncbirc", program: "blastn", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, registry: { ".ncbirc": EF }, logfile: "q.fa", expect: "refusal", cliRefuses: "q.fa" },
    { id: "s2-ncbirc-self", program: "blastn", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, registry: { ".ncbirc": EF }, logfile: ".ncbirc", expect: "refusal", cliRefuses: ".ncbirc" },
    { id: "s2-batches-query", program: "tblastx", query: ["q.fa", B], subject: ["s.fa", S], work: {}, logfile: "q.fa", expect: "refusal", cliRefuses: "q.fa" },
    // (3) /dev/stdout in a search: stream 8 file named /dev/stdout (with and without -out on CLI)
    { id: "s3-stdout", program: "tblastx", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, logfile: "/dev/stdout", stdoutSearch: true },
    { id: "s3-stdout-out", program: "tblastx", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, logfile: "/dev/stdout", stdoutSearchOut: true },
    // (4) normalized file names and a/../run.log with/without `a`
    { id: "s4-space", program: "tblastx", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, logfile: " run.log" },
    { id: "s4-slash", program: "tblastx", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, logfile: "logs/" },
    { id: "s4-dot", program: "tblastx", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, logfile: "./run.log" },
    { id: "s4-up", program: "tblastx", query: ["q.fa", Q], subject: ["s.fa", S], work: { "a/keep": Buffer.from("k\n") }, logfile: "a/../run.log" },
    { id: "s4-up-nofolder", program: "tblastx", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, logfile: "a/../run.log" },
    { id: "s4-cwdlink", program: "tblastx", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, logfile: "/proc/self/cwd/run.log" },
    // Registered `-conffile` and `-window_masker_db` folders and files
    { id: "s-conffile-folder", program: "tblastx", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, registry: { "sub/settings.ini": CONF }, extra: ["-conffile", "sub/settings.ini"], logfile: "sub/run.log" },
    { id: "s-conffile-dir", program: "tblastx", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, registry: { "sub/settings.ini": CONF }, extra: ["-conffile", "sub/settings.ini"], logfile: "sub" },
    { id: "s-conffile-self", program: "tblastx", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, registry: { "sub/settings.ini": CONF }, extra: ["-conffile", "sub/settings.ini"], logfile: "sub/settings.ini", expect: "refusal", cliRefuses: "sub/settings.ini" },
    { id: "s-wmdb-folder", program: "blastn", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, counts: { "wm/c.obinary": COUNTS }, extra: ["-window_masker_db", "wm/c.obinary"], logfile: "wm/run.log" },
    { id: "s-wmdb-dir", program: "blastn", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, counts: { "wm/c.obinary": COUNTS }, extra: ["-window_masker_db", "wm/c.obinary"], logfile: "wm" },
    { id: "s-wmdb-self", program: "blastn", query: ["q.fa", Q], subject: ["s.fa", S], work: {}, counts: { "wm/c.obinary": COUNTS }, extra: ["-window_masker_db", "wm/c.obinary"], logfile: "wm/c.obinary", expect: "refusal", cliRefuses: "wm/c.obinary" },
    // D19b: `-db` missing alias file `.nal` refused at validate and run (CLI creates and reads it back).
    { id: "s2-db-nal", program: "blastn", query: ["q.fa", Q], db: "db/wm", work: { "db/wm.nin": Buffer.from("") }, logfile: "db/wm.nal", expect: "refusal", cliRefuses: "db/wm.nal" },
    // D41: a run opens an id index only where the other file of its pair exists and it looks that kind of id up; the
    // headers of `x` hold no string id (`BL_ORD_ID` only), so the run reads neither file of its string-index pair and the
    // CLI takes `x.nsd` as its log (as NCBI BLAST+ 2.17.0); LOSAT Web refuses it as an existing file of the run's
    // directory, which it writes none of (as `s2-other`). BLASTN writes no line to the log here (its warning goes to
    // standard error), so its case shows only that the CLI runs and keeps `x.nsd`; TBLASTX's warning goes to the log, so
    // its twin shows the append.
    { id: "s2-db-component", program: "blastn", query: ["q.fa", Q], db: "db/x", work: { ...DBX, "db/x.nsi": Buffer.from("x"), "db/x.nsd": Buffer.from("x") }, logfile: "db/x.nsd", expect: "refusal", cliAppends: "db/x.nsd" },
    { id: "s2-db-component-tbx", program: "tblastx", query: ["q.fa", Q], db: "db/x", work: { ...DBX, "db/x.nsi": Buffer.from("x"), "db/x.nsd": Buffer.from("x") }, logfile: "db/x.nsd", expect: "refusal", cliAppends: "db/x.nsd" },
    // D26: the files of a `-db` that the run checks or opens, missing ones too, are refused by LOSAT Web and the CLI
    // alike (one producer): the group alias file, a lookup candidate of a database that does not resolve, with a mask option
    // the columns of a database without GI masks, and the GI-mask index of the alias file's MASKLIST and the GI of
    // each OID (`.nog`) of a database with GI masks. A file of the database that this run cannot open (an id index
    // that the volume does not have, the `.nog` and the GI-mask files without a mask option) or of the database's
    // folder that the run does not read is the run's log (round 1: only the files that the run opens).
    { id: "s0-db-component-absent", program: "blastn", query: ["q.fa", Q], db: "db/x", work: DBX, logfile: "db/x.nsd" },
    { id: "s2-db-group-alias", program: "blastn", query: ["q.fa", Q], db: "db/x", work: DBX, logfile: "db/index.alx", expect: "refusal", cliRefuses: "db/index.alx" },
    { id: "s2-db-unresolved", program: "blastn", query: ["q.fa", Q], db: "db/none", work: DBX, logfile: "db/none.nal", expect: "refusal", cliRefuses: "db/none.nal" },
    { id: "s2-db-gi-mask", program: "blastn", query: ["q.fa", Q], db: "db/m", work: { ...DBX, "db/m.nal": Buffer.from("TITLE m\nDBLIST x\nMASKLIST mk\n") }, extra: ["-db_soft_mask", "0"], logfile: "mk.gni", expect: "refusal", cliRefuses: "mk.gni" },
    { id: "s2-db-column", program: "blastn", query: ["q.fa", Q], db: "db/x", work: DBX, extra: ["-db_hard_mask", "0"], logfile: "db/x.naa", expect: "refusal", cliRefuses: "db/x.naa" },
    { id: "s2-db-gi-index", program: "blastn", query: ["q.fa", Q], db: "db/m", work: { ...DBX, "db/m.nal": Buffer.from("TITLE m\nDBLIST x\nMASKLIST mk\n") }, extra: ["-db_hard_mask", "0"], logfile: "db/x.nog", expect: "refusal", cliRefuses: "db/x.nog" },
    { id: "s0-db-gi-index-unasked", program: "blastn", query: ["q.fa", Q], db: "db/x", work: DBX, logfile: "db/x.nog" },
    { id: "s0-db-gi-mask-unasked", program: "blastn", query: ["q.fa", Q], db: "db/m", work: { ...DBX, "db/m.nal": Buffer.from("TITLE m\nDBLIST x\nMASKLIST mk\n") }, logfile: "mk.gni" },
    { id: "s0-db-log", program: "blastn", query: ["q.fa", Q], db: "db/x", work: DBX, logfile: "db/run.log" },
  ];
  const { reactor, close, waitForWorkers } = await engine.open(workDir);
  try {
    for (const c of cases) {
      const label = `${engine.name} ${c.id}`;
      clearDirectory(workDir);
      clearDirectory(cliDir);
      clearDirectory(absDir);
      const writeInto = (root, map) => {
        for (const [rel, bytes] of Object.entries(map || {})) {
          const full = path.resolve(root, rel);
          fs.mkdirSync(path.dirname(full), { recursive: true });
          fs.writeFileSync(full, bytes);
        }
      };
      // `/work` holds only the non-registered files (`c.work`), while the CLI directory holds everything.
      writeInto(workDir, c.work);
      const cliInputs = c.db
        ? { [c.query[0]]: c.query[1], ...c.work, ...c.registry, ...c.counts }
        : { [c.query[0]]: c.query[1], [c.subject[0]]: c.subject[1], ...c.work, ...c.registry, ...c.counts };
      writeInto(cliDir, cliInputs);
      const regHandles = [];
      for (const [kind, map] of [[2, c.registry], [1, c.counts]]) {
        for (const [name, bytes] of Object.entries(map || {})) {
          const begun = reactor.call("losat_web2_file_begin", kind, name, bytes.length);
          assert.ok(begun.status > 0, `${label} register ${name}: ${begun.error}`);
          assert.equal(reactor.call("losat_web2_file_chunk", begun.status, bytes).status, 0);
          assert.equal(reactor.call("losat_web2_file_end", begun.status).status, 0);
          regHandles.push(begun.status);
        }
      }
      const qHandle = reactor.call("losat_web2_register", c.program, 0, 1, 0, c.query[1]);
      assert.ok(qHandle.status > 0, `${label} query: ${qHandle.error}`);
      const sHandle = c.db ? { status: 0 } : reactor.call("losat_web2_register", c.program, 1, 1, 0, c.subject[1]);
      if (!c.db) assert.ok(sHandle.status > 0, `${label} subject: ${sHandle.error}`);
      const targetArgs = c.db ? ["-db", c.db] : ["-subject", c.subject[0]];
      const words = [c.program, "-query", c.query[0], ...targetArgs, ...T, ...(c.extra || []), "-logfile", c.logfile];
      const validated = reactor.call("losat_web2_validate", argvOf(words));
      const run = reactor.call("losat_web2_run", argvOf(words), qHandle.status, sHandle.status);
      if (waitForWorkers) await waitForWorkers();
      if (c.expect === "refusal") {
        const expectedError = `a -logfile file '${c.logfile}' that is a file of the run's directory (LOSAT Web reads the run's files and writes none of them) is not supported by LOSAT's ${c.program.toUpperCase()}`;
        assert.equal(validated.status, -1, `${label}: validate refuses`);
        assert.equal(validated.error, expectedError, `${label}: validate refusal`);
        assert.equal(run.status, -1, `${label}: run refuses`);
        assert.equal(run.error, expectedError, `${label}: run refusal`);
        assert.ok(!run.streams.has(8), `${label}: no stream 8`);
        if (c.cliRefuses || c.cliAppends) {
          const targetRel = c.cliRefuses || c.cliAppends;
          const targetPath = path.resolve(cliDir, targetRel);
          // A refused name may be a missing file that the run would read once `-logfile` made it (D26).
          const existed = fs.existsSync(targetPath);
          const beforeBytes = existed || c.cliAppends ? fs.readFileSync(targetPath) : undefined;
          const beforeMtime = beforeBytes === undefined ? undefined : fs.statSync(targetPath, { bigint: true }).mtimeNs;
          const outPath = path.join(cliDir, "o.txt");
          const cli = nativeOnPipes(native, [...words, "-out", "o.txt"], cliDir);
          if (c.cliRefuses) {
            const cliRefusalLine = `Error: a -logfile file '${c.logfile}' that is also an input file read by this run (appending diagnostics to an input file corrupts it and can cause an endless read loop) is not supported by LOSAT's ${c.program.toUpperCase()}\n`;
            assert.equal(cli.status, 1, `${label}: native CLI refuses: ${cli.stderr}`);
            const cliStderr = cli.stderr.toString();
            assert.equal(cliStderr, cliRefusalLine, `${label}: native CLI stderr`);
            if (beforeBytes === undefined) {
              assert.ok(!fs.existsSync(targetPath), `${label}: ${targetRel} not created`);
            } else {
              assert.ok(fs.readFileSync(targetPath).equals(beforeBytes), `${label}: ${targetRel} bytes unchanged`);
              assert.equal(fs.statSync(targetPath, { bigint: true }).mtimeNs, beforeMtime, `${label}: ${targetRel} mtime unchanged`);
            }
            assert.ok(!fs.existsSync(outPath), `${label}: o.txt not created`);
          } else {
            assert.equal(cli.status, 0, `${label}: native CLI append: ${cli.stderr}`);
            assert.ok(fs.existsSync(outPath), `${label}: o.txt created`);
            const afterBytes = fs.readFileSync(targetPath);
            // `-max_target_seqs 1` (T) warns: TBLASTX, RPSBLAST and RPSTBLASTN send it to the log (they make their
            // diagnostics handler after `-logfile`), which grows by it; the other programs send it to standard error and
            // write nothing to the log, whose bytes the run keeps as they were.
            if (["tblastx", "rpsblast", "rpstblastn"].includes(c.program)) {
              assert.ok(
                afterBytes.length > beforeBytes.length && afterBytes.subarray(0, beforeBytes.length).equals(beforeBytes),
                `${label}: native CLI appends to ${targetRel}`,
              );
              assert.equal(cli.stderr.toString(), "", `${label}: native CLI stderr`);
            } else {
              assert.ok(afterBytes.equals(beforeBytes), `${label}: native CLI keeps the bytes of ${targetRel} (writes no log line)`);
              assert.equal(cli.stderr.toString(), `Warning: [${c.program}] Examining 5 or more matches is recommended\n`,
                           `${label}: native CLI stderr`);
            }
          }
        }
      } else {
        assert.equal(validated.status, 0, `${label}: validate: ${validated.error}`);
        assert.equal(run.status, 0, `${label}: run: ${run.error}`);
        const before = new Set(filesIn(cliDir));
        const cliWords = c.stdoutSearch ? words : [...words, "-out", "o.txt"];
        const cli = nativeOnPipes(native, cliWords, cliDir);
        assert.equal(cli.status, 0, `${label}: native CLI: ${cli.stderr}`);
        const out6 = c.stdoutSearch ? undefined : fs.readFileSync(path.join(cliDir, "o.txt"));
        if (!c.stdoutSearch) fs.rmSync(path.join(cliDir, "o.txt"));
        const madeFiles = filesIn(cliDir).filter((file) => !before.has(file));
        assert.ok(madeFiles.length <= 1, `${label}: CLI made ${madeFiles}`);
        const expectedEntries = (c.stdoutSearch || c.stdoutSearchOut)
          ? [["/dev/stdout", c.stdoutSearchOut ? cli.stdout : (run.streams.get(6) ? cli.stdout.subarray(run.streams.get(6).length) : cli.stdout)]]
          : madeFiles.length === 1 ? [[path.relative(cliDir, madeFiles[0]), fs.readFileSync(madeFiles[0])]] : [];
        if (c.stdoutSearch) {
          // Search without -out and -logfile /dev/stdout: CLI stdout is report + warning (or warning + report);
          // Web keeps report on stream 6 and warning on stream 8 `/dev/stdout`, whose lengths sum to CLI stdout.
          const report6 = run.streams.get(6) || Buffer.alloc(0);
          const sent = storedZipEntries(run.streams.get(8));
          assert.equal(sent.length, 1, `${label}: one stream 8 file`);
          assert.equal(sent[0][0], "/dev/stdout", `${label}: stream 8 name`);
          assert.equal(report6.length + sent[0][1].length, cli.stdout.length, `${label}: report + log = CLI stdout`);
          assert.ok(cli.stdout.includes(sent[0][1]), `${label}: CLI stdout holds the log`);
        } else {
          assert.equal(sha256(run.streams.get(6) || Buffer.alloc(0)), sha256(out6), `${label}: outfmt 6`);
          const sent = run.streams.has(8) ? storedZipEntries(run.streams.get(8)).map(([e, b]) => [e, b.toString()]) : [];
          assert.deepEqual(sent, expectedEntries.map(([e, b]) => [e, b.toString()]), `${label}: stream 8`);
        }
        assert.equal((run.streams.get(3) || Buffer.alloc(0)).toString(), cli.stderr.toString(), `${label}: stream 3`);
      }
      assert.equal(reactor.call("losat_web2_release", qHandle.status).status, 0);
      if (!c.db) assert.equal(reactor.call("losat_web2_release", sHandle.status).status, 0);
      for (const h of regHandles) assert.equal(reactor.call("losat_web2_file_release", h).status, 0);
    }
  } finally {
    await close();
    fs.rmSync(workDir, { recursive: true, force: true });
    fs.rmSync(cliDir, { recursive: true, force: true });
    fs.rmSync(absDir, { recursive: true, force: true });
  }
  return cases.length;
}

// The frames of stream 12 (abi_v2.md §5): `chunks`, the run's emits, as the files they write in the order of their
// numbers: [{ name, bytes, writes, ended }], `bytes` the file as the frames leave it and `writes` the number of its
// frames of bytes. Each frame is one emit of at most 1 MiB: 8 bytes (the file's number from 0, in the order the run
// opens its files, and the kind, each a u32 LE) and a payload; a file's frames come as beginning (0, its name), bytes
// (1, at a u64 LE offset, written there with zero bytes before them past the end), truncation (3, a u64 LE length) and
// end (2), and every file that the run opened ends when the run does, in the order of their numbers.
function toolFiles(chunks) {
  const files = [];
  let ends = 0;
  for (const chunk of chunks) {
    assert.ok(chunk.length >= 8 && chunk.length <= 1 << 20, `a frame of ${chunk.length} bytes`);
    const [number, kind] = [chunk.readUInt32LE(0), chunk.readUInt32LE(4)];
    const payload = chunk.subarray(8);
    if (kind === 0) {
      assert.equal(number, files.length, "files are numbered from 0 in the order they open");
      assert.equal(ends, 0, "no file opens after the first end (the ends come when the run ends)");
      files.push({ name: payload.toString("utf8"), bytes: Buffer.alloc(0), writes: 0, ended: false });
      continue;
    }
    assert.ok(number < files.length && !files[number].ended, `frame of kind ${kind} of file ${number}: it is open`);
    const file = files[number];
    if (kind === 1 || kind === 3) {
      assert.ok(payload.length >= 8 && (kind === 1 || payload.length === 8), `frame of kind ${kind} of ${payload.length} bytes`);
      const at = Number(payload.readBigUInt64LE(0));
      assert.ok(Number.isSafeInteger(at) && at < 1 << 30, `an offset or length of ${payload.readBigUInt64LE(0)}`);
      if (kind === 1) {
        const bytes = payload.subarray(8);
        assert.ok(bytes.length > 0, "a frame of bytes has bytes");
        const end = at + bytes.length;
        if (end > file.bytes.length) file.bytes = Buffer.concat([file.bytes, Buffer.alloc(end - file.bytes.length)]);
        bytes.copy(file.bytes, at);
        file.writes++;
      } else {
        file.bytes = at <= file.bytes.length ? file.bytes.subarray(0, at) : Buffer.concat([file.bytes, Buffer.alloc(at - file.bytes.length)]);
      }
    } else {
      assert.equal(kind, 2, `the kind of a frame (${kind})`);
      assert.equal(payload.length, 0, "the end of a file has no payload");
      assert.equal(number, ends, "the files end in the order of their numbers");
      file.ended = true;
      ends++;
    }
  }
  for (const [number, file] of files.entries()) assert.ok(file.ended, `file ${number} (${file.name}) ends with the run`);
  return files;
}

// The folder of a tool search's files: `files` (published path -> source file) copied under `directory`.
function writeToolFiles(directory, files) {
  for (const [name, source] of Object.entries(files)) {
    fs.mkdirSync(path.dirname(path.join(directory, name)), { recursive: true });
    fs.copyFileSync(source, path.join(directory, name));
  }
}

// One search of `"tool"` (see the header): `instance` is the engine's instance whose "/work" is `directory`, a folder of
// the search's files, which the engine does not write to. Returns the results row.
async function checkTool(engine, instance, directory, search, options, scratch) {
  const label = `${engine.name} ${search.cases.join(",")}`;
  const words = [search.program, ...search.argv];
  const programLabel = search.program.toUpperCase();
  const before = new Set(filesIn(directory).map((file) => path.relative(directory, file)));
  // The CLI's run, in a folder of the same files.
  const folder = fs.mkdtempSync(path.join(scratch, "tool."));
  writeToolFiles(folder, search.files);
  const known = new Set(filesIn(folder).map((file) => path.relative(folder, file)));
  const cli = nativeOnPipes(options.native, words, folder);
  // The CLI writes the folder's path where the run's directory is named (NCBI's search path of a database that is not
  // found, `[db/none] in search path [<folder>::]`); the engine's directory is `/work` (the host's preopen, abi_v2.md §3).
  const place = (bytes) => Buffer.from(bytes.toString("latin1").split(folder).join("/work"), "latin1");
  cli.stdout = place(cli.stdout);
  cli.stderr = place(cli.stderr);
  const made = filesIn(folder).map((file) => path.relative(folder, file)).filter((name) => !known.has(name)).sort();
  const created = made.map((name) => [name, place(fs.readFileSync(path.join(folder, name)))]);
  fs.rmSync(folder, { recursive: true, force: true });
  const reactor = instance.reactor;
  let row;
  if (search.tool === "validate") {
    const validated = reactor.call("losat_web2_validate", argvOf(words));
    assert.equal(reactor.chunks.size, 0, `${label}: validate emits nothing`);
    if (search.expect === "refusal") {
      // LOSAT's refusal of a -logfile or -out naming a file of the run's directory (abi_v2.md §4).
      const isLog = search.argv.includes("-logfile") && !search.argv.includes("-out");
      const named = search.argv[search.argv.indexOf(isLog ? "-logfile" : "-out") + 1];
      const pattern = isLog
        ? new RegExp(`^Error: a -logfile file '.*' that is a file of the run's directory .* is not supported by LOSAT's ${programLabel}$`)
        : new RegExp(`^Error: an output file '.*' .* is not supported by LOSAT's ${programLabel}$`);
      assert.equal(validated.status, -1, `${label}: validate refuses the argv`);
      assert.match(validated.error, pattern, `${label}: the refusal`);
      assert.ok(validated.error.includes(`'${named}'`), `${label}: the refusal names ${named}`);
      assert.equal(validated.streams.size, 0, `${label}: nothing emitted`);
    } else if (search.expect === "late_failure") {
      // The command line's run fails after it opened a file, where validation stops (abi_v2.md §4).
      assert.notEqual(cli.status, 0, `${label}: the CLI's run fails`);
      assert.equal(validated.status, 0, `${label}: validate accepts what the command line checks before its files: ${validated.error}`);
      assert.equal(validated.streams.size, 0, `${label}: nothing emitted`);
    } else if (search.expect === "run_refusal") {
      // LOSAT Web's run refuses the -out once it has read its input's contents; validation leaves it to the run.
      assert.equal(validated.status, 0, `${label}: validate leaves the -out to the run: ${validated.error}`);
      assert.equal(validated.streams.size, 0, `${label}: nothing emitted`);
    } else if (search.expect !== "failure") {
      assert.equal(cli.status, 0, `${label}: the CLI's run of a valid argv (${cli.stderr})`);
      assert.equal(validated.status, 0, `${label}: validate: ${validated.error}`);
      assert.equal(validated.streams.size, 0, `${label}: nothing emitted`);
    } else {
      // The CLI's standard error, then its standard output (for -logfile /dev/stdout) or the file of -logfile, without the last line end.
      const log = created.map(([, bytes]) => bytes);
      let text = Buffer.concat([cli.stderr, cli.stdout, ...log]).toString();
      if (text.endsWith("\n")) text = text.slice(0, -1);
      assert.notEqual(cli.status, 0, `${label}: the CLI's run of an invalid argv`);
      assert.equal(validated.status, -1, `${label}: validate refuses the argv (the CLI's exit ${cli.status})`);
      assert.equal(validated.error, text, `${label}: validate gives the CLI's standard error`);
      assert.equal(validated.streams.size, 0, `${label}: nothing emitted`);
    }
    row = { engine: engine.name, threads: 0, program: search.program, cases: search.cases, argv: search.argv, formats: {}, frozen: {},
            tool: "validate", status: validated.status };
  } else {
    const run = reactor.call("losat_web2_tool", argvOf(words));
    const frames = (reactor.chunks.get(12) || []).map((chunk) => Buffer.from(chunk));
    if (instance.waitForWorkers) await instance.waitForWorkers();
    assert.equal(run.status, 0, `${label}: ${run.error}`);
    const status = JSON.parse(run.streams.get(2).toString()).status;
    if (search.expect === "refusal") {
      // LOSAT's refusal of an -out or -logfile name that LOSAT Web does not write (abi_v2.md §4), where the command
      // line writes the file: exit status 1, the refusal on stream 3, no output and no file.
      const isLog = search.argv.includes("-logfile") && !search.argv.includes("-out");
      const named = search.argv[search.argv.indexOf(isLog ? "-logfile" : "-out") + 1];
      const pattern = isLog
        ? new RegExp(`^Error: a -logfile file '.*' that is a file of the run's directory .* is not supported by LOSAT's ${programLabel}\n$`)
        : new RegExp(`^Error: an output file '.*' .* is not supported by LOSAT's ${programLabel}\n$`);
      assert.equal(status, 1, `${label}: the refusal's exit status`);
      assert.match((run.streams.get(3) || "").toString(), pattern, `${label}: the refusal`);
      assert.ok((run.streams.get(3) || "").toString().includes(`'${named}'`), `${label}: the refusal names ${named}`);
      assert.ok(!run.streams.has(11) && toolFiles(frames).length === 0, `${label}: no output and no file`);
      assert.deepEqual(filesIn(directory).map((file) => path.relative(directory, file)).sort(), [...before].sort(), `${label}: the run's folder`);
      console.log(`ok ${label}`);
      return { engine: engine.name, threads: 0, program: search.program, cases: search.cases, argv: search.argv, formats: {}, frozen: {},
               tool: "run", status, files: [] };
    }
    assert.equal(status, cli.status, `${label}: the exit status (${run.streams.get(3) || ""})`);
    assert.equal(status !== 0, search.expect === "failure", `${label}: the run ${status !== 0 ? "fails" : "completes"} (exit ${status})`);
    assert.equal(sha256(run.streams.get(11) || Buffer.alloc(0)), sha256(cli.stdout), `${label}: stream 11 is the CLI's standard output`);
    assert.equal((run.streams.get(3) || Buffer.alloc(0)).toString(), cli.stderr.toString(), `${label}: stream 3 is the CLI's standard error`);
    for (const stream of [0, 1, 4, 5, 6, 7, 8, 9, 10]) assert.ok(!run.streams.has(stream), `${label}: no stream ${stream}`);
    const files = toolFiles(frames);
    assert.deepEqual(files.map((file) => file.name).sort(), created.map(([name]) => name), `${label}: the files of the run`);
    for (const file of files) {
      const want = created.find(([name]) => name === file.name)[1];
      assert.equal(sha256(file.bytes), sha256(want), `${label}: the bytes of ${file.name} (${want.length} bytes)`);
    }
    const logfile = search.argv.indexOf("-logfile");
    if (logfile >= 0 && files.length > 0) {
      const rawLog = search.argv[logfile + 1];
      const normLog = path.posix.normalize(rawLog.trim().replace(/\/+$/, ""));
      if (created.some(([name]) => name === normLog)) {
        assert.equal(files[0].name, normLog, `${label}: the file of -logfile opens first`);
      }
    }
    const largest = Math.max(0, ...files.map((file) => file.writes));
    if (search.frames !== undefined) assert.ok(largest >= search.frames, `${label}: ${largest} frames of bytes, at least ${search.frames}`);
    row = { engine: engine.name, threads: 0, program: search.program, cases: search.cases, argv: search.argv, formats: {}, frozen: {},
            tool: "run", status, files: files.map((file) => [file.name, file.bytes.length, file.writes]) };
  }
  // The engine does not write to the run's directory.
  assert.deepEqual(filesIn(directory).map((file) => path.relative(directory, file)).sort(), [...before].sort(), `${label}: the run's folder`);
  console.log(`ok ${label}`);
  return row;
}

// `open()` with the variables of `env` set in this process's environment, which are put back after it.
async function withEnvironment(env, open) {
  const saved = Object.entries(env ?? {}).map(([name, value]) => {
    const before = process.env[name];
    process.env[name] = value;
    return [name, before];
  });
  try {
    return await open();
  } finally {
    for (const [name, before] of saved) {
      if (before === undefined) delete process.env[name];
      else process.env[name] = before;
    }
  }
}

// The files and folders under `directory` after a run: [relative path, bytes or null for a folder], by path.
function treeOf(directory) {
  return fs.readdirSync(directory, { recursive: true, withFileTypes: true })
    .filter((entry) => entry.isFile() || entry.isDirectory())
    .map((entry) => {
      const full = path.join(entry.parentPath ?? entry.path, entry.name);
      return [path.relative(directory, full), entry.isDirectory() ? null : fs.readFileSync(full)];
    })
    .sort(([a], [b]) => (a < b ? -1 : a > b ? 1 : 0));
}

// The bytes of a makeblastdb run without what the clock gives besides the day, the hour and the minute: the seconds of
// NCBI's "MM/DD/YYYY HH:MM:SS" (the report's "current time", the mask and GI-mask files) and the time that the run took
// ("added N sequences in S seconds"). The dates of minutes (the index, the alias file, the manifest) stay.
function withoutSeconds(bytes) {
  const text = bytes.toString("latin1")
    .replace(/(\d{2}\/\d{2}\/\d{4} \d{2}:\d{2}):\d{2}/g, "$1:##")
    .replace(/( sequences? in )[0-9.e+-]+( seconds)/g, "$1#$2");
  return Buffer.from(text, "latin1");
}

// One row of makeblastdb (v_abi_cases.py, `makeblastdb`; line NP WW4b1, D-WW4b-1 to D-WW4b-3, 2026-11-27): the engine's
// run (`losat_web2_tool`) on an instance whose `/work` is a folder of the row's files, with the row's `TZ`, and the
// CLI's run of the same words in another folder of the same files with the same `TZ`. The exit status, the standard
// output and error, every file and folder that the two folders hold afterwards, and the files that the CLI wrote outside
// its folder (above it, `../db`, and at a name of the run, `/tmp/<id>/db`), which the engine gives on stream 12 and
// makes in its `/outside` (left empty; line NP WW4i, 2026-11-28), are compared, byte for byte but the seconds
// (`withoutSeconds`); a run that crossed a minute is made again once. A `"names"` row compares the names and
// sizes. `validate` (`losat_web2_validate`) gives the CLI's verdict and writes nothing to the folder. Returns the row.
async function checkMakeblastdb(engine, search, options, scratch) {
  const label = `${engine.name} ${search.cases.join(",")}`;
  const env = { TZ: search.tz };
  for (let attempt = 1; ; attempt++) {
    // Names outside the run's folder: a name of this attempt (`<id>`), which the CLI writes and the engine gives on
    // stream 12 (`/tmp/<id>.log`, `/tmp/<id>/db`, `/tmp/<id>-m`: every file and folder beside the name's part that holds
    // the id whose name begins with that part), and the folder above the run's (`../db`): each run's folder is `run` in
    // a folder of its own, whose other files the CLI wrote above it (line NP WW4i, 2026-11-28).
    const id = `losat-v-abi-mk-${process.pid}-${engine.name}-${search.cases[0]}-${attempt}`;
    const words = ["makeblastdb", ...search.argv.map((word) => word.replace("<id>", id))];
    const roots = words.flatMap((word) => word.split(",")).filter((name) => name.includes(id)).map((name) => {
      const end = name.indexOf("/", name.indexOf(id) + id.length);
      return end < 0 ? name : name.slice(0, end);
    });
    const cliParent = fs.mkdtempSync(path.join(scratch, "makeblastdb.cli."));
    const engineParent = fs.mkdtempSync(path.join(scratch, "makeblastdb.engine."));
    // The engine's folder `/outside` (abi_v2.md §3), which it leaves empty.
    const outsideFolder = fs.mkdtempSync(path.join(scratch, "makeblastdb.outside."));
    const cliFolder = path.join(cliParent, "run");
    const engineFolder = path.join(engineParent, "run");
    fs.mkdirSync(cliFolder);
    fs.mkdirSync(engineFolder);
    writeToolFiles(cliFolder, search.files);
    writeToolFiles(engineFolder, search.files);
    const before = treeOf(engineFolder);
    // The files that a run wrote outside its folder, by the names that the engine gives them: `../<path>` above it, the
    // path of each name of `roots`.
    const rooted = () => [...new Set(roots.flatMap((root) => {
      const folder = path.dirname(root);
      return (fs.existsSync(folder) ? fs.readdirSync(folder) : []).filter((name) => name.startsWith(path.basename(root)))
        .map((name) => path.join(folder, name));
    }))];
    const outsideFiles = (parent) => [
      ...treeOf(parent).filter(([name, bytes]) => bytes !== null && !name.startsWith(`run${path.sep}`))
        .map(([name, bytes]) => [`../${name}`, bytes]),
      ...rooted().flatMap((entry) => (fs.statSync(entry).isDirectory()
        ? treeOf(entry).filter(([, bytes]) => bytes !== null).map(([name, bytes]) => [`${entry}/${name}`, bytes])
        : [[entry, fs.readFileSync(entry)]])),
    ].sort(([a], [b]) => (a < b ? -1 : a > b ? 1 : 0));
    const removeRoots = () => { for (const entry of rooted()) fs.rmSync(entry, { recursive: true, force: true }); };
    const instance = await engine.open(engineFolder, env, undefined, outsideFolder);
    try {
      const reactor = instance.reactor;
      // The CLI's folder is the engine's `/work`, and the folder above it the root (`../db` is `/db` there).
      const place = (bytes) => Buffer.from(bytes.toString("latin1").split(cliFolder).join("/work").split(cliParent).join(""), "latin1");
      const nothingOutside = (what) => {
        assert.deepEqual(outsideFiles(engineParent), [], `${label}: ${what} writes no file outside`);
        assert.deepEqual(treeOf(outsideFolder), [], `${label}: ${what} leaves /outside empty`);
      };
      if (search.tool === "validate") {
        const validated = reactor.call("losat_web2_validate", words.join("\0"));
        nothingOutside("validate");
        const cli = nativeOnPipes(options.native, words, cliFolder, env);
        removeRoots();
        assert.equal(validated.streams.size, 0, `${label}: validate emits nothing`);
        assert.deepEqual(treeOf(engineFolder), before, `${label}: validate writes nothing to the run's folder`);
        if (search.expect === "failure") {
          // The CLI's standard error, then its standard output, then the file of -logfile, without the last line end.
          const made = treeOf(cliFolder).filter(([name, bytes]) => bytes !== null && !before.some(([known]) => known === name));
          let text = Buffer.concat([cli.stderr, cli.stdout, ...made.map(([, bytes]) => bytes)].map(place)).toString();
          if (text.endsWith("\n")) text = text.slice(0, -1);
          assert.notEqual(cli.status, 0, `${label}: the CLI's run of an invalid argv`);
          assert.equal(validated.status, -1, `${label}: validate refuses the argv (the CLI's exit ${cli.status})`);
          assert.equal(validated.error, text, `${label}: validate gives the CLI's standard error`);
        } else {
          assert.equal(cli.status !== 0, search.expect === "late_failure", `${label}: the CLI's run (exit ${cli.status}: ${cli.stderr})`);
          assert.equal(validated.status, 0, `${label}: validate: ${validated.error}`);
        }
        console.log(`ok ${label}`);
        return { engine: engine.name, threads: 0, program: search.program, cases: search.cases, argv: search.argv, formats: {}, frozen: {},
                 tool: "validate", status: validated.status };
      }
      const run = reactor.call("losat_web2_tool", words.join("\0"));
      const frames = (reactor.chunks.get(12) || []).map((chunk) => Buffer.from(chunk));
      if (instance.waitForWorkers) await instance.waitForWorkers();
      nothingOutside("the engine");
      const cli = nativeOnPipes(options.native, words, cliFolder, env);
      const cliOutside = outsideFiles(cliParent);
      removeRoots();
      assert.equal(run.status, 0, `${label}: ${run.error}`);
      const status = JSON.parse(run.streams.get(2).toString()).status;
      assert.equal(status, cli.status, `${label}: the exit status (${run.streams.get(3) || ""} / ${cli.stderr})`);
      assert.equal(status !== 0, search.expect === "failure", `${label}: the run ${status !== 0 ? "fails" : "completes"} (exit ${status})`);
      for (const stream of [0, 1, 4, 5, 6, 7, 8, 9, 10]) assert.ok(!run.streams.has(stream), `${label}: no stream ${stream}`);
      // Stream 12: the files outside the run's folder, with the bytes that the CLI wrote there.
      const given = toolFiles(frames);
      assert.deepEqual(given.map((file) => file.name).sort(), cliOutside.map(([name]) => name), `${label}: the files of stream 12`);
      const engineTree = treeOf(engineFolder);
      const cliTree = treeOf(cliFolder).map(([name, bytes]) => [name, bytes === null ? null : place(bytes)]);
      assert.deepEqual(engineTree.map(([name, bytes]) => [name, bytes === null]), cliTree.map(([name, bytes]) => [name, bytes === null]),
                       `${label}: the files and folders of the run's folder`);
      const compared = (bytes) => (bytes === null ? "folder" : search.expect === "names" ? bytes.length : sha256(withoutSeconds(bytes)));
      const differing = [
        ...given.filter((file) => compared(file.bytes) !== compared(place(cliOutside.find(([name]) => name === file.name)[1])))
          .map((file) => file.name),
        ...(sha256(withoutSeconds(run.streams.get(11) || Buffer.alloc(0))) === sha256(withoutSeconds(place(cli.stdout))) || search.expect === "names" ? [] : ["standard output"]),
        ...(withoutSeconds(run.streams.get(3) || Buffer.alloc(0)).equals(withoutSeconds(place(cli.stderr))) ? [] : ["standard error"]),
        ...engineTree.filter(([name, bytes], i) => compared(bytes) !== compared(cliTree[i][1])).map(([name]) => name),
      ];
      if (differing.length > 0 && attempt === 1) {
        console.log(`again ${label}: ${differing.join(", ")} (a minute may have passed between the runs)`);
        continue;
      }
      assert.deepEqual(differing, [], `${label}: as the CLI's (${(run.streams.get(3) || "").toString()})`);
      console.log(`ok ${label}`);
      return { engine: engine.name, threads: 0, program: search.program, cases: search.cases, argv: search.argv, formats: {}, frozen: {},
               tool: "run", status, files: engineTree.filter(([, bytes]) => bytes !== null).map(([name, bytes]) => [name, bytes.length]),
               outside: given.map((file) => [file.name, file.bytes.length]) };
    } finally {
      await instance.close();
      removeRoots();
      for (const folder of [cliParent, engineParent, outsideFolder]) fs.rmSync(folder, { recursive: true, force: true });
    }
  }
}

// One instance of the module whose host changes `TZ` between two makeblastdb runs (line NP WW4b1 R2, finding 5,
// 2026-11-28; abi_v2.md §3: the host may change `TZ` between runs, and the engine reads it at each run's start): each
// run's report and database are the CLI's with the `TZ` of that run, on the serial module and on the threaded one.
// A run that crossed a minute is made again once. Returns the number of runs.
async function checkTimeZoneChange(engine, options, scratch) {
  const tests = path.join(ROOT, "LOSAT/tests");
  const files = { "ns.fna": path.join(tests, "dropin_corpus/ns.fna") };
  const zones = ["<+09>-9", "<-07>7", "<+0530>-5:30"];
  let zone = zones[0];
  const engineFolder = fs.mkdtempSync(path.join(scratch, "tz.engine."));
  writeToolFiles(engineFolder, files);
  const instance = await engine.open(engineFolder, {}, () => [`TZ=${zone}`]);
  let runs = 0;
  try {
    for (const [index, given] of zones.entries()) {
      zone = given;
      const words = ["makeblastdb", "-in", "ns.fna", "-dbtype", "nucl", "-out", `db${index}`];
      const label = `${engine.name} TZ ${given} (run ${index + 1} of one instance)`;
      for (let attempt = 1; ; attempt++) {
        const cliFolder = fs.mkdtempSync(path.join(scratch, "tz.cli."));
        try {
          writeToolFiles(cliFolder, files);
          const run = instance.reactor.call("losat_web2_tool", words.join("\0"));
          if (instance.waitForWorkers) await instance.waitForWorkers();
          const cli = nativeOnPipes(options.native, words, cliFolder, { TZ: given });
          assert.equal(run.status, 0, `${label}: ${run.error}`);
          assert.equal(JSON.parse(run.streams.get(2).toString()).status, 0, `${label}: ${run.streams.get(3) || ""}`);
          const place = (bytes) => Buffer.from(bytes.toString("latin1").split(cliFolder).join("/work"), "latin1");
          const made = (folder) => treeOf(folder).filter(([name]) => name.startsWith(`db${index}.`));
          const differing = [
            ...(withoutSeconds(run.streams.get(11) || Buffer.alloc(0)).equals(withoutSeconds(place(cli.stdout))) ? [] : ["standard output"]),
            ...made(engineFolder).filter(([name, bytes]) => {
              const theirs = made(cliFolder).find(([known]) => known === name);
              return theirs === undefined || !withoutSeconds(bytes).equals(withoutSeconds(place(theirs[1])));
            }).map(([name]) => name),
          ];
          if (differing.length > 0 && attempt === 1) {
            console.log(`again ${label}: ${differing.join(", ")} (a minute may have passed between the runs)`);
            for (const [name] of made(engineFolder)) fs.rmSync(path.join(engineFolder, name));
            continue;
          }
          assert.deepEqual(differing, [], `${label}: as the CLI's with TZ=${given}`);
          runs += 1;
          break;
        } finally {
          fs.rmSync(cliFolder, { recursive: true, force: true });
        }
      }
    }
  } finally {
    await instance.close();
    fs.rmSync(engineFolder, { recursive: true, force: true });
  }
  return runs;
}

// One instance of the module whose host changes `BLASTDB` between calls (abi_v2.md §3: the host gives the `BLASTDB` of a
// run's command, and every call that takes an argv reads the host's environment at that call; line WQA D35, 2026-11-30):
// each `validate` refuses a `-logfile` exactly when the CLI with the `BLASTDB` of that call refuses it, never by the
// `BLASTDB` of an earlier call. `a/b/taxdb.bti` is missing; a search of `a/b/tfp` along `BLASTDB=a/b:a` checks it before
// it finds `a/taxdb.bti`, and a search of `tfp` without `BLASTDB` does not look there. Returns the number of calls.
async function checkBlastdbChange(engine, options, scratch) {
  const source = path.join(ROOT, "LOSAT/tests/db_search/taxfilter");
  const taxdb = path.join(ROOT, "LOSAT/tests/seqdb/taxdb/good");
  const files = { "q.faa": path.join(source, "q.faa"), "a/taxdb.bti": path.join(taxdb, "taxdb.bti"), "a/taxdb.btd": path.join(taxdb, "taxdb.btd") };
  for (const name of fs.readdirSync(source).filter((name) => name.startsWith("tfp."))) {
    files[name] = path.join(source, name);
    files[`a/b/${name}`] = path.join(source, name);
  }
  const calls = [
    ["a/b:a", "a/b/tfp", true],
    [undefined, "tfp", false],
    ["a/b:a", "a/b/tfp", true],
    [undefined, "a/b/tfp", false],
  ];
  let blastdb;
  const engineFolder = fs.mkdtempSync(path.join(scratch, "blastdb.engine."));
  writeToolFiles(engineFolder, files);
  const instance = await engine.open(engineFolder, {}, () => (blastdb === undefined ? [] : [`BLASTDB=${blastdb}`]));
  // The CLI's words, and the start of LOSAT Web's, whose refusal of a file of the run says so in its own words.
  const refusal = "a -logfile file 'a/b/taxdb.bti' that is also an input file read by this run";
  const refused = "a -logfile file 'a/b/taxdb.bti' that is";
  try {
    for (const [index, [given, db, refuses]] of calls.entries()) {
      blastdb = given;
      const words = ["blastp", "-query", "q.faa", "-db", db, "-logfile", "a/b/taxdb.bti"];
      const label = `${engine.name} validate ${given === undefined ? "without BLASTDB" : `BLASTDB=${given}`} -db ${db} (call ${index + 1} of one instance)`;
      const cliFolder = fs.mkdtempSync(path.join(scratch, "blastdb.cli."));
      try {
        writeToolFiles(cliFolder, files);
        const cli = nativeOnPipes(options.native, words, cliFolder, given === undefined ? {} : { BLASTDB: given });
        const checked = instance.reactor.call("losat_web2_validate", words.join("\0"));
        assert.equal(cli.status !== 0, refuses, `${label}: the CLI ${refuses ? "refuses" : "runs"} it: ${cli.stderr}`);
        if (refuses) assert.ok(cli.stderr.toString().includes(refusal), `${label}: the CLI's refusal: ${cli.stderr}`);
        assert.equal(checked.status < 0, refuses, `${label}: ${checked.error} (the CLI's exit status ${cli.status})`);
        if (refuses) assert.ok(checked.error.includes(refused), `${label}: ${checked.error}`);
      } finally {
        fs.rmSync(cliFolder, { recursive: true, force: true });
      }
    }
  } finally {
    await instance.close();
    fs.rmSync(engineFolder, { recursive: true, force: true });
  }
  return calls.length;
}

// PSW1: psiblast (-subject, -db, -query, -in_msa, -in_pssm, -num_iterations, -out_pssm,
// -out_ascii_pssm, -save_pssm_after_last_round, -save_each_pssm, -export_search_strategy, -phi_pattern) and tblastn -in_pssm (-subject, -db),
// compared byte-for-byte with native CLI across formats 0, 6, 7, diagnostics, HSP records, and stream 8 PSSM files.
async function checkPsiblastAndTblastnPssm(engine, native, scratch) {
  const losatDir = path.join(ROOT, "LOSAT");
  const subjIds = "tests/fasta/psiblast/q1_subj_ids.faa";
  const pssmAsn = "tests/fixtures/pssm/q1b_gi.asn";
  const cases = [
    {
      id: "psiblast.subject.it2.pssm",
      program: "psiblast",
      query: "tests/fasta/psiblast/q1b_gi.faa",
      subject: subjIds,
      extra: ["-num_iterations", "2", "-out_pssm", "out.asn", "-out_ascii_pssm", "out.ascii", "-save_pssm_after_last_round"],
    },
    {
      id: "psiblast.db.it2.each",
      program: "psiblast",
      query: "tests/fasta/psiblast/ps5_pk.faa",
      db: "tests/db_search/paja",
      extra: ["-num_iterations", "2", "-out_pssm", "each.asn", "-out_ascii_pssm", "each.ascii", "-save_each_pssm", "-save_pssm_after_last_round"],
    },
    {
      id: "psiblast.db.in_msa",
      program: "psiblast",
      queryFileFlag: "-in_msa",
      queryFile: "tests/fixtures/msa/ps6_b_db_0.aln",
      db: "tests/db_search/paja",
      extra: ["-msa_master_idx", "2", "-out_pssm", "msa.asn", "-save_pssm_after_last_round"],
    },
    // Line RG item F1w-r3: two options of one file, the run's one file as the CLI's (the log opened first; the PSSM
    // file of version 0 removes it and makes another, a numbered one empties it).
    {
      id: "psiblast.subject.it2.logfile_pssm",
      program: "psiblast",
      query: "tests/fasta/psiblast/q1b_gi.faa",
      subject: subjIds,
      extra: ["-num_iterations", "2", "-logfile", "L", "-out_pssm", "L", "-save_pssm_after_last_round"],
    },
    {
      id: "psiblast.subject.it2.logfile_each",
      program: "psiblast",
      query: "tests/fasta/psiblast/q1b_gi.faa",
      subject: subjIds,
      extra: ["-num_iterations", "2", "-logfile", "E.1", "-out_pssm", "E", "-save_each_pssm", "-save_pssm_after_last_round"],
    },
    // Line WQA D37: a strategy file of the name of a PSSM file, and of the log's and a PSSM file's, is the run's one file
    // as the CLI's (the strategy file empties the log's file; the PSSM file of version 0 removes it and makes another).
    {
      id: "psiblast.subject.it2.strategy_pssm",
      program: "psiblast",
      query: "tests/fasta/psiblast/q1b_gi.faa",
      subject: subjIds,
      extra: ["-num_iterations", "2", "-export_search_strategy", "S", "-out_pssm", "S", "-save_pssm_after_last_round"],
    },
    {
      id: "psiblast.subject.it2.logfile_strategy_pssm",
      program: "psiblast",
      query: "tests/fasta/psiblast/q1b_gi.faa",
      subject: subjIds,
      extra: ["-num_iterations", "2", "-logfile", "X", "-export_search_strategy", "X", "-out_pssm", "X", "-save_pssm_after_last_round"],
    },
    {
      id: "psiblast.subject.in_pssm.it2",
      program: "psiblast",
      queryFileFlag: "-in_pssm",
      queryFile: pssmAsn,
      subject: subjIds,
      extra: ["-num_iterations", "2", "-out_ascii_pssm", "inpssm.ascii", "-save_pssm_after_last_round"],
    },
    // A PSSM file with the name of a file that the run reads: the run's file under that name, with the bytes of the
    // CLI's run that writes it elsewhere; the input in "/work" stays as it is. A file of the run's own database is
    // refused (run_strategy_tests.rs); one of another database is a file like any other.
    {
      id: "psiblast.subject.in_pssm.same_name",
      program: "psiblast",
      queryFileFlag: "-in_pssm",
      queryFile: pssmAsn,
      subject: subjIds,
      extra: ["-num_iterations", "2", "-out_pssm", pssmAsn, "-out_ascii_pssm", subjIds, "-save_pssm_after_last_round"],
      inputs: [pssmAsn, subjIds],
    },
    {
      id: "psiblast.db.query_name",
      program: "psiblast",
      query: "tests/fasta/psiblast/ps5_pk.faa",
      db: "tests/db_search/paja",
      extra: ["-num_iterations", "2", "-out_pssm", "tests/fasta/psiblast/ps5_pk.faa", "-out_ascii_pssm", "tests/db_search/paja_taxid.phr"],
      inputs: ["tests/fasta/psiblast/ps5_pk.faa", "tests/db_search/paja_taxid.phr"],
    },
    {
      id: "psiblast.subject.in_pssm.parse_deflines",
      program: "psiblast",
      queryFileFlag: "-in_pssm",
      queryFile: pssmAsn,
      subject: "tests/fasta/psiblast/q1_ref.faa",
      extra: ["-parse_deflines"],
    },
    // PHI-BLAST (-phi_pattern, its pattern file in the run's directory; line WUX item WUX-WEB-PHI, 2026-12-22): the strategy
    // file of a PHI round (the db_search rows db.phi.st.*, which v_abi_cases.py's `phi_pattern` leaves to this section) and
    // the PSSM files of the rounds after it (db.phi.b.it3.each with files to save).
    ...[
      ["st.q3.cbs2", "tests/fasta/psiblast/ps8_q3.faa", { db: "tests/db_search/paja" }, "c2c.pat", ["-comp_based_stats", "2"]],
      ["st.q3.pam", "tests/fasta/psiblast/ps8_q3.faa", { db: "tests/db_search/paja" }, "c2c.pat", ["-matrix", "PAM250"]],
      ["st.e1q3", "tests/fasta/psiblast/ps8_e1_q3.faa", { db: "tests/db_search/paja" }, "c2c.pat", []],
      ["st.sub", "tests/fasta/psiblast/ps8_q3.faa", { subject: "tests/fasta/psiblast/ps8_s_lc.faa" }, "c2c.pat", ["-evalue", "1000"]],
      ["st.ax", "tests/fasta/psiblast/ps8_x10_p30.faa", { subject: "tests/fasta/psiblast/ps8_s_dneq.faa" }, "x3.pat", []],
    ].map(([id, query, target, pattern, more]) => ({
      id: `psiblast.phi.${id}`,
      program: "psiblast",
      query,
      ...target,
      extra: ["-phi_pattern", `tests/fixtures/phi/${pattern}`, "-num_iterations", "1", ...more, "-export_search_strategy", "S"],
    })),
    {
      id: "psiblast.phi.b.it3.each",
      program: "psiblast",
      query: "tests/fasta/psiblast/tk.faa",
      db: "tests/db_search/paja",
      extra: ["-phi_pattern", "tests/fixtures/phi/ploop.pat", "-num_iterations", "3", "-save_each_pssm", "-out_pssm", "P", "-out_ascii_pssm", "A"],
    },
    {
      id: "tblastn.subject.in_pssm",
      program: "tblastn",
      queryFileFlag: "-in_pssm",
      queryFile: pssmAsn,
      subject: "tests/fasta/psiblast/q1b_gi_nt.fna",
      extra: [],
    },
  ];
  const { reactor, close, waitForWorkers } = await engine.open(losatDir);
  let runs = 0;
  try {
    for (const c of cases) {
      const cliDir = fs.mkdtempSync(path.join(scratch, `psw1-cli-${c.id}.`));
      const baseArgv = [
        c.program,
        ...(c.queryFile ? [c.queryFileFlag, c.queryFile] : ["-query", c.query]),
        ...(c.db ? ["-db", c.db] : ["-subject", c.subject]),
        ...c.extra,
      ];
      // The CLI writes the argv's files in its own folder.
      const cliArgv = baseArgv.map((w, i, arr) => (i > 0 && ["-out_pssm", "-out_ascii_pssm", "-logfile", "-export_search_strategy"].includes(arr[i - 1]) ? path.join(cliDir, w) : w));
      const inputs = (c.inputs ?? []).map((name) => [name, sha256(fs.readFileSync(path.join(losatDir, name)))]);
      for (const [name] of inputs) fs.mkdirSync(path.dirname(path.join(cliDir, name)), { recursive: true });
      const cliFiles = () => fs.readdirSync(cliDir, { recursive: true }).filter((name) => fs.statSync(path.join(cliDir, name)).isFile()).sort();
      const formats = FORMATS[c.program];
      const cliOut = new Map();
      let cliStderr = null;
      let cliPssmFiles = [];
      for (const format of formats) {
        const out = path.join(cliDir, `out.${format}`);
        const res = require("node:child_process").spawnSync(native, [...cliArgv, "-outfmt", String(format), "-num_threads", "1", "-out", out], {
          cwd: losatDir,
          maxBuffer: 1 << 28,
        });
        assert.equal(res.status, 0, `${c.id} native outfmt ${format}: ${res.stderr}`);
        cliOut.set(format, fs.readFileSync(out));
        fs.rmSync(out);
        if (format === 0) {
          cliStderr = res.stderr;
          cliPssmFiles = cliFiles().map((name) => [name, fs.readFileSync(path.join(cliDir, name))]);
        }
        for (const name of cliFiles()) fs.rmSync(path.join(cliDir, name), { force: true });
      }
      // What the archive adds to stream 3 (its error where it fails alone) follows the CLI's standard error of the argv.
      const archive = nativeArchive(native, cliArgv, cliDir, { cwd: losatDir });
      const held = new Map();
      cliStderr = Buffer.from([cliStderr, archive.stderr].map((text) => linesAfter(held, text.toString("latin1"))).join(""), "latin1");
      fs.rmSync(cliDir, { recursive: true, force: true });
      const started = reactor.call("losat_web2_start", argvOf(baseArgv));
      assert.equal(started.status, 0, `${c.id}: start: ${started.error}`);
      const start = JSON.parse(started.streams.get(2).toString());
      assert.equal(start.database, Boolean(c.db), `${c.id}: start.database`);
      assert.equal(start.query_file, c.queryFile ?? null, `${c.id}: start.query_file`);
      const queryBytes = c.queryFile ? Buffer.alloc(0) : fs.readFileSync(path.join(losatDir, c.query));
      const subjectBytes = c.db ? Buffer.alloc(0) : fs.readFileSync(path.join(losatDir, c.subject));
      const registerPair = (argvStr, ctxLabel) => {
        const reg = reactor.call("losat_web2_register_inputs", argvStr, queryBytes, subjectBytes);
        assert.equal(reg.status, 0, `${ctxLabel}: register_inputs: ${reg.error}`);
        return recordAnswer(reg, "inputs", ctxLabel);
      };
      let qHandle = 0, qIds, qRecords = [], sHandle = 0, shownIds;
      if (start.register_inputs) {
        const parsed = registerPair(argvOf([...baseArgv, "-num_threads", "1"]), c.id);
        qHandle = parsed.query ? parsed.query.handle : 0;
        qRecords = parsed.query ? parsed.query.records : [];
        qIds = parsed.query ? qRecords.map((r) => r.id) : undefined;
        sHandle = parsed.subject ? parsed.subject.handle : 0;
        if (parsed.subject) {
          shownIds = {
            query: parsed.query ? parsed.query.records.map((r) => r.shown_id) : [],
            subject: parsed.subject.records.map((r) => r.shown_id),
          };
        }
      } else {
        if (!c.queryFile) {
          const regQ = reactor.call("losat_web2_register", c.program, 0, 1, 0, queryBytes);
          assert.ok(regQ.status > 0, `${c.id}: register query: ${regQ.error}`);
          qHandle = regQ.status;
          qRecords = recordAnswer(regQ, "register", `${c.id}: register query`).records;
          qIds = qRecords.map((r) => r.id);
        }
        if (!c.db) {
          const regS = reactor.call("losat_web2_register", c.program, 1, 1, 0, subjectBytes);
          assert.ok(regS.status > 0, `${c.id}: register subject: ${regS.error}`);
          sHandle = regS.status;
        }
      }
      for (const threads of engine.threads) {
        const label = `${engine.name} n${threads} ${c.id}`;
        const argv = argvOf([...baseArgv, "-num_threads", String(threads)]);
        let runQHandle = qHandle, runSHandle = sHandle, releasePerThread = false;
        if (start.register_inputs && threads !== 1) {
          const pair = registerPair(argv, label);
          runQHandle = pair.query ? pair.query.handle : 0;
          runSHandle = pair.subject ? pair.subject.handle : 0;
          releasePerThread = true;
        }
        const val = reactor.call("losat_web2_validate", argv);
        assert.equal(val.status, 0, `${label}: validate: ${val.error}`);
        const run = reactor.call("losat_web2_run", argv, runQHandle, runSHandle);
        if (waitForWorkers) await waitForWorkers();
        assert.equal(run.status, 0, `${label}: run: ${run.error}`);
        for (const fmt of formats) {
          assert.equal(sha256(run.streams.get(fmt) || Buffer.alloc(0)), sha256(cliOut.get(fmt)), `${label}: outfmt ${fmt}`);
        }
        assert.equal((run.streams.get(3) || Buffer.alloc(0)).toString("latin1"), cliStderr.toString("latin1"), `${label}: diagnostics`);
        checkArchive(run, archive.bytes, label);
        const sentFiles = run.streams.has(8) ? storedZipEntries(run.streams.get(8)).sort((a, b) => a[0].localeCompare(b[0])) : [];
        assert.deepEqual(sentFiles.map(([n]) => n), cliPssmFiles.map(([n]) => n), `${label}: stream 8 PSSM files`);
        // Each file's option, the comment of its entry: the option whose name the file has (`F` or `F.<round>`), and
        // the strategy file's (`-export_search_strategy F`) when no PSSM file has its name (a PSSM file of that name
        // replaces it, line WQA D37).
        const optionOf = (name) => ["-out_ascii_pssm", "-out_pssm", "-export_search_strategy"].find((flag) => {
          const at = c.extra.indexOf(flag);
          return at >= 0 && (name === c.extra[at + 1] || (flag !== "-export_search_strategy" && name.startsWith(`${c.extra[at + 1]}.`)));
        })?.slice(1);
        assert.deepEqual(sentFiles.map(([, , option]) => option), sentFiles.map(([n]) => optionOf(n)), `${label}: stream 8 PSSM files' options`);
        for (let i = 0; i < sentFiles.length; i++) {
          assert.equal(sha256(sentFiles[i][1]), sha256(cliPssmFiles[i][1]), `${label}: PSSM file ${sentFiles[i][0]}`);
        }
        for (const [name, before] of inputs) {
          assert.equal(sha256(fs.readFileSync(path.join(losatDir, name))), before, `${label}: the input ${name}`);
        }
        checkHits(run.streams, c.program, label, qIds, withFound(shownIds, run, label, Boolean(c.db)), Boolean(c.db), false, c.extra.includes("-phi_pattern"), baseArgv);
        if (releasePerThread) {
          if (runQHandle > 0) assert.equal(reactor.call("losat_web2_release", runQHandle).status, 0);
          if (runSHandle > 0) assert.equal(reactor.call("losat_web2_release", runSHandle).status, 0);
        }
        runs++;
      }
      if (qHandle > 0) assert.equal(reactor.call("losat_web2_release", qHandle).status, 0);
      if (sHandle > 0) assert.equal(reactor.call("losat_web2_release", sHandle).status, 0);
    }
  } finally {
    await close();
  }
  return runs;
}

async function main() {
  const options = parseArgs(process.argv.slice(2));
  const scratch = fs.mkdtempSync(path.join(os.tmpdir(), "losat-v-abi-"));
  const results = [];
  const selected = (options.engines || "serial,threads").split(",");
  const engines = [
    { name: "serial", open: (directory, env, environment, outside) => openSerial(options.serial, directory, env, environment, outside),
      threads: [1] },
    // The threaded host gives its threads this process's environment at the instance's start
    // (LOSAT/tests/wasi_thread_worker.js), which the module reads at each run's start: `env` is set for the start.
    { name: "threads", open: (directory, env, environment, outside) =>
      withEnvironment(env, () => openThreads(options.threads, directory, environment, outside)),
      threads: [1, 2, 4] },
  ].filter((engine) => selected.includes(engine.name));
  const all = JSON.parse(fs.readFileSync(options.cases, "utf8"));
  for (const engine of engines) {
    const { reactor: own, close, waitForWorkers } = await engine.open();
    assert.equal(own.exports.losat_web2_abi_version(), 25);
    checkSurface(own, options.native);
    console.log(`ok ${engine.name} describe, validate, register, scan`);
    console.log(`ok ${engine.name} memory of long records: ${await checkManyLongRecords(engine)} inputs`);
    const psw1Rows = await checkPsiblastAndTblastnPssm(engine, options.native, scratch);
    console.log(`ok ${engine.name} psiblast and tblastn -in_pssm: ${psw1Rows} runs + PSSM files as the CLI's`);
    console.log(`ok ${engine.name} TZ changed between runs of one instance: ${await checkTimeZoneChange(engine, options, scratch)} runs as the CLI's`);
    console.log(`ok ${engine.name} BLASTDB changed between calls of one instance: ${await checkBlastdbChange(engine, options, scratch)} checks as the CLI's`);
    const logRows = await checkLogfileNames(engine, options.native, scratch);
    console.log(`ok ${engine.name} -logfile names: ${logRows} runs as the CLI's`);
    const runFileLogRows = await checkLogfileRunFiles(engine, options.native, scratch);
    console.log(`ok ${engine.name} -logfile run files: ${runFileLogRows} runs as the CLI's or refused`);
    const strategyRows = await checkStrategyFiles(own, options.native, scratch, engine, waitForWorkers);
    console.log(`ok ${engine.name} -export_search_strategy: ${strategyRows} runs of two or more batches as the CLI's`);
    const importRows = await checkStrategyImports(engine, options.native, scratch);
    console.log(`ok ${engine.name} -import_search_strategy: ${importRows} runs with inputs of their own as the CLI's`);
    console.log(`ok ${engine.name} losat_web2_strategy: ${checkStrategyInputs(own, options.native, scratch)} checks of what a strategy file gives`);
    console.log(`ok ${engine.name} help and version: ${await checkPrints(engine, own, options.native)} argvs as the CLI`);
    const subjects = new Map(); // "program subject data_loaders" -> handle, kept across runs
    const subjectReactors = new Map(); // the same key -> the reactor that holds the handle (a run directory's instance has its own)
    // Per reactor, the -window_masker_db value or taxid file name -> { handle, file }, kept across runs: a file registered
    // on one instance (the engine's own or a run directory's) is known there only, and released there.
    const counts = new Map();
    const countsOn = (reactor) => counts.get(reactor) ?? counts.set(reactor, new Map()).get(reactor);
    let countsRegistered = 0, countsKept = 0;
    const databases = new Map(); // a -db search's directory -> the engine's instance whose "/work" it is
    const tools = new Map(); // a tool search's files -> [folder, the engine's instance whose "/work" it is]
    for (const search of options["native-outputs"] && engine.name === "threads" ? all.toReversed() : all) {
      const program = search.program;
      if (search.tool && program === "makeblastdb") {
        // Each run writes its folder: a folder and an instance of its own (`checkMakeblastdb`); the threaded module's
        // export runs the rows marked so (the Web runs tools on the serial instance).
        if (engine.name === "serial" || search.threaded) results.push(await checkMakeblastdb(engine, search, options, scratch));
        continue;
      }
      if (search.tool) {
        const key = JSON.stringify(search.files);
        if (!tools.has(key)) {
          const directory = fs.mkdtempSync(path.join(scratch, "toolfiles."));
          writeToolFiles(directory, search.files);
          tools.set(key, [directory, await engine.open(directory)]);
        }
        const [directory, instance] = tools.get(key);
        results.push(await checkTool(engine, instance, directory, search, options, scratch));
        continue;
      }
      // A search with `"run_directory"` has a subject like any other and files in its directory too (the repeat
      // database of BLASTN `-filtering_db`, line RG item D4): it runs on the instance of that directory.
      const inDirectory = search.database || search.run_directory;
      if (inDirectory && !databases.has(search.cwd)) databases.set(search.cwd, await engine.open(search.cwd));
      const instance = inDirectory ? databases.get(search.cwd) : { reactor: own, waitForWorkers };
      const reactor = instance.reactor;
      // A search of -in_msa or -in_pssm reads its query from that file in the run's directory, as the application runs
      // it: no query is registered, and the run takes query handle 0 (the PSW1 section's runs; line WUX item WUX-WEB-PHI).
      const query = search.argv.includes("-query") ? inputPath(search, "-query") : undefined;
      const subject = search.database ? undefined : inputPath(search, "-subject");
      const expected = suiteNativeOutputs(options.native, search, scratch, options["native-outputs"]);
      const started = reactor.call("losat_web2_start", argvOf(search.argv));
      const start = started.status === 0 ? JSON.parse(started.streams.get(2).toString()) : undefined;
      const together = start?.register_inputs === true;
      // The host registers the file of -conffile, then validates the argv, whose *validation* says whether the
      // run reads its inputs with NCBI's data loaders on, and registers the inputs so (abi_v2.md §4, §9; line
      // WQA's D16, 2026-11-20). An argv that validate refuses is read with them on, as before any registry.
      const registry = start?.conffile ? registerRegistry(reactor, search, start.conffile) : null;
      const custom = search.outfmt === undefined ? [] : ["-outfmt", search.outfmt];
      const first = reactor.call("losat_web2_validate", argvOf([...search.argv, ...custom, "-num_threads", "1"]));
      const dataLoaders = first.status === 0 ? JSON.parse(first.streams.get(2).toString()).data_loaders : true;
      const subjectKey = `${program} ${subject} ${dataLoaders} ${inDirectory ? search.cwd : ""}`;
      // An input that the CLI's reader refuses (a first line that may be a Seq-id with the data loaders on) fails
      // the search as the CLI fails, before any hit: the subject first, as the CLI reads it first. The application
      // shows the error on the input and runs nothing; the CLI has written no output for a subject (read with the
      // arguments) and at most the outfmt 0 prolog for a query (read after it).
      const refusedInput = (registered, role) => {
        assert.equal(search.expect, "failure", `${engine.name} ${search.cases.join(",")}: register ${role}: ${registered.error}`);
        assert.ok(registered.error.length > 0 && expected.own.toString().endsWith(cliError(registered.error)),
                  `${engine.name} ${search.cases.join(",")}: the CLI's error (${registered.error})`);
        for (const format of FORMATS[program]) {
          if (role === "query" && format === 0) continue;
          assert.equal(expected.outputs.get(format).length, 0, `${search.cases.join(",")}: the CLI writes no outfmt ${format}`);
        }
        results.push({ engine: engine.name, threads: 0, program, cases: search.cases, argv: search.argv, formats: {}, frozen: {}, failure: registered.error });
        console.log(`ok ${engine.name} ${search.cases.join(",")} (fails as the CLI, reading the ${role})`);
        if (registry !== null) assert.equal(reactor.call("losat_web2_file_release", registry).status, 0);
      };
      if (!together && !search.database && !subjects.has(subjectKey)) {
        const registered = reactor.call("losat_web2_register", program, 1, dataLoaders ? 1 : 0, 0, fs.readFileSync(subject));
        if (registered.status < 0) {
          refusedInput(registered, "subject");
          continue;
        }
        subjects.set(subjectKey, registered.status);
        subjectReactors.set(subjectKey, reactor);
      }
      const q = together || query === undefined ? undefined : reactor.call("losat_web2_register", program, 0, dataLoaders ? 1 : 0, 0, fs.readFileSync(query));
      if (q && q.status < 0) {
        refusedInput(q, "query");
        continue;
      }
      let queryRecords = q ? recordAnswer(q, "register", `${search.cases.join(",")}: the query`).records : [];
      let queryIds = q && queryRecords.map((record) => record.id);
      const taxid = registerTaxidCounts(reactor, countsOn(reactor), search);
      const named = registerCounts(reactor, countsOn(reactor), search) ?? taxid;
      if (named) named.held === "registered" ? countsRegistered++ : countsKept++;
      for (const threads of engine.threads) {
        const argv = argvOf([...search.argv, ...custom, "-num_threads", String(threads)]);
        // The application validates the argv on the instance that holds its counts file, then runs it
        // (abi_v2.md §4): an error of validate is the CLI's first error. So is that of a search that
        // fails without a counts file, whose validate makes the checks of the argv's own search (§7).
        let refused;
        if (named ? named.held !== "absent" : search.expect === "failure") {
          const validated = reactor.call("losat_web2_validate", argv);
          if (search.expect === "failure" && validated.status !== 0) {
            assert.ok(expected.own.toString().endsWith(cliError(validated.error)), `${engine.name} n${threads} ${search.cases.join(",")}: validate gives the CLI's error (${validated.error})`);
            refused = validated.error;
          } else {
            assert.equal(validated.status, 0, `${engine.name} n${threads} ${search.cases.join(",")}: validate: ${validated.error}`);
          }
        }
        const label = `${engine.name} n${threads} ${search.cases.join(",")}`;
        // The application runs an argv only after validate accepts it, and gives query handle 0 only to the file query that
        // the argv's start names (*start* `query_file`, -in_pssm or -in_msa; abi_v2.md §4, engine-worker/runtime.ts). An argv
        // that validate refuses with the CLI's error and that has neither -query nor such a file query (-in_msa or -in_pssm
        // with -phi_pattern, which the CLI's parser refuses: no start) has no run that the application could make.
        if (refused !== undefined && query === undefined && start?.query_file == null) {
          results.push({ engine: engine.name, threads, program, cases: search.cases, argv: search.argv, formats: {}, frozen: {}, failure: refused });
          console.log(`ok ${label} (fails as the CLI, at validate)`);
          continue;
        }
        let handles = [q?.status ?? 0, search.database ? 0 : subjects.get(subjectKey)], shownIds;
        if (together) {
          const inputs = reactor.call("losat_web2_register_inputs", argv, query === undefined ? Buffer.alloc(0) : fs.readFileSync(query), subject === undefined ? Buffer.alloc(0) : fs.readFileSync(subject));
          if (inputs.status < 0) {
            // The CLI fails reading the inputs, before any output.
            assert.equal(search.expect, "failure", `${label}: register_inputs: ${inputs.error}`);
            assert.ok(inputs.error.length > 0 && expected.own.toString().endsWith(`${inputs.error}\n`), `${label}: the CLI's error (${inputs.error})`);
            for (const format of FORMATS[program]) assert.equal(expected.outputs.get(format).length, 0, `${label}: the CLI writes no outfmt ${format}`);
            results.push({ engine: engine.name, threads, program, cases: search.cases, argv: search.argv, formats: {}, frozen: {}, failure: inputs.error });
            console.log(`ok ${label} (fails as the CLI, reading the inputs)`);
            continue;
          }
          const response = recordAnswer(inputs, "inputs", label);
          handles = [response.query.handle, response.subject === null ? 0 : response.subject.handle];
          queryRecords = response.query.records;
          queryIds = queryRecords.map((record) => record.id);
          shownIds = { query: response.query.records.map((record) => record.shown_id), subject: (response.subject?.records ?? []).map((record) => record.shown_id) };
        }
        const run = reactor.call("losat_web2_run", argv, ...handles);
        if (instance.waitForWorkers) await instance.waitForWorkers();
        if (together) for (const handle of handles.filter((handle) => handle !== 0)) assert.equal(reactor.call("losat_web2_release", handle).status, 0);
        if (search.expect === "failure") {
          checkFailure(run, expected, search, label);
          results.push({ engine: engine.name, threads, program, cases: search.cases, argv: search.argv, formats: {}, frozen: {},
                         failure: run.error });
          console.log(`ok ${label} (fails as the CLI)`);
          continue;
        }
        assert.equal(run.status, 0, `${label}: ${run.error}`);
        const row = { engine: engine.name, threads, program, cases: search.cases, argv: search.argv, outfmt: search.outfmt, formats: {}, frozen: {} };
        for (const format of FORMATS[program]) {
          const actual = run.streams.get(format) || Buffer.alloc(0);
          const want = expected.outputs.get(format);
          assert.equal(sha256(actual), sha256(want), `${label}: outfmt ${format}`);
          row.formats[format] = sha256(actual);
          if (search.frozen[format]) frozenChecks.add(row.frozen, format, [toFrozen(actual, search.frozen_prefix)], search.frozen[format]);
        }
        if (search.files) {
          const sent = run.streams.get(CUSTOM_STREAM) || Buffer.alloc(0);
          const entries = storedZipEntries(sent);
          // A standard reader (Python's zipfile) reads it too, every CRC-32 checked.
          const archive = path.join(scratch, "archive.zip");
          fs.writeFileSync(archive, sent);
          const checked = require("node:child_process").spawnSync("python3", ["-I", "-c",
            "import sys, zipfile\nwith zipfile.ZipFile(sys.argv[1]) as z:\n    sys.exit(z.testzip() is not None)", archive]);
          assert.equal(checked.status, 0, `${label}: zipfile reads the archive: ${checked.stderr}`);
          fs.rmSync(archive, { force: true });
          const cli = expected.outputs.get(CUSTOM_STREAM);
          assert.deepEqual(entries.map(([name]) => name), cli.map(([name]) => name), `${label}: -outfmt ${search.outfmt} files`);
          for (const [index, [name, bytes]] of entries.entries()) {
            assert.equal(sha256(bytes), sha256(cli[index][1]), `${label}: -outfmt ${search.outfmt} ${name}`);
          }
          row.formats.custom = sha256(sent);
          const [master, ...sides] = [entries[entries.length - 1], ...entries.slice(0, -1)].map(([, bytes]) => toFrozen(bytes, search.frozen_prefix));
          if (search.frozen.custom) frozenChecks.add(row.frozen, "custom", [master], search.frozen.custom);
          if (search.frozen.sides !== undefined) frozenChecks.add(row.frozen, "sides", sides, search.frozen.sides);
        } else if (customStream(search)) {
          const sent = run.streams.get(CUSTOM_STREAM) || Buffer.alloc(0);
          const actual = search.sam ? withoutCl(sent) : sent;
          const cli = expected.outputs.get(CUSTOM_STREAM);
          assert.equal(sha256(actual), sha256(search.sam ? withoutCl(cli) : cli), `${label}: -outfmt ${search.outfmt}`);
          row.formats.custom = sha256(actual);
          if (search.frozen.custom) frozenChecks.add(row.frozen, "custom", [toFrozen(actual, search.frozen_prefix)], search.frozen.custom);
        } else {
          assert.ok(!run.streams.has(CUSTOM_STREAM), `${label}: no stream ${CUSTOM_STREAM} without an -outfmt of its own`);
        }
        checkArchive(run, expected.outputs.get(ARCHIVE_STREAM) ?? null, label);
        const diagnostics = run.streams.get(3) || Buffer.alloc(0);
        assert.equal(sha256(diagnostics), sha256(expected.stderr), `${label}: diagnostics\n${diagnostics}`);
        row.diagnostics = sha256(expected.stderr);
        // The run's signal of stream 10 says where its messages go (abi_v2.md §5; line WQA's sweep, D7, 2026-11-20): one
        // signal of 4 bytes; stream 3 without -logfile; the file of -logfile only where the run gave it.
        const messages = run.streams.get(10) || Buffer.alloc(0);
        assert.equal(messages.length, 4, `${label}: one signal of 4 bytes (stream 10)`);
        const messagesPlace = messages.readUInt32LE(0);
        assert.ok([3, 8, 0xffffffff].includes(messagesPlace), `${label}: the place of the run's messages (${messagesPlace})`);
        if (!search.argv.some((word) => word === "-logfile" || word.startsWith("-logfile="))) {
          assert.equal(messagesPlace, 3, `${label}: the run's messages go to stream 3 without -logfile`);
        }
        // The run's signals of stream 9 name the streams that it could not write: those whose CLI run of the argv
        // fails (abi_v2.md §5; line WQA's sweep, D7, 2026-11-19), each with where its error is (2026-11-20): stream 3,
        // which then holds it, or nowhere where the run's messages go nowhere; never the file of -logfile, which holds
        // what the CLI's file holds for the argv (line WQA's sweep, D3 review r2, 2026-11-19).
        const signals = run.streams.get(9) || Buffer.alloc(0);
        assert.equal(signals.length % 8, 0, `${label}: signals of 8 bytes (stream 9)`);
        const failed = Array.from({ length: signals.length / 8 }, (_, i) => [signals.readUInt32LE(8 * i), signals.readUInt32LE(8 * i + 4)]);
        const failedStreams = failed.map(([stream]) => stream).sort((a, b) => a - b);
        assert.deepEqual(failedStreams, expected.failedStreams, `${label}: the streams that the run says failed (stream 9)`);
        for (const [stream, place] of failed) {
          if (place === 3) assert.ok(diagnostics.length > 0, `${label}: the error of stream ${stream} is on stream 3, which is empty`);
          else {
            assert.equal(place, 0xffffffff, `${label}: the place of the error of stream ${stream}`);
            assert.equal(messagesPlace, 0xffffffff, `${label}: the error of stream ${stream} is nowhere, where the run's messages go`);
          }
        }
        if (messagesPlace === 8) assert.ok(run.streams.has(8), `${label}: the run's messages are in the file of -logfile, which the run did not give`);
        row.hits = WITH_HITS.has(program) ? checkHits(run.streams, program, label, queryIds, withFound(shownIds, run, label, search.database), search.database, search.argv.includes("-html"), search.argv.includes("-phi_pattern"), search.argv, search.joined) : null;
        if (together) row.inputs = "register_inputs";
        results.push(row);
        console.log(`ok ${label}`);
      }
      if (q) assert.equal(reactor.call("losat_web2_release", q.status).status, 0);
      if (registry !== null) assert.equal(reactor.call("losat_web2_file_release", registry).status, 0);
    }
    for (const [key, handle] of subjects) assert.equal(subjectReactors.get(key).call("losat_web2_release", handle).status, 0);
    for (const [holder, held] of counts) for (const { handle } of held.values()) assert.equal(holder.call("losat_web2_file_release", handle).status, 0);
    for (const instance of databases.values()) await instance.close();
    for (const [, instance] of tools.values()) await instance.close();
    if (countsRegistered + countsKept) console.log(`ok ${engine.name} -window_masker_db and -window_masker_taxid: ${countsRegistered} searches that registered counts, ${countsKept} searches with counts kept or unregistered`);
    await close();
  }
  frozenChecks.settle();
  if (options.out) fs.writeFileSync(path.join(options.out, "v-abi-results.json"), JSON.stringify(results, null, 2) + "\n");
  const frozen = results.flatMap((row) => Object.entries(row.frozen).map(([format, same]) => ({ ...row, format, same })));
  const differing = [...new Set(frozen.filter((row) => !row.same).map((row) => `${row.cases.join(",")} outfmt ${row.format}`))];
  if (phiTablesCompared > 0) console.log(`ok PHI-BLAST: ${phiTablesCompared} occurrence tables of stream 15 matched the CLI's outfmt 0 (Max Score, E value); ${phiOccurrencesUntabled} occurrences with subjects in queries whose first occurrence has none (No hits found, no table)`);
  console.log(`${results.length} runs matched the native CLI; frozen hashes: ${frozen.length - frozen.filter((row) => !row.same).length}/${frozen.length} equal${differing.length ? `, differing: ${differing.join("; ")}` : ""}`);
  if (differing.length) process.exitCode = 1;
  fs.rmSync(scratch, { recursive: true, force: true });
}

main().catch((error) => {
  console.error(error);
  process.exit(1);
});
