# Simple native / Wasm comparison

Use `run_comparison.sh` and the three `plot_*.py` scripts for everyday checks.
They share the 45 historical pairs in `comparison_cases.tsv` (TBLASTX, Megablast,
BLASTN and BLASTP), and retain the familiar `.out` / Bash `time` `.log` filenames inside a fresh run
directory. The standard Wasm comparison uses the same threaded artifact for
n1 and nN. A small `run.json` and per-output `.run.json` bind status, argv and
file hashes to that run. `wasm_performance.py` remains available for detailed
performance work; these quick checks do not require profiling or certification.

From the repository root:

```bash
cd LOSAT
cargo build --release --bin losat
cargo build --release --bin losat --target wasm32-wasip1-threads --features wasm-threads,no-web-abi-v1 --target-dir target/threaded-command
cd tests

./run_comparison.sh
./plot_overall_trend.py
./plot_comparison.py
./plot_execution_time.py
```

Requirements: Bash 4+, a current Node.js release with WASI support (the current
frozen snapshot used Node 26.8.2), NCBI BLAST+ (`blastn`, `blastp`,
`tblastx`, `makeblastdb`), Python 3 with `matplotlib`, `pandas` and `seaborn>=0.12`
(`requirements-wasm-threading.txt` holds the versions CI installs, with their hashes).
`--bin losat` builds the command artifact with `_start`; library Wasm artifacts
cannot run these CLI comparisons. Missing or incorrect artifacts fail explicitly.

To compare Wasm with a fresh NCBI oracle without running native LOSAT:

```bash
RUN_NATIVE=0 ./run_comparison.sh
./plot_overall_trend.py
./plot_comparison.py
./plot_execution_time.py
```

`run_wasm_comparison.sh` collects Wasm-only diagnostics in a new directory.
Without a matching fresh oracle, those results are not eligible for comparison
plots. Separate invocations cannot append results to an existing run.

To run LOSATN/BLASTN and LOSATP/BLASTP without TBLASTX, select both nucleotide
tasks (`megablast` and `blastn`) and the protein task (`blastp`):

```bash
BENCHMARK_PROGRAMS=megablast,blastn,blastp ./run_comparison.sh
```

This keeps the native, threaded Wasm n1/nN and NCBI runners enabled.
The plotting scripts automatically reuse the recorded selection. For nucleotide
comparisons only, use `BENCHMARK_PROGRAMS=megablast,blastn`; for protein
comparisons only, use `BENCHMARK_PROGRAMS=blastp`. Use
`unset BENCHMARK_PROGRAMS` to restore the default selection of all programs.

To run a small selection and keep previous results intact:

```bash
BENCHMARK_PROGRAMS=blastp BENCHMARK_CASE=WSSV.PajaWSV LOSAT_THREADS=4 ./run_comparison.sh
./plot_overall_trend.py
./plot_comparison.py
./plot_execution_time.py
```

`BENCHMARK_PROGRAMS` accepts comma-separated `tblastx,megablast,blastn,blastp`;
`BENCHMARK_CASE` matches a substring of `losat_stem` in the table. An unmatched
selection is an error. By default all pairs run with `LOSAT_THREADS=8`.
The complete set includes long genomes; use these filters for quick checks.
Searches run without a time limit. Failed searches stop the run and are excluded
from plots. Caught Wasm worker exceptions print their diagnostic and terminate the
command immediately (SIGTERM, shell exit 143), including while its main thread
waits inside Wasm. Both Wasm runners preserve explicit WASI exit codes.
When an agent supervises a long benchmark command, it polls at ten-minute
intervals to avoid wasting agent/tool tokens; short expected completions and
immediate failure diagnosis are the only exceptions.
Formal benchmark collection uses one untimed warmup followed by exactly three
retained timed repetitions for each case and execution mode. Summaries use the
median and full three-sample min-max range; no fastest-sample selection is
allowed. Additional repetitions require an explicit request or evidence that
the three retained samples are inconclusive. The everyday comparison command
below remains a one-run diagnostic unless wrapped by that formal protocol.
No directory settings are needed for normal use. Each comparison saves into a
new `tests/benchmark-runs/<timestamp>-<pid>/` directory containing `blast_out/`
and `losat_out/`; the three plotting scripts save into that run's `plots/`.
`tests/benchmark-runs/latest.json` records the latest default attempt. Plotting
automatically reads that run and its program selection, case filter, and thread
count. If it failed or is still running, plotting stops with an error instead of
silently reading an older run. Existing run files are preserved.

`BENCHMARK_DIR` is an optional override for a custom destination or for plotting
an older run. Relative paths resolve from this `tests` directory, even when the
scripts are launched elsewhere. A comparison destination must not already exist.
Explicit destinations do not change the default latest-run selection. If you
previously exported `BENCHMARK_DIR`, use `unset BENCHMARK_DIR` to return to the
automatic location. Explicit program/case/thread settings override the recorded
plotting defaults.

`RUN_LOSAT_WASM_THREADED=0 ./run_comparison.sh` runs native and NCBI only.
`RUN_LOSAT_WASM=1` adds serial compatibility checks; it is independent of
`RUN_LOSAT_WASM_THREADED`. Build that optional artifact with
`cargo build-wasi-command-serial` or set `BUILD_LOSAT_WASM=1` together with
`RUN_LOSAT_WASM=1`. `BUILD_LOSAT_WASM_THREADED=1` builds the standard threaded
artifact independently. `RUN_NATIVE=0` and
`RUN_NCBI=0` disable those runners. Plotting admits only successful outputs with matching run metadata, argv,
log and output hashes. Runner switches do not import results from older runs. See `./run_comparison.sh --help` for binary
overrides and optional Wasm build switches.

The script uses `node` from your current `PATH`; it does not install or pin Node.
Set `NODE_BIN=/path/to/node` to select a different executable for both serial and
threaded Wasm. `run_comparison.sh` and `run_wasm_comparison.sh` now add
`--no-liftoff --no-wasm-tier-up` **only for TBLASTX**. This TurboFan compilation
profile was verified on Node 24.21.0 / V8 13.6.233.17-node.53. Five measured cold
runs per condition gave 6.56 → 4.44 seconds on the primary n8 fixture; two
preserved controls gave about 2.8× speedups. Peak process RSS increased by about
28, 47 and 37 MiB respectively. The TBLASTX memory tradeoff was explicitly accepted;
BLASTN and BLASTP retain their common Node settings. See the
[follow-up evidence](../../docs/evidence/wasm_performance_20260913/run-20260913-02/REPORT.md)
for the exact fixtures, historical measurement limits and acceptance policy.

Set `NODE_TBLASTX_ARGS_JSON='[]'` to disable the TBLASTX additions, including when
collecting an ordinary-compilation baseline. `NODE_ARGS_JSON='[]'` supplies common
Node arguments for all programs; TBLASTX-specific arguments follow them. Both
variables require JSON arrays of strings. The run manifest records the effective
argv by program, and each result records the actual ordered command.

These defaults belong to the comparison scripts. Direct Node invocations must
supply the flags before the runner script, for example:

```bash
"$NODE_BIN" --no-liftoff --no-wasm-tier-up run_losat_wasi_threads.js \
  "$LOSAT_WASM_THREADED_BIN" tblastx -query fasta/MelaMJNV.fasta \
  -subject fasta/PemoMJNVA.fasta -outfmt 6 -num_threads 8 -out /tmp/tblastx.out
```

The measured improvement applies to cold Node/WASI launches. It does not establish
a browser speedup or the same gain for reused modules/reactors. Unsupported flags
fail explicitly; there is no silent fallback to a different compilation mode.
At startup the comparison script prints the actual Node/V8 versions, executable
path, and Wasm file paths/modification times. When building Wasm it also prints the
Rust/Cargo versions. Rust compiles the release Wasm artifacts; Node executes them.

The threaded runner applies a shared-memory compatibility guard for all search
modes. Node 24.21.0 and 26.8.2 exposed false out-of-bounds traps after another
worker grew memory: NZ_CP006932 self BLASTN failed at `memory.fill`, and
AP027131/NZ_CP006932 BLASTP failed at `memory.copy`. V8's
[bulk-operation helpers](https://github.com/nodejs/node/blob/v24.21.0/deps/v8/src/wasm/wasm-external-refs.cc#L778-L810)
check per-instance bounds that can lag behind the actual shared memory.

Before compiling the threaded module, `wasi_shared_memory.js` guards every copy
and fill. If a range exceeds the instance's cached memory length, it executes
`memory.grow(0)` to refresh that instance, then performs the original operation.
This requests no additional pages; real invalid accesses still trap. Normal
optimizing compilation and threading remain enabled. No extra flags are needed.

Atomic memory instructions (loads, stores, read-modify-writes, compare-exchanges,
`memory.atomic.wait32/64`, `memory.atomic.notify`) get the same guard, through one
helper per opcode and memarg. V8's baseline compiler
[checks each atomic access](https://github.com/nodejs/node/blob/v26.8.2/deps/v8/src/wasm/baseline/liftoff-compiler.cc)
against the same per-instance bound, where it leaves plain accesses to the trap
handler: a rayon worker trapped at its first `Stealer::steal`, in `Arc::clone`, on
memory that existed (dc-megablast at 16 threads, 1 of the 483 threaded runs on record;
`docs/evidence/wasm_oob_20261101/`).

On ARM64 outside macOS V8 checks plain multi-byte stores against that bound too: real
blastp at 16 threads trapped in `dlmalloc` in 64 and 100 of 100 runs on `ubuntu-24.04-arm`
(Node 26.8.2, 24.21) with only the bulk instructions guarded, 11 and 29 with the atomics too.
A module has about 200,000 such stores, so they stay as they are. Instead `memory.grow`
goes through a helper that records the new size in low memory, and each atomic instruction
that reads memory (all but the stores and notify) compares `memory.size` with the
record afterwards and refreshes a stale bound. A thread that takes a lock or reads a
published address therefore has the new bound before it uses the address.

A host of a guarded module must not write bytes 16-19 of the shared memory (the record), and
must not grow the memory by more than 0 pages while a search runs: `memory.grow(0)` is always
safe, and so is growing before the first instance exists. The guard changes no import, export
or memory limit.

The build applies the same guard to the threaded artifacts, so that hosts other
than this runner (browsers) get guarded bytes too (release v0.2.0 DECISIONS 52):
`build_wasi_artifacts.py` writes `losat-threaded-command.wasm` and
`losat-threaded-reactor.wasm` guarded (their JSON records the unguarded SHA-256
under `shared_memory_guard`), the release workflow guards the threaded release
artifact, and LOSAT Web's build guards its threaded reactor (`web/app/build/reactors.ts`).
`prepare_release_candidate.py wasm` takes the threaded artifact with
`--unguarded-binary`, refuses it unless it is the guard's output of that module,
and records both hashes in the sidecar; `verify_release_archive.py` and
`aggregate` refuse a threaded archive without a guard. The archive holds the guarded
module without its function names (`scripts/strip_release_binary.py`, as every archive):
`shared_memory_guard.sha256` is the archived file's hash, and
`binary.names_removed.input_sha256` the guarded module's.
The command line is
`node wasi_shared_memory.js guard <input.wasm> <output.wasm>` and
`node wasi_shared_memory.js verify <file.wasm>`; both print a JSON record. A
guarded module carries a custom section `losat.shared_memory_guard` with the
guard's version and counts. The runner, and the guard function itself, use a
module that has it as it is (it is not guarded twice and not written to the
guard cache). `guard` exits 1 and writes nothing when the reader declines an
instruction encoding, when the module has no `memory.fill`, `memory.copy`,
`memory.grow` or atomic instruction, or when its output does not verify; `verify`
exits 1 unless the helpers, the call sites and the counts are the guard's own. `memory.init` is not guarded: only
`__wasm_init_memory` (the module's start) and `__wasm_init_tls` (the spawning
thread, from `pthread_create`) use it. Adapter parsing
and compilation are included in the measured startup time. Keep `run_losat_wasi_threads.js`,
`wasi_thread_host.js`, `wasi_thread_worker.js`, `wasi_artifact.js`,
`wasi_shared_memory.js`, and `wasi_files.js` together when copying the runner; set
`LOSAT_WASI_THREADS_DEBUG=1` to log the number of guarded instructions.
Unsupported module encodings fail explicitly. This guard addresses the observed
stale-bound traps; it does not suppress other memory faults or fix OOM.

Run the host regression checks with
`"$NODE_BIN" --test test_wasi_runners.js test_wasi_shared_memory.js`
(or substitute `node`). They exercise real Wasm commands, exit codes, worker
exceptions, shared-memory growth, overlapping copies, and invalid ranges, and
the host variables `LOSAT_WASI_PRESPAWN`, `LOSAT_WASI_RECYCLE` and
`LOSAT_WASI_GUARD_CACHE` (see "Threading contract gates").

Each completed search immediately prints its measured wall time, for example
`Finished WSSV.PajaWSV.losatp.wasm: 7.446 s`. Failed searches also
print elapsed seconds and their exit status. The displayed seconds and the plot
logs use the same Bash timer.

The figures show BLAST+ requested n1/nN, native n1/nN and threaded Wasm n1/nN results,
plus serial Wasm n1 when compatibility comparisons are enabled.
With `LOSAT_THREADS=1`, BLAST+ and native each run once and the two Wasm builds stay distinct.
LOSAT file naming remains compatible with previous results:

| Condition | LOSAT output/log stem |
| --- | --- |
| Native n1 | `<losat_stem>` (TBLASTX: `<losat_stem>.n1`) |
| Native nN | `<losat_stem>.nN` |
| Serial Wasm n1 | `<losat_stem>.wasm` |
| Threaded Wasm nN | `<losat_stem>.wasm.nN` |

Every NCBI timing task writes database-search `<ncbi_stem>.n1` and
`<ncbi_stem>.nN` output/log files. This avoids the NCBI
`blast_args.cpp:3223–3239` rule that reduces local-subject searches to one
thread. BLASTN and BLASTP also write `<ncbi_stem>.subject.n1` solely for hit
distributions, where the local-subject target is intentionally retained.
TBLASTX distributions use the database-search n1 output so non-default subject
genetic codes such as `db_gencode=4` are applied, following NCBI
`blast_args.cpp:1052–1054`.

Each run prepares a `nucl` or `prot` database per distinct NCBI subject FASTA
with `-parse_seqids`. Database preparation is outside the search timer;
separate `.makeblastdb.log` and `.makeblastdb.json` files record its wall time,
command, input hash, and tool identity. DBs are reused only within that run.
Task and genetic-code options remain unchanged.

The TBLASTX, BLASTN and megablast fixtures each contain one subject sequence.
Database searches distribute subject OIDs to search workers
(`blast_engine.c:1411–1475`); a single subject therefore does not supply eight
independent search jobs. In TBLASTX, frames and long-subject chunks are handled
sequentially within that worker (`blast_engine.c:478–593,804–841`). The nN
label records the requested count, not a claim that all workers are busy.

Runs using previous mixed-target or single-oracle protocols cannot be plotted
with the current target/thread labels. The plot scripts report that a fresh run is required;
previous records and rendered figures remain historical evidence.

Each condition has **one wall-time sample, including process startup and Wasm
compilation**, with no warmup. Thread counts are requested counts; they are not
measurements of active workers. These plots are quick diagnostics, not release
certification or repeated-sample speed claims. `plots/execution_times.tsv`
contains the plotted seconds and source log paths. New logs record exit status;
failed or interrupted runs are excluded. Old logs without explicit successful
status and matching provenance are historical evidence only and cannot be
plotted as current results. Timing bars retain every successful,
provenance-verified invocation independently of output equality. Output equality
is checked separately using the target rules for hit-distribution plots; it does
not discard a valid database-search wall time.

Per-pair plots accept any available LOSAT series with NCBI. Overall distributions
use only the intersection of pairs available across the series present in each
program group, and report excluded pairs. Empty files count as valid zero-hit
results. A group whose paired results are all empty has no distribution to plot.
Timing plots may show partial series; absent timings are not zero-time bars.
Distribution similarity and hit counts do not establish byte parity: compare
raw `.out` files separately with `cmp`/`diff` when investigating a discrepancy.


## Threading contract gates

Use Rust 1.92.0 and Node 24.21.0 for the reproducible gates. Native, threaded
command and threaded reactor are separate artifacts. The default helper builds
the two threaded Wasm kinds in distinct target directories; `--reverse-order`
verifies the opposite build order:

```bash
python build_wasi_artifacts.py --target-dir ../target --output-dir ../../.tmp/wasi-artifacts
python check_wasm_threading.py --native ../target/release/losat \
  --threaded ../../.tmp/wasi-artifacts/losat-threaded-command.wasm \
  --reactor ../../.tmp/wasi-artifacts/losat-threaded-reactor.wasm \
  --output-dir ../../.tmp/threading-gates
```

`--kind serial-reactor` (repeat for more kinds) builds only that artifact.
For compatibility checks, add `--include-serial` to the builder and pass
`--serial` and `--serial-reactor` with those explicit artifacts to the checker.
To also check native without parallel support, build it using
`cargo build --release --bin losat --no-default-features --target-dir target/native-serial`
from the crate directory and pass `--native-serial` to the checker.
The comparison gate requires NCBI BLAST+ 2.17.0 only as a test oracle. It retains
raw bytes, argv, stderr, artifact identity, and worker lifecycle records.
It also runs every psiblast row of `outfmt0_manifest.tsv` (through
`docs/evidence/losat_web_e2a/check_losat.py`) through each WASI command it is given (the
threaded one, and `--serial`) at `-num_threads 1`, with a wrapper script in the place
of the binary (`<output-dir>/psiblast-fixtures/<kind>/`).
Its `makeblastdb-logfile/` section runs every makeblastdb `-logfile` row of the drop-in
corpus (`dropin_corpus.py check`, frozen NCBI bytes) through each WASI command, then two
runs that append a log, a warning and an error to one file, whose stdout, stderr, exit
status and log bytes (without the lines of the time and the path) must be the native
command's.
Its `stdin/` section reads standard input in every search program through each WASI
command (`-query -`, no `-query`, an empty pipe, `-subject -`, both, and a regular file as
the standard input) and requires the native command's stdout, stderr and exit status of
the same run.
Its `blastx-xml-fixtures/` section runs every blastx row of BLAST XML, XML2 and JSON
(`-outfmt` 5 and 13 to 16; `--outfmts` of the two checkers) of `outfmt0_manifest.tsv`
(`check_losat.py`) and of `db_search_manifest/blastx*.tsv` (`db_search_fixtures.py check`)
through each WASI command at `-num_threads 1`, exactly: in these formats blastx reads its
query file before the search, on the open file itself.
Its `rpstblastn-xml-fixtures/` section runs every rpstblastn row of the same formats
(`-outfmt` 5 and 13 to 16) of `db_search_manifest/rpstblastn*.tsv`
(`db_search_fixtures.py check`), including piped and regular-file standard-input queries
(`rpstblastn.tsv` and `rpstblastn.kb7e.tsv`), through each WASI command at `-num_threads 1`,
exactly: rpstblastn shares blastx's query pre-scan and seekable-copy path on WASI.

Every supported explicit N > 1 uses N total compute threads: the caller plus
N-1 child workers. Diagnostics report pool_threads=N and caller_participates=true;
host spawn/ready/exit counts are N-1. n1 creates no child workers; serial targets reject n2/n4. Invalid or excessive requests and
invalid `LOSAT_WASI_THREAD_CAP` settings fail before spawning workers. Repeated
reactor calls join all guest workers and await the host's record of each guest
thread's end (`exited`: the Node worker's exit, or with `LOSAT_WASI_RECYCLE` the
worker's report that the thread returned). Recoverable
spawn rejection returns the underlying cause and clears old result bytes;
traps and worker failures terminate the host process and require a fresh one.

`LOSAT_WASI_THREADS_DEBUG=1` writes actual pool size and per-stage job/path
records to stderr, plus host spawn-attempt, spawned, ready and exit events.
Pool size is distinct from measured worker activity (null when unmeasured).
The detailed performance parser rejects absent or inconsistent evidence.
`LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS=1` describes sequential diagnostic chunking;
the old `LOSAT_TBLASTX_PARALLEL_SCAN_CHUNKS` name has been removed.

Three host variables of the Node threaded runner (`wasi_thread_host.js`) shorten
its fixed startup cost. None changes the module, the guest or its output.
`LOSAT_WASI_PRESPAWN` (`auto`) and `LOSAT_WASI_RECYCLE` (`1`) are on by default
since 2026-10-18 and `LOSAT_WASI_GUARD_CACHE` since 2026-10-19
(`LOSAT_WASI_PRESPAWN=0`, `LOSAT_WASI_RECYCLE=0` and `LOSAT_WASI_GUARD_CACHE=0`
give the runner of before).

- `LOSAT_WASI_PRESPAWN=auto|N` (`auto` when unset) boots thread workers before
  `_start`, all at once, instead of one per `thread-spawn` call while the guest
  waits. `auto`
  takes N-1 from `-num_threads N` in the command line (0 when it is absent, not
  a number, below 2, or above the guest's limit of 255 threads); an integer from
  0 to 254 sets the count, and any other value is an error before the command
  starts. Each worker instantiates the module with the shared memory and waits.
  `thread-spawn` hands the next standby worker its tid and start argument. A
  worker that already waits for its order has instantiated the module, so the
  spawn returns the tid without waiting for its start confirmation, as
  `pthread_create` returns before the new thread runs; a failure of that thread
  still ends the command. A worker that still boots is waited for as for a new
  worker, with the same timeout and message. When none is left, `auto` boots the next N workers together (the most one set
  of threads asks for: a pool whose threads are all new, such as blastn's
  query-batch slots, `standby_refill` event) and an integer creates one worker
  per spawn as before. Unused workers are terminated
  when the run ends and never keep the process alive. With
  `LOSAT_WASI_THREADS_DEBUG=1`, spawn-attempt, spawned, ready and exit events keep
  their meaning for the guest's threads (`spawned` of a prebooted worker carries
  its `standby` index; the `ready` of a worker that already waited carries
  `waiting: true` and is written at the hand-over, before the thread starts), and prebooted workers have their own `standby_spawned`,
  `standby_unused` and `standby_exited` events (`standby_rejected` when a worker
  cannot be created). The test-only startup faults act at worker boot, so with
  this variable an injected startup error ends the command as soon as a
  prebooted worker boots, which can be before the first `thread-spawn`. A
  reactor has no `-num_threads` when it is created, so `auto` boots none there.
- `LOSAT_WASI_RECYCLE=0|1` (`1` when unset; any other value is an error when
  the host is created) keeps a reactor's thread workers between calls, as the
  browser's thread host does. When a guest thread returns, its worker
  instantiates the module again on the shared memory (a new instance for every
  guest thread, as before) and waits for a start order; `thread-spawn` takes a
  waiting worker, waits briefly for one that is instantiating again, and boots a
  new worker only when every worker runs a thread (a thread of the previous pool
  returns only after the next pool's spawns). `close()` ends the workers. The
  guest gets the same threads in the same order. Commands are not affected:
  their workers exit with their threads. With `LOSAT_WASI_THREADS_DEBUG=1`,
  `spawned` of a recycled worker carries its `recycled` index, and `exited`
  (code 0) records that the worker reported its thread's return. Measured on
  p03 (TBLASTX, `-num_threads 8`, ABI v2 reactor, i9): the host's spawns took
  148-205 ms of every later search without it and 1 ms with it.
- `LOSAT_WASI_GUARD_CACHE=<dir>|0` stores the output of the shared-memory guard
  in `<dir>` (created if needed), keyed by the SHA-256 of the artifact and of
  `wasi_shared_memory.js`. Unset, the directory is `losat/wasi-guard` in the
  user's cache directory (`$XDG_CACHE_HOME` if absolute, else `~/.cache`;
  `~/Library/Caches` on macOS; `%LOCALAPPDATA%` on Windows), and a run that
  cannot use it computes the guard as before; a directory that the variable
  names must work. `0` turns the cache off. A later run uses the stored bytes
  only when their SHA-256 and length match the sidecar record, whose own
  SHA-256 covers the key and the fill/copy counts; otherwise it recomputes the
  guard and replaces the entry through a temporary file and a rename. A write
  keeps the 8 entries used last. The stored bytes are the guard's output, byte
  for byte. An index file `index-<dev>-<ino>-<size>-<mtimeNs>-<ctimeNs>.json`,
  named by the identity of the input file, records the input's SHA-256 and the
  guard version, so that a later run compiles the cached guarded bytes at once;
  index files are kept and pruned like entries (8). Every check of a hit still
  runs, during the compile: the input's SHA-256 from the input read again, the
  guard version, the sidecar, and the length and SHA-256 of the cached bytes. A
  check that fails discards the compiled module, and the run takes the path
  without the index, which writes the index again. With
  `LOSAT_WASI_THREADS_DEBUG=1` the runner logs `guard cache hit`, `miss`,
  `invalid` or `unusable`, and for the index `guard cache index hit: <path>`,
  `guard cache index stale: <path>`, `guard cache index not used (<reason>)`,
  `guard cache index: cached bytes did not compile (<reason>)` and
  `guard cache index not written (<reason>)`. Measured on the i9 (threaded command, 6.8 MB):
  the guard takes 150-220 ms and a hit 9-13 ms; TBLASTX p03 at 8 threads took
  0.83-1.05 s instead of 0.95-1.18 s (8 pairs). `test_wasi_runners.js` keeps
  its own cache directory.

The nightly workflow (`nightly.yml`, also `workflow_dispatch` and release
readiness; its schedule tests `main`, starts a run of `dev` and a full run of `platform-checks.yml` on `dev`) runs `check_wasm_threading_regressions.py --jobs 3` against all frozen
manifest rows and `check_tblastx_thread_thresholds.py` for the LC738874/LC738875
E-value 10/100/10000 sweep. The frozen runner executes every row and fails on
any mismatch except the known ones in `frozen_mismatch_allowlist.json` (which
pass only with their listed output); an entry that matches again, or is not
executed, fails so the list is cleaned. Pull requests run
`ci_fast_regressions.py` instead: the `capture_outputs.py` cases of the programs
selected from the changed paths against the S02 baseline and the frozen hashes,
the `-subject` fixtures of `outfmt0_manifest.tsv` (`check_losat.py`) and the `-db` fixtures of the five programs
(`db_search_fixtures.py`), and the command lines of the downstream tools and each program's common forms
(`dropin_corpus.py`, inputs and provenance in `dropin_corpus/README.md`), without NCBI executables (TBLASTX runs only its short
cases; `--all-cases` runs all of them nightly). Besides the rules the comparison tools name
(the SAM @PG CL tag, `check_losat.py`'s database lines of the approved TBLASTX rows, the drop-in
corpus's `<RUNDIR>` and makeblastdb report lines, the `{OUT}` and `{LOSAT}` paths of the captured stderr), there
is one replacement of a checkout-path prefix (Owner 2026-11-05: replace the prefix when comparing):
the TBLASTN Stage G cases froze NCBI's outfmt 0/7 bytes of inputs named under the developer
machine's checkout `/mnt/c/Users/genom/GitHub/LOSAT`, so `capture_outputs.py` runs them from the
repository root with the relative run root of `frozen_paths.py` in its place (of the same length,
so outfmt 0 wraps its `Database:` lines at the same columns) and puts the prefix back into the
output and stderr before hashing; no link to that path is needed. Both manifests freeze NCBI's
outfmt 0/6/7 and, in the rows `sa.*` and `db.sa.*`, outfmt 8 (Seq-annot, ASN.1 text),
12 (Seq-annot, JSON) and 9 (Seq-annot, binary ASN.1; the ids ending `.9`, a subset of the 8
rows' searches) of all five programs (the BLASTX `-subject` rows are 8, 9 and 12 only);
and 5 (BLAST XML, text) of BLASTN and BLASTP (OF4a: the ids ending `.5` and the `x5.*` rows of
`outfmt0_manifest.tsv`, each the search of an existing row; `check_xml_layout.py` of the OF4 line
checks the layout of the frozen files);
`run_oracle.py --freeze --only sa.` and `db_search_fixtures.py freeze --only db.sa.`
freeze those rows alone (`--only` takes any id prefix, so `--only sa.multi.megablast.9` freezes
one row). A row that needs NCBI's settings of its process (the `-html` rows of a run directory's `.ncbirc`,
FMTCFG, `$NCBI` or NCBI_DONT_USE_NCBIRC) is a row of `db_search_manifest/` with the tokens `cwd=DIR`
and `NAME=VALUE` (its README.md), which `freeze` and `check` run alike and `check --library` skips;
`outfmt0_manifest.tsv` has no such row (`run_oracle.py` refuses those variables). The readers of
`outfmt0_manifest.tsv`, `check_losat.py` (with `--library` too) and the Web's checks
(`web/adapter/tools/v_abi_cases.py`, `web/adapter/src/run.rs`, `run_local_blastx.rs`, web/app's
`hsp-correspondence.test.ts` and verification table), run its `-html` rows as the others: LOSAT Web takes
`-html` (line RG, decision T4a2-5). The bytes of formats 1 to 4 with `-html` are compared with NCBI's by
`check_losat.py` (the `html.*` rows of `outfmt0_manifest.tsv`) and `db_search_fixtures.py check` (the
`db.html.*` rows), each on the command line and through the library (`--library`, which LOSAT Web runs);
the Web's checks above take only the rows of outfmt 0, 6 and 7, so they never reach those formats. The
library's own tests (`src/api/run_tests.rs`) compare each `-html` format of a call of several formats with
that format alone, and the Web's end-to-end test (`web/app/tests/e2e/results.spec.ts`) runs one search
with `-html -outfmt 1` (line RG T4b). The `.gitattributes` at the repository root keeps the committed bytes of every file in every checkout (`* -text`). `--jobs` overlaps independent
comparison processes; it does not change a search's requested thread count.
The frozen runner uses a 3600-second per-search deadline, configurable with a
positive `--timeout-seconds`; long genome cases can exceed a 900-second limit.
A deadline failure remains a failed attempt, even if a later retry succeeds.
These runs are correctness checks and must not be used for speed comparisons.

Native Gate A's frozen LOSAT hashes are not rewritten: an approved new output
goes into a new manifest version (`platform_native_v011_canonical.tsv` = v0.1.0's
43 hashes with the approved Sakai.MG1655.megablast output, PD 1.3; the driver
checks that derivation, and `capture_outputs.py` reads the driver's manifest).
The allowlist is empty since then. The separate registered-platform Gate B is
unchanged. The local Linux oracle check is
explicitly diagnostic.
The hosted Windows, macOS and Linux arm64 certification
(`certify_platform_native_v010.py`) applies the same allowlist to Gate A. It reads the file from the candidate
commit. An entry that names a case of the 61-step plan and that case's frozen
hash must declare exactly the case's matrix and repeatability steps in
`frozen_gate_a_steps`; any other entry must not have that field and is left to
the suite it belongs to. A listed case passes only with its listed output on
every platform and is recorded as `ALLOWED_KNOWN_MISMATCH`
(`all_exact_canonical_raw_bytes` is then false in the platform summary).

`benchmark_wasm_threading.py --candidate-dir <build-root> --artifacts <wasi-dir>
--baseline-dir <baseline-build-root> --baseline-runners <saved-test-dir>
--oracle-dir <ncbi-bin-dir> --output-dir <evidence-dir>` records five workload
shapes, at least one warmup and five measured repetitions, and rejects incorrect
baseline output from timing comparisons. Cold processes, explicitly reused
compiled modules, and repeated reactor instances have separate results. Reuse
RSS is the process lifetime maximum, not an individual search's peak. Stage
selection never substitutes for measured worker activity.

BLASTP format checks cover long titles, empty query result sets, formats 0/7,
and custom fields through both streaming and rendered-alignment paths. `qacc`
and `qaccver` remain distinct columns. As in NCBI local FASTA searches, `stitle`
is `N/A` when no ASN BLAST defline object exists; the FASTA description is still
used by pairwise output.

Standard artifact/CI defaults are threaded command and reactor. The reusable or
manually dispatched `wasm-threading.yml` workflow accepts
`include_serial_compatibility: true` to build and check serial compatibility.
`build_wasi_artifacts.py --include-serial` and checker `--serial` arguments are
explicit opt-ins. `benchmark_wasm_threading.py` defaults to native/threaded;
include `serial` in `--kinds` when comparing the compatibility build. Frozen
v0.1.0 certification and release contracts retain their historical target scope.

## Rust integration tests

The files `tests/*.rs` are built into eight test binaries: the suites `blastn`, `blastp`, `blastx`,
`tblastn`, `tblastx` and `common` (`tests/suites/<suite>.rs`, one module per file) and the two files that
change the process environment or process-wide state, `blastn_report_stream_api` and
`thread_memory` (a counting global allocator). Unit tests are in the crate (`#[cfg(test)] #[path = "<stem>_tests.rs"] mod tests;`,
the module's file next to the code, `cargo test --lib`). A test
is named `<file>::<test>`. Run one file with `cargo test --all-features --test blastn blastn_strand::`
(keep `--test <suite>`, since the filter is a substring: `blastx_hitbf::` alone also runs
`tblastx_hitbf::`), or with nextest `-E 'test(/^blastn_strand::/)'` (the binary id is `losat::blastn`). A
new file goes into its program's suite root (`common` for the command line, the output formats and the
shared parts) with two lines, `#[path = "../<file>.rs"]` and `mod <file>;`; `tests/suite_layout.rs`
checks that every file is in exactly one binary. Plain `cargo test` runs a suite's tests together, up to
the CPU count at once; pass `-- --test-threads N` on a busy machine.
What the tests share is in `tests/support/`: the binary in a cleaned environment (`losat()`), the ends
of a run (`.run()`, `.ok()`, `.silent()`), `makeblastdb`, the paths of the test files, FASTA text and
scratch directories. A suite root declares it once (`#[path = "../support/mod.rs"] mod support;`) and
its files write `use crate::support::{losat, LosatCommand};`. Every suite declares it, and
a new file uses it; a run that starts the binary through another program gives that command to `clean`
(the binary's path: `losat().get_program()`). A test that every program's output format file repeats has one
body in `support/formats/`; the program's file keeps the `#[test]` function and calls it. The files
that clean the environment themselves or declare the older helper directories (`temp_support/`,
`reach_support/`, `run_local_support/`) are not converted yet. A helper module is compiled once per file that
declares it, so a `static` in it is per copy, and a name it makes needs `module_path!()`.

The files that still start `losat` themselves or declare an older helper directory are the ones that did
so before `check_support_module.py` (a row of `run_checks.py`, compared with the base commit): it fails
for any other, a new file or one that goes back.

The tables of rows frozen from NCBI BLAST+ 2.17.0 that `masker_fixtures.rs` runs from `cases.tsv`
(dustmasker, segmasker, windowmasker, convert2blastmask and blast_formatter) are one per program:
`<program>/cases.tsv`, then each file `<program>/cases.d/<name>.tsv` in the byte order of the names, all
of one form (`<name>`, a tab, the arguments as shell words), with the outputs in
`<program>/ncbi/<name>.{out,err,rc}` (blast_formatter's `streams.tsv` stays a table of its own, without
a `cases.d/`);
the table of the mask FASTA reader's unit test, `dustmasker/reader/`, is made of the same files (its rows
name the program too). Add new rows in a file of your own,
`<program>/cases.d/<item>.tsv` (one file name: a branch name has its `/` written `-`), not at the end of
`cases.tsv`: rows that every pull request added at the end of `cases.tsv` made the other open ones
conflict there whenever one merged. Give each
row a name no other row has, the name of its outputs: a name that an earlier row has, in `cases.tsv` or in
`cases.d/`, fails the tests and names both rows (a row whose name a later row took ran never). `cases.d/` holds only `.tsv` files; another file there fails the tests, so that no row is
left out unread. `case_table_support/mod.rs` lists the files for both tests, and
`windowmasker/make_fixtures.py` freezes the rows of the same files.

Coverage: Nightly's `coverage (k/4)` jobs run the test set of ci.yml's `rust-tests`
(`cargo llvm-cov nextest --all-features --partition count:k/4`), and `coverage report` adds the shards'
lcov files (`coverage_summary.py`, tested by `test_coverage_summary.py`) into the line and function
coverage of LOSAT's sources. The job summary has the totals and a table by module; the artifact
`coverage` has the merged lcov file and a table per file. The jobs run in the nightly run of dev and in
dispatched runs of other branches, not on `main`; they have no threshold and do not change the run's
result. cargo-llvm-cov leaves out the test files (`tests/`, `examples/`, `tests.rs`, `*_tests.rs`), so the
unit tests of the `src` files, which live in sibling `*_tests.rs` files, are not counted (before 2026-11-21 their inline
`#[cfg(test)]` modules were: about a third of the functions, 2026-11-07).
Locally, `cargo llvm-cov nextest --all-features` (cargo-llvm-cov 0.9.1 and the `llvm-tools-preview`
component) ran the tests 6.3 times as long as `cargo nextest run` (2026-11-07, 8 test threads on a loaded
32-core machine); set `LLVM_PROFILE_FILE_NAME=LOSAT-%8m.profraw` as the jobs do, or its default writes
one profile file per process (29 GB for the whole test set). Profile files of an earlier run stay in the
target directory and are counted again; `cargo llvm-cov clean --profraw-only` removes them.

## Conflict markers

`check_conflict_markers.py` (tested by `test_check_conflict_markers.py`) fails `rust lint`, as its
first check, and the dev quick check when a line of a file Git tracks is a conflict marker as Git's
merge writes it: a line that starts with exactly seven `<`, `|` or `>` and then a space or nothing,
or a line of exactly seven `=` inside such a conflict (a line end of CR LF counts as LF). Seven is
Git's default marker size; in a file whose `conflict-marker-size` attribute is a decimal number from
1 to 2147483647 (as Git 2.48 and later read it), that number takes its place. It prints
`file:line:` and the kind of each marker, followed by `(marker size N)` when N is not 7. It reads
the files `git ls-files` lists, except symlinks, files whose `merge` attribute is unset or `binary`
(the `binary` attribute macro unsets it), and files with a NUL byte in their first 8000 bytes (Git's
test for binary content, which Git's merge applies to each version it merges; the check applies it
to the file as it is). Files with `merge=union` are read. A Markdown or reStructuredText underline
of seven `=` outside a conflict passes. A fixture that must keep marker lines gets `-merge` or
`binary` in a `.gitattributes`, which the check skips. A document that shows a conflict gets a
`conflict-marker-size` other than the number of `<`, `|`, `=` or `>` its example lines start with
(such as 10 for lines of seven), so that Git keeps merging it as text and those lines are no
markers at that size. Resolve the conflict and commit; a script that runs
`git merge-tree --write-tree` reads its exit status first (1 means conflicts, and the tree it wrote
holds the markers).

A file that `git ls-files` lists also fails, as
`file: conflict-marker-size=<value> is read differently by Git versions; set it to a number from 1
to 2147483647 (or remove it, for 7) in the .gitattributes line that sets it for this file`,
when Git 2.47 and earlier can take its `conflict-marker-size` as another size than Git 2.48 does.
Those versions read the value with C's atoi: the number at its start, whatever follows (`10x` is 10
there and 7 since Git 2.48), and for a number outside C's int a result that C does not define
(with glibc, `4294967306` is 10). Values that both read alike, such as `10`, `abc` or `0`, do
not fail.

## Review record of a change of `.github/`

`check_review_record.py --repo <owner/name> --pr <number>` (tested by `test_check_review_record.py`)
fails the job `review record` of `ci.yml`, and with it `rust`, when a pull request changes `.github/`
and its description has no line
`Review record: <full SHA of the reviewed commit>, 0 open findings`, or when its change of `.github/`
is no longer the one at that commit. It reads GitHub through `gh api`, not the working tree; its
docstring has the rules and the exceptions.

## Python tool tests

The `test_*.py` files here test the Python tools beside them (regression drivers, certification
audits, ratchets, release tooling) with small files and stand-in programs.
`python3 LOSAT/tests/run_checks.py --tests` (CI: `rust lint`) runs each `LOSAT/tests/test_*.py` and
`tests/test_*.py` file in a process of its own, side by side; `python3 LOSAT/tests/run_checks.py` runs
the read-only checks from one table (`CHECKS`: what each protects and needs; `--list`, `--only`, `--base`).
Tests that need more than `rust lint` has (matplotlib, node, the Wasm artifacts) stand in
`TESTS_ELSEWHERE` with the workflow that runs them, and check scripts it does not run in
`CHECKS_ELSEWHERE`; `test_run_checks.py` fails when the tables and the files disagree.
`check_tests_in_ci.py` (tested by
`test_check_tests_in_ci.py`) fails `rust lint` when a `test_*.py` or `test_*.js` file of the
repository is neither run by `run_checks.py --tests` nor named in the `run:` commands of a workflow that
runs on push, pull request or
schedule (or of a workflow one of them calls); a release workflow that runs only when dispatched
does not count. `python/tests/`, pylosat's pytest suite, runs as a directory in `python.yml`;
web/app's vitest and Playwright files (`*.test.ts`, `*.spec.ts`) run as suites in `web.yml` and are
not read. A new test file under `LOSAT/tests/` needs no step; delete a test
together with the tool it tests. `check_github_yaml.py` (tested by `test_check_github_yaml.py`)
fails `rust lint` when a YAML file under `.github/` does not load with PyYAML's safe loader, uses a
YAML merge key (`<<`, which GitHub's workflow reader does not expand), gives a key twice in one
mapping (in a workflow or a composite action's `action.yml` without regard to case, as GitHub
compares keys), or holds a plain scalar
followed by a comment that reads as text cut from it: any comment after a plain `run:` or `script:`
value, and after another plain value a comment whose `#` is glued to text (`#1459`) or that follows
a double quote, a `${{` or (in `if:`) a single quote left open. CI installs PyYAML from
`requirements-github-yaml.txt`, by version and wheel hash.

`check_function_size.py --base <commit>` (tested by `test_check_function_size.py`) fails `rust lint`
on a pull request into dev that lengthens a function of `LOSAT/src` to less than 20 lines below its
bound (1,000 lines, or its cap), or adds one there; a function that is moved or renamed may stay as
long as it is, but one that takes the name of a shorter function that goes away in its file is
compared with that one. It compiles `function_size_limit.rs`, which measures the functions and holds
the bounds and the margin, as a program of its own and runs its tests on the working tree and on
`LOSAT/src` of the base commit. `cargo test` holds the bounds without the margin.
