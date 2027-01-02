# LOSAT debug and diagnostics environment variables

Moved from `AGENTS.md` on 2026-10-08 so that it is read only when needed.

## Floating-point contract

The reports match NCBI's bytes only while every floating-point value is computed as NCBI's C
code computes it on the same machine. Every build keeps these rules (written down 2026-10-18,
plan v4 D6 (c)); `LOSAT/tests/check_fp_contract.py` checks them in CI: `source` in the `rust`
job and in the release workflow's quality job, `binary` on the release binary of the
`fast output regressions` job, on the Linux x64 release artifact, and on the release binary of
the Linux arm64 cell of `platform-checks.yml` (since 2026-10-18, plan v4 D6 (a)(b)).

- **No contraction.** rustc emits each `*`, `+`, `-` and `/` as its own IEEE operation, rounded
  once, and never fuses `a * b + c` into a fused multiply-add: it sets no `contract` or fast-math
  flag, whatever the target CPU or `#[target_feature]`. An FMA-capable target (x86-64-v3,
  aarch64, the `avx512f` helper of `x_newton_exact.rs`) changes only how `mul_add` itself is
  computed. Do not add fast-math LLVM options (`-C llvm-args=-fp-contract=fast`,
  `-enable-unsafe-fp-math`, `-enable-no-nans-fp-math` and the like), the `*_fast` and
  `*_algebraic` operations, FMA intrinsics (`_mm*_fmadd_*` and the other `_mm*_fm*` /
  `_mm*_fnm*`, `vfmaq_*`, `vfmsq_*`), or the Wasm `relaxed-simd` feature (its `relaxed_madd`
  fuses or not depending on the engine). The Wasm builds enable `+simd128` only.
- **Fused multiply-adds in two places.** First, `f64::mul_add` in `stats/spouge.rs::x_product_error`: the exact
  rounding error of a product in the double-double emulation of `expl` in ErfC's long-double
  product (Boost (NCBI 598d8ae6 copy): c++/src/algo/blast/core/boost_erf.c:143). The other call is
  its test
  `x_dekker_product_error_matches_fused_multiply_add`. `mul_add` rounds once (IEEE 754
  fusedMultiplyAdd) on every target, so an instruction and a library routine give the same bits.
  In the release binary of dev 79fab14e it sits in `stats::spouge::erf_impl_ncbi`:
  - on baseline x86-64, as calls (13 call sites, through one GOT slot) of the `fma` of Rust's
    compiler-builtins, not glibc's. That `fma` takes `vfmadd213sd` when the CPU has FMA, the FMA4
    form when it has only FMA4, and a software fused multiply-add otherwise; these two
    instructions are the binary's only FMA instructions;
  - with `-C target-cpu=x86-64-v3`, as 13 inline `vfmsub213sd`, and no other function holds an
    FMA instruction; the same with PGO (`-Cprofile-use`, dev 0b928fff);
  - on aarch64, as 13 inline `fnmsub` (a cross build for `aarch64-unknown-linux-musl` of dev
    0b928fff, counted with `llvm-objdump`; that static build also holds the 7 FMA instructions
    of musl's `log`, `log2` and `pow`, which the glibc build of the Linux arm64 cell calls in
    the shared libm instead).

  PGO and other inlining changes may move the site into a caller outside `stats::spouge`; the
  check then fails and names the function.

  Second, `Fused::fma` in `utils/glibc_fma_libm.rs` (since 2026-11-20, #1344): every fused
  operation of glibc 2.35's x86-64 FMA `exp`, `log` and `pow`, the functions NCBI BLAST+ called
  for the reference output. Its test `the_emulated_fma_rounds_once` holds the other two calls.
  On baseline x86-64 each entry point is chosen on its first call (the copy compiled with
  `fma` when the CPU has FMA, else the emulation) and then called through a pointer, as glibc's
  ifunc does: rustc drops `#[inline(never)]` on a `#[target_feature]` function, and a caller whose
  features imply `fma` (`optimize_avx512`) inlined the copy. On aarch64 the entry points are never
  inlined. So the FMA instructions stay in `losat::utils::glibc_fma_libm::` functions; on
  baseline x86-64 the cold `exp_specialcase` calls the `fma` of compiler-builtins. In the
  baseline x86-64 release binary of #1344 (2026-11-20): 88 FMA instructions in the `fused`
  copies of `x86_fma::{exp,ln,log10,pow}` (15, 23, 23, 27) and one `fma` reference in
  `exp_specialcase`.

  A new `mul_add` needs the same argument (the fused result is the value NCBI computes) and an
  entry in the checker's `MUL_ADD_SITES` (and, in another module, `MUL_ADD_FUNCTION_PREFIXES`).
- **The C library's math functions.** `exp`, `ln`, `log10` and `pow` (`powf`) come from
  `utils/glibc_fma_libm.rs` on every target (since 2026-11-20, #1344): the code of Arm Optimized
  Routines (MIT; `log10`: Sun's fdlibm), which gives glibc 2.35's x86-64 FMA versions bit for bit,
  with `f64::mul_add` where the CPU has FMA and an exact emulation of the FMA elsewhere (WebAssembly, x86-64 CPUs without FMA). NCBI's reference bytes were written with
  glibc's FMA variants (`__log_fma` and the others, picked from the CPU when glibc is loaded);
  the other libms (glibc without FMA, Apple's, the UCRT, wasi-libc) differ from them by 1 ULP on
  some arguments. `LOSAT/clippy.toml` refuses the transcendental methods of `f64` and `f32`
  outside the module; a new one is added to it from a permissively licensed source of the same
  code (Arm Optimized Routines, musl, fdlibm) with that source's notice, and tests check that it
  gives glibc 2.35's bits; glibc's (LGPL) source is not read (AGENTS.md). Do not call the `libm` crate
  (`LOSAT/tests/check_fp_contract.py` rejects `libm::<fn>`).
- **Release builds.** `cargo build --release`: fat LTO, one codegen unit, `panic = "abort"`
  (`LOSAT/Cargo.toml`), the x86-64 loop alignment of `LOSAT/.cargo/config.toml` and, on Windows
  x86-64 (MSVC), its `+crt-static` (the C runtime is linked into `losat.exe`), for the
  baseline CPU of the target; the AVX2 kernels are chosen at run time
  (`is_x86_feature_detected!`). Extra flags for one build go in `CARGO_TARGET_<TRIPLE>_RUSTFLAGS`,
  which cargo joins with the configuration's `[target.'cfg(target_arch = "x86_64")']` flags;
  `RUSTFLAGS` replaces them. Measured 2026-10-18 (plan v4 D6 (a)(b); ws, 11 small bench5 jobs
  of all five programs at 1 and 8 threads, 8 rounds; every output identical): a build for
  `x86-64-v3` takes ×1.00 of the baseline's time at 1 thread and ×1.01 at 8 (TBLASTX ×1.01 to
  ×1.035: 2.9 % fewer instructions, 3 % more cycles), and PGO (`-Cprofile-use`, profile of 8 of
  the jobs) ×0.98 (best ×0.93, megablast at 1 thread; a 0.06 s BLASTN job ×1.03 to ×1.07).
  The release builds stay at the baseline CPU, without PGO.

## Debug and trace variables

### Diagnostic build

The trace, debug, dump and profile variables that no test, script or CI step sets are read only by
a build with the `diagnostics` cargo feature (`cargo build --release --features diagnostics`; the WASI
command adds `--target wasm32-wasip1 --no-default-features`). A build without it ignores them and
writes one stderr line for each that is set (`utils/xdiag.rs`). They take the values their entries below
give.

The variables of the diagnostic build (the entries marked "(diagnostic build)" below):

```text
BLEMIR_DEBUG
BLEMIR_DEBUG_WINDOW
LOSAT_DEBUG_BLASTP_TRACE_HSP
LOSAT_DEBUG_BLASTP_WSSV
LOSAT_DEBUG_CHAINING
LOSAT_DEBUG_CUTOFFS_ALL
LOSAT_DEBUG_EXTENSION
LOSAT_DEBUG_HSP_SAVING
LOSAT_DEBUG_SCAN_SOFF
LOSAT_DEBUG_SCAN_WINDOW
LOSAT_DUMP_TBLASTX_STAGE
LOSAT_LINK_WIDE_KEYS
LOSAT_STARTUP_TRACE
LOSAT_TRACE_CHAIN_HSP
LOSAT_TRACE_HSP
LOSAT_TRACE_HSP_MASKS
LOSAT_TRACE_LINK_SELECTIONS
LOSAT_X_ADJMEMO_STATS
LOSAT_X_DPCAPTURE
LOSAT_X_DPCAPTURE_EVERY
LOSAT_X_NEWTONEXACT_PROF
```

### All debug and trace variables

- `LOSAT_TRACE_HSP="qstart,qend,sstart,send"` (diagnostic build) trace a specific TBLASTX HSP.
- `LOSAT_TRACE_HSP_MASKS=1` (diagnostic build) print mask coverage for the traced TBLASTX HSP.
- `LOSAT_TRACE_CHAIN_HSP="qstart,qend,sstart,send"` (diagnostic build) trace TBLASTX chain
  selection for a specific HSP.
- `LOSAT_TRACE_LINK_SELECTIONS=1` (diagnostic build) print TBLASTX link-selection details.
- `LOSAT_LINKING_LEGACY=1` TBLASTX sum-statistics linking by the literal port
  `link_hsp_group_ncbi` instead of the default kernel (the incremental kernel of
  `tblastx/sum_stats_linking/linking_incr.rs`; same result). The linking traces
  (`LOSAT_TRACE_HSP`, `LOSAT_TRACE_CHAIN_HSP`, `LOSAT_TRACE_LINK_SELECTIONS`,
  `LOSAT_DEBUG_CHAINING`; all diagnostic build) also run the literal port, which prints them.
- Checks of the default TBLASTX linking kernel: `LOSAT_LINK_FAST_VERIFY=1` (every
  pass against a pass computed from scratch by NCBI's scans; slow on large
  groups), `LOSAT_LINK_FAST_SHADOW=1` (every group also linked by the literal
  port, all fields compared), `LOSAT_LINK_WIDE_KEYS=1` (diagnostic build; u128 keys for every
  group, to measure their cost), `LOSAT_LINK_STATS=1` (per-group counters,
  `[LINK_INCR_STATS]` lines).
- `LOSAT_DUMP_TBLASTX_STAGE=<dir>` (diagnostic build) append TBLASTX stage snapshots as TSV files.
- `LOSAT_TRACE_BLASTN_HSP="qstart,qend,sstart,send"` trace a specific BLASTN
  HSP.
- `LOSAT_TRACE_BLASTN_SEED="q,s"` trace a specific BLASTN seed.
- `LOSAT_TRACE_BLASTN_CONTEXT=<context_idx>` restrict BLASTN tracing by context.
- `LOSAT_TRACE_BLASTN_SUBJECT=<subject_id_or_index>` restrict BLASTN tracing by
  subject.
- `LOSAT_TRACE_BLASTN_STAGE=<seed|ungapped|prelim|traceback|purge|hitlist|all>`
  restrict BLASTN tracing by stage.
- `LOSAT_DEBUG_CUTOFFS=1` cutoff calculations (tblastx + blastn).
- `LOSAT_DEBUG_CUTOFFS_ALL=1` (diagnostic build) verbose TBLASTX cutoff diagnostics.
- `LOSAT_DEBUG_CHAINING=1` (diagnostic build) chaining debug (legacy; tblastx).
- `LOSAT_DEBUG_EXTENSION=1` (diagnostic build) tblastx extension debug.
- `LOSAT_DEBUG_HSP_SAVING=1` (diagnostic build) TBLASTX HSP-save diagnostics.
- `LOSAT_DEBUG_OUTPUT_FILTER=1` TBLASTX output filter diagnostics.
- `LOSAT_DEBUG_BLASTN=1` blastn hit loss diagnostics.
- `LOSAT_DEBUG_COORDS=1` blastn coordinate transforms.
- `LOSAT_DEBUG_COORDS_START=<int>` narrow selected BLASTN coordinate diagnostics.
- `LOSAT_DEBUG_SCAN_SOFF=<int>` (diagnostic build) tblastx scan debug center subject offset.
- `LOSAT_DEBUG_SCAN_WINDOW=<int>` (diagnostic build) tblastx scan debug window size.
- `LOSAT_DEBUG_BLASTP_TRACE_HSP="[qidx,sidx,]qstart,qend,sstart,send"` (diagnostic build) trace one
  BLASTP HSP through the composition-based redo (4 or 6 comma-separated fields). `qidx` counts the
  searched queries of the call: all of them in the search of all queries, also where its preliminary
  stage runs in blocks (`LOSAT_X_BPQBLOCK`, item SC8b-2); a block of the block search counts from its
  own first query.
- `LOSAT_DEBUG_BLASTP_WSSV=1` (diagnostic build) print the redo's `[BLASTP_WSSV]` line for the one HSP
  q 78-789 x s 0-665.
- `LOSAT_TIMING=1` timing breakdown. Every search program prints one line last, after its own lines
  (`utils/xtiming.rs`):
  `[TIMING] common: since_start .. outside_search .. read_fasta .. encode .. translate .. seg .. build_lookup .. search .. output .. (search_sum ..)`.
  `since_start` is the wall time from the entry of `main` to the line; `search` is the wall time during
  which at least one of the program's search intervals ran (batches searched side by side count once),
  `search_sum` adds those intervals up, and `outside_search = since_start - search` is the run's fixed cost.
  The other fields add up the intervals the program's driver marks (on several threads at once their wall
  times add up): reading the FASTA query and subject files, encoding, translating the query (BLASTX,
  TBLASTX), the query's SEG (DUST for BLASTN), building the lookup tables, writing the reports. The command
  line codes a `-subject` set of blastp, psiblast and deltablast as it reads it: that is in `read_fasta`. Work done
  inside the search on its threads (per-subject translation, the lookup tables of BLASTX's parallel chunks and
  of TBLASTN's subject side) is in `search`; BLASTX's `read_fasta` is the `input` of its `blastx_run` line
  (`loop - search - render`), and BLASTN's streamed reports (`LOSAT_X_RPTSTREAM`) are in `search` too.
  A field a program does not have stays 0.
  TBLASTX also prints `[TIMING] x_unit: unit_sum .. seed .. extend .. (units=N hits=N extends=N seed_ns_per_hit .. extend_ns_per_call .. clock_overhead .. table_kib_mean .. table_kib_max ..)`
  after `x_pairpar`: the time of the default unit path's units (`unit_sum`, added over the threads that ran
  them) split into the seed stage (table reset, scan, two-hit test, saving init HSPs) and the two-hit
  extensions, with two reads of the time-stamp counter around each extension (x86-64; `Instant` elsewhere)
  whose measured cost is taken out of both parts (`clock_overhead`); an estimate
  (`tblastx/x_unit_probe.rs`). Without the variable the units run without the probe.
  TBLASTX prints, per query batch, after its other lines:
  `[TIMING] x_search: setup .. subjects .. collect ..` (three wall times that add up to
  `search_total`: before the first subject, the subject loop, after it) and
  `[TIMING] x_subject: enter .. translate .. prepare .. units .. units_release .. merge .. frame_loop .. seed_release .. link1 .. reap .. reevaluate .. link2 .. convert .. emit .. end .. sum .. (subjects=N)`
  (the stages of the per-subject work in the order they run; one clock per subject is read at
  every stage boundary, so the stages add up to `sum`, and `end` includes the release of the
  subject's translation; with several subjects the times are sums over the subjects and their
  threads). `link1` is the first linking call, on every HSP the seed stage saved; `link2` is the
  call `sum_stats_linking` times (`tblastx/x_search_timing.rs`). Two more lines follow, one per
  linking call:
  `[TIMING] x_link1: reset .. sort .. groups .. kernels .. assemble .. final_sorts .. replay .. sum .. (calls=N hsps=N groups=N largest_group=N kernel_sum ..s kernel_max ..s)`
  and `[TIMING] x_link2:` in the same form (the steps of the default linking call,
  `x_hsp_inplace::link_in_place`, in the order they run; one clock per call, so the steps add up
  to `sum`. `kernels` is the wall time of the per-group linking, `kernel_sum` the per-group
  times added over the threads that ran them, `kernel_max` the longest group, which `kernels`
  cannot go below; `largest_group` is the number of HSPs in the largest group; with several subjects
  `largest_group` and `kernel_max` are the largest over the calls, the other values sums. A linking call
  that takes the reference body (`LOSAT_DIAGNOSTICS`, `LOSAT_DEBUG_CUTOFFS`) is not timed there:
  `calls=0`;
  `tblastx/x_link_timing.rs`). The clock is not read without the variable.
  BLASTX prints six kinds of lines at the end of a run (`blastx/x_timing.rs`):
  `[TIMING] blastx_run: startup .. prolog .. read_stores .. loop .. epilog .. total .. (search .. render .. titles .. input ..)`
  (wall times of the thread that runs the program; inside `loop`, the time it waits for searches, writes reports (of
  which `titles` reads the reported sequences' titles with `-db`), and the rest, `input`);
  `[TIMING] blastx_waves: waves=N batches=N wall .. busy .. threads=N idle .. tail=N tail_wall ..`
  (at 2+ threads with several query batches: the waves of query batches searched side by side, the searches' own times added over the
  threads, `idle = wall x threads - busy`, and the batches searched one at a time with the whole pool: the end of the
  input, or a long query);
  `[TIMING] blastx_subject_waves: waves=N tasks=N wall .. busy .. longest .. latest_start .. last_end .. threads=N idle ..`
  (the parallel subject waves of a query chunk, the `scan_par` stage: a task is the subjects one worker searches in a
  wave; `busy` adds the tasks' times, `longest` each wave's longest task, `latest_start` / `last_end` each wave's
  latest task start / end after the wave began: `longest` near `wall` with `busy` well below `wall x threads` is uneven
  work);
  `[TIMING] blastx_subject_flow: loops=N tasks=N ahead=N taken=N board=N wall ..` (`LOSAT_X_BXSUBJFLOW`, below: the
  subject loops run as a flow, their tasks, those searched ahead of the loop (by a helper, or by the loop's thread while
  it waited for a helper's task) and those of them the loop took (it searched the others itself at their turn), the
  passes posted on the build board of the flow across chunks, per chunk the pass of its contexts' Karlin blocks and
  the passes of its table's build (`LOSAT_X_BXCHUNKFLOW` with `LOSAT_X_BXBUILDPAR`, `x_clut_par.rs` `XBuildBoard`;
  0 for a flow over one chunk or a build in one part), and
  the wall time, which is the batch line's `scan_par`, the hand-over to the sink included);
  `[TIMING] blastx_batch_side:` / `blastx_batch_alone: batches=N ka_once=N query_setup .. setup .. chunks_par .. lookup .. scan_par .. scan_inline .. replay .. chunk_end .. batch_end .. sum ..`
  (the stages of a query batch in the order they run; `side` = batches searched on one thread beside others, times
  added over the threads; `alone` = a batch searched by itself, with the pool if there is one, wall times; `replay`
  hands the subjects to the sink in subject order and includes `scan_inline`; `ka_once` counts the batches whose one
  chunk took the Karlin blocks of the batch's setup, `LOSAT_X_BXKAONCE`: every batch that is not split, 0 with `=0`) and
  `[TIMING] blastx_batch_end_side:` / `blastx_batch_end_alone: init .. read .. kappa_spec .. kappa_serial .. loop .. finish .. (matches=N reused=N serial=N ahead=N pool_ends=N workers=N)`
  (inside the end of a batch: the composition-based redo made ahead on the pool, the redo done in the in-order loop,
  and the hit lists after it; `matches` counts the batch ends' matches, `reused` those whose redo made ahead the loop
  took, `serial` those it redid itself, `ahead` those the flow of `LOSAT_X_BXREDOFLOW` redid ahead, taken or not;
  `pool_ends` counts the batch ends whose redo is made ahead on the pool and `workers` adds up their redo workers,
  `min(threads, matches)` each (`LOSAT_X_BXKAPPAFIT`; one per pool thread with `=0`).
  With the flow `kappa_spec` is the loop's wait for the flow's results, during which it redoes other matches ahead.
  The redo is made ahead only in `alone` batches, so `side` has `reused=0 ahead=0`: a batch searched on one thread
  beside others starts no parallel work).
- `LOSAT_DIAGNOSTICS=1` general diagnostics counters.
- `LOSAT_X_STATS=1` with TBLASTX's default unit path: `[X_STATS] TBXSEED` lines at exit
  (`tblastx/x_unit_probe.rs`; with `LOSAT_TIMING` too, these take the place of the `x_unit` split). Per cell
  of a unit's diagonal table (one diagonal of the concatenated query): the outcomes of the two-hit test
  (`masked flag_reset too_far overlap context_boundary extended saved`, summing to `hits`); the hits per
  cell over the whole unit and over each `scansub` batch (`hbar` = hits / cells hit, histograms 1 / 2 / 3 /
  4-7 / 8+ by cells and by hits); the isolated hits (no other hit on the cell less than the window before
  or after); the runs of consecutive `masked` and of consecutive `too_far` outcomes on a cell (lengths 1 /
  2 / 3 / 4-7 / 8-15 / 16-63 / 64+); the extensions' cells (word, left, right; counted by repeating each
  extension, `extension/two_hit.rs::x_two_hit_cells`) and `rescan` = cells / distinct subject positions
  per cell (positions past the furthest one an earlier extension of the cell reached). The statistics
  repeat every extension, so the run is slower; reports do not change.
- `LOSAT_X_REACH=<absolute directory>` records, at the decision points of the conditional switches of the strict set
  (`utils/xreach.rs`, `x_reach!`), whether each took its own path or the reference path while it was on, and
  writes `reach-<pid>-<ns>.tsv` (`switch new ref program`) into the directory at exit; output unchanged.
  A value that is not an absolute path (on Windows: with a drive or UNC prefix; values such as `0` or `1` once
  left `LOSAT/0/` and `LOSAT/1/` in a checkout, #715) is ignored: the run writes no file and says so once on
  stderr at its end (`[X_REACH] ignored: ...`).
  `LOSAT/tests/switch_reach_check.py` compares the folded files with `LOSAT/tests/switch_reach_expected.tsv`
  (one row per switch of the set and per graduated one, `GRADUATED`: class `always`, `platform` or
  `conditional`, never `always` for a graduated one; for a conditional switch each
  side `required` or `gap` with the input that would reach it). CI runs the fast regressions with it and the
  check after them. A new switch of the set adds its row; a conditional one also marks its decision points
  and, where cheap, adds a fixture for each side, or writes `gap` with the reason.
- `LOSAT_STARTUP_TRACE=1` (diagnostic build) startup trace.
- `LOSAT_WASI_THREADS_DEBUG=1` threaded-WASI scheduling diagnostics.
- `LOSAT_WASI_PRESPAWN=auto|N` (Node threaded runner; `auto` when unset since
  2026-10-18, `0` boots none) boot N thread workers (`auto`: `-num_threads` - 1)
  before `_start`; with `auto`, a spawn that finds none left boots the next
  `-num_threads` workers together (`standby_refill` event); same output, extra
  `standby_*` debug events. See
  `LOSAT/tests/README.md`, "Threading contract gates".
- `LOSAT_WASI_RECYCLE=0|1` (Node threaded runner, reactors; `1` when unset since
  2026-10-18) keep the thread workers between calls; a returned thread's worker
  instantiates the module again and waits for the next thread. Same output.
- `LOSAT_WASI_GUARD_CACHE=<dir>|0` (Node threaded runner; on by default since
  2026-10-19 in `losat/wasi-guard` of the user's cache directory, `0` turns it
  off) reuse the shared-memory guard's output, checked by SHA-256 and rebuilt
  when it does not match; keeps the 8 entries used last. See
  `LOSAT/tests/README.md`, "Threading contract gates".
- `LOSAT_TBLASTX_PARALLEL_CHUNKS=1` force TBLASTX subject-chunk parallel path
  for diagnostics.
- `LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS=1` diagnostic-only sequential TBLASTX
  scan-interior chunking; this does not enable parallel scan work.
- `LOSAT_TBLASTX_TEST_CHUNK_SIZE=<n>` (debug builds only, `cfg(debug_assertions)`) cuts TBLASTX
  subject frames at `n` residues (at least the chunk overlap + 3) in place of NCBI's
  `MAX_DBSEQ_LEN` (5,000,000), so that tests reach chunk boundaries with small inputs; the search
  is then not NCBI's. `LOSAT_TBLASTX_TEST_SCAN_CHUNK_SIZE=<n>` (debug builds only) sets the size of
  the scan pieces of `LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS` (at least 1). A release build reads
  neither (`tblastx/blast_engine/run_impl.rs`).
- `LOSAT_WASI_THREAD_CAP=<n>` (every build) makes a `-num_threads` above `n` an error before the
  search, as a host that runs at most `n` threads would fail (`utils/threading.rs`,
  `validate_threads`; `LOSAT/tests/README.md`, "Threading contract gates"). A value that is not a
  positive integer is an error.
- `LOSAT_BLASTX_WORKER_LOG=<file>` (cargo feature `blastx-worker-probe` only) the file that the
  probe appends its lines to (BLASTX's workers and every program's search pool), opened once per
  process: at the start of a command line's run, before any file of the run, or else with the first
  line. Without it the probe is silent. Where the file cannot be opened or written, the log ends, one
  line on stderr says so (once per process), and the run goes on.
- `BLEMIR_DEBUG=1` (diagnostic build) BLASTN lookup-table sizes and engine debug lines on stderr
  (any value turns it on; `blastn/lookup.rs`, `blastn/blast_engine/run.rs`). Like
  `LOSAT_DEBUG_BLASTN`, it turns off the streamed reports of BLASTN (`x_debug_output`); the report
  bytes do not change.
  `BLEMIR_DEBUG_WINDOW="q_start-q_end,s_start-s_end"` (diagnostic build) adds a `Focusing on
  window` line under `BLEMIR_DEBUG` and filters no line; set on its own, it turns off some faster
  BLASTN paths (`LOSAT_X_QGROUPPAR`, `LOSAT_X_DIAGLV`: the `diagnostics` fields and `x_lv_ref` of
  `blastn/blast_engine/run.rs`) without changing the report bytes. Both are read through
  `utils/xdiag.rs`: a build without the `diagnostics` feature ignores them, so they turn nothing
  off there, and `main` writes the one notice line for each that is set.

## Performance switches (on by default)

Ported from the round 3-5 performance work (2026-10, `perf/strict-set` and the packages after it).
Each switch of the strict set gives the reference result by construction (the same integer
results, or the same floating-point operations in the same order, or only a change of order,
placement or reuse), so none of them changes the output. Until main 62102f7a every switch was
off unless its variable was set. Since `perf/strict-default` (2026-10-12) the switches of the
strict set are on by default (43 at first; the block below lists the set as it is now), and
their variables mean
(`LOSAT/src/utils/xswitch.rs`):

| `LOSAT_X_<NAME>` | the switch is |
| --- | --- |
| `0` | off |
| not set, empty, or any other value | on (a value switch takes the number if it is in range, otherwise its built-in value) |

- `LOSAT_X_DEFAULT`, which turned every switch of the set off at once (the previous, reference
  paths), was removed on 2026-10-23 (switch-tidy item 3); a run ignores it. CI runs the default:
  the tests of a switch compare it with its own `=0`, and `LOSAT_X_REACH` (above) checks that the
  default reaches the fallback sides that `LOSAT/tests/switch_reach_expected.tsv` requires.
- `LOSAT_X_<NAME>=0` turns one switch off, to find which path a problem comes from. Single
  switches off are a diagnostic aid: `TBNKEEPFEW` only with four or more query batches;
  `TBNBATCHRULE` only where query batches are searched side by side (2 or more threads, four or
  more batches); `TBNOWNPOOLS` only with `TBNBATCHRULE`, natively; `TBNPAGES` only where a
  search keeps subject plans (four or more batches, `TBNKEEPFEW` above); `TBNREDOLPT` only where the
  composition-based redo runs on the pool (2 or more threads, 2 or more matches, not the Smith-Waterman redo of
  e-value mode); `REDOCONTAINIDX` only where
  one query's list of kept alignments in a composition-based redo reaches 32; `TBNXLATESIMD` only
  on a packed subject (tblastn `TBNSTORE`: `-subject`, the plans of `run_local`'s letters; `-db`; tblastx `TBXPACKXLATE`)
  and where a vector loop runs (AVX2, or `TBNXLATE128`'s; `=0` turns off both); `TBXPACKXLATE` only on a tblastx subject of 2-bit bases (`-subject`, `-db`) and with `TBXFRAMEPAR`; `TBNXLATE128`
  only where `TBNXLATESIMD`'s AVX2 loop does not run (`=2`: in its place); `BPSUBJRUN` acts only in the parallel `-subject` loop of blastp (2 or
  more threads, several subjects); `BPDIAG` batches only with AVX2 and POPCNT, or with `BPCELL128` on wasm32 simd128 and with SSSE3, SSE4.1 and
  POPCNT (else the per-hit loop); `BPDEFER` acts only
  in `BPDIAG`'s AVX2 batch; `BPGAP` runs the
  vector alignment only with AVX2, BMI1 and LZCNT, or with `BPGAP128` on wasm32 simd128, on aarch64
  and with SSSE3 and SSE4.1 (else the reference function); `BPGAP16` acts only
  in `BPGAP`'s vector alignment, where its costs fit 16 bits; `BPGAP128` only where the AVX2 rows do not run
  (`=2`: in their place) and `BPGAP16` is on; `BPQBLOCK` takes the block path only for one output of outfmt 0, 5, 6, 7, 8, 9, 11, 12, 13, 14, 15 or 16, or a
  `run_local` call with several outputs, the hit records or an observer, with more than one block, and blastp's search of all queries
  (the other reports, `-query_loc`) runs its preliminary stage in blocks of the same letters, closed on their words
  before the search (see its entry);
  `BNSTREAM` only in blastn's `-subject` search at 2 or more threads;
  `TBXNEXT=0` changes only a TBLASTX search of several subjects at 2 or more threads (native
  builds and the threaded Wasm module; any other search runs the same loop on one thread); `TBXBOARD` in native builds with 2 or more threads (every batch: one
  subject, or several in `TBXNEXT`'s loop); `BPCLUT` acts on `blastp -task blastp-fast` only, and `BPLKPFLAT` only where the search's pool
  builds the flat table of `BPCLUT` (`BPCLUT` on, 2 or more threads), so with `BPCLUT=0` it changes
  nothing.
- White space around a value is ignored (`set LOSAT_X_BPSUBJRUN=0 && ...` in cmd.exe stores `0 `).
  Only `0` means off; `00`, `false` or `off` are "any other value".
- The variables are read once per process (once per Wasm instance). The Web
  reactors get an empty WASI environment, so they always run the default.
- The `...SHADOW` / `...VERIFY` switches run the new and the reference computation side by side
  and stop with an assertion on the first difference. They, the counters, the timing aids and the
  tuning variables are not part of the set: they are off unless set to any value, and a shadow
  switch turns its switch on whatever its variable says. A
  shadow compares the kernel the default selects.
- The names are provisional (`x_` prefixes, `EXPERIMENT` comments). A switch graduates after it has
  reached `main`, at the first graduation round for which it is due (`AGENTS.md`, "Speed-up switches",
  "Lifetime", has the rule; `scripts/graduation_round.py` lists the switches that are due): its
  variable and its `...SHADOW` mode go, an always-on switch loses its previous code, and a
  conditional or platform switch keeps its rule and its fallback path and moves to `GRADUATED` in
  `xswitch.rs` (its `x_reach!` marks and its row of `switch_reach_expected.tsv` stay).
  `LOSAT_X_<NAME>=0` does not reach a graduated switch's previous path. In the descriptions below `LOSAT_X_<NAME>=1` shows the switch, not a
  setting that is needed, and "strict-set candidate" marks the round-5 switches, which are in
  the set.

The strict set (the variables that are on; `STRICT_SET` in `xswitch.rs`), written as the
environment that turned it on before the change, one variable per line in the order of
`STRICT_SET` (by name; a unit test in `xswitch.rs` compares the two). The numbers are the
built-in values. A switch that joins the set adds its line here, in order, and says since when
and on what evidence in its own entry below; it adds no paragraph after this block and no
count of the set anywhere, so that two pull requests that each add a switch do not conflict:

```bash
export LOSAT_X_ARCHDUST=1
export LOSAT_X_ARCHPACK=1
export LOSAT_X_BNCSR=1
export LOSAT_X_BNCSRPACK=1
export LOSAT_X_BNDBCUT=1
export LOSAT_X_BNDBSMALL=1
export LOSAT_X_BNDBSTREAM=1
export LOSAT_X_BNDBWIDE=1
export LOSAT_X_BNDCONE=1
export LOSAT_X_BNDECODE=1
export LOSAT_X_BNEXTFIRST=1
export LOSAT_X_BNFEWSUBJ=1
export LOSAT_X_BNFLANKS=1
export LOSAT_X_BNHITGROUP=1
export LOSAT_X_BNHLGROW=1
export LOSAT_X_BNMAPPED=1
export LOSAT_X_BNPACKPAR=1
export LOSAT_X_BNPOPCNT=1
export LOSAT_X_BNPVONCE=1
export LOSAT_X_BNQGANY=1
export LOSAT_X_BNQPACK=1
export LOSAT_X_BNQPARTS=1
export LOSAT_X_BNREAD=1
export LOSAT_X_BNSCANTILE=1
export LOSAT_X_BNSEEDBOUND=1
export LOSAT_X_BNSEEDLISTS=1
export LOSAT_X_BNSORTINPLACE=1
export LOSAT_X_BNSTORE=1
export LOSAT_X_BNSTREAM=1
export LOSAT_X_BNTABPAR=1
export LOSAT_X_BNTBRANGE=1
export LOSAT_X_BPCELL128=1
export LOSAT_X_BPCLUT=1
export LOSAT_X_BPDBCUT=1
export LOSAT_X_BPDBKEEP=1
export LOSAT_X_BPDBWIDE=1
export LOSAT_X_BPDEFER=1
export LOSAT_X_BPDIAG=1
export LOSAT_X_BPFFILL=1
export LOSAT_X_BPGAP=1
export LOSAT_X_BPGAP128=1
export LOSAT_X_BPGAP16=1
export LOSAT_X_BPHITBF=1
export LOSAT_X_BPHITSFLAT=1
export LOSAT_X_BPIHPOOL=1
export LOSAT_X_BPLISTEDLEAN=1
export LOSAT_X_BPLK16=1
export LOSAT_X_BPLKDROP=1
export LOSAT_X_BPLKPAHEAD=1
export LOSAT_X_BPLKPFLAT=1
export LOSAT_X_BPLKREUSE=1
export LOSAT_X_BPQBLOCK=50000
export LOSAT_X_BPRECOUNTO=1
export LOSAT_X_BPREDOLPT=1
export LOSAT_X_BPREDOPAR=1
export LOSAT_X_BPSEGWIN=4096
export LOSAT_X_BPSUBJRUN=1
export LOSAT_X_BPTREECELLS=1
export LOSAT_X_BPUNGAPSENT=1
export LOSAT_X_BXBUILDPAR=1
export LOSAT_X_BXCAPFILL=4
export LOSAT_X_BXCHUNKFLOW=1
export LOSAT_X_BXCLUTPOOL=1
export LOSAT_X_BXCROSS=1
export LOSAT_X_BXCROSS128=1
export LOSAT_X_BXCROSSDEFER=1
export LOSAT_X_BXCTXONCE=1
export LOSAT_X_BXDIAG=1
export LOSAT_X_BXDIAGKEEP=1
export LOSAT_X_BXENDMEM=1
export LOSAT_X_BXFLOW=1
export LOSAT_X_BXGAPKEEP=1
export LOSAT_X_BXHITBF=1
export LOSAT_X_BXKAONCE=1
export LOSAT_X_BXKAPPAFIT=1
export LOSAT_X_BXPOOLN1=1
export LOSAT_X_BXREDOFLOW=1
export LOSAT_X_BXSCANBYTE=1
export LOSAT_X_BXSUBJFLOW=1
export LOSAT_X_BXTASKRES=1
export LOSAT_X_BXUNGAPSENT=1
export LOSAT_X_BXUNITCAP=8
export LOSAT_X_BXW4CAP=1
export LOSAT_X_CLUTBLOCK=1
export LOSAT_X_COPYHOLD=1
export LOSAT_X_COPYTWO=1
export LOSAT_X_CSRQSKEEP=1
export LOSAT_X_DBIDXREAD=1
export LOSAT_X_DCCSR=1
export LOSAT_X_DCEMITHOIST=1
export LOSAT_X_DCFOLDREG=1
export LOSAT_X_DCLATEST=1
export LOSAT_X_DCQSAHEAD=1
export LOSAT_X_DCSEEDLEAN=1
export LOSAT_X_DIAGLV=1
export LOSAT_X_DIAGLV2=1
export LOSAT_X_DISCLUTPAR=1
export LOSAT_X_DP32=1
export LOSAT_X_DPEDGE=1
export LOSAT_X_DPEMASK=1
export LOSAT_X_DPNEON2=1
export LOSAT_X_DPNIBBLE=1
export LOSAT_X_DPNTSO=1
export LOSAT_X_FOLDLEAN=1
export LOSAT_X_GREEDYROWFUSE=1
export LOSAT_X_LISTSTEP=1
export LOSAT_X_MB24=1
export LOSAT_X_MBCSR=1
export LOSAT_X_MBFILL=1
export LOSAT_X_MBHITPF=1
export LOSAT_X_MBLUTKEEP=1
export LOSAT_X_MBLUTONCE=1
export LOSAT_X_MBLUTPREFAULT=1
export LOSAT_X_MBONCEBAR=1
export LOSAT_X_PAIRPARDISC=1
export LOSAT_X_PAIRPARDISCARR=1
export LOSAT_X_PAIRPARFOLD=1
export LOSAT_X_PAIRPARHOME=1
export LOSAT_X_PAIRPARMERGE=1
export LOSAT_X_PAIRPARNA=1
export LOSAT_X_PAIRWISEPAR=1
export LOSAT_X_PSIARCH=1
export LOSAT_X_PSSMCELL=1
export LOSAT_X_QGROUPPAR=1
export LOSAT_X_QPREPPAR=1
export LOSAT_X_QSTREAM=1
export LOSAT_X_REDOCONTAINIDX=1
export LOSAT_X_RPSPAIR=1
export LOSAT_X_RPSSEGONCE=1
export LOSAT_X_RPTSTREAM=1
export LOSAT_X_SEEDCOMPACT=1
export LOSAT_X_SEEDPIECE=1
export LOSAT_X_SEEDUNMAP=1
export LOSAT_X_TBNBATCHRULE=1
export LOSAT_X_TBNFLOWHELP=1
export LOSAT_X_TBNKEEPFEW=1
export LOSAT_X_TBNLINKCTX=1
export LOSAT_X_TBNLOOPFREE=1
export LOSAT_X_TBNLUTLEAN=1
export LOSAT_X_TBNOWNPOOLS=1
export LOSAT_X_TBNPAGES=1
export LOSAT_X_TBNREAPIDX=1
export LOSAT_X_TBNREDOLPT=1
export LOSAT_X_TBNSCANBYTE=1
export LOSAT_X_TBNSCANRESUME=1
export LOSAT_X_TBNSTAGEDROP=1
export LOSAT_X_TBNSTORE=1
export LOSAT_X_TBNUNGAP=1
export LOSAT_X_TBNUNITXLATE=1
export LOSAT_X_TBNXLATE128=1
export LOSAT_X_TBNXLATESIMD=1
export LOSAT_X_TBXBOARD=1
export LOSAT_X_TBXCELLCOPY=1
export LOSAT_X_TBXCTXTABLE=1
export LOSAT_X_TBXEXTBATCH=256
export LOSAT_X_TBXFEWGROUPS=1
export LOSAT_X_TBXFRAMEPAR=1
export LOSAT_X_TBXHITBF=1
export LOSAT_X_TBXHITSTEP=1
export LOSAT_X_TBXKMERGE=1
export LOSAT_X_TBXLUT=1
export LOSAT_X_TBXNEXT=1
export LOSAT_X_TBXPACKXLATE=1
export LOSAT_X_TBXPIPE=1
export LOSAT_X_TBXPREFETCH=1536
export LOSAT_X_TBXQFRAMES=1
export LOSAT_X_TBXQSLICE=1
export LOSAT_X_TBXRESOLVE=1
export LOSAT_X_TBXRPTPAR=1
export LOSAT_X_TBXSCANBF=1
export LOSAT_X_TBXSCANBYTE=1
export LOSAT_X_TBXSTORE=1
export LOSAT_X_TBXUNGAPSENT=1
export LOSAT_X_TBXUNITMASK=256
export LOSAT_X_WIDEPOOL=1
```

Value switches: `LOSAT_X_TBXPREFETCH` (2 to
4,194,304, built-in 1,536: KiB of a subject's largest unit table), `LOSAT_X_TBXEXTBATCH` (2 to
4,194,304, built-in 256: Ki letters of a subject's largest unit query-group span), `LOSAT_X_TBXQSLICE`
(2 to 1,073,741,824: letters of a query slice, on every group longer than that; `1` or unset: the
built-in rule, slices of 131,072 letters where a group's span times the threads reaches 6 Mi
letters on x86-64, or its span 640 Ki letters on aarch64), `LOSAT_X_TBXUNITMASK` (2 to 4,194,304, built-in 256 for `1` or unset: KiB of the largest
masked unit diagonal table a unit takes for its size alone at eight threads or more),
`LOSAT_X_BPQBLOCK` (1 or
more, built-in 50,000: query letters per block; a value that is not a positive number is the
built-in value; a block also ends before a batch whose lookup-table words would take it past the
most of a block, NCBI's largest table or for the standard table at least 2^22 words, so a block of
`-word_size 4` holds one batch or a few; the search of all queries, which writes the reports that
the block search does not take, runs its preliminary stage in blocks of the same letters, closed on
their words before the search, each with its own lookup table, and joins their hit lists before the
redo and the reports, item SC8b-2). With `-word_size 4` the blocks take x1.07-1.36 of the time of
one table (each block scans every subject again) for 66-96 % less memory, all of it below NCBI's,
and the default word size 3 is faster
(x0.60-0.74); the Owner accepted that exchange on 2026-11-15 (Ready for review on pull request
#1165, which named that as the answer).

`LOSAT_X_SEEDBUCKET` was in the block of the round 3-4 set and was left out when the set became
the default: it numbered the lookup hits of one chunk scan in a 32-bit counter, exact only up to
2^32 hits per scan, which a query and a subject of a few megabases pass. It now numbers the hits
per flush, which is exact for any number of hits, and joined the set on 2026-10-12. It graduated
on 2026-10-22 (see its entry below): its rule, now without a variable, acts on the TBLASTX
searches that the PAIRPAR unit path leaves to the scan loop and whose
diagonal table has at least 2^21 cells (a query of 524 kb or more): a query of 0.9-1.05,
1.8-2.1, 3.6-4.2 or 7.2-8.4 Mb against a subject longer than the table's spare cells
(`x_pair_par.rs` `guard`), and on threaded Wasm also a subject of more than one chunk (more than
15 Mb) at more than one thread. Measured there on 2026-10-12 (alternating pairs with and without
the switch, the same output in every run; Linux x86_64 with a 36 MiB L3, node 26 for Wasm), as
time with the switch over time without. On a quiet machine: a 1.0 Mb query against 1.0 Mb (the
smallest table it acts on, 8 MiB) at 8 threads 0.84-1.12 natively (median 0.88 of five pairs) and
0.77-0.98 on threaded Wasm, at one thread 0.85-1.09 natively (median 0.99) and 0.79-0.96 on
serial Wasm; a 1.0 Mb query against 5.0 Mb 0.99 and 1.08 (native, 8 threads); a 2.0 Mb query
against 5.0 Mb (16 MiB table) 0.62 and 0.67. With other work on the machine the scan order slows
down more than the bucketed one: most pairs at 1.0 Mb were then between 0.40 and 0.89, single
ones up to 1.44. A 0.6 Mb query against a 15.1 Mb subject on threaded Wasm with a 4 GiB memory:
0.76 and 0.85 (loaded machine). The Wasm memory reaches the same size with and without it.

`LOSAT_X_PAIRLUT` and `LOSAT_X_HSPINPLACE` were added after the default changed, as switches
that were off unless set, and joined the set on 2026-10-12. Both lower the memory of TBLASTX:
the unit path (PAIRPAR) then builds only the tables it scans with, and the HSP list
of a subject is sorted and linked without a second whole copy. PAIRLUT acts only
where the unit path runs. Both graduated on 2026-10-22 (see their entries below): `LOSAT_X_HSPINPLACE`
has no variable and no `LOSAT_X_HSPINPLACESHADOW`; PAIRLUT has no variable and no
`LOSAT_X_PAIRLUTSHADOW`.

`LOSAT_X_TBNOIDCHUNK` was added after the default changed, as a switch that was off unless set,
and joined the set on 2026-10-13. It changes only which subjects one entry into the tblastn
search pool takes (2 or more threads, several subjects) and needs no other switch. Since
2026-10-14 its chunks are bounded by residues, as NCBI's database reader cuts them for its
search threads. It graduated on 2026-10-22 together with `LOSAT_X_TBNOIDNEXT`,
`LOSAT_X_TBNOIDUNITS`, `LOSAT_X_TBNSSIDE` and `LOSAT_X_TBNBATCH` (no variable; the rules stay,
see their entries below).

`LOSAT_X_SEEDRELEASE` was added after the default changed, as a switch that was off unless set,
and joined the set on 2026-10-13. It lowers the peak memory of TBLASTX further: the tables that
only the seed stage reads are freed before the HSP list of a query batch's last subject is
merged and linked. It changes no value and no order of computation, acts on every TBLASTX path
(the unit path and the scan loop) and needs no other switch. It graduated on
2026-10-22 (see its entry below).

`LOSAT_X_GREEDYFUSE` was added after the default changed, as a switch that was off unless set,
and joined the set on 2026-10-14. It ran the preliminary score-only greedy alignment of megablast
as one fused loop over distances. It changed no value and no order of computation and acted on
the blastn searches whose preliminary stage takes the score-only greedy alignment on an unpacked
subject. It graduated on 2026-10-22 (see its entry below).

`LOSAT_X_LINKSORT` was added after the default changed, as a switch that was off unless set, and
joined the set on 2026-10-14. It speeds up TBLASTX at two or more threads: the linking call sorts
its output order once where it sorted twice, and a long index sort runs as a stable parallel sort
on the search pool. It changes only how an index order is computed, not the order. It graduated on
2026-10-22 (see its entry below), with its shadow `LOSAT_X_LINKSORTSHADOW`.

`LOSAT_X_NEWTONLANES8` was added after the default changed, as a switch that was off unless set,
and joined the set on 2026-10-15. On aarch64 the Newton lanes (blastp and tblastn) solve eight
problems per round instead of four; it changes only which independent problems share a vector, not
the operations of a problem. It graduated on 2026-10-22 together with `LOSAT_X_NEWTONLANES`: no
variable; the eight lanes run on aarch64 only, the lanes stay four wide on x86-64 and Wasm.

`LOSAT_X_TBNSTATE` and `LOSAT_X_TBNXLATE` were added after the default changed, as switches that
were off unless set, and joined the set together on 2026-10-15. They cut the work tblastn does per
subject on the unit path: a thread keeps the scan state of the units from one
subject to the next instead of making and clearing it per subject and per unit, and the six frames
of a subject are read from codon tables instead of through letters. Neither changes a value; they
were timed together because `TBNSTATE` alone was 3 % slower on the fly genome at 8 threads. Both
graduated on 2026-10-22 (no variable, no `LOSAT_X_TBNXLATESHADOW`; the clearing per unit and the
letter-wise subject translation of tblastn are gone).

`LOSAT_X_TBNOIDNEXT` and `LOSAT_X_TBNOIDUNITS` were added after the default changed, as switches
that were off unless set, and joined the set together on 2026-10-15. They change how tblastn hands
the chunks of `LOSAT_X_TBNOIDCHUNK` to its threads (2 or more threads, several subjects): the
threads take the next chunk when they are free instead of waiting at the end of each entry, and
the units of a subject longer than a chunk's budget (a chromosome) run on the pool instead of on
the thread that took it. Neither changes a value or the order in which the results are entered;
they are timed together because `TBNOIDUNITS` alone was slower on the human genome at 8 and 16
threads. On main's path before the kept scan state joined the set they cost 5-11 % more CPU time on genomes;
with it the CPU time is the same. Both graduated on 2026-10-22 (no variable; the pool takes the
next chunk when a thread is free, and a subject beyond a chunk's budget runs its units on the
pool; the entries of chunks and of one subject per thread are gone).

`LOSAT_X_LINKSLICES` was added after the default changed, as a switch that was off unless set, and
joined the set on 2026-10-15. It lowers the memory of TBLASTX and, at two or more threads, its time:
the linking call links the groups of a subject's HSP list where they lie in the one sorted list,
where it cut the list into one Vec per group and copied the linked groups into a new list, so the
list no longer exists twice. It changes where the groups are linked, not a value or an order. It
graduated on 2026-10-22 (see its entry below), with its shadow `LOSAT_X_LINKSLICESSHADOW`.

`LOSAT_X_BPSUBJRUN` was added after the default changed, as a switch that was off unless set, and
joined the set on 2026-10-16. With two or more threads blastp's `-subject` loop searches the
subjects in runs of consecutive subjects, each run with one diagonal table that is cleared once and
one search scratch per thread, instead of a new scratch for every piece rayon splits the subjects
into and a clearing of the table for every subject. It changes no value; a run's later subjects
start at the diagonal offset the one-thread loop has. On the workstation (16 physical cores, medians
of alternating pairs, every output hash equal, max RSS equal) `blastp-fast` of the human proteome
against the yeast proteome took 0.89 of the time at 16 threads (6 pairs; 0.88 with
`LOSAT_X_BPQBLOCK=20000`), 0.90 and 0.92 at 8 and 0.92 at 4, exact `blastp` 0.998 at 16 (8 pairs)
and 0.995 at 8 (4 pairs). One thread and `-db` are not affected.

`LOSAT_X_TBNSTORE` was added after the default changed, as a switch that was off unless set, and
joined the set on 2026-10-16. tblastn `-subject` holds each subject packed (about a quarter of a
byte per base) instead of its letters, translates a subject's frames from the packed bases and
makes only the windows of a subject that the redo and the report read; it changes where the bases
are held, not a value. Timed on the workstation (main 20cfc555 with the switch's commits, rounds
alternating with `LOSAT_X_TBNSTORE=0`, the same reports): at 8 threads 0.94-1.00 of the time
without it (one protein against the zebrafish transcriptome 0.94 and genome 0.95, 55 proteins
against 16S 1.00, searches of 2 to 4 batches against the fly, zebrafish and human genomes and the
transcriptomes 0.97-1.00), at one thread 0.98 (zebrafish genome) and 0.99 (zebrafish
transcriptome); peak memory fell in every case, for example 2,556-2,627 to 1,261-1,263 MiB (one
protein against the zebrafish genome, 8 threads) and 1,863 to 975-979 MiB (the human
transcriptome).

`LOSAT_X_DPNEON` was added after the default changed, as a switch that was off unless set, and
joined the set on 2026-10-15. On aarch64 it let the vector X-drop kernels run, built over NEON, the
kernel bodies x86_64 and wasm32 run. It changed no value and no order of computation and acted on
aarch64 only. It graduated on 2026-10-22 (see its entry below).

`LOSAT_X_TBNBATCHRULE` was added after the default changed, as a switch that was off unless set,
and joined the set on 2026-10-16. Where query batches are searched side by side (the rule that
was `LOSAT_X_TBNBATCH`) it chooses which tblastn query batches
are searched side by side (the full waves of a small subject set) and which one after another
with the pool inside each; every batch is searched as before and the reports keep the batch
order, so no value changes. Timings are in its entry below.

The eight blastp switches `LOSAT_X_BPSEED`, `LOSAT_X_BPUNGAP`, `LOSAT_X_BPGAP`, `LOSAT_X_BPLUT`,
`LOSAT_X_BPPFREE`, `LOSAT_X_BPPCOMPACT`, `LOSAT_X_BPREDOFIT` and `LOSAT_X_BPQBLOCK` were added
after the default changed (the OrthoFinder work, 2026-10-13/14), as switches that were off unless
set, and joined the set on 2026-10-14, after a 49-job full-scale run of 7-species protein
searches with all of them on (the blocks at 50,000 letters): every output equal to NCBI's
`-db` output (or the known `-subject` / `-db` difference), and the max RSS below NCBI's on
every job. They change no value and no order of computation. `LOSAT_X_BPQBLOCK` is a value
switch whose built-in value is 50,000 query letters: a `-outfmt 6` blastp search of more than
50,000 query letters in more than one query batch now runs in query blocks.
`LOSAT_X_BPSEED`, `LOSAT_X_BPUNGAP`, `LOSAT_X_BPLUT`, `LOSAT_X_BPPFREE`, `LOSAT_X_BPPCOMPACT` and
`LOSAT_X_BPREDOFIT` graduated on 2026-10-26 with `LOSAT_X_BPCOMPOREUSE` and `LOSAT_X_BPSCANBF` (see the
entries; the tuning variable `LOSAT_X_BPSEED_PREFETCH` became the constant 16).

`LOSAT_X_BNSTREAM` was added after the default changed, as a switch that was off unless set, and
joined the set on 2026-10-16. With two or more threads blastn hands each subject's HSPs of a
subject set (`-subject`) to the hit lists in OID order from a window of at most 64 subjects per
thread while the threads search the next ones, instead of holding the HSPs of every subject of a
query batch until all are searched (one thread always hands them over at once). It changes no
value and not the order in which the hit lists take the subjects; it lowers the peak memory and,
on the workstation, the time (0.94 at 8 threads and 0.88 at 16 on 100 16S queries against 28,036
16S sequences). A database search (`-db`) has its own drivers and is not affected.

`LOSAT_X_TBXNEXT` and `LOSAT_X_TBXFRAMES` (graduated 2026-10-26: no variable) were added after the default changed, as switches that
were off unless set, and joined the set together on 2026-10-17. With two or more threads TBLASTX's
subject loop gives each thread the next subject when it is free, instead of rayon's pieces of the
subject range cut before the search (a genome's chromosome arms, listed first, fell into one piece
and were searched one after another on one thread); and a subject's frames are made in windows when
the seed stage reads them and freed after it, the frames of its letters only when HSPs reach the
re-evaluation. Neither changes a value or the order of the reports. They joined together because
the hand-out alone holds the frames of several long subjects at once. On the workstation (node 0,
medians of alternating pairs, every report equal to NCBI's `-num_threads 1` report): 3 fruit fly
transcripts against the fruit fly genome database (1,870 sequences) 11.59 -> 9.75 s at one thread
(NCBI BLAST+ 2.17.0 `-db` 10.05 s), max RSS 257 -> 107 MiB (NCBI 162); 11.48 -> 2.58 s at 8 threads
(NCBI 2.73 s), 257 -> 316 MiB (NCBI 359); 3.52 s at 4 threads (NCBI 3.50) and 2.58 s at 16 (NCBI
2.71); 10 transcripts against the zebrafish cDNA database x0.98 at one thread and x0.94 at 8. The
paths without them (`LOSAT_X_DEFAULT=0`) ran at x0.991-1.000 of main's time (V-PERF).

`LOSAT_X_BPDIAG` (the two-hit diagonal test of a lookup cell eight hits at a time) was added after
the eight, off unless set, and joined the set on 2026-10-17 after a second run of the 49 jobs with
all nine on: every output equal to the run with the eight (so to NCBI's `-db` output or the known
difference), the max RSS below NCBI's on every job, and the sum of the job times 0.457 of NCBI's
(0.597 with the eight; NCBI's times from an earlier run of the same jobs). It changes no value and
no order of computation; without AVX2 it takes `LOSAT_X_BPCELL128`'s batches or keeps the per-hit loop. Its diagnostic
`LOSAT_X_BPDIAG_SIMD=0` (the scalar batch) stays outside the set.

`LOSAT_X_SEEDCOMPACT` was added after the default changed, as a switch that was off unless set, and
joined the set on 2026-10-17. A unit of TBLASTX's parallel seed stage keeps its saved ungapped hits
as 28-byte records, the shape NCBI BLAST+ keeps them in, copied out at their exact length, and the
merge makes each chunk's list at its exact length and moves the first one into the frame's list
instead of copying it. It changes no value and no order. On the workstation (8 rounds, every report
equal to NCBI BLAST+ 2.17.0) max RSS went from 109 to 87 MiB at one thread and from 157 to 148 MiB at
8 threads on the 0.66 Mb by 0.61 Mb pair (AP027131 x AP027133, genetic code 4), and from 130 to 121
MiB and from 215 to 209 MiB on a genome against itself (NZ_CP006932); the whole search took
x0.97-0.99 of the time.

`LOSAT_X_BPCLUT` and `LOSAT_X_BPLKPFLAT` were added after the default changed, as switches that were
off unless set, and joined the set together on 2026-10-17 (Owner decision 2026-10-16, "if there is a
merit, put it in"). `blastp -task blastp-fast` builds each query block's compressed lookup table flat
(count, layout, fill) and, with two or more threads, on the search's pool; `LOSAT_X_BPLKPFLAT`
schedules that pool build with one synchronization per pass, reuses the previous block's table
vectors and makes the contexts' Karlin blocks tasks of the build. `LOSAT_X_BPLKPFLAT` acts only where
the pool builds the flat table of `LOSAT_X_BPCLUT`, so both joined in one change. Neither changes a
value: the table and the report are the reference's. Timings (workstation, 2x Xeon 6338; every output hash equal
to the expected one) are in the entries below: with both on, `blastp-fast` of the human proteome
against the yeast proteome with `-subject` took 0.784 of the time at 16 threads with
`LOSAT_X_BPSUBJRUN` also on (0.741 with `LOSAT_X_BPQBLOCK=20000`), and `LOSAT_X_BPLKPFLAT` alone,
with `LOSAT_X_BPCLUT` on in both arms, 0.893 (0.858) at 16 threads and 0.938 (0.928) at 8; exact
`blastp` builds no compressed table and is not affected.

`LOSAT_X_BPDEFER` (the candidates of a lookup cell's AVX2 batches called after the cell's last batch
of eight) was added after `LOSAT_X_BPDIAG`, off unless set, and joined the set on 2026-10-17 after a
third run of the 49 jobs with all ten on: every output equal to the run with the nine, the max RSS
below NCBI's on every job (at most 0.923 of it), and the sum of the job times 0.407 of NCBI's (0.457
with the nine; NCBI's times from the same earlier run). On the same jobs, both arms in one run, its
summed CPU cycles were 0.938 of the run without it. It changes no value and keeps the order of the
calls; it acts only where `LOSAT_X_BPDIAG`'s AVX2 batch runs.

`LOSAT_X_TBNOWNPOOLS` was added after the default changed, as a switch that was off unless set,
and joined the set on 2026-10-17. With `LOSAT_X_TBNBATCHRULE` it searches
the tblastn query batches the rule leaves one after another at the same time, each on a search
pool of its own with its share of the threads; every batch is the same search and the reports
keep the batch order, so no value changes. Timings are in its entry below.

What runs per target:

- x86_64: the vector X-drop DP (the 128-bit `DPW128` kernels, SSE4.1 or AVX; the 256-bit
  kernels with AVX2; blastn's score-only kernel `DPNTSO`), the AVX2 builds of the greedy rows and of the Newton kernels where the CPU has AVX2,
  the megablast lookup fill with the prefetch instruction (`LOSAT_X_MBFILL`'s delayed queue).
- wasm32 (built with simd128): the simd128 X-drop DP (the `DPW128` kernels),
  the megablast lookup fill in batches (`LOSAT_X_MBFILL`) instead of the prefetch, the Dekker product in
  the ErfC emulation (`DEKKER`, graduated), the vector forms of the scan on presence bytes for every table, as with
  AVX2 (`LOSAT_X_TBNSCANBYTE`, `LOSAT_X_BXSCANBYTE`, `LOSAT_X_TBXSCANBYTE`), and the block scan of tblastn's and
  blastx's compressed tables of word sizes 5 to 7 (`LOSAT_X_CLUTBLOCK`); everything else is the same Rust as on
  x86_64 without AVX2.
- aarch64: the NEON X-drop DP (blastn's score-only kernel `DPNTSO`, the two-register `DPNEON2` kernels, the
  `DPW128` kernels where they decline; no 256-bit AVX2 kernel), the megablast lookup fill with the prefetch
  instruction (`LOSAT_X_MBFILL`) and every other cache hint of x86_64 (`utils/x_hint.rs`), but not the hint of blastp's
  diagonal entries;
  the codons of packed subjects 64 at a time (`LOSAT_X_TBNXLATE128`; 16 on wasm32);
  the vector forms of the scan on presence bytes, as with AVX2: for every table of tblastn's units and of
  blastx's direct loop (`LOSAT_X_TBNSCANBYTE`, `LOSAT_X_BXSCANBYTE`, with `LOSAT_X_LISTSTEP`, `LOSAT_X_COPYHOLD` and
  `LOSAT_X_COPYTWO`; little-endian only), but not for tblastx's tables of
  the full backbone, which keep NCBI's loop (`LOSAT_X_TBXSCANBYTE`);
  the block scan of tblastn's and blastx's compressed tables of word sizes 5 to 7 (`LOSAT_X_CLUTBLOCK`; little-endian only),
  as with AVX2;
  the Dekker product is
  compiled for wasm32 only; the Newton lanes take eight problems per round;
  long query groups of tblastx are scanned in slices, as on x86_64 but by a bound of its own (`LOSAT_X_TBXQSLICE`; never on
  wasm32);
  everything else as on wasm32.
- Any other target: no vector X-drop DP is compiled (the scalar port runs), the codons of packed subjects come eight
  at a time from one word, the Newton lanes stay four wide, the scan on presence bytes runs its plain loops, for
  sparse tables only, and the compressed tables of word sizes 5 to 7 are scanned a word at a time (both on big-endian
  aarch64 too); there is no cache hint, the megablast lookup fill runs in batches as on wasm32, and there are no slices
  of long tblastx queries (none of the three holds for big-endian aarch64, which has all as aarch64 does); otherwise as
  on aarch64.
- One thread (`-num_threads 1`, a build without the `parallel` feature, wasm32 without
  `wasm-threads`): the scheduling switches (`AHEAD`, `GREEDYSPEC`, `PAIRPAR` for
  blastn/megablast, `BXPAR`,
  `BXPOOL`, `BXBATCH`, `BXCHUNK`, `BNSTREAM`, and the rules of the graduated `SEGSHARE`,
  `TBNBATCH`, `TBNOIDCHUNK`, `TBNOIDNEXT`, `TBNOIDUNITS`) leave the reference code running. The unit paths have no thread-count gate: the tblastn units
  (only its parallel redo needs a pool) and the TBLASTX `PAIRPAR`
  units run in order on the calling thread.

Same values, faster computation:

- DPFAST (graduated 2026-10-22; no variable, no `LOSAT_X_DPSHADOW`; always on) X-drop gapped DP
  (score-only and traceback) in vectors (8-bit or 16-bit lanes; AVX2/SSE on x86_64,
  simd128 on Wasm, NEON on aarch64), blastn task blastn and the protein programs
  (`utils/xdrop_simd.rs`; the 128-bit kernels are in `utils/x_xdrop_w128.rs`). The scalar ports of `Blast_SemiGappedAlign`, `s_BlastAlignPackedNucl` and
  `ALIGN_EX` stay for the calls that do not fit 8/16 bits and for a target without a vector kernel
  (`KERNEL_COMPILED`); the side-by-side comparison at the call sites went with `LOSAT_X_DPSHADOW`.
  The random unit test `simd_kernels_match_scalar_loops_on_random_problems` still compares the
  kernels with the scalar loops. Timing aids (separate variables, they stay): `LOSAT_X_DPNO8=1` (no
  8-bit kernel), `LOSAT_X_DPNOAVX=1` (no AVX2).
- DPAVX2 (graduated 2026-10-22; no variable; class platform, the name stays in `GRADUATED` for the
  reach table) the same X-drop DP in 256-bit AVX2 vectors (32 x i8 or 16 x i16 lanes, x86_64 with
  AVX2 only; the rule is `x_xdrop_avx2::available()`): the same values, lane width and band steps
  as the 128-bit kernels, so the same result and edit script; a call the 256-bit kernel does not
  take runs on the 128-bit kernel (`utils/x_xdrop_avx2.rs`). `LOSAT_X_DPNOAVX=1` turns it off.
- `LOSAT_X_DP32=1` (every program's vector X-drop DP, speed; in the strict set from #1097,
  2026-11-14; `=0` returns to the previous path) a call whose X-drop the 16-bit lanes cannot hold
  (raw X above about 26,700, or `gap_extend > 4095`: `fits_16bit`, the 16-bit kernels' own value-range test)
  no longer returns None to the caller's scalar port (`ALIGN_EX`, `Blast_SemiGappedAlign`,
  `s_BlastAlignPackedNucl`). First the X-drop is clamped to `R = max_m * min(M, N) + 3 * goe + ge * (M + N + 1)`:
  for every X >= R the C loops drop no cell and give the same offsets, score, fence flag, edit script and cells
  (the argument is at the head of `utils/xdrop_simd.rs`), so a small problem with a huge X-drop runs on the
  16-bit or 8-bit lanes; a call whose clamped X-drop is still past them runs on 32-bit lanes, 4 per vector, on
  x86_64 (SSE4.1 / AVX), aarch64 (NEON) and wasm32 (simd128) alike (`kernel::align_body32`: the 16-bit
  kernel's recurrence, blocks, script bits, traceback rows, walk and band, with values up to `i32::MAX`). It
  declines a call in which a row letter meets a column letter whose 16-bit table entry is -32768 (perhaps a
  clamped lower score), and the scalar port runs that call. `=0` runs neither the clamp nor the 32-bit lanes.
  The rule (conditional, not a new rule: the path runs exactly where the scalar fallback ran,
  `docs/decisions/SWITCH_APPROVALS.md` (ii)) is marked per call (`x_reach!`: own path = an X-drop past the
  16-bit lanes, which the switch clamps onto the 16-bit or 8-bit lanes or runs on the 32-bit lanes). The 8-bit
  and 16-bit kernels' machine code is unchanged (x86_64 objdump of every function of the release binary
  against dev 3733304a0: 4,502 functions the same, among them every 8/16-bit kernel, `walk`, `XTrace` and
  `build_row_table`; `xdrop_align` (637 -> 619 instructions) and `fits_8bit` (`max_score` no longer inlined)
  differ, 67 functions differ only in the `x_reach!` line number the new line moved by one, the rest are the
  new 32-bit functions). Evidence: the random tests of `utils/xdrop_simd.rs`
  (`wide_lanes_*`, `x_drop_clamp_keeps_every_scalar_result`, X-drops up to 2^31 - 300) and the blastn / blastp
  tests that compare the dispatched extensions with their scalar ports in one process
  (`wide_lanes_give_the_scalar_ports_results`); `tests/blastn_dp32.rs` and `tests/blastp_dp32.rs` compare whole
  reports with `=0`. One-thread timing on a quiet core of the workstation (node 1, the same run, user + system
  seconds) of `blastn -task blastn -xdrop_gap_final 1e5`, 12 kb x 20 kb: NCBI 55.5, dev 3733304a0 39.5, with the
  switch 18.8, all three reports equal; `-xdrop_gap 1e5` 36.0 -> 17.3 (NCBI 51.2), dc-megablast
  `-xdrop_gap_final 1e6` 17.5 -> 7.4 (NCBI 22.5); max RSS 294 -> 258 MB (NCBI 273). The default path keeps
  its time and max RSS (same-run A/B against dev of megablast, blastn, dc-megablast, blastp, blastx, tblastn
  and tblastx: CPU x0.9988-x1.0023, user instructions x0.99994-x1.00082; blastx over 31 pairs x1.0001,
  where dev against itself gives x0.9997).
- `LOSAT_X_DPEDGE=1` (with the 256-bit AVX2 kernel, speed; in the strict set from the pull request that
  added it, 2026-11-24; `=0` returns to the previous kernel) the 8-bit 256-bit X-drop kernel
  (`align8`) masks the lanes at and past the end of the matrix (`limit`: the end of `B`, or the
  fence) only in the one block that crosses it, the row's last; the other blocks no longer test
  `limit`, select a mask (all ones there) and AND it into H. Every lane holds the same value, so
  results and edit scripts do not change (the argument is at the head of `utils/x_xdrop_avx2.rs`;
  the fuzz test against the scalar NCBI loops runs both instances). On the workstation (one core
  unless noted, median, same run against dev 9ba71edbf): blastn (31,168 Drosophila cDNAs x 3 Mb
  genome) x0.972 with 2.8 % fewer user instructions, blastp (WSSV x PajaWSV) x0.989,
  blastn-short x0.999, the blastn case at 16 threads x0.996 and dc-megablast at 16 threads x0.989;
  megablast runs no `align8` (the same instruction count, x0.9993 cycles); max RSS the same. Line FN
  s7 measured seven row-frame items of `align8` one by one and in 14 combinations; this one was the
  only item faster on both the traceback and the score-only rows.
- `LOSAT_X_DPEMASK=1` (with the 256-bit AVX2 kernel, speed; in the strict set from the pull request that
  added it, 2026-10-19; `=0` returns to the previous kernel) the 8-bit
  256-bit X-drop kernel (`align8`: blastp's and the translated programs' score-only DP, blastn's
  DP) stores the E (`score_gap_col`) of a dropped cell as minus infinity and no longer clears E
  right of the last survivor at the end of each row; it also keeps the row buffers' high-water
  mark as a max instead of a branch. A dropped cell's E is below the X-drop threshold in both
  forms, so no surviving cell's score, drop decision or script bit the traceback walk reads changes
  (the argument is at the head of `utils/x_xdrop_avx2.rs`); the fuzz test against the scalar NCBI loops and the capture replay
  run both instances. Without the clearing stores the next row's E loads are forwarded instead of
  waiting for those stores to be written (line R, R1). On the workstation (one core, captured
  problems, cycles per row): blastp score-only x0.88-0.93 (OrthoFinder Blast0_6, WSSV x
  PajaWSV), blastn x0.89-0.91 (AP027202 x LC738875), blastn traceback x0.97; store-forward blocks
  0.5-1.0 -> 0.03-0.12 per row, 7-9 fewer instructions per row. The 8-bit kernel also takes the
  traceback calls whose scores fit 8 bits (blastn; protein traceback with an unscaled matrix, for
  example `-comp_based_stats 0`). The 16-bit kernel (`align16`) has the same row end since 2026-12-29,
  without a switch: on the wide bands of a scaled matrix (the traceback of the composition-based redo)
  it measures the same (x0.98-1.01); on bands of one block per row (for example `blastn -task blastn
  -gapopen 10 -gapextend 10`) x0.90-0.93 (a laptop, made-up problems, wall time per call).
  The rows of the vector kernels (`XdropScratch`: H and E on 16- and 8-bit lanes and the column letters `sb`; the
  traceback rows stay a `Vec`) start on 64-byte boundaries (`Rows` in `utils/xdrop_simd.rs`, no switch: placement
  only, the same values and lengths; perf/dc-fold-lean). The 256-bit kernels store 32 bytes at `PAD + first` plus
  multiples of 32 and load them in the next row, so whether those stores split a cache line now depends on the
  band start only. From glibc's 16-byte alignment it also depended on the heap's history: one more allocation
  elsewhere (that branch's) made blastn of 31,168 dmel cDNAs against 3 Mb at 16 threads x1.023 slower, with the
  same instructions and blocked store forwards x3.1, all in this kernel; with the rows aligned x1.002 against dev
  [0.999-1.004], dev with the same rows x1.003.
- `LOSAT_X_DPWINDOW` (every program's vector X-drop DP, memory; no variable since 2026-11-03, the fold of line
  SF S3 family dp-trace; before, a value switch in the strict set from the pull request that added it,
  2026-10-23: `=<n>`, 128 or more, was the band start at which the rows move, built-in 1024; `=0` or
  `LOSAT_X_DEFAULT=0` returned to rows that hold every column. Now: where NCBI enlarges `score_array` (the rows
  do not hold the band's end, `XdropScratch::fits`), a kernel calls `XdropScratch::x_room` at the start of the
  row: when half the rows or more lie below the band start `first`, the rows move down (`x_shift`, by
  `(first - 64) & !63` lanes), otherwise they grow as before. There is no band start constant, the rows stay
  within a few times the band and its margins (about four times just after they double), and each move copies
  at most as many lanes as the band crossed since the last; the kernels test once per row (`fits`) instead of twice. There is no way back to rows that
  hold every column except the test-only `x_test_rows(None)`. Measured with the fold: Sakai x EDL933 `-subject` at 16 threads, blastn and dc-megablast x0.993 and x0.995 the time and x1.015 and x1.005 the max RSS (rounds 0.93-1.12, as dev's own spread); one-thread instructions x0.994-0.999. A band of more than about 1,000 lanes can keep up to twice the rows the 1,024 start kept (about 40 KiB more per scratch for a 2,000-lane band); a narrow band keeps 1,024 lanes where the old rows grew to 2,048. History of
  the switch:) the vector kernels
  (`utils/xdrop_simd.rs`, `x_xdrop_avx2.rs`, `x_xdrop_w128.rs`) kept their DP rows (`H` and `E` on 8- and
  16-bit lanes and the column letters, 10 bytes per column) indexed by column, as NCBI's `score_array` is,
  so a scratch grew, zero-filled, to the last column its longest band reached: 524,288 lanes (5 MiB) on
  Sakai x EDL933, and a search grows one scratch per worker and stage (blastn `-subject` 16 threads: 92).
  With the switch a kernel whose band start reached the bound moved the lanes from `first - 64`, rounded down to
  a multiple of 64, to lane 0 and lowered every column it kept by the same amount (`XdropScratch::x_shift`:
  the band, the buffers' write ends, the filled column letters, the fence and bad-letter columns); the best
  cell and the traceback rows keep absolute columns (still so). The lanes keep their values and the freed
  lanes are zero as lanes never written are, so every score, drop decision, script byte and cell count is the
  same. The fuzz tests against the scalar NCBI loops run each kernel with rows of 128 and 320 lanes to start with
  and with rows that hold every column (`x_test_rows`), and every family and lane width moves rows there
  (20,000 cases); `band_window_keeps_every_result` compares rows of 128 lanes to start with against every
  column on long problems. All six 8-bit and 16-bit kernels of
  `xdrop_align` move their rows: AVX2, DPW128 and NEON2 (`x_xdrop_neon2.rs`, `LOSAT_X_DPNEON2`, on by default
  on aarch64; its fuzz and window tests run in the platform checks). Until 2026-12-29 the two older
  ones of `xdrop_simd.rs`, now deleted, did too. Memory on the workstation
  (dev cd8e0f89 / this switch / `=0`, max RSS MiB, `v4-B/results/b16c/mem1/`, same output): Sakai x
  EDL933 `-subject` blastn 16 threads 592-597 / 526-550 / 575-622, dc-megablast 16 threads 689-736 /
  614-630 / 651-684, 4 threads 289-292 / 268-272 / 296-303 (blastn 4 threads and 1 thread, the D.
  melanogaster `-db` cells and blastp unchanged within 15 MiB); NCBI `-subject` (one thread) 164-177. The
  rest of the genome-pair excess is the traceback rows of the long alignments, one per worker. Time
  (workstation node 1, against dev cd8e0f89, per-pair median wall, `v4-B/results/b16c/summary_ab1.txt`):
  Sakai x EDL933 blastn 16 threads x0.954 (8 pairs), 4 threads x0.986 (6), dc-megablast 16 threads x0.886
  (8; user x0.838), 4 threads x0.985 (6); D. melanogaster cDNAs x genome `-db` dc-megablast 16 threads
  x1.011 (4 pairs, 0.993-1.015; user x1.000, instructions x0.9995); blastp sp4 `-subject` x1.000 (6),
  yeast `-db` x1.001 (4); user-space instructions x0.970-0.9995 in every cell.
- `LOSAT_X_DPNTSO=1` (x86-64 with SSSE3 and SSE4.1 and, since perf/spd-arm-ntso, 2026-12-30, aarch64; speed; in
  the strict set from the pull request that added it, 2026-12-27; `=0` returns to `xdrop_align`'s kernels) blastn's preliminary gapped stage
  runs the score-only extension of a packed subject (`s_BlastAlignPackedNucl`) on its own 8-bit
  kernel (`utils/x_xdrop_ntso.rs`) in every task that extends by dynamic programming (blastn,
  blastn-short, rmblastn, dc-megablast, megablast with `-no_greedy`). The shared kernel sets up for
  tracebacks, fences and any alphabet: it copies the query letters, keeps two H rows and clears its
  buffers around each call, and one hit of this stage is two calls of a few dozen rows. This one
  updates one H row in place, loads the letters from the query, and leaves every lane outside the band
  0, so nothing is cleared. The lanes compute the same values (the argument is at the head of the
  file); a unit test compares it with the scalar NCBI loop on every instance (SSE4.1, AVX2, NEON), and
  `tests/blastn_dp_ntso.rs` compares whole reports with `=0`. `LOSAT_X_STATS=1` prints
  `[X_STATS] DPNTSO calls= declined=`: the calls it ran, and the calls it handed to `xdrop_align`
  after it began (none in a search). A call whose X-drop, gap costs or reward the 8-bit lanes cannot
  hold is refused before by a test of a few instructions and not counted. `LOSAT_X_DPNO8=1` turns
  it off and, on x86-64, `LOSAT_X_DPNOAVX=1` keeps it on SSE4.1, as they do for the shared kernels;
  `LOSAT_X_DPCAPTURE` records its calls only with `LOSAT_X_DPNTSO=0`. aarch64 runs the AVX2 instance's
  blocks with 32 lanes in two registers (`utils/x_xdrop_ntso_lanes.rs` holds the lane operations of both
  targets) and has no 16-lane instance. Tried on Neoverse-N2 and V3 and not taken (wall against dev, blastn AP027131 x
  AP027133, where the form taken gives x0.92-0.93): 16-lane blocks only x1.01 (N2; on V3 x1.01
  for Sakai x EDL933), blocks that start on multiples
  of 32 lanes (each row loads what the last one stored) x1.01-1.03, the row gap in the form of
  the DPW128 kernels (a carry of two operations) no change. The last two on x86-64 with AVX2 against the
  kernel as it is: x1.06 (blocked store forwards x0.20, more blocks per row) and x1.00.
  Instructions against `=0` (same binary, one thread, reports equal): rmblastn of 800 queries against a
  synthetic nucleotide database x0.583; LvMJNV x MeenMJNV rmblastn x0.973, blastn x0.863, blastn 1/-2 x0.790,
  megablast (greedy, does not run it) x0.998.
- `LOSAT_X_DPNIBBLE=1` (every program's vector X-drop traceback, memory; in the strict set from the
  pull request that added it, 2026-10-24; from 2026-11-03 (the fold of line SF S3 family dp-trace) to
  2026-11-06 (line EB P2', next entry) it also governed the pool of long traces, folded from `LOSAT_X_DPTRACEPOOL` (entry below): a trace past the four-bit
  rows of one NCBI chunk (`CHUNKSIZE` 2,097,152 cells, `blast_gapalign.c:61`, 1 MiB) comes from a pool the
  scratches on a Rayon pool thread share, and the pool keeps two idle pairs; `=0` returns to one byte per cell
  and every scratch keeps its own trace. Measured with the fold: Sakai x EDL933 `-subject` at 16 threads, blastn and dc-megablast x0.993 and x0.995 the time and x1.015 and x1.005 the max RSS (rounds 0.93-1.12, as dev's own spread), at 4 threads x0.998 / x0.997 and x1.007 / x1.008; one-thread instructions x0.994-0.999; outputs equal to dev's and NCBI's) the
  traceback rows of the vector kernels (`XdropScratch::trace`, NCBI's `edit_script`) held one byte of
  `SCRIPT_*` bits per DP cell of the band, so a long gapped alignment kept one byte per cell: up to 36 MiB
  for one Sakai x EDL933 traceback, and each worker keeps its largest. Now the kernels store a code of
  four bits per cell (bits 0-1 the operation: 0 `SCRIPT_GAP_IN_A`, 1 `SCRIPT_SUB`, 2 `SCRIPT_GAP_IN_B`;
  bit 2 extend A, bit 3 extend B), two adjacent cells per byte, packed in registers before a store of half
  the size (x86 `pmaddubsw` + `packuswb`, wasm32 a shift, an or and a byte shuffle, aarch64 `usra` +
  `xtn` / `uzp1`), and the walk (`kernel::finish`) follows the codes with the same state machine and
  pushes each operation's NCBI value. A code comes from the same comparisons as the byte, so every script,
  edit operation, score and offset is the same. All the kernels on 8-bit and 16-bit lanes (256-bit AVX2,
  128-bit DPW128, NEON2) and the 32-bit lanes; the fuzz tests against the scalar NCBI loops run every family in both layouts (20,000 cases),
  and `nibble_trace_keeps_every_result` compares long problems in both. The rule (conditional): a
  search's scratch takes the codes when it is made on a thread of a Rayon pool, that is in a search on
  two threads or more; a one-thread search
  (no pool) keeps one byte per cell, because there the packing cost time and the saving is one trace.
  Workstation, node 1, against dev a806eaa5 (per-pair median wall, max RSS MiB, `v4-B/results/b16e/`,
  same output): Sakai x EDL933 `-subject` dc-megablast 16 threads x0.962 (8 pairs), 613 -> 414; blastn 16
  threads x0.980 (8), 529 -> 373; dc-megablast 4 threads x0.987 (6), 277 -> 208; blastn 4 threads x1.002
  (6, 0.993-1.004), 244 -> 197; with the codes at one thread both tasks took x1.009 (cycles x1.010-1.012)
  for 140 -> 123 and 137 -> 121 MiB, hence the rule. D. melanogaster cDNAs x genome `-db` dc-megablast 16
  threads x1.014 (6 pairs, 0.985-1.045; user x0.996, cycles x0.994: steps of `time %e`), blastp sp4
  `-subject` 16 threads x1.002, 1,000 proteins 1 thread x1.002, yeast `-db` x0.997, blastx 50 kb x dmel
  proteome `-db` x1.000. NCBI `-subject` (one thread) 164-177 MiB. Against dev aa8281a7 (the merged form:
  the kernels' script codes in `const` blocks keep a one-byte kernel's register allocation, one thread at
  dev's instructions, x0.998 / x0.999): dc-megablast 16 threads x0.984 (8 pairs), 633 -> 476; blastn 16
  threads x0.986 (8), 535 -> 379; 4 threads x0.993 / x1.000 (6), 217 -> 189 / 257 -> 197.
- `LOSAT_X_DPTRACEPOOL=1` (every program's vector X-drop traceback, memory; superseded on 2026-11-06, line EB
  P2', by the rows in chunks, which no switch governs: every scratch keeps its traceback rows and their
  records in a list of 1 MiB chunks as NCBI keeps `GapStateArrayStruct` (`XTrace`, `blast_gapalign.c:61,70-137`;
  a row that does not fit the free part of the chunk being filled goes to the next), the chunks after a
  scratch's first come from one pool shared by every scratch and go back when the traceback call ends, and
  `LOSAT_X_DPNIBBLE` sets only the four-bit layout; folded into `LOSAT_X_DPNIBBLE` on
  2026-11-03, line SF S3 family dp-trace: no variable any more, the pool follows `LOSAT_X_DPNIBBLE`'s rule
  (a scratch on a Rayon pool thread) and `LOSAT_X_DPNIBBLE=0` gives every scratch its own trace; the pool keeps
  two idle pairs as before (one was measured: dc-megablast Sakai x EDL933 `-subject` 1.046x the time at 16
  threads and 1.16x the max RSS at 4, a trace given back to a full pool was freed and made again), and its size
  is written as the four-bit rows of one NCBI chunk (`CHUNKSIZE` 2,097,152 cells), the same 1 MiB. Measured
  with the fold: Sakai x EDL933 `-subject` at 16 threads, blastn and dc-megablast x0.993 and x0.995 the time and x1.015 and x1.005 the max RSS (rounds 0.93-1.12, as dev's own spread), at 4 threads x0.998 / x0.997 and x1.007 / x1.008; one-thread instructions x0.994-0.999; outputs equal to dev's and NCBI's. History of the switch: in the strict set from the pull
  request that added it, 2026-10-26; `=0` returned to one trace per scratch) each scratch of a search
  (`XdropScratch`, one per worker and look-ahead helper) kept the largest traceback rows it ever held
  (`trace` and `rows`, NCBI's `edit_script` and `edit_start_offset`), so on 16 threads every worker ended
  the traceback stage of a genome pair holding a long trace (Sakai x EDL933: 130 dc-megablast calls of 1 MiB
  or more, spread over the whole stage). Now a trace that passes 1 MiB while it grows takes the largest idle
  pair of a pool the scratches share (the rows so far are copied over; the thread's own small buffers wait
  in a thread-local) and gives it back after the traceback call; the pool keeps at most two idle pairs and
  frees the smallest (two left less memory than four at the same time), and the last scratch to go (the end
  of a search's traceback stage) frees them, as the scratches' own traces went with them before. The kernels
  write and the walk reads the same rows, so every script, edit operation, score and offset is the same; the
  1 MiB test runs at the kernels' row reserve, which takes only the two buffers (`x_trace_reserve`), so the
  kernels run the same instructions (one thread x1.0000 against dev). The rule (conditional): a trace that
  grew past 1 MiB by itself goes to the pool on a thread of a Rayon pool (searches on two threads or more);
  a one-thread search keeps its one trace, as it has nothing to share it with.
  `trace_pool_keeps_every_result` runs long problems through the pool on a two-thread pool. Workstation,
  node 1 (per-pair median wall, max RSS MiB, `v4-B/results/b16e2/`, same output) against dev 3be64b7d (12
  pairs at 16 threads, 6 at 4): dc-megablast 16 threads x0.945 (0.933-0.959), 473 -> 316; blastn 16 threads
  x0.971 (0.931-1.023), 360 -> 262; 4 threads x0.993 / x1.000, 190 -> 155 / 193 -> 182; D. melanogaster
  cDNAs x genome `-db` dc-megablast 16 threads x1.000 (8 pairs), 105 -> 105; blastp 3,000 proteins x
  Species6 `-subject` 16 threads x0.998 (6), 55 -> 54. One thread (6 rounds, one core): instructions x1.0000
  / x1.0001, cycles within the A/A. Probe 4 chose two idle pairs over four (dc-megablast 16 threads 307 vs
  327 MiB at x0.941 vs x0.934) and 1 MiB over 2 MiB. NCBI `-subject` (one thread) 164-177 MiB: what stays
  above it at 16 threads is the stage start, where 16 workers run long tracebacks at once.
- DPW128 (graduated 2026-10-22; no variable; class platform, the name stays in `GRADUATED`) the
  128-bit X-drop DP kernels with the per-row savings of the 256-bit AVX2 kernels (first and last
  survivor kept while the row runs,
  row gap as a prefix maximum with a two-operation carry, the first lane's missing diagonal as a
  lane mask, column residues copied 16 at a time, row tables of `Rows28` / `Flat` matrices built
  with vector instructions, byte shifts in the form V8 compiles to `palignr`)
  (`utils/x_xdrop_w128.rs`). Since 2026-12-29 they are the only 128-bit kernels of `xdrop_align` on
  8-bit and 16-bit lanes (the two older ones of `utils/xdrop_simd.rs` were deleted; no result
  changed): they run every such call on wasm32 simd128 and on an x86_64 CPU without AVX2 (SSE4.1),
  and on an AVX2 machine or aarch64 the calls the 256-bit or NEON2 kernels, which keep priority,
  decline. blastn's score-only calls that DPNTSO takes do not come here. A call
  whose row gap does not fit the 8-bit lanes (`127 - (gap_open + gap_extend) + 16 * gap_extend > 255`)
  counts as not fitting 8 bits (`fits_8bit`) and runs on 16-bit lanes; a call no kernel takes runs
  the scalar port.
- DPNEON (graduated 2026-10-22; no variable; class platform, the name stays in `GRADUATED`; in the
  strict set from 2026-10-15) the vector X-drop kernels on aarch64: the DPW128
  kernels built over a NEON `arch` / `ext` layer (`mod arch` in `utils/xdrop_simd.rs`, `mod ext` in
  `utils/x_xdrop_w128.rs`; the kernel bodies are the ones x86_64 and wasm32 run). They always run
  on aarch64; there is no switch back to the scalar port, which stays for the calls the kernels
  decline. Platform checks no longer have the mode `noneon`; they hash the default (NEON) and, on
  the Linux and macOS arm64 runners, `nodpneon2` (`LOSAT_X_DPNEON2=0`, the DPW128 NEON kernels; blastn's
  score-only calls run DPNTSO in both modes).
- `LOSAT_X_DPNEON2=1` (aarch64 only, speed; in the strict set since 2026-10-24: on unless
  `LOSAT_X_DPNEON2=0`, which runs the DPW128 NEON kernels; blastn's score-only calls that DPNTSO takes come to
  neither)
  the X-drop DP kernels of the 256-bit AVX2 kernels on NEON, each
  256-bit vector in two registers (32 x i8 or 16 x i16 lanes per block, the same band steps, the
  row gap in the form of the DPW128 kernels): the same values and result as the 128-bit kernels; a
  call they do not take (8-bit lanes with `32 * gap_extend - (gap_open + gap_extend) > 128`, 16-bit
  lanes with `16 * gap_extend - (gap_open + gap_extend) > 32768`) runs on the DPW128
  kernels (`utils/x_xdrop_neon2.rs`). It takes the place the 256-bit AVX2 kernels have on
  x86_64 (first in the dispatch). They move their DP rows with the band like the other
  kernels (`XdropScratch::x_room`; `LOSAT_X_DPWINDOW` until its fold on 2026-11-03). Evidence: #208, bench run 38590719673 on ubuntu-24.04-arm, 1 thread
  x0.867-0.974 on the cases with X-drop DP, x0.994-1.004 without, 4 threads x0.902-0.979, equal
  output hashes. Platform checks hash `=0` on the Linux and macOS arm64 runners (mode `nodpneon2`);
  the mode `dpneon2` was equal to the default on both arm64 runners in every run since 2026-10-15.
- GREEDYFAST (graduated 2026-10-22; no variable, no `LOSAT_X_GREEDYSHADOW`, no `X_GREEDY_TEST_MODE`
  hook; always on) megablast greedy alignment, one distance in passes over blocks of 256 cells (three; two
  with `LOSAT_X_GREEDYROWFUSE`), match extension 8 bases at a time, on an unpacked subject (`x_greedy_row` in
  `blastn/alignment/greedy.rs`).
  `x_greedy_row` runs every traceback call and the score-only calls the fused loop (GREEDYFUSE) declines;
  the ported distance loop stays only for lengths that do not fit the slices (no production call passes
  them). The greedy functions take an unpacked subject only; the packed-subject scans (`rem != 4`) were
  deleted at graduation.
- GREEDYPRELIM (graduated 2026-10-22; no variable, no `LOSAT_X_GREEDYPRELIMSHADOW`, no counters;
  always on) the preliminary (score-only) megablast greedy alignment reads a one-byte-per-base copy
  of the packed ncbi2na subject (the NCBI-resolved codes) with `compressed_subject = false` instead
  of the packed bytes: the same comparisons, bounds and results
  (`algorithm/blastn/alignment/x_greedy_prelim.rs`), with the fast rows. Memory: one byte per subject
  base while the subject is searched (made on the first chunk with ungapped hits, shared by its chunks
  and threads). A score-only greedy call always runs on the copy: the packed score-only call
  (`greedy_gapped_alignment_score_only`, `compressed_subject = true`), its re-export and the unit test that
  compared the two forms were deleted at graduation (D2 review; nothing the default runs reached them).
- GREEDYFUSE (graduated 2026-10-22, in the set since 2026-10-14; no variable, no
  `LOSAT_X_GREEDYFUSESHADOW`; always on) the score-only megablast greedy alignment on an unpacked
  subject (the preliminary stage): the whole
  loop over distances of `BLAST_GreedyAlign` in one function, one pass over the diagonals of a
  distance, eight bases per slide step, the same cells of the two rolling rows and of `max_score`
  written in the C order (`algorithm/blastn/alignment/x_greedy_fused.rs`, exactness argument in
  its module doc). It replaces the per-distance `x_greedy_row` there; a traceback call (an edit block)
  and a call it declines run `x_greedy_row`, and the affine alignment keeps its own path. x86_64 with
  AVX2/BMI runs a build with `tzcnt`/`lzcnt`, other CPUs and targets the plain build of the same code. The
  unit tests compare it with `x_greedy_row` (a call with an edit block) and the two builds with each other.
- COMPFAST, NEWTONEXACT (graduated 2026-10-22; no variables, no `LOSAT_X_COMPSHADOW`, no
  `LOSAT_X_NEWTONEXACTSHADOW`) composition adjustment (Newton). COMPFAST: the loops of the Newton
  iteration reordered with the same element operations in the same order (`step_bound`,
  `ScaledSymmetricProductA`, `MultiplyByA`, `MultiplyByAtranspose`, the divisions of `Dinv`, the
  column-major Cholesky factor and forward solve). NEWTONEXACT: the iteration with fixed-size storage, a
  structured right-looking column Cholesky and AVX2, same element operations
  (`core/composition_adjustment/x_newton_exact.rs`). Both always run. The line-by-line ports stay where
  the default still takes them: `optimize_target_frequencies_reference` for a problem without the
  relative-entropy constraint (`desired_re <= 0`: the unconstrained rule, or a relative entropy that could not be computed). `optimize_target_frequencies` asserts
  that the alphabet size is 20, as NCBI's only caller passes `COMPO_NUM_TRUE_AA`, so the ports for a larger
  vector or matrix (`step_bound_reference`, `scaled_symmetric_product_a_reference`, `factor_ltriang_pos_def`,
  `solve_ltriang_pos_def`) were deleted. The original-order
  `MultiplyByA` / `MultiplyByAtranspose` loops and the bitwise shadow comparisons were deleted. The unit tests
  compare the exact module and the lanes with the port bitwise. `LOSAT_X_NEWTONEXACT_LEVEL=0|2` (scalar | try
  AVX-512) and `LOSAT_X_NEWTONEXACT_PROF=1` (diagnostic build; cycle counters per phase) are separate variables and stay.
- NEWTONLANES, NEWTONLANES8 (graduated 2026-10-22; no variables, no `LOSAT_X_NEWTONLANESSHADOW`; class
  conditional / platform, the names stay in `GRADUATED` as the keys of `x_reach!`) Newton problems of the
  composition adjustment solved ahead, four problems side by side (one per AVX2 lane, each lane with the operations of
  `x_newton_exact`; `core/composition_adjustment/x_newton_lanes.rs`): blastp, and psiblast's first round, the first
  adjustment of the next 16 matches of a query (serial and query-parallel redo; the single-query match-parallel redo
  solves none), tblastn the adjustments of the coming windows of a match (at least 64 problems at a time, fewer where
  the match has no more; the window ranges, translation + SEG, computed ahead are handed to the redo loop). A call
  uses a stored result only when its input (q, row and column probabilities, relative entropy) has the same bits;
  otherwise the exact module runs. NEWTONLANES8 (aarch64 only; in the strict set from 2026-10-15 to
  2026-10-22): batches of five or more problems use eight lanes (`F8`, four 128-bit NEON operations per
  value); once the queue is empty and at most four lanes hold a problem, those problems move to four lanes
  (bit copies of the values kept between rounds) and finish there. Each problem keeps its operation
  sequence, so the results are the same bits (`x_newton_lanes.rs`, module header). On other targets the
  lanes stay four wide: on x86-64 the two 256-bit operations per value gained nothing (0 to 3 % slower on
  blastp / tblastn), and Wasm is not measured. Measured 2026-10-15 on the GitHub runners, bench5's
  blastp_wssv / tblastn_small at one thread, wall relative to four lanes: Linux arm64 (Neoverse-N2)
  0.981 / 0.959, macOS arm64 0.974 / 0.893 (macOS rounds are noisy); on Neoverse-N2 no lanes gave
  0.967 / 0.941. With `LOSAT_X_STATS=1` it prints
  `[X_STATS] NEWTONLANES prefetched= hits= misses= unused= ...` and, on aarch64,
  `[X_STATS] NEWTONLANES8 batches8= rounds8= tail_rounds=` (rounds on eight lanes and after the move; no
  `xstats` feature needed). Strict-set candidate (S-F, round 5).
- SEGFAST, SEGMEMO (graduated 2026-10-22; no variable, no `LOSAT_X_SEGSHADOW`) SEG window as a residue
  histogram updated in O(1), entropy memoised per state vector. Always run (`SegMasker::mask_sequence`)
  for a window of at most 15 letters and the 20-letter alphabet (`x_fast_applies`); other settings run
  `mask_sequence_reference`, the port of `s_SegSeq`, and a segment of more than 127 letters is trimmed by
  the port of `s_Trim`. The memo falls back to the port of `s_Entropy` for a state vector that does not
  pack (more than 15 letters). The unit tests compare the histogram path with the port on random sequences.
- SEGTRIMMEMO (graduated 2026-10-26, in the set from 2026-10-19; no variable; always on for the maskers that
  ask for it; the trim without the memo went with the variable) (speed) SEG's trim of a candidate segment (the
  port of `s_Trim`: about L^2 / 2 evaluations of `s_GetProb` for a segment of L letters up to
  maxtrim + 1 = 51, about 1,275 for longer ones) is kept by the segment's letters and
  `maxtrim`, and a segment with the same letters takes the stored offsets instead of being trimmed
  again (`utils/x_seg_trim_memo.rs`; the histogram SEG path). The offsets are a function of those letters,
  `maxtrim` and the fixed 20-letter alphabet; the whole slice is compared, the hash only picks the
  slot. Only the maskers that repeat segments use it (`SegMasker::x_with_trim_memo`): TBLASTN's
  redo windows (a window around every alignment, so a low-complexity stretch of the subject is
  trimmed once per query whose window covers it: AP027131 x AP027133 118,765 trims of 12,584
  distinct segments, 89 % of the trim work repeated) and BLASTX's query SEG (the chunks of a split
  query repeat the whole query's segments: 51 % of the trim work). TBLASTX d04 would repeat 2 %, and
  the other maskers keep no table. Until 2026-11-15 a thread kept at most 32,768 segments and 1 MiB
  of letters (table up to 768 KiB), then cleared the table; segments over 127 letters are not kept
  (line C, v4-C DECISIONS 31-34). Since 2026-11-15 all threads share one table behind one lock, with
  the same bounds, so a segment one thread trimmed is not trimmed again by another (line EB s23-s24;
  workstation 16 threads, 8 rounds, against the dev commit it merged: TBLASTN AP027131 x AP027133
  0.954-0.964 of the time, BLASTX 0.968-0.980, peak memory 0.960-0.990; one thread unchanged).
  Workstation, one core or eight, 8 rounds (2026-10-19): TBLASTN AP027131 x AP027133 n1 0.924 of
  the time (pairs 0.921-0.926), n8 0.971; BLASTX AP027131 x AP027133 n1 0.927, n8 0.985 (memo on
  every masker, e91c8864); with the two maskers of this version (cc7306b2, load 12-45) n1 0.932 /
  0.935. WSSV x PajaWSV, OrthoFinder q0 x Species6 n8 and TBLASTX d04 do not use it. Max RSS +1 to
  +4 MiB (BLASTX n8 68 MiB; NCBI n1 88 MiB). At eight threads the repeats fall on other threads'
  tables, hence the smaller gain.
- SUMPMEMO (graduated 2026-10-27, in the set from 2026-10-23; no variable; always on) (BLASTX, TBLASTN and
  TBLASTX, the sum P-value of linked HSPs; speed) `blast_sum_p` (the port of
  `s_BlastSumP`, `stats/sum_statistics.rs`) keeps per thread the arguments (`r` and the bits of `s`) and values of its
  last two calls of `blast_sum_p_calc` (the port of `s_BlastSumPCalc`: for r > 4, a Romberg integral of a Romberg
  integral, hundreds of `exp` and `log` per call) and returns the stored value for the same arguments. The value is a
  function of `r` and `s` alone. TBLASTX's linking asks for the sums of the best chain of each ordering method in every
  round (`link_hsps.c:901-953`), and the chain that was not chosen is asked for again in the next round: AP027131 x
  AP027133 (genetic code 4) at one thread calls `blast_sum_p_calc` 59,452 times, 56,780 of them with the arguments of
  one of the two calls before (the same chain up to 296 times in a row), MelaMJNV x PemoMJNVA 16,121 and 14,796. BLASTX
  and TBLASTN of AP027131 x AP027133 do not reach `blast_sum_p_calc`. Workstation, one core, the same binary with
  `=0` and without, 8 rounds in alternating order (2026-10-23, outputs identical in every run): TBLASTX AP027131 x
  AP027133 x0.942 of the time (cycles x0.946, instructions x0.943), MelaMJNV x PemoMJNVA x0.950 (cycles x0.945);
  eight threads (eight cores, siblings idle) x0.923 and x0.965 (cycles x0.944 and x0.946). LOSAT Web (Node, serial
  reactor, 8 rounds in one process against dev 32a63700): the whole search x0.945 and x0.946 of the cycles, the sum
  P-value stage x0.09 and x0.15.
- DISPTABLE (graduated 2026-10-27, in the set from the pull request that added it, 2026-10-24; no variable; always
  on; the scan of each codon stays as the reference of the unit test) (TBLASTX and TBLASTN, the displayed residues;
  speed) `display_residue` (`tblastx/report.rs`) reads a
  codon's displayed residue from a table of the 4,096 codons of 4-bit codes, made once per genetic code at its first
  use (`display_table`, each entry `display_codon` of its codon; `GeneticCode::display_slot`), and the bases' codes
  from two 256-byte tables (plus strand and complement). NCBI's display does the same (`CTrans_table`: `sm_BaseToIdx`
  and `m_AminoAcid`, `Genetic_code_table.cpp`). Before, each base's code was found among the IUPAC letters and each
  codon translated by the nested loops of `display_codon`. The residues are the same (unit test
  `display_table_gives_the_residues_of_the_scan` over every byte, codon and code). TBLASTX translates the displayed
  rows again for the identities of every HSP, the outfmt 0 rows and LOSAT Web's hit records; TBLASTN for its subject
  rows. The table of a code is filled once per process (4,096 calls of `display_codon`). Workstation, the same binary
  with `=0` and without, 8 rounds in alternating order (2026-10-24, outputs identical in every run): TBLASTX
  AP027131 x AP027133 (genetic code 4) with outfmt 0 at one thread x0.979 of the time (cycles x0.980, instructions
  x0.987), MelaMJNV x PemoMJNVA x0.957 (cycles x0.960); with outfmt 6 (the identities only) x0.991 and x0.982;
  eight threads (eight cores, siblings idle) with outfmt 0 x0.994 and x0.971 (cycles x0.982 and x0.965). LOSAT Web
  (Node, serial reactor, 8 rounds in one process, the same reactor with `=0`): the whole search x0.984 and x0.967
  of the cycles, the report stage x0.63 and x0.46. TBLASTN was not timed.
- DUSTFAST, DUSTRING (graduated 2026-10-22; no variables, no `LOSAT_X_DUSTSHADOW`) DUST perfect-interval
  list built in one merge, window kept in a ring buffer. Always run: `find_perfect` is the
  merge (the literal `std::list` port was deleted), and `DustMasker::mask_range` uses a ring buffer (the
  window is at most 64, `DustParams::new`; DUSTREG below). `DustMasker::mask_range_reference`, the port of
  `CSymDustMasker::operator()`, is test code (`utils/dust_tests.rs`): the unit test compares the ring buffer
  with it on random sequences.
- DUSTREG (graduated 2027-01-01; no variable, no previous path): DUST's loop (BLASTN's query masking, `dustmasker`, the
  sdust step of `windowmasker`) keeps the window's scalars in registers and its triplets in a ring written twice
  (`utils/x_dust_regs.rs` `DustMasker::x_mask_range_regs`).
- KARLINFAST (graduated 2026-10-22; no variable) Karlin K convolution in eight lanes (same per-lane
  order). Always run where `first == 0` and eight positions remain; the scalar loop runs for `first != 0`
  and for the remaining positions. The unit test that compared the lanes with the scalar-only run went
  with the variable.
- ERFMEMO (graduated 2026-10-22; no variable) Spouge ErfC memoised per thread by the argument's bits;
  always on, `erf_impl_ncbi` computes the missing values.
- ERFABSORB (graduated 2026-10-26, in the set from 2026-10-19; no variable; always on) (speed) Spouge ErfC returns 2.0 for an
  argument below -6 without evaluating ErfImpl. The reference computes `2.0 - ErfImpl(-z, TRUE)`
  there, and ErfImpl of 6 or more is below 2.2e-17 (a fifth of 2^-53; the bound is argued at
  `erfc_ncbi` in `stats/spouge.rs`), so the difference rounds to 2.0. The unit test
  `x_erfc_below_minus_six_is_two_and_the_switched_function_has_the_reference_bits` checks the
  reference on a grid, on random arguments and on the doubles next to -6.
  ErfImpl's long-double `expl` (double-double, 40 series terms and nine squarings) costs about
  5,000 cycles a call; on WSSV x PajaWSV (blastp, one thread) 13,046 of the 18,964 calls that
  reached it had an argument below -6 (line C, v4-C DECISIONS 25). Workstation, one core, 8
  rounds (2026-10-19): WSSV x PajaWSV n1 0.969 of the time with this switch alone (0.943 with
  BPCOMPOREUSE as well, n8 0.958), tblastn AP027131 x AP027133 0.994, blastx
  AP027131 x AP027133 0.987, OrthoFinder q0 x Species6 n8 0.995 and n1 1.00 (both switches).
- DEKKER (graduated 2026-10-22; no variable; platform: wasm32 only) ErfC product error by Dekker's
  product instead of `fma` (`stats/spouge.rs` `x_product_error`), where the product and the
  factors are in range (2^-900 < |product| < 2^900, |a|, |b| < 2^900); other targets and values
  out of range keep `mul_add`.
- CODONFAST (graduated 2026-10-22; no variable) an unambiguous codon translated by one table read; a
  codon with an ambiguity code still runs the port of `s_CodonToAA`'s loops (`GeneticCode::get`).
- PURGEFAST (graduated 2026-10-22; no variable; always on) blastn common-endpoint purge without
  shifting the array per removal (`filtering/purge_endpoints.rs`). The NCBI-literal shifting loops
  of both passes went; the survivors and the removed entries land in the slots the C shifts would
  leave them in.
- ITREEFAST (graduated 2026-10-22; no variable, no `LOSAT_X_ITREESHADOW`, no `X_ITREE_TEST_MODE`
  hook; always on) blastn interval tree with side indexes (grid, endpoint bitmaps) that
  answer "none contained" / "no such endpoint" without walking the tree. The tree walk stays: it
  answers while tracing is on (`LOSAT_DEBUG_*`, the index may name another container) and where
  the index was dropped (an HSP the index does not describe, or a size limit).
- CTXFAST (graduated 2026-10-22; no variable, no `LOSAT_X_CTXSHADOW`; always on) blastn
  query-offset-to-context lookup by binary search over the runs of the contexts instead of a
  per-base table. The per-base table (`direct_map`) stays for overlapping runs.
- CTXO1 (graduated 2026-10-27, in the set from 2026-10-19; no variable; always on, and the binary search
  over the runs still answers where the layout does not allow the form) (blastn, speed) the
  context of a lookup hit's query offset in constant time (`blastn/blast_engine/x_ctx_o1.rs`, argument
  in its header): where every context has the same length `L`, `offset / (L + 1)` by a multiplication
  (NCBI's `BSearchContextInfo` shortcut), else one `u32` per block of `2^k` offsets (the context at the
  block's start and the place of the block's sentinel), with `k` the largest value at which at most one
  block in 256 holds two sentinels; those few blocks keep the binary search. The answer is the per-base
  table's at every offset. The binary search reads up to 16 entries of 24 bytes per context for each
  lookup hit (R8: 52 % of the cycles of blastn-short with 30,000 queries, 318 cycles a hit). The block
  table takes 4 bytes per `2^k` query letters (375 KB for 30,000 queries of 18 to 30 letters, 2.8 MB for
  both strands of 31,168 cDNAs of 30 to 71,382 letters); it is not built above 64 MiB, nor where the
  contexts are not laid out one after another with one sentinel, and the binary search answers.
  `LOSAT_X_CTXO1FORM=blocks` (tuning, not in the strict set) builds the block table where the lengths
  are equal. The binary search of the crowded blocks is covered by a unit test.
  Measured (workstation, Xeon 6338, booked cores of one node, alternating order, medians, every report
  identical; base = the binary before): blastn-short of 30,000 queries of 24 letters against 3 Mb of
  D. melanogaster 2L at one thread 57.15 -> 29.98 s (x0.525; NCBI `-db` 28.87 s; the block table instead
  of the division x0.571), of lengths 18 to 30 57.36 -> 33.74 s (x0.588; NCBI 48.81 s); dc-megablast of
  31,168 cDNAs against the same subject x0.822 at one thread, x0.939 at 16; blastn of the same x0.949
  / x0.960; max RSS unchanged. `=0` x1.000-1.005 of the binary before (1.6 % more instructions on
  blastn-short: the binary search moved out of line behind the check for this form).
- `LOSAT_X_BNPVONCE=1` (BLASTN, the serial scan and the strip scan of a contiguous table laid out as packed CSR
  of 4^11 cells or fewer, speed; in the strict set from the pull request that added it, 2026-10-31
  (perf/abr-pv-once); `=0` tests the presence vector first) tests each word once, in the head's presence bits
  (`x_bn_pv_once`). The head has one bit per cell; the presence vector's bit stands for four cells of 4^11, so at the
  15 % of filled cells of ABRicate's form it is set for about half of the words, which then test again. A larger head
  (megablast's 4^12 cells, 4 MiB of bits) keeps the presence vector in front. Evidence (ws, one core of node 0, eight rounds, against the
  previous `dev` in the same run): ABRicate's ncbi DB x its assembly x0.950, Sakai draft 200 contigs x the same DB x0.973,
  ECTyper x0.979, Easyfig ex2a x0.996; megablast instructions x1.00000; the same reports, the same memory.
  While `LOSAT_X_BNSCANTILE` is on, the serial scan takes neither of its forms (that switch's scan tests the head's bits
  of any size), so it acts in the strip scan of `LOSAT_X_PAIRPAR` (`x_pair_seed`) only, and in the serial scan with
  `LOSAT_X_BNSCANTILE=0`.
- `LOSAT_X_BNSCANTILE=1` (BLASTN, the serial scan of a contiguous table laid out as packed CSR (`LOSAT_X_BNCSRPACK`),
  any size of its head: lut 9-11 and megablast's 4^12 cells, speed; in the strict set from the pull request that added
  it, 2026-12-25 (ldb-scantile); `=0` runs the scans of `LOSAT_X_BNPVONCE`) tests each word in the head's presence bits
  with one branch per tile of 64 words (`two_stage_scan::x_scan_tiled`). The words of a scan range are known before its
  scan, so a tile is a counted loop of its own instead of the scanner with a closure: it reads each word and takes its bit
  into the tile's mask (`XTileReads::bits`; four steps are whole bytes, so four byte offsets and four factors, made once per
  range, place every word of it), and the words of the set bits then go to the head's ring out of line in the scan's order
  (`XTileHits::hand_on`, which computes their positions and reads their letters again; `XRing::push`, the word ranked
  there once, as before). Cause removed: each step
  branched on a bit read from 4 MiB of bits at random (megablast's head), a read that misses the cache, and the branch is
  unpredictable where about half the steps find a filled cell, so each misprediction threw away the reads of the words
  after it and the scan waited for the reads one by one (the two loads of the bits stood for 22 % of the cycles of a
  megablast search of a large database). The loop computes no position and tests no range end per word, so a table
  with few filled cells, whose branch predicts well, does not pay for the form either. The presence vector is not read in this
  form: its bit is set for every non-empty cell, so it keeps no other word. The words, their order, runs and every value
  are the same. The strip scan of `LOSAT_X_PAIRPAR` keeps its loop. Evidence: the tables of the pull request that added it.
- BNRANKONCE (merged into `LOSAT_X_BNCSR` with #2294; no variable: a run ignores `LOSAT_X_BNRANKONCE`, and
  `LOSAT_X_BNCSR=0`, the chains, is the other side) (BLASTN, the serial scan and the strip scan of a contiguous table
  laid out as CSR, either head (`LOSAT_X_BNCSR`, `LOSAT_X_MBCSR`, `LOSAT_X_BNCSRPACK`), speed; in the strict set from
  the pull request that added it, 2026-11-16 (perf/dt13-rank), until the merge; its `=0` read each word's run again
  from its cell, a form that was deleted with the variable: it had no rule of its own) takes each word's run from the head
  element that the scans' ring hands over with it (`x_dc_csr::XRing::push` and `flush`, `XHead::run_at`): the rank of a
  packed head's word, which the ring computed where the word entered it (to prefetch the word's offsets), or the cell of
  a head of one element per cell. Cause removed: the scans' `emit` read the run through `XHead::run(cell)`, which ranked
  a packed head's word a second time (its presence bit tested and the bits below it counted again; a dozen instructions
  on the default x86-64 target, `LOSAT_X_BNPOPCNT`). The words, their runs and order and every value are the same; a
  head of one element per cell does the same work in either form. Evidence (ws, base dev d9527a7da; every report the
  same): time on one core of node 1 (timed lease, both arms alternating, warm-up + 8 rounds, medians) MOB-suite x0.974,
  BlobToolKit x0.974, mlst `example.fna` / `messy.fa` x0.975 / x0.974 (`novel.fa` 0.15 s in both), ABRicate's ncbi /
  resfinder x0.983 / x0.982, ECTyper x0.993, Easyfig ex2a x0.990, the same max RSS; cycles (perf stat, node 0, 5 runs)
  x0.960-0.989 and instructions x0.982-0.992 on the same cases; callgrind of mlst's `example.fna` 3.131 G -> 3.094 G.
- `LOSAT_X_BNPOPCNT=1` (BLASTN, the packed CSR heads of `LOSAT_X_BNCSRPACK` on x86-64 CPUs with `popcnt`, speed; in
  the strict set from the pull request that added it, 2026-11-16 (perf/dt13-popcnt); `=0` counts with `count_ones`)
  counts the presence bits of a packed head with x86-64's `popcnt` instruction: the rank of a word in the scans and the
  place passes (`x_dc_csr::x_rank`), and the presence and sum passes of the table's build (`x_presence8`,
  `x_sum_packed`). `x_dc_csr::XPop` reads the CPU (`is_x86_feature_detected!`) and the switch once and is carried by
  value into those loops; the instruction is inline `asm!` on one register (in and out, so it waits on no other
  register's last writer). Cause removed: the default x86-64 target has no `popcnt`, so `count_ones` was a dozen
  instructions there (on aarch64 and in Wasm it is the target's own count, and the form is unchanged). Every count,
  rank and report is the same. `LOSAT_TIMING`'s `[TIMING] x_bn_csr:` line ends `popcnt=1` when the instruction ran.
  Evidence (ws, Xeon 6338; every report the same): time on one core of node 1 (timed lease, warm-up + 8 rounds, arms
  alternating, medians) against `LOSAT_X_BNRANKONCE` alone (dev 889212747 + #1218): mlst `example.fna` / `messy.fa`
  x0.947 / x0.944 (`novel.fa` 0.14 s in both), BlobToolKit x0.974, Easyfig ex2a x0.988, ABRicate's resfinder / ncbi
  x0.989 / x0.992, MOB-suite x0.990, ECTyper x0.994, the same max RSS; with #1218 against that dev mlst x0.919-0.966,
  BlobToolKit x0.951, MOB-suite x0.966, ABRicate x0.974-0.975. Callgrind of mlst's `example.fna` 3.094 G -> 2.950 G
  (the table build's place pass 549 M -> 442 M with the instruction alone).
- BNUNGAPCOUNT (graduated 2026-10-27, in the set from 2026-10-22; no variable; always on; the ported loops
  stay as the unit test's reference) (blastn, speed) the exact ungapped extension
  (`s_NuclUngappedExtendExact`: blastn-short and other word sizes below 11, and the exact pass after the
  approximate one reaches the reduced cutoff) with the step count of each direction worked out first:
  `min(q_off, s_off)` to the left, `min(q_avail, s_avail)` to the right, the C loop conditions on
  `(s, base)` written as those counts (`blastn/x_ungap_count.rs`, argument in its header). The same
  steps, tests and results; the ported loops also tested the query offset against both ends (never true
  within the counts) and bounds-checked the matrix cell, and their two-part loop condition on `(s, base)`
  cost 0.8 branch misses a call more than the counts (premise probe on bs24: NCBI's loop shape without the
  extra tests kept the misses, the counted loops dropped them).
  R8 (`LOSAT_X_CTXFAST` / `CTXO1` era): 167 cycles, 574 instructions and 3.10 branch misses a call
  against NCBI's 135 / 497 / 2.56.
  Measured 2026-10-22 on the workstation (node 1, one pinned core, HT sibling idle, warmed 3 s; 3 rounds,
  the arm order reversed every other round; `perf stat` cycles against the binary before, `dev`
  249c7454; outputs identical in every arm): blastn-short of 30,000 queries of 24 letters against
  dmel_dna_3M x0.916 (30.00 -> 27.50 s), of 18 to 30 letters x0.920 (33.63 -> 30.96 s): 9 % fewer
  instructions and 18 % fewer branch misses, about 36 cycles and 96 instructions less a call over R8's
  220 M calls; blastn and dc-megablast of 31,168 dmel cDNAs against the same subject x0.995 / x1.000,
  megablast Sakai x MG1655 x0.997; max RSS unchanged. `=0` x1.008-1.010 on blastn-short (8 more
  instructions a call: the mode check now inlined in front of the ported loops, which were already a
  call of their own), x0.999-1.003 on the others.
- LUTARENA (graduated 2026-10-22; no variable; always on) protein lookup-table chains carved from one
  arena per table (`tblastx/lookup/backbone.rs`, all four protein programs); the `Vec` chain went.
- MBDELAY, MBBATCH (graduated 2026-10-22; no variables; class platform, the names stay in
  `GRADUATED` for the reach table) megablast lookup construction touches (prefetches) hash cells
  ahead; same update order. The rule is the CPU: x86_64 and aarch64 (since perf/spd-arm-hints) prefetch each word's cell and apply the
  update 16 words later (`MBDELAY`); every other target collects batches of 64 words, reads their
  cells in one loop, then applies the updates (`MBBATCH`, built-in 64, `X_MB_BATCH`). Both run in
  `x_fill_mb_queued` (`blastn/lookup.rs`), which one-thread builds reach only with `LOSAT_X_MBFILL=0` or database word
  counts (`LOSAT_X_MBFILL`'s loop over runs has the same two queues and fills the table on every
  target); the unqueued loop of `build_mb_lookup` went, as nothing
  reaches it any more (PAIRPAR's pool fill, when it takes the build, comes first).
- ENVCACHE (graduated 2026-10-22; no variable) blastn debug variables (`LOSAT_DEBUG_COORDS`,
  `LOSAT_DEBUG_COORDS_START`) read once per process instead of per extension (`utils/xenv.rs`).
- BXLAZYCTX (graduated 2026-10-22; no variable; always on) blastx seed context lookup made after the diagonal
  test, as NCBI does (`blastx/seed.rs` `word_finder`, `blastx/x_seed_scan.rs`).
- BXLEAN (graduated 2026-10-22; no variable; always on) does not build records nobody reads (candidate copies
  when the observer is passive, `x_passive`); no tree or DP space for a (chunk, subject) without initial HSPs. The tblastn search never collects the
  test-only comparison events (the serial preliminary stage that collects them runs in unit tests
  only); this has no switch.
- BXLUT (graduated 2026-10-22; no variable, no `LOSAT_X_BXLUTSHADOW`; always on) blastx lookup table filled in
  place from per-cell counts (same append order as `s_AddNeighboringWords` and `BlastAaLookupFinalize`),
  neighbour-word lists memoised per thread (`tblastx/lookup/x_lut_direct.rs`). The chain builder
  (`build_lookup_from_prepared`) stays for diagnostics mode, a backbone index wider than 16 bits, and the
  tblastx and blastp tables that still choose between the two builders; the shadow and its
  `[X_SHADOW] BXLUT` line went (the unit tests still compare the two builders field by field).
- BXSCAN (graduated 2026-10-22; no variable, no `LOSAT_X_BXSCANSHADOW`; always on) blastx seed loop reads the
  scanner's per-thread offset-pair buffer in place instead of a fresh buffer and a copy per subject
  (`blastx/x_seed_scan.rs`); not in the diagnostic stages, where the reference `word_finder` runs (BLASTX has
  no bucketed order: its seed loop is the scan-order one). The shadow and its `[X_SHADOW] BXSCAN` and
  `[X_SHADOW] BXHITBF` lines went; the unit tests still compare the direct loop with `word_finder`.
- SEEDBUCKET (graduated 2026-10-22; no variable, no `LOSAT_X_SEEDBUCKETSHADOW`; class conditional,
  the name stays in `GRADUATED` for the reach table; it was in the strict set since 2026-10-12)
  TBLASTX two-hit stage: hits buffered per diagonal range and processed range by range, HSPs
  restored to scan order (`tblastx/x_seed_bucket.rs`). The rule stays: only for diagonal tables of
  at least `LOSAT_X_SEEDBUCKET_MIN_CELLS` cells (default 2^21) and never in a traced or debugged
  run; the fallback is the scan-order loop (`scan_chunk_plain`). It acts only where the PAIRPAR unit
  path leaves a batch to the scan loop. Tuning (variables that stay): `LOSAT_X_SEEDBUCKET_MIN_CELLS`,
  `LOSAT_X_SEEDBUCKET_CELLS` (cells per bucket), `LOSAT_X_SEEDBUCKET_BUDGET` (hits per flush;
  values above 2^31 are read as 2^31, and memory, 12 bytes per hit reserved up front, limits a
  real setting long before that). A test that needs the bucketed order on a small input sets
  `LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS=1` (a gate of the unit path, which sends the batch to the scan
  loop) and `LOSAT_X_SEEDBUCKET_MIN_CELLS=0`, and checks `[X_STATS] PAIRPAR units=0`. With `LOSAT_X_STATS=1` the line
  `[X_STATS] SEEDBUCKET bucketed_scans=... flushes=...` tells how many scans ran in the bucketed
  order (`LOSAT/tests/tblastx_seed_bucket.rs` uses it). The shadow (HSP lists and the whole
  diagonal table compared with the scan-order loop on every chunk) went with the variable. BLASTX
  keeps the scan-order loop: an opt-in
  bucketed order for BLASTX (blastx_ap 8.4 -> 8.7 s, no gain measured) and its shadow were
  removed, and SEEDBUCKET acts on TBLASTX only.

Rebuilding less:

- SEGSHARE (graduated 2026-10-22; no variable, no `LOSAT_X_SEGSHARESHADOW`; conditional: the
  query-parallel redo and the windows of `x_redo_par`, 2+ threads) blastp: the subject SEG masks
  shared by the whole search, as in the one-thread path. The one-thread loop keeps one cache for
  the search; the match-parallel redo makes one per match (`BlastpKappaSubjectRangeCache::new`).
- BPCOMPOREUSE (graduated 2026-10-26, in the set since 2026-10-19; no variable; always on) (blastp, speed) an
  entry of the subject SEG
  cache also keeps the amino-acid composition of its masked bytes, read once when the entry is
  made, and the composition-based redo and its Newton prefetch take it instead of reading the
  same bytes again for every query (`read_aa_composition` on the same bytes gives the same
  bits). A range SEG does not mask (near-identical or not biased) is read as before; a masked
  range whose window the redo skips has its composition read once anyway. The unit test
  `x_masked_subject_range_carries_the_composition_of_its_bytes` checks the stored composition against a
  fresh read. On WSSV x PajaWSV (one
  thread) the subject composition was read 9,434 times from 86 different byte strings, all of them
  cache entries (line C, v4-C DECISIONS 25). Each entry holds a pointer and, when the switch is
  on, 232 bytes on the heap. Workstation, one core, 8 rounds (2026-10-19): WSSV x PajaWSV n1 0.978
  of the time with this switch alone (0.943 with ERFABSORB as well); max RSS unchanged.
- TBNQSIDE (graduated 2026-10-22; no variable; always on) tblastn: query SEG and lookup table
  once per query set (`XQuerySide`); the per-subject build is gone.
- TBNSSIDE (graduated 2026-10-22; no variable; conditional: its rule stays) tblastn: subject
  six-frame translations once per search of four or more
  query batches (20,000 query residues per batch), up to 256 MiB of translated residues
  (`XSubjectSide::KEEP_FROM_BATCHES`, `KEEP_LIMIT`; whether a plan is kept is decided from the
  subject's length by the first batch that reaches it, `XSubjectSide::keeps`, and a plan that is
  not kept is made per use as the plans of a search without a side are: since 2026-10-28 without
  residues when they do not fit the 1.5 MiB buffer a thread keeps, `TBNUNITXLATE`). The batches go to
  `x_search_batches` at any thread count. A
  search of one to three batches keeps none and translates a subject again for each batch, as
  NCBI does (`blast_engine.c:627-631`): one batch has no later reader, and two or three give
  the time the kept translations would save for their memory. Timed with two and three batches
  at 4 and 8 threads, with other work on the machine: on 28,036 16S subjects (40.6 Mb) the
  search without them has 115 MiB less (max RSS 218-226 -> 103-113 MiB) and takes a median of
  1.03-1.11 of the time, on one 606 kb genome the same memory and 1.05-1.08 of the time
  (0.01-0.06 s). Four batches at 8 threads gave 1.06 on the 16S set, so the saving does not
  start at four batches: the number is where the memory is preferred to it. Side by side
  (the rule of `TBNBATCH`) needed the kept translations, so two or three batches with at least
  one batch per thread are searched one after another instead of side by side: 1.02-1.07 of the
  time on the 16S set and 1.12-1.24 on the genome (0.04-0.09 s) with one batch per thread,
  0.75-0.86 with three batches on two threads. Since `TBNKEEPFEW` (2026-10-19) a search of four
  or more batches keeps the translations only when they hold no more than the threads have in
  flight; the batches are laid out as before (the layout reads the number of batches, not the
  kept translations).
- `LOSAT_X_TBNBATCHRULE=1` tblastn, where query batches are searched side by side (speed; in the
  strict set since 2026-10-16, on by default, `=0` turns it off; `tblastn/stage_d_pipeline.rs`
  `x_batches_side_by_side`): which query batches go side by side. With `=0`
  every batch goes side by side once there is one batch per thread. By default, only the batches of the
  full waves (a multiple of the threads) go side by side and the others one after another with the pool inside each, and
  only when the subjects hold at most 24 Mb or there are fewer than two subjects per thread
  (otherwise every batch one after another). The report does not change (every batch is searched
  as before, the reports keep the batch order). With `LOSAT_WASI_THREADS_DEBUG=1` a line
  `[losat-thread-stage] program=tblastn stage=query_batches batches= threads= side_by_side=
  one_after_another= own_pools=` gives the split (printed whenever the batches are dispatched on a
  pool, with or without the rule; `own_pools` is 0 with `LOSAT_X_TBNOWNPOOLS=0`, without the rule, in
  WebAssembly, and where its conditions below are not met). Timed on the workstation
  (perf-si-20261012 session 17, node 1, one hash per
  case; time of each arm / time of main's side by side): 16S (28,036 records, 40.6 Mb) x 10
  batches at 8 threads 0.68 (13.2 -> 8.9 s), 5 batches at 4 threads 0.69 with
  `LOSAT_X_TBNBATCH=0` (the variable of the rule that graduated 2026-10-22); one 0.6 Mb genome x
  10 batches at 8 threads 0.77 with the rule (8 side
  by side, 2 after), 1.07 with `TBNBATCH=0`; three E. coli genomes (15.7 Mb) x 16 batches at 12
  threads 0.80 with the rule; three fly chromosomes (76.9 Mb) x 16 batches at 16 threads 1.29
  with `TBNBATCH=0` (the rule keeps them side by side), the same bases in 79 pieces 0.95.
  Where all batches are a multiple of the threads and the set is small (0.3-15.7 Mb, one to
  5,000 subjects) side by side took 0.26-0.96 of the time of one after another.
- `LOSAT_X_TBNOWNPOOLS=1` tblastn, with `LOSAT_X_TBNBATCHRULE` (speed;
  in the strict set since 2026-10-17, on by default, `=0` turns it off; `tblastn/stage_d_pipeline.rs`
  `x_batches_on_own_pools`): the query batches `TBNBATCHRULE` leaves one after another (all of
  them when there are fewer batches than threads, else those after the full waves) are searched
  at the same time instead, each on a search pool of its own with its share of the threads
  (`threads / k`, the first `threads % k` one more), after the shared pool has ended. Only with
  fewer than two subjects per thread, and for two to `threads - 1` batches when the subjects
  hold at most 24 Mb (a pool may then have one thread), otherwise two to `threads / 2`. Native
  builds only: in WebAssembly only the main thread can start threads, and each pool is built on
  a thread of its own, so the batches stay one after another there. The report does not change
  (every batch is the same search, the reports keep the batch order; `tests/tblastn_batch_rule.rs`);
  the `query_batches` line above gives `own_pools=`, and one `[losat-thread-pool]` line is printed
  per pool. Timed on the workstation (perf-si-20261012 session 19, node 0, one hash per case,
  outputs equal; time with the switch / main's default): one 4.7 Mb genome (E. coli MG1655) x 16
  batches at 32 threads 0.20 (`-subject`, 3.86 -> 0.79 s) and 0.19 (`-db`), x 10 batches at 32
  threads 0.24, x 5 batches at 32 / 16 / 8 threads 0.27 / 0.45 / 0.97, x 2 batches at 8 threads
  0.89; one 0.6 Mb genome x 16 batches at 32 threads 0.15, x 5 batches at 16 / 8 threads 0.45 /
  0.61; three fly chromosomes (76.9 Mb) x 16 batches at 32 threads 0.81, x 5 batches at 16 threads
  0.89. Left out by the conditions, as measured with all of them on pools of their own: three fly
  chromosomes x 5 batches at 8 threads 1.44 (two pools of one thread), 5,000 16S records (7.7 Mb) x
  5 batches at 8 / 16 threads 1.38 / 1.09, 28,036 16S records x 5 batches at 8 / 16 threads 1.67 /
  0.98, the fly transcriptome x 5 batches at 16 threads 1.16. With `=0`, 16 batches on the 4.7 Mb
  genome at 32 threads took 1.60 (`-subject`) and 2.86 (`-db`) times NCBI BLAST+ 2.17.0 `-db` at 32
  threads (1.59 s).
- `LOSAT_X_TBNPAGES=1` tblastn (memory; in the strict set from the pull request that added it,
  2026-12-25, line SPD-TBN item C5; `=0` turns it off; class conditional (ii): it runs wherever a
  search keeps subject plans, `XSubjectSide::for_batches`: four or more query batches, searched side
  by side or with plans that fit, `TBNKEEPFEW`; `tblastn/search_seed.rs` `x_pages_on`,
  `TranslationPages::for_batches`, `ring_pages`, `read`) keeps the subject plans (the six translated
  frames and their scan ranges) of such a search in a ring of pages of 32 consecutive subjects (page
  `oid / 32` in cell `page % pages`) instead of keeping every subject's plan to the end of the
  search. The structural cause: the store of the whole search holds one plan per subject, about 2
  bytes per base and its records, until the search ends, although query batches searched side by side
  read a subject within a short window of each other.
  The size of the ring (`ring_pages`): the pages that hold 8 MiB of plans of the search's mean
  subject length (`RING_BYTES`; 2 bytes per base and the fixed bytes of a plan), at least 16
  (`PAGE_COUNT`), and never more than one for every 32 subjects. So a search of at most 512
  subjects, or of short subjects whose plans are within the 8 MiB, never evicts a page and keeps
  every plan the store of the whole search keeps. So does a search of any number of subjects whose
  plans are no more than its threads could have in flight (`kept_within_threads`, the existing rule
  of `TBNKEEPFEW`: a genome of a few chromosomes and many short scaffolds at enough threads): there
  the ring has a page for every 32 subjects and uses the memory of the store of the whole search (no
  gain). Where the long sequences are most of the bases evicting would make their plans again in
  every batch and save no peak memory; where they are not (one 10 Mb sequence with 5,000 of 14 kb) it
  would hold less. That rule decides between evicting and keeping all; the three constants size the
  form and choose no path.
  Reading: a reader pins the page of its subject through the subject's length, plan decision,
  translation and scan, and keeps it for its next subject, so it takes the cell's lock and a
  reference only when its subject leaves that page (one subject in 32). It drops the page at the end
  of its loop over a batch's subjects or a flow's chunks (`x_leave_page`). A page that a later one
  replaced in its cell is freed when its last reader drops it and gives its bytes back to the
  search's budget (the live pages share `KEEP_LIMIT`, 256 MiB, as the store of the whole search
  does). A reader whose page was replaced builds the rest of that page's plans into it, and a batch
  that comes to such a page while it is still read puts it back in its cell (`XPageCell::read`), so
  no plan is held twice and the ring holds no more plans than the store of the whole search. Sharing
  stays advisory: no reader waits for another.
  The plan (`XSubjectPlan`) has one form in every tblastn search, with the switch and with `=0`: the
  six frames of a subject of up to 786 kb (1.5 MiB of residues, `X_JOINED_BYTES`) lie one after
  another in one buffer, as in NCBI's `BLAST_GetAllTranslations`; a longer subject's have a buffer
  each, as every frame had before, those of 1 MiB or more of a packed subject a mapping (glibc) or, in a `-db` search, an
  idle buffer of `utils::x_mapped::X_BYTES`. Beside them is one list of units, of which a masked one
  holds its scan ranges. A plan a search keeps has buffers of its own and dropping it frees them (a
  packed subject's frame of 1 MiB or more goes to `X_BYTES` in a `-db` search); a plan made for one use takes its thread's kept
  buffers (`TBNFRAMEREUSE`).
  Where the ring has fewer pages than the subjects fill, so that it replaces them, the other buffers of
  128 KiB or more of its plans are mapped too (64-bit glibc). From the heap they left holes (2,400
  proteins against 1,030 sequences, 31 of them of 700 kb, `-db`, 4 threads, peak anonymous memory,
  medians of 8 runs of one build, no huge pages: 101 MiB from the heap, 67 MiB mapped). Mapped again
  for every plan they faulted again on every page, so those of a replaced page that no reader holds go
  to the plans of the page that took its cell (`XPageSpares`), each of which grows or shrinks the one
  nearest in size in place (`mremap`). Where none waits, the pages of a new buffer are not cleared twice and,
  from Linux 5.14 on, asked for in one call (`utils::x_mapped::x_fill_new`). The waiting buffers and
  the new page's plans are together never more bytes than the replaced page's plans or the new page's
  own, and what still waits when a reader leaves the new page is freed. A frame of 1 MiB or more never waits (lib tests
  `c5_large_buffers_of_page_plans_are_mapped`, `c5_a_plan_takes_the_waiting_buffer_nearest_in_size`,
  `c5_waiting_buffers_and_new_plans_fit_in_the_replaced_page`,
  `c5_a_page_takes_over_the_buffers_of_the_page_it_replaces`).
  Byte identity: every plan is built from the subject in the same way with or without the ring, and
  every residue and both sentinels of each frame are written before the plan is read (lib tests
  `x_buffers_of_a_dropped_plan_make_the_next_plan_for_one_use`,
  `c5_ring_plans_equal_the_plans_without_a_store_with_four_batches_side_by_side`,
  `c5_a_reader_keeps_its_page_when_another_batch_evicts_it`,
  `c5_ring_keeps_what_the_whole_store_keeps_within_512_subjects`,
  `c5_the_ring_keeps_a_genome_of_many_scaffolds_between_batches`,
  `c5_ring_pages_hold_the_ring_bytes_of_short_subjects`; `tests/tblastn_c5_pages.rs`: the reports of
  10,000 subjects of 120 bases, where pages are evicted, of 300 subjects, and of a 287 kb sequence
  with 600 short ones, against the one-thread report and `=0`, with the number of plans made).
  Where the form does not hold: a batch that starts at the first subject again when more subjects
  than the ring's have passed finds the first pages gone and makes their plans again, where the store
  of the whole search kept up to `KEEP_LIMIT` of plans. That is every later round of batches side by
  side, batches of one round further apart than the ring, the batches after the full rounds, searched
  one after another, and `TBNKEEPFEW=0` over subjects whose plans are more than the threads have in
  flight.
- LUTSPLIT (graduated 2026-10-22; no variable; always on) tblastn: build only the half (contexts
  or table) a caller uses (`x_lookup_table_for_profile`, `x_lookup_contexts_for_profile`). The
  contexts-only caller still takes the full `build_ncbi_lookup_for_profile` in diagnostics mode.
- IDEALMEMO (graduated 2026-10-22; no variable) BLOSUM62 ideal Karlin block computed once per process
  (`x_compute_blosum62_ideal_karlin_params` is the memo's source).
- BXSEGMEMO (graduated 2026-10-22; no variable, no `LOSAT_X_BXSEGMEMOSHADOW`; always on) blastx redo stage: the
  subject SEG once per subject instead of once per window (per-thread memo of the last subject, byte-equal
  input; `blastx/x_seg_memo.rs`; the masker runs on a miss). The shadow and its `[X_SHADOW] BXSEGMEMO` line went.
- HSPINPLACE (graduated 2026-10-22, in the set since 2026-10-12; no variable, no `LOSAT_X_HSPINPLACESHADOW`;
  always on) (TBLASTX, memory) the HSP list of a subject is sorted, linked as sub-slices
  and replayed into NCBI's output order without a second whole copy alive (`tblastx/x_hsp_inplace.rs`,
  exactness argument in its header). The index sorts of `sort_ungapped_hits_by_index_replay` (score order,
  link order) move the records inside the list, cycle by cycle, after the index sort; the linking call links
  its groups as sub-slices of the list (LINKSLICES), with the same per-group functions (serially or on the
  pool), and applies the output replay as a permutation in place. A replay that leaves an HSP out or repeats
  one returns the reference's cloned list (`LOSAT_X_STATS=1` counts both:
  `[X_STATS] HSPINPLACE sorts= linkings= hits= groups= replay_inplace= replay_fallbacks= gate_reference=`).
  The per-group scratch of the literal port is not reserved unless that port can run (`LOSAT_LINKING_LEGACY`,
  a linking trace, `LOSAT_LINK_FAST_SHADOW`). A linking call with `LOSAT_DEBUG_CUTOFFS` or
  `LOSAT_DIAGNOSTICS` runs the reference linking body in `sum_stats_linking/linking.rs` (`gate_reference`;
  its cutoff debug output lives there); its first sort is the in-place sort. The reference sort copy of
  `sort_ungapped_hits_by_index_replay`, the shadow and its `[X_SHADOW] HSPINPLACE` line went.
- BPLUT (graduated 2026-10-26, in the set since 2026-10-14; no variable; always on) (BLASTP, memory) the lookup
  table of the default (non-compressed) BLASTP lookup is
  filled in place from per-cell counts by BLASTX's (BXLUT's) builder (same append order as
  `s_AddNeighboringWords` and `BlastAaLookupFinalize`; `tblastx/lookup/x_lut_direct.rs`, exactness
  argument in its header), so the per-cell chains of the reference builder, about 1.5 times the
  finished table, are never held. In diagnostics mode the reference builder runs (and a backbone index
  wider than 16 bits falls back to it). The unit test `bplut_table_and_contexts_equal_build_ncbi_lookup`
  still compares the table and the contexts with `build_ncbi_lookup` field by field.
- BPREDOFIT (graduated 2026-10-26, in the set since 2026-10-14; no variable; always on) (BLASTP, memory) the
  composition-based redo builds each redone HSP list with room for
  exactly its alignments, and a list from which HSPs were removed afterwards gives back their room
  (`blastp/x_redo_fit.rs`): the list's vector used to grow by `push`, whose first allocation has room for
  four HSPs of 168 bytes, while most lists hold one. The lists hold the same HSPs in the same order, so there
  was no shadow. With `LOSAT_TIMING=1` each search of a query set prints
  `[TIMING] x_bpredofit: lists=<n> hsps=<m>`. Measured once (human proteome block 1, 566 proteins, 50,404
  letters, x human proteome, one thread, with `LOSAT_X_BPQBLOCK=50000` and the other memory switches; max RSS):
  121,304 -> 82,180 kB (NCBI -db 151,476 kB in the same run).
- `LOSAT_X_BPSUBJRUN=1` (BLASTP, speed; in the strict set since 2026-10-16, on by default; acts only
  where a `-subject` search gives its subjects to the pool: more than one thread and more than one
  subject) the parallel preliminary loop searches the subjects in
  runs of consecutive subjects instead of one by one (`blastp/blast_engine/x_subject_runs.rs`, exactness
  argument in its header). Without it each piece rayon splits the subjects into makes its own scratch
  (with its own diagonal table and offset-pair array) and every subject starts by filling the whole
  diagonal table (`prepare_independent_subject`; 65,536 entries of 4 bytes for a query block of 50,000
  letters). With it the subjects are cut into runs as guided self-scheduling cuts work (each run the next
  1 / (4 x threads) of the letters left, so the runs shrink to single subjects at the end and end together;
  runs of equal size made exact blastp up to 2.5 % slower at 16 threads), one task per thread takes the runs
  in order from one counter (one `rayon::scope`) with one scratch, and a run fills the table once,
  at the one-thread order's diagonal offset of its first subject; its later subjects are searched as the
  one-thread loop searches them, at the offset the previous subject's `finish_subject`
  (`Blast_ExtendWordExit`) left, which is the one-thread order's, and with every other per-subject reset.
  An entry left by an earlier subject of the run lies below the later subject's offset by at least the
  window, so it reads as a cleared entry (the property the `-db` path uses for its blocks); the reset at
  INT4_MAX / 4 (offset back to the window, table cleared) happens inside a run as in the one-thread loop.
  Results are merged by subject index as without the switch. Memory: one scratch per thread instead of one
  per rayon piece. At one thread, and with `-db`, nothing changes.
- `LOSAT_X_BPDBCUT=1` (BLASTP, speed; in the strict set since 2026-10-17 (perf/perfmb-default-bundle, evidence at the end of this entry): on unless it is `0`; acts only where a `-db` search runs its preliminary stage on the pool:
  more than one thread; every BLASTP task (blastp, blastp-fast, blastp-short), the only program whose search
  reaches the `-db` block driver) the preliminary stage of `-db` reads the database in blocks of
  clamp(sequence bytes / (4 x threads), 4 KiB, 1 MiB) instead of 1 MiB, where the sequence bytes are the letters, one per sequence and one more (the size
  of a one-volume `.psq` file) (`blastp/blast_engine/database/x_db_cut.rs`, exactness argument in its
  header). Without it a database of a few MiB is a few blocks, and a round of the parallel stage has fewer
  tasks than threads: OrthoFinder's `BlastDBSpecies6` (2.92 MB) is 3 blocks, so 3 of 16 threads search
  (12.85 s of wall for 33.7 s of CPU on the workstation). With it the same database is about 64 blocks at 16
  threads; a database of at least 4 x threads MiB keeps blocks of 1 MiB, and one thread is unchanged. This
  changes dbsearch decision (6) ("blocks of 1 MiB, 8 per thread and round") at more than one thread while the
  switch is on; the rounds of 8 blocks per thread stay. The cut only moves where blocks end: every block
  starts from a cleared diagonal table at the one-thread order's offset of its first sequence, and the
  round's results are merged in ordinal order, as for blocks of 1 MiB. A search that fails (a damaged
  database) returns the one-thread order's error: the blocks of 1 MiB are read and prepared again in order up
  to the first error, because a smaller block can meet another error first or name another byte range.
  Memory: a worker holds one block of at most the cut (or one longer sequence), and a round covers at most
  the bytes it covers without the switch; more threads search at once, each with its search scratch. Measured on the
  workstation (alternating runs, node 0, the same outputs; NCBI `-db -num_threads 1` tables for the
  OrthoFinder jobs): blastp-fast human (23,879 proteins) x `BlastDBSpecies6` at 16 threads 19.92 -> 8.69 s
  (x0.44, 4 pairs; max RSS 95.1-96.8 -> 93.5-95.8 MiB), at 8 threads 21.0 -> 13.0 s, at 4 threads 26.0 -> 21.8 s;
  exact blastp of 3,000 human proteins at 16 threads 29.5 -> 9.3 s (x0.31, 2 pairs; max RSS 37.2 -> 43-44
  MiB); OrthoFinder jobs atha x scer 281.3 -> 87.7 s and cele x scer 217.1 -> 68.4 s at 16 threads (max RSS
  55 -> 57 and 53 -> 48 MiB). User time grows for exact blastp (82.8 -> 114 s) where all 16 cores now run.
  Default ON since 2026-10-17 (perf/perfmb-default-bundle; workstation (2x Xeon Gold 6338, 16 physical cores of one
  node with their siblings idle, alternating rounds, every output the expected one; perf-mb
  `logs/defaultset_ws_report.md` unless named); a reduction is 1 - with / without the switch, the other switches of
  the candidate set on): blastp-fast of 23,879 human proteins against `BlastDBSpecies6` (`-db`, 2.9 MB) at 16 threads
  -52.8 % wall (four rounds, -50.5..-60.4 %), exact blastp of 3,000 of them -69.7 % (-69.2..-70.1 %), at 4 threads
  -11.6 / -28.1 %; exact blastp of the proteome `Species1` against it at 16 threads 49.9 s with the candidate set against 174.6 s without
  it (NCBI `-db` 75.5 s); the yeast proteome all against all (6,066 proteins, 2.9 M aa; dbsearch `REPORT_db6.md`
  follow-up) at 16 threads 32.7-35.1 s against 99.2-99.3 s without it and 60.5-61.6 s for NCBI `-db`. Max RSS -5..+9
  MiB, below NCBI's in every cell (116 vs 582, 44 vs 131 MiB). It does not act at one thread or on a database of at
  least 4 MiB per thread (Swiss-Prot keeps its 1 MiB blocks).
- `LOSAT_X_BNDBCUT=1` (BLASTN, every task, speed; in the strict set from the pull request that added it (perf/bn-db-cut,
  evidence at the end of this entry): on unless it is `0`; acts only where a
  `-db` search runs its preliminary stage on the pool: more than one thread) the preliminary stage of `-db` reads the
  database in blocks of clamp(sequence bytes / (4 x threads), 4 KiB, 1 MiB) instead of 1 MiB, where the sequence bytes
  are a quarter of the letters and one per sequence (the sequence files without their ambiguity data)
  (`blastn/blast_engine/x_db_cut.rs`, exactness argument in its header; BLASTP's `LOSAT_X_BPDBCUT` cuts by the same
  rule). Without it a database of a few MiB is a few blocks, and a round of the parallel stage has fewer tasks than
  threads: 28,036 16S rRNA genes (10.3 MB of `.nsq`) are 10 blocks, so 10 of 16 threads search, and their first 2,000
  (0.72 MB) are one block, so one thread searches. With it both are about 64 blocks at 16 threads; a database of at
  least 4 x threads MiB keeps blocks of 1 MiB, and one thread is unchanged. The cut only moves where blocks end: the
  merge in ordinal order makes each sequence's decisions those of the one-thread loop, whatever the worker's scratch
  searched before it (`diag_spec.rs`; a two-hit search on the diagonal hash whose stored soft masks are out of order
  has no parallel stage). A search that fails (a damaged database)
  returns the one-thread order's error: the blocks of 1 MiB are read again in order up to the first error, because a
  smaller block can meet another error first or name another byte range. Memory: a worker holds one block of at most
  the cut (or one longer sequence); more threads search at once, each with its scratch, as in the parallel `-subject`
  path. Measured on the workstation (node 1; 16 or 8 booked cores with their siblings idle, or one core; a 3 s warm-up
  before each run, alternating order, medians of 3 timed pairs after an untimed one, against `LOSAT_X_BNDBCUT=0` with the same binary; every
  output equal to NCBI 2.17.0 `-db -num_threads 1`; line G `results/g3ab/ab.tsv`), 100 16S queries: megablast x the
  first 2,000 16S at 16 threads 2.60 -> 0.97 s (x0.373; NCBI `-db` 3.08 s), at 8 threads 3.08 -> 1.81 s (x0.588);
  megablast x 28,036 16S at 16 threads 6.42 -> 5.84 s (x0.910; NCBI 10.26 s), at 8 threads 12.81 -> 10.06 s
  (x0.785); dc-megablast x the first 2,000 16S at 16 threads 6.19 -> 1.39 s (x0.225; NCBI 6.48 s), at 8 threads 6.52
  -> 2.46 s (x0.377); megablast of the Sakai genome (one 5.5 Mb query) x 28,036 16S at 16 threads 0.60 -> 0.54 s
  (x0.900), at 8 threads 1.10 -> 0.78 s (x0.709). One thread unchanged (x0.999-1.005). User and system time fall
  (dc-megablast at 16 threads: user 31.9 -> 18.6 s, system 8.71 -> 0.37 s), and the median max RSS falls in every cell (139-143
  -> 119-122 MiB and 147-151 -> 117-121 MiB for megablast at 16 threads), below NCBI's except for the Sakai query at
  16 threads: 197-203 MiB with the switch and 200-203 MiB without it, against NCBI's 194 MiB.
- `LOSAT_X_BNDBSMALL=1` (BLASTN, every task, memory; in the strict set from the pull request that added it
  (perf/bn-db-small-blocks, v4-D12 s29-s30, evidence at the end of this entry): on unless it is `0`; acts for `-db` at
  more than one thread) the largest block of `LOSAT_X_BNDBCUT`'s cut is 256 KiB of the sequence file
  (`X_BNDBSMALL_BLOCK_BYTES` in `blastn/blast_engine/x_db_cut.rs`) instead of 1 MiB (`BLOCK_BYTES`), and the blocks are
  listed in runs of the index (below). When a search starts, each thread holds the block it reads and the results of the
  blocks that wait for the owner, before the owner has handed any over, and that memory stays on the thread's arena.
  Where most sequences hit most queries it is large: 1,000 amplicons against SILVA at 16 threads gave about 1 MiB of
  preliminary HSPs per 1 MiB block, two or three blocks of them per thread, plus the 1 MiB read buffers, 5.9 MiB per
  thread in all (heaptrack raw records read by arena, `v4-D12/STATE.md` s29). `LOSAT_X_BNDBWIDE`'s window keeps its bytes
  (16 MiB of the sequence file per thread, `x_wide_blocks_per_thread` in `x_db_stream.rs`): 16 blocks of 128 KiB per thread
  took x1.16 on core_nt. The list: `stream_blocks` lists a segment's blocks on one thread while the others wait, at every
  query batch, and `next_block` reads two index entries and 1,024 more for each block; 81,218 blocks of 256 KiB of
  ref_prok_rep_genomes took 183 ms per batch against 59 ms for its 26,469 blocks of 1 MiB, and that made a first form
  without the new list x1.003-1.011 slower there. `SeqDb::x_next_blocks` reads a volume's sequence offsets up to 16 Ki
  entries at a time (`BlockLister`: 1,024 first, doubled at each read) and keeps them
  for the next blocks (`Volume::x_listed_block_end`): 5-7 ms per batch (probe exp/d12s30-wait). The cut, the window and
  the list decide only which thread searches which sequences when, so reports are unchanged for the reasons given under
  `LOSAT_X_BNDBSTREAM`, and the listed blocks are `next_block`'s (seqdb tests against `next_block` and `block_end` on
  every fixture volume, multi-volume and taxid-restricted databases, runs of 1 entry to the whole volume;
  `LOSAT/tests/blastn_db_stream.rs` `reports_with_small_blocks_are_the_reports_with_large_ones`). One thread keeps blocks
  of 1 MiB and `next_block`.
  Evidence 2026-11-02 (v4-D12 s30, workstation node 1, membind 1, head ca9cfbec on dev f62da7f6b; arms dev, default and
  `=0`, rotated, 8 rounds unless stated, peak VmHWM and anonymous memory from 2 ms samples with the wall time of the same
  runs; every report identical across arms, and to NCBI 2.17.0's where it ran): 1,000 amplicons against SILVA 144 SSURef
  NR99 with QIIME 2 classify-consensus-blast's options at 16 threads, max RSS 41.4 [40.4-41.7] MiB against dev's 101.9
  [99.4-104.4] (`=0` 100.8; 58.2-63.0 MiB lower in 8 of 8), peak anonymous memory 33.3 against 93.6 (NCBI 20.9, its max
  RSS 546.3 with the database's pages), wall x0.9717 (8 of 8 below 1); 100 amplicons at 8 and 4 threads 27.6 and 21.0
  against 59.1 and 36.8 MiB (8 of 8 lower), wall x0.9891 and x1.0014 (`=0` x0.9971 and x1.0027); 10^6 reads with
  megablast at 16 threads 571.8 against 601.5 MiB (8 of 8), wall x0.9655; 100 16S queries against 28,036 16S rRNA genes
  at 16 threads, whose cut of 161 KiB keeps dev's blocks, megablast, dc-megablast and blastn wall x1.0018, x1.0052 and
  x0.9984 (`=0` x1.0060, x1.0027 and x0.9971), max RSS within 1 MiB; `draft200` with
  BlobToolKit's megablast options against ref_prok_rep_genomes at 32 / 16 / 8 threads wall x0.9922 / x0.9938 / x0.9960
  of dev (8 of 8 below 1; `=0` x1.0032 / x1.0003 / x1.0003) with max RSS unchanged within the rounds' spread, and against
  its first volume at 2 threads x0.9996 (`=0` x1.0009); `draft200` against core_nt at 16 threads (4 rounds) wall
  x0.9918 (`=0` x0.9979), system time 95.5 -> 88.0 s, max RSS unchanged within the rounds' spread (both the default and
  `=0` 16-18 MiB below dev at the median); one thread (node 0, `perf stat`, 8 rounds)
  instructions x1.00000-1.00002 of dev and the same peak anonymous memory.
- `LOSAT_X_BNDBSTREAM=1` (BLASTN, every task, memory; in the strict set from the pull request that added it
  (perf/bn-db-stream, evidence at the end of this entry): on unless it is `0`;
  acts only where a `-db` search runs its preliminary stage on the pool: more than one thread) the parallel preliminary
  stage of `-db` has no rounds: the threads claim the blocks once each in ordinal order, and one of them hands each
  block's results to the hit lists in that order while the others search the next blocks, at most 2 blocks per thread
  past the last one handed over (16 with `LOSAT_X_BNDBWIDE`; `blastn/blast_engine/x_db_stream.rs`, exactness argument in its header; the driver is
  `x_bnstream::search_in_order`, that of the `-subject` path's `LOSAT_X_BNSTREAM`, here with its `assist`: a thread
  that waits for room in the window, or the owner for the next block, runs the pool's pending jobs first, such as the
  chunks of a long sequence that another thread's search hands out). The blocks are listed 65,536 at a time. Without
  it the stage searches rounds of 8 blocks per thread and merges a round's results when the whole round is searched,
  so the preliminary HSP lists of all sequences of the round are in memory together; blocks hold at most 1 MiB, so
  every database below 8 x threads MiB of sequence bytes is one round (128 MiB at 16 threads). Megablast of 100 16S queries x the 28,036 16S rRNA
  genes at 16 threads: the round held 69 MiB of preliminary HSP lists, against 16 MiB for the lookup table, and the
  arenas kept the freed space to the end (103 MiB free in them at exit; probe of the live allocations by thread and
  region, v4-B session 10). The order of the merges is the one-thread order, every block is searched once, and a
  thread keeps one scratch for the blocks it claims in increasing order (the hand-over makes each sequence's decisions
  those of the one-thread loop, whatever the scratch searched before it: `diag_spec.rs`; a two-hit search on the
  diagonal hash whose stored soft masks are out of order has no parallel stage); a failed search returns the first
  error in ordinal order after merging the blocks before it, as a round does, and blocks not yet claimed are not
  searched. Memory measured on the workstation (node 0, untimed, v4-MEM's `mem_run.py`: VmHWM and RssAnon every 50 ms;
  both arms and NCBI 2.17.0 `-db` in the same run; every output equal to NCBI's `-num_threads 1` output; v4-B
  `results/b14ab/mem.tsv`), megablast of 100 16S queries x 28,036 16S, max RSS with / without the switch (NCBI): 16
  threads outfmt 6 77-78 / 114-115 MiB (141), outfmt 8 81-82 / 117-120 (108), outfmt 9 78-79 / 118-119 (107), outfmt
  12 79-83 / 120-123 (109); 8 threads outfmt 6 70-74 / 105-108 (146), outfmt 8 77-78 / 115-117 (114), outfmt 9 68-75 /
  108-110 (115), outfmt 12 79-80 / 113-118 (115); one thread unchanged (33 MiB with outfmt 8, NCBI 112). Time measured
  on the workstation (node 1; 16, 8 or 2 booked cores with their siblings idle, a 3 s warm-up before each run, alternating
  order, against `LOSAT_X_BNDBSTREAM=0` with the same binary; every output identical; v4-B `results/b14ab/ab3.tsv`,
  `ab4.tsv`, `ab5.tsv`), 100 16S queries x 28,036 16S at 16 threads: megablast (outfmt 8) 5.885 -> 5.055 s (x0.859),
  dc-megablast 12.76 -> 10.17 s (x0.797), blastn 13.01 -> 10.56 s (x0.812); megablast at 8 threads 10.18 -> 9.41 s
  (x0.924), at 2 threads 36.47 -> 35.97 s (x0.986); megablast of the Sakai genome x 28,036 16S at 16 threads 0.575 ->
  0.490 s (x0.852; max RSS 199 -> 174 MiB). User-space instructions fall where the round held many results
  (dc-megablast 1,570 -> 1,500 G at 16 threads): one scratch per thread, and no merge after the round. A database of
  a few long sequences is unchanged (the D. melanogaster genome, 1,870 sequences with arms of 23-32 Mb: blocks of one
  sequence and the nested chunk stage, which the waiting threads join): 1,500 2L cDNAs, blastn per-pair median x1.009
  (9 pairs, 0.971-1.033) at 16 threads and x1.001 (8 pairs) at 8, dc-megablast x0.995 (7 pairs) at 16; max RSS equal
  with and without the switch (blastn at 16 threads 568-640 / 572-629 MiB, which is above NCBI's 382 MiB either way: a
  per-thread excess this switch does not touch).
- `LOSAT_X_BNDBWIDE=1` (BLASTN, every task, speed; in the strict set from the pull request that added it
  (perf/bn-db-wide2, evidence at the end of this entry): on unless it is `0`; acts only where `LOSAT_X_BNDBSTREAM`'s
  window runs: `-db`, more than one thread, and a list of more blocks than 2 per thread) the window of
  `LOSAT_X_BNDBSTREAM` is 16 blocks per thread (`X_BNDBWIDE_BLOCKS_PER_THREAD`), and it narrows to the old 2 per thread
  while more than 1 MiB per thread of results wait for the owner (`x_bnstream::WaitingBound`, the same 2 per thread
  keep the head moving; `blastn/blast_engine/x_db_stream.rs`). The old window was shorter than the blocks: on core_nt
  at 16 threads its 32 blocks were about 24 ms of the wall clock, and a block took 54 ms at p99, so the threads ran out
  of room behind every slow block. They waited 3,344 s of 10,860 s of thread time, evenly over the run (11.8 of the 16
  CPUs busy in every 30 s bin; 15.8 for a window of 16 per thread without the bytes, and for NCBI), and the owner's merges took only 11.9 s (probe
  perf/mb-wait-probe, `dropin-survey-20261029/BIGDB/STATE.md`). Which thread searches a block changes, and the order of
  the merges does not, so reports are unchanged for the reason given under `LOSAT_X_BNDBSTREAM`. A list of 2 blocks per
  thread or fewer behaves as without the switch. Reach: recorded with the window; the fixtures' databases do not reach
  the new side, `LOSAT/tests/blastn_db_stream.rs` checks both sides and the reports at 2, 4 and 8 threads, and
  `x_bnstream`'s `the_bytes_narrow_the_window_to_its_floor` the bound.
  Evidence (ws, node 1, booked CPUs with their siblings idle, one booking per round, three rounds with the arm order
  rotated, medians, every output equal per case and equal to NCBI's where it ran; dev caf4c166e against `=0` and on, both
  built from da1f0db42; `dropin-survey-20261029/BIGDB/s2/ab1.tsv`), `draft200` with the options of BlobToolKit's
  megablast, dev / `=0` / on (max RSS, MiB, dev / `=0` / on): core_nt (92 volumes, 298 GB, 575,156 blocks) at 16 threads
  651.9 / 657.6 / 451.0 s (844-960 / 861-924 / 841-852), against NCBI 2.17.0 516.8 s (x0.873 of NCBI; 257 GiB), with user
  7,580 -> 7,068 s and system 277 -> 94 s; ref_prok_rep_genomes (27 volumes) at 16 threads 45.95 / 47.35 / 42.29 s
  (549-559 / 549-577 / 452-459), against NCBI 48.59 s (x0.870; 25 GiB); at 8 threads 87.38 / 87.25 / 82.28 s (322-353 /
  331-351 / 283-297); at 32 threads 30.02 / 30.00 / 27.25 s (908-974 / 964-981 / 759-779); its first volume at 2 threads
  14.11 / 14.11 / 13.83 s (129-135 / 129-135 / 130-133). A small database, 100 16S queries x the 28,036 16S at 16 threads,
  is the same within the rounds' spread: megablast 4.43 / 4.42 / 4.44 s (68-70 / 68-69 / 68-72), dc-megablast 9.68 / 9.70 /
  9.61 s (62-63 / 61-63 / 61-67), blastn 9.94 / 9.95 / 9.97 s (48-49 / 47-49 / 48-51). RSS falls where the waits fall.
  Results pile up only behind a stall: untimed on node 0 (`perf/bn-db-wide-tune`, two rounds, 5 arms, 16 threads), the
  results waiting at their peak were 28-36 MiB on the 16S with the old window as well, and max RSS was flat across
  windows of 2, 8 and 16 blocks per thread with budgets of 1 MiB, 4 MiB and none. On databases made dense with hits
  (draft200 or 100 16S queries, 16 threads on node 1, two rounds, the same output; `dropin-survey-20261029/BIGDB/s3/dense/`,
  2026-10-31), bound / no bound / `=0` / NCBI: 1,600 mutated Sakai copies in 1 kb contigs with seven slow stretches of a repeated
  1 kb window 25.6 / 24.7 / 27.8 / 33.5 s, max RSS 114 / 133 / 100 / 3,090 MiB, results waiting at their peak 22 / 43 / 9.7 MiB. 50
  mutated copies of the 28,036 16S 190 / 189 / 192 / 307 s, 131 / 125-134 / 130 / 671 MiB, 62-70 / 49-83 / 67-81 MiB; with a long
  subject every 140,000 genes 209 / 209 / 210 / 422 s, 317 / 324-332 / 317-330 / 913-930 MiB, 54-62 / 56-64 / 59-62 MiB. The bytes
  act only behind a stall on a database of many hits, and there they cost 3 % of the time for 14 % of the memory; without
  them no run held more than 83 MiB. One thread does not run the window: one core of node 0, the first volume
  dev / `=0` / on 27.45 / 27.20 / 27.34 s, 110 MiB in each arm (three rounds; `dropin-survey-20261029/BIGDB/s2/n1_ab.tsv`).
- `LOSAT_X_BNDCONE=1` (BLASTN `-task dc-megablast`, speed; in the strict set from the pull request that added it
  (perf/dc-one-thread, evidence at the end of this entry): on unless it is `0`; acts only where a chunk in scope has
  one thread: a search with no pool of two threads or more, and, since #2552, a subject or a chunk of a long
  subject searched as a task of the pool, or a subject of several that are searched in order on one table; nothing while
  `LOSAT_X_PAIRPARDISC` / `LOSAT_X_PAIRPARDISCARR` is `0`) the seed stages of `LOSAT_X_PAIRPARDISC` (diagonal hash) and
  `LOSAT_X_PAIRPARDISCARR` (diagonal array) also run on one thread: a chunk in their scope (masked or not, `scan_range` 0, no
  debug or trace) is scanned and folded on this thread, since #2552 each scan range as one strip with one fold per 4,096
  seeds and one at the end (`run_ranges_alone`; before, in the strips of two or more threads) (`blastn/blast_engine/x_pair_seed_disc.rs`); megablast given `-template_type` (a
  discontiguous table) takes them too. Before, such a chunk took the reference fold (`extend_offset_pairs`), which
  keeps neither the memo of `LOSAT_X_DIAGLV2` nor the lean folds of `LOSAT_X_FOLDLEAN` (it reads the CSR table of
  `LOSAT_X_DCCSR` as the stage does). Exact for the stages' reason: the owner folds every
  pair in the reference order with the reference statements whatever the number of threads (their entries). Until #2552 the subject and chunk tasks of a
  search on two threads or more (many subjects on a pool) kept the reference fold in every worker; since then each task
  runs the stage on its own thread, with no pool or lock of its own, and `=0` gives it the reference fold as before.
  The dated measurements below are of the earlier scope. Reach: recorded where a chunk in the scope has one thread. Tests:
  `LOSAT/tests/blastn_pairpar_disc.rs` and `blastn_pairpar_disc_arr.rs` (`the_stage_runs_at_one_thread`: the same
  bytes as the reference, the stage's chunks counted, none with the switch `0`), `blastn_diag_lv.rs` (the memo
  answers at one thread with the switch).
  Evidence (ws, node 1 timed, dev c9303778 against perf/dc-one-thread 84c92737, medians of the per-pair ratios, pairs
  in rotated order, every output dev's; v4-A15 pr4, megablast pr6 and mbctr_s8): one thread, 31,168 dmel cDNAs against 3 Mb of dmel genome with
  `-subject` 20.06 -> 14.50 s (x0.723, 6 of 6 pairs) and as `-db` 20.08 -> 14.47 s (x0.721); 1,775 cDNAs x0.730 (20
  pairs); 236 cDNAs x0.836 (60); 7 cDNAs of 6,993 letters (the diagonal array) x0.843 (80); one 16S against a 16S
  `-db` (the array, 28,036 chunks) x0.953 (30); 10 16S against it (the hash, 56,072 chunks of one subject each) x0.977
  (8); the switch at `0` x0.998 to x1.001. Where it does not act: 100 16S against the 16S `-db` at 16 threads x0.999,
  the 31,168 cDNAs at 16 threads x1.001, megablast of the 31,168 cDNAs at one thread x1.0015 with the switch
  at `0` x1.0017 (16 pairs each) and dev's instructions (-0.002 %: the code layout, the hot functions 320 to 768 bytes
  further on in their pages). Memory (peak RSS, the same runs): one thread on the 31,168
  cDNAs `-subject` 85.0 -> 86.3 MiB and `-db` 83.3 -> 85.6 MiB (`MALLOC_ARENA_MAX=1`: 85.1 -> 86.7 and 83.6 -> 85.3
  MiB; NCBI at one thread 313.4 and 151.0 MiB), the other cases within 1 MiB. After the review fixes (6b9281b6, v4-A15
  pr7, the same dev): one thread on the 31,168 cDNAs x0.723, 236 cDNAs x0.836, the 7 cDNAs x0.844, 236 cDNAs against
  15,000 200-bp pieces of the genome as `-subject` x0.994 (16 pairs), megablast with a coding 18 template (a
  discontiguous table) x1.000; the one-thread slots of `LOSAT_X_QBATCHPAR` (4 threads with `LOSAT_X_QBATCHPARSLOTS=4`; slots, removed on 2026-10-28)
  on the 31,168 / 1,775 cDNAs x0.726 / x0.732 (peak RSS +13 MiB on the 31,168, the four slots' strips), by default at
  4 threads x1.001 / x0.999; megablast at one thread x0.9997 with the switch at `0` x0.9996 (the layout difference
  above is gone in this binary), 16 threads unchanged.
- `LOSAT_X_BNDECODE=1` (BLASTN `-db`, every task, speed; in the strict set from the pull request that added it,
  2026-11-17 (perf/dt16-nadecode); `=0` runs the previous decode) makes a database sequence's BLASTNA letters four bases
  per stored byte: each stored 2-bit byte gives its four letters at once from a table of 256 entries
  (`seqdb/volume.rs` `X_PACKED_TO_BLASTNA`, the form of `nucleotide_iupac`'s `PACKED_TO_IUPAC`), and each ambiguity run
  writes its BLASTNA letter (`x_blastna_by_byte`), for the whole sequence (`nucleotide_blastna` and its mapped form,
  the preliminary search's and the traceback's) and for the traceback's ranges (`x_nucleotide_blastna_ranges`,
  `LOSAT_X_BNTBRANGE`). Cause removed: the decode made each base's NCBI8na value from its two bits one base at a time
  (a shift by the base's place in its byte, an index of the stored bytes per base) and then read and mapped every byte
  again with `NCBINA8_TO_BLASTNA8` (NCBI's `s_SeqDBMapNA2ToNA8` and `s_SeqDBMapNcbiNA8ToBlastNA8`, two passes); that map
  is per byte, so mapping each letter where it is written gives the same bytes. The form holds for every sequence
  (no rule; a range that starts or ends inside a stored byte takes that byte's bases one by one). Tests: the lib test
  `seqdb::volume::tests::the_by_byte_decode_equals_the_by_base_decode` (600 random sequences with every stored byte
  value, ordered and shuffled runs of every code, offsets of 2^31 and more, runs past the end; the whole sequence and
  ranges cut inside stored bytes, against `=0`'s functions), and `LOSAT/tests/blastn_db_search.rs`
  (`the_by_byte_decode_gives_the_reports_of_the_decode_by_base`: EDL933 as a database, 2,466 ambiguity runs of 11 codes,
  queries across 24 of them; the reports of the default and of `=0`, with and without `LOSAT_X_BNTBRANGE`, the same,
  and `sseq` shows the codes).
  Evidence (ws, base dev 24652e373, every report the same as dev's): cycles (perf stat, node 0, one timed core, both
  arms alternating, 3 runs, medians) BlobToolKit x0.869 (instructions x0.715), MOB-suite x0.928 (x0.831), Kaptive's
  exact match x0.976 (x0.979), ECTyper x0.997 (x0.990), and QIIME 2, rBLAST, ABRicate's ncbi, pyani, BRIG, Easyfig and
  SISTR within 0.5 % (instructions x0.995 to x1.000); time (node 0, one timed core, alternating, warm-up + 5 rounds,
  medians) MOB-suite x0.927 (each of the five pairs faster), BlobToolKit x0.922, mlst x0.980 to x1.000; max RSS within
  0.6 % (MOB-suite 86.5 / 87.0 MiB, BlobToolKit 220.8 / 221.8 MiB; x0.994 and x0.999 in a second run). The decode's
  share of MOB-suite's cycles 8.6 % -> 1.5 % (perf record).
- `LOSAT_X_BNEXTFIRST=1` (BLASTN, two-stage tables but the small-query one, window 0 or above; speed; in the strict
  set from the pull request that added it (perf/bn-ext-first, 2026-11-16); `=0` keeps the order before) looks up a
  hit's query context later than at the hit's start (`pair_extend::extend_offset_pairs`), in one of two forms that the
  table's widths give.
  `FULL_WORD` (perf/spd-dc-fullword): the lookup width is the word size (`-task blastn`'s 11 of 11, from about 90,000
  query letters, 10 of 10 and 12 of 12, and the general loop of dc-megablast: `-window_size 0`,
  `-off_diagonal_range`). The hit is its word (NCBI's `s_BlastNaExtendDirect`), the word type is 1 with no call
  (na_ungapped.c:531) and the diagonal's steps read offsets only, so the context is looked up for the ungapped
  extension (na_ungapped.c:730, 900), as in NCBI: a hit that its diagonal rejects, or that waits for a second hit
  (`-window_size` above 0), looks up none. Evidence for `FULL_WORD` (workstation, Xeon 6338, one thread, one core of a
  timed lease, arms alternating, medians; the base = dev 664812d97d; every report identical), wall time and
  instructions: 300 zebrafish cDNAs against a database, `-task blastn` x0.918 / x0.901, `-window_size 40` x0.780 /
  x0.723, `-word_size 10` x0.900 / x0.884, dc-megablast `-window_size 0` x0.935 / x0.919 and `-off_diagonal_range 5`
  x0.935 / x0.867, megablast (the other form) x1.00 / x0.998; Sakai against EDL933, `-task blastn -window_size 40`,
  x0.883 / x0.817.
  `EXT_FIRST`: the lookup width is below the word size (`-task megablast` and `-word_size` 13 or more, `-task blastn`
  with a lookup width of 9 or 10). It extends each lookup hit to its word before it looks up the hit's query context,
  as NCBI's `s_BlastNaExtend` does (the context is looked up in `s_BlastnDiag*ExtendInitialHit`, for a word
  that was found). The extension reads neither the context nor its bounds (the query's sentinels end it), so the same
  hits extend to the same words; a hit whose word is not found does nothing more. The order before looks up the context
  of every hit first. Neither form runs with the small-query
  table (its extension takes the context's bounds), nor with LOSAT_DEBUG_BLASTN, the
  debug window or blastn traces, which print or count a hit before its extension (`x_reach!` marks the form per batch).
  Evidence for `EXT_FIRST` (workstation, Xeon 6338, one thread; the base = dev 9f630198e; every report identical): instructions
  (perf stat) MOB-suite's megablast 112.3 G -> 101.8 G (cycles x0.926), mlst's search (`example.fna` against the 225,777
  pubMLST alleles, word 32, lookup width 12) 3.33 G -> 3.02 G (x0.971), ABRicate (width 11 of 11, the form before)
  x0.998-0.999, Easyfig's `-task blastn` x0.999; time (a timed lease of 8 cores, both arms alternating, warm-up + 5
  rounds, medians) mlst x0.930-0.935, MOB-suite x0.931, SISTR x0.963, BlobToolKit x0.959, ABRicate's 9 DBs x0.972-1.010,
  geometric mean of 23 downstream-tool cases x0.983; the same max RSS (mlst `messy.fa` 49.9-50.4 MB in all three of dev,
  the new binary and its `=0`). Callgrind of mlst's search: the steps of the pairs 708 M -> 489 M instructions.
- `LOSAT_X_BNFEWSUBJ=1` (BLASTN `-subject`, every task whose seed stage has strips (PAIRPAR,
  `LOSAT_X_PAIRPARDISC`, `LOSAT_X_PAIRPARDISCARR`), speed; in the strict set from the pull request that added it
  (perf/bn-few-subj, evidence at the end of this entry): on unless it is `0`;
  acts only on a pool of 2+ threads) a `-subject` search whose longest work unit is a large part of its letters searches
  its subjects one at a time on the whole pool, and a subject's batch of chunks the same way its chunks one at a time, so
  that the seed stage scans each chunk in strips (`blastn/blast_engine/x_few_subj.rs`, exactness argument in its
  header). Without it a search of two subjects or more searches each subject as one task of the pool, and a subject of
  two 5 Mb chunks or more (`MAX_DBSEQ_LEN`) its chunks as tasks, both without strips on the pool (since
  #2552 a dc-megablast task scans strips too, on its own thread: `LOSAT_X_BNDCONE`): the Sakai genome against MG1655 and
  its 92 kb plasmid scanned MG1655 on one thread. The rule: the longest unit's letters x S^(p) > all the letters, the
  unit a subject up to 5 Mb (subjects) or a chunk with its overlap (a batch), S^(p) per kind of table at the largest of
  2 / 4 / 8 / 16 threads not above p: dc-megablast 1.7 / 2.5 / 3.2 / 3.4, blastn 1.7 / 2.9 / 4.1 / 4.7, any other
  task 1.5 / 2.0 / 2.5 / 2.7 (the lowest one-thread / new-shape wall the probe below measured, floored to tenths;
  integers in tenths). The subjects keep their tasks with `-lcase_masking` (a masked chunk has no strips), and a
  batch's chunks keep theirs when the subject has lowercase letters under it; never for `-db` (plan v4 line D). The
  new shape is the one of a one-subject search (strips, `LOSAT_X_QGROUPPAR`, the speculative traceback), and the
  subjects reach `sink` in OID order in both shapes. It has no shadow of its own (it only chooses between
  two shapes with the same bytes). Memory: the shape holds one chunk's seed stage on
  the whole pool. The pull request that added the switch also cut the one-hit strips of `LOSAT_X_PAIRPARFOLD` to 64
  per thread with a look-ahead of 2 per thread (about 1/32 of a chunk's seeds, as dc-megablast's; before 8 / 2, a
  quarter), for every search and not under this switch (`=0` keeps them). That also lowers one-subject blastn (Sakai
  against MG1655 alone at 16 threads 282 -> 213 MiB median, at 4 threads 193 -> 151; NCBI 192 MiB) at x0.95-1.00 of
  the time. Test: `LOSAT/tests/blastn_few_subj.rs`.
  Measured on the workstation (node 1; 16 / 8 / 4 / 2 booked cores with their siblings idle, a 3 s warm-up before each
  run, rotated order; every output equal to NCBI 2.17.0 `-subject`; line G `results/g4probe/ab.tsv` (the shape forced
  for any 2+ subjects or chunks, exp/bn-few-subj-force 80fca36a, 3 timed pairs) and `results/g4conf2/ab.tsv` (this
  binary, 8 timed pairs)), the Sakai genome (5.5 Mb) as the query, with the switch against `LOSAT_X_BNFEWSUBJ=0`:
  against MG1655 + pO157 dc-megablast 1.88 -> 0.51 s at 16 threads (x0.271; NCBI 8.55 s), x0.330 / 0.485 / 0.716 at 8 /
  4 / 2; blastn 4.66 -> 1.40 s (x0.303; NCBI 22.17 s), x0.349 / 0.476 at 8 / 4; megablast 0.34 -> 0.25 s (x0.735; NCBI
  1.41 s), x0.911 at 2; against EDL933 (5.53 Mb, two chunks) dc-megablast x0.423 / 0.456 / 0.565 / 0.778 at 16 / 8 / 4 /
  2, blastn x0.275 / 0.313 / 0.438 / 0.679, megablast x0.711 / 0.725 / 0.800 at 16 / 8 / 4 and x0.907 at 2 (this
  binary); against MG1655 + EDL933 (longest
  unit 0.49) dc-megablast x0.493 / 0.557 / 0.734 at 16 / 8 / 4, blastn x0.416 / 0.501 / 0.704, megablast x0.881 / 0.889
  at 16 / 8 (this binary); against MG1655 in 3 records dc-megablast x0.614 / 0.706 and blastn x0.679 / 0.770 at 16 / 8; 75,000
  reads of 150 bases against MG1655 + pO157 megablast x0.667 / 0.841 at 16 / 8; dc-megablast of 2,000 pieces of 1 kb of
  Sakai against MG1655 + pO157 0.66 -> 0.13 s at 16 threads (x0.197; NCBI 3.07 s), x0.434 at 4 (this binary). The
  probe's blastn and megablast cells ran the strips before the 64 / 2 change, which takes x0.95-1.00 of their time. The
  cells it leaves
  as they were: MG1655 in 10 records (the new shape x1.01-1.48 slower), 2,000 16S genes (x5.2 slower), MG1655 + EDL933
  at 2 threads (x0.94-1.06) and with megablast at 4 (x0.96), MG1655 in 3 records at 2 / 4 threads (x0.86-0.96) and with megablast (x0.94-1.04). Max RSS
  (median, MiB, with / without; NCBI): blastn against MG1655 + pO157 203 / 195 at 16 threads (192), 180 / 151 at 8,
  150 / 125 at 4; megablast against MG1655 + EDL933 149 / 161 at 16; dc-megablast of the 2,000 pieces 66 / 64 at 16
  (125). On node 0 (untimed, 4 cores for 16 / 8 threads, two runs each, `results/g4rss3/rss.tsv`; these read the old
  shape about 20 % below the probe's 16 cores) the cells with EDL933 or 3 records, at 16 threads: blastn against
  MG1655 + EDL933 420-484 / 494-539 MiB, against EDL933 616-647 / 671-703, against MG1655 in 3 records 198-199 /
  220-236; dc-megablast against MG1655 + EDL933 658-711 / 639-768, against EDL933 671-672 / 665-689; at 8 threads the
  new shape's runs are within or above the old one's (blastn against MG1655 + EDL933 378-397 / 353-383,
  dc-megablast against EDL933 449-477 / 418-460). With EDL933, blastn and dc-megablast take 2.3-4.4 times NCBI's max
  RSS (164-286 MiB) in both shapes (outside this switch); megablast stays below NCBI's.
- `LOSAT_X_BNMAPPED=1` (BLASTN, every task, memory; in the strict set from the pull request that added it
  (perf/bn-mapped-pool, evidence at the end of this entry): on unless it is `0`;
  acts only with 64-bit glibc (Linux) and on buffers of 1 MiB or more, except the block buffer of the preliminary
  stage below) the large per-subject buffers of BLASTN are
  kept where glibc returns them to the system when they are dropped: the blocks and sequences read from a `-db`
  (`seqdb` `x_read_block_into` from 1 MiB on, `x_read_sequence_mapped`), their BLASTNA letters (`blastn/blast_engine/database.rs`
  `x_blastna` and `x_blastna_whole`), megablast's one-byte copy of a chunk, made on the chunk's first preliminary greedy call that meets a
  fence (`blastn/alignment/x_greedy_prelim.rs` `XPrelimChunkCopy`, from `blastn/blast_engine/prelim_subject.rs`), the
  ungapped hits of a subject as the seed stages push them (`run.rs` `x_push_ungapped`) and the
  scratch of their sort by score (`utils/x_mapped.rs` `x_sort_by_mapped`; only with `LOSAT_X_BNSORTINPLACE=0`: by
  default the hits are sorted in place, with no scratch). Such a buffer gets a capacity above glibc's
  largest dynamic mmap threshold (32 MiB and one page) once it needs 1 MiB, so glibc maps it; its pages beyond its
  length are not resident until they are touched. Without it glibc raises its threshold to the size of each mapped
  block that is freed, so after a few frees the chromosome-sized buffers of the worker threads come from their arenas,
  and the space they leave stays resident there for that thread only: the D. melanogaster genome `-db` (arms of 23-32
  Mb) at 16 threads had 605 MB free in the arenas at the peak (probe of the live allocations, v4-B session 11). A
  mapped block that is freed and mapped again faults on every page (x1.04 wall at 16 threads there), so the buffers
  that are done after every subject go to pools shared by all threads (`utils/x_mapped.rs` `XPool`), from which the
  next buffer that must grow past 1 MiB is taken with its pages resident: the database's blocks, sequences and BLASTNA
  letters and the chunk copies (given back when the chunk's gapped stage drops its copy, after every call that read it)
  to `X_BYTES` (idle bound `LOSAT_X_POOLIDLE`, below), the sort's scratch to `X_SORT` (`run.rs`, idle bound
  `LOSAT_X_SORTIDLE`, below; only with `LOSAT_X_BNSORTINPLACE=0`). The hits are mapped but not pooled: a thread keeps
  its scratch, and with it its hit buffer, from one subject to the next (as NCBI keeps its `init_hitlist`), so idle
  hit buffers in a pool only added to those in use (Sakai x EDL933 `-subject` blastn at 4 threads: max RSS 298-327 MiB
  with a pool of 64 MiB, 245-264 without, 238-261 with the switch off). The sort with `LOSAT_X_BNSORTINPLACE=0` is a
  stable merge sort with the same comparator (runs of 64 KiB sorted with `sort_by`, merged pairwise into the scratch
  and back, the left run first among equal elements), so the order is that of `sort_by`; its scratch is as long as the
  hits (a half-size scratch, the left run copied out before each merge, held no less at the peak).
  The preliminary stage's blocks below 1 MiB (the usual block: at most 1 MiB at one thread, 256 KiB with
  `LOSAT_X_BNDBSMALL` at more) are read, with every allocator, into one buffer per worker (the one-thread loop, the
  rounds' `map_init`, the window of `LOSAT_X_BNDBSTREAM`) that the worker keeps from one block to the next
  (`blastn/blast_engine/database.rs` `x_read_block`, `seqdb` `x_read_block_into` and `SequenceBlock::x_into_kept`,
  `utils/x_mapped.rs` `x_filled_kept` and `x_keep`, the path of `LOSAT_X_BPDBKEEP`'s blocks): it is allocated once
  per worker and grows only for a larger block, and only its bytes past the last block's length are zeroed. Before,
  each block was a new buffer, zeroed and freed (BLASTN syn megablast at one thread: 54 `memset` calls, 14.1 M
  instructions). A block of 1 MiB or more takes a buffer of `X_BYTES` and gives it back, so a worker keeps at most a
  buffer below 1 MiB, freed when its stage (or the window's segment, or the `map_init` run) ends. NCBI reads the
  sequences in place in the mapped volume (seqsrc_seqdb.cpp:375, seqdbvol.cpp:1817) and allocates each search
  thread's structures once (blast_engine.c:1376-1378). With `=0` every block is a new buffer (`read_block`), but one
  job's bytes of a long sequence (LOSAT_X_BNREAD) come from the pool at both values.
  Measured on the workstation (line NP C4-3, dev bc182b374, node 1, 11 rounds, dev / null / head rotated; every output
  equal to NCBI 2.17.0's): task-clock many40 megablast x0.991 (10/11 rounds faster), the mlst example x0.994 (10/11),
  syn `-task blastn` x0.998 (10/11); syn megablast, many40 `-db_hard_mask`, SILVA at 1 and 16 threads and the zebrafish
  genome at one thread within the null arm (x0.999-1.003; null x1.000-1.006). Callgrind: syn megablast -3.0 % instructions (block reads'
  `memset` 14.1 M -> 2.1 M), mlst -1.7 % (54.5 M -> 2.1 M); perf counts glibc's `rep stosb` as few instructions, so
  user-space instructions are flat. Max RSS (21 runs, 61 for syn at 16 threads): many40 at one thread +68 KiB
  (+0.39 %; with `MALLOC_MMAP_THRESHOLD_` fixed equal: glibc raises its mmap threshold when the kept buffer is freed at
  the end of the stage instead of after the first block), mlst -0.9 MiB, the others equal within the runs' spread.
  Every pooled buffer is written before it is read (zeroed and read into, or BLASTNA letters or a chunk copy's bases
  written whole), so values and order never change; it only chooses where the bytes live and when they are freed.
  The chunk copy (one chunk of the subject, at most `MAX_DBSEQ_LEN` = 5,000,000 bases, 4.77 MiB; from the pool from
  1,048,573 bases on, where its room of 4 x ceil(length / 4) bytes reaches 1 MiB) joined the switch on 2026-12-25
  (64-bit Linux with glibc only): before, a plain `Vec` zeroed by `calloc` and freed into the arena of the thread that
  made it; at the private-memory high of `draft200` with BlobToolKit's megablast options against
  ref_prok_rep_genomes at 16 threads (RssAnon 359,404 KiB, NCBI 283,955; heaptrack of dev 7069e043ba, whose copy then
  held the whole subject, 1-32 MiB) 110,088 KiB of the 144,964 KiB free and resident in the thread arenas were space
  such copies had left. Its bases are written into the buffer's room with no zero pass (the loop over a zeroed
  buffer's chunks of 4 that `=0` ran before, on room that is not cleared), and the bytes, the copies made and the
  calls that read them are those of `=0`. A copy given back is kept while the bytes it touched are within the pool's
  idle bound (`LOSAT_X_POOLIDLE` below) and freed at once otherwise. Not mapped: the merge of the
  folded strips (`x_pair_seed_part.rs`) and the per-query sorts of `LOSAT_X_QGROUPPAR`. With other allocators (macOS,
  Windows, musl, Wasm) and on 32 bits (glibc's ceiling is 512 KiB there) the capacities are those of `Vec` and nothing
  is pooled. No shadow (allocation only). Tests: the unit tests of `utils/x_mapped.rs` (capacities, the sort against
  `sort_by` for 0-200,003 elements and runs of 4, the pools' lending and idle bound) and of
  `blastn/alignment/x_greedy_prelim.rs` (the chunk copy's bases with and without a pool for lengths around 1 MiB, a
  pooled buffer of 0xFF bytes overwritten and given back at its address, nothing given back without the pool, below
  1 MiB or with no copy made, and fenced score-only calls on chunks of 1 MiB or more whose copies reuse one pooled
  buffer that held 0xFF bytes and then a longer copy's bases, with each call's result that of the chunk's bases); the
  gate runs every BLASTN fixture with `=0` as well.
  Memory measured on the workstation (node 0, untimed, v4-MEM's `mem_run.py`: VmHWM every 50 ms; with the switch and
  without it in the same run, rotated order; every output equal to NCBI 2.17.0's; v4-B `results/b16ab/mem8.tsv`,
  `mem9.tsv` with the max RSS of the timed runs `ab8.tsv`, `ab9.tsv`; 5-23 runs per arm), max RSS median with /
  without the switch (NCBI): 1,500 D. melanogaster 2L cDNAs x the D. melanogaster genome `-db`, blastn at 16 threads
  321 / 624 MiB (372), at 8 threads 272 / 343 (336); dc-megablast at 8 threads 186 / 222 (193), at 16 threads 268 / 284
  (191; above NCBI either way: the traceback decoded whole chromosome arms, NCBI fetches only the HSPs' ranges, as
  `LOSAT_X_BNTBRANGE` below now does); the
  Sakai genome x EDL933 `-subject` (blastn at 4 threads hit lists of 1.0-11.4 MiB, dc-megablast below 1 MiB), blastn at
  4 threads 264 / 264, at 16 threads 585 / 586, dc-megablast at 4 threads 294 / 292, at 16 threads 686 / 697 (equal
  within the run-to-run spread of 20-60 MiB; NCBI 177 / 164 MiB on its one `-subject` thread: the long tracebacks of
  several threads at once, outside this switch); megablast of 100 16S x 28,036 16S `-db` at 16 threads 85 / 87 (139).
  Time measured on the workstation (node 1; 16, 8 or 4 booked cores with their siblings idle, a 3 s warm-up before each
  run, alternating or rotated order, against `LOSAT_X_BNMAPPED=0` with the same binary; every output identical; v4-B
  `results/b16ab/ab8.tsv`, `ab9.tsv`), per-pair median: the D. melanogaster cells blastn at 16 threads x0.999 (12 pairs,
  0.980-1.046), at 8 x0.992 (10), dc-megablast at 8 x1.011 (12, 0.977-1.038); Sakai x EDL933 blastn at 16 threads
  x1.008 (16, 0.964-1.092), at 4 x0.998 (14), dc-megablast at 16 x0.996 (12), at 4 x1.008 (14, 0.988-1.016); megablast
  of the 16S cells at 16 threads x1.000 (4). User-space instructions are equal; system time rises where buffers are
  mapped (D. melanogaster blastn at 16 threads 2.5 -> 3.3 s, inside the same wall).
- `LOSAT_X_POOLIDLE=<MiB>` (tuning variable of `LOSAT_X_BNMAPPED`; not in the strict set, read once when the pool
  first takes a buffer back) the bound of the bytes that the idle buffers of `X_BYTES` (BLASTN's database blocks of
  1 MiB or more, sequences and BLASTNA letters, megablast's chunk copies of 1 MiB or more, BLASTP's database blocks
  of 1 MiB or more, TBLASTN's and TBLASTX's `-db` reads and frames of 1 MiB or more) may have touched, 0 to 65,536;
  and, apart, of those of BLASTX's bucket fill (`X_BX_ARENAS`), where it also decides
  which arenas return their pages during the fill (`x_bx_pay`); and, each apart, of TBLASTX's linking blocks and index
  arrays (`utils/x_block.rs`, `X_INDICES`; its lists of final HSPs, `X_HIT_LISTS`, have a fixed bound of 4 MiB). The
  oldest idle buffers beyond it are freed, and a
  buffer that alone touched more is freed at once. Unset or any other value gives 64, without a message, as the value
  switches of `utils/xswitch.rs` give their built-in value. The output does not depend on it. D. melanogaster blastn
  at 16 threads (above): max RSS 273 MiB with 0, 317-331 with 64, 346-367 with 256; with 0 every reuse faults again
  (x1.04 wall).
- `LOSAT_X_SORTIDLE=<MiB>` (tuning variable of `LOSAT_X_BNMAPPED`; not in the strict set, read once when the pool
  first takes a scratch back) the same bound for `X_SORT`, the scratch of the ungapped hits' sort (only with
  `LOSAT_X_BNSORTINPLACE=0`: by default the hits are sorted in place, with no scratch, and this bound has no effect),
  0 to 65,536. Unset
  or any other value gives 16 (one scratch of the largest hit lists measured: 11.4 MiB, Sakai x EDL933 blastn),
  without a message. The output does not depend on it. Sakai x EDL933 blastn at 4 threads (above), per-pair against
  16: 8 x1.009 (6 of 8 pairs slower; the scratches of 9.6-11.4 MiB are mapped again at every sort), 0 x1.009-1.027,
  for 10 MiB less max RSS (median 251 against 261 MiB); elsewhere no change in memory. The idle scratches are freed
  when a query batch's preliminary stage ends (`x_clear_idle` next to the lookup drop, `run.rs`), so the bound holds
  only while preliminary stages run; the first large sort of the next batch maps one again. Two searches of one process
  at once (pylosat threads) share the pool: one search's clear frees the other's idle scratch (time only).
- `LOSAT_X_BNSEEDBOUND=1` (BLASTN, the searches whose lookup table is not two-stage: `-task blastn-short` and the other
  word sizes 4 to 8 when the query block is large enough for a full-width table (`coordination.rs`
  `choose_na_lookup_table`: word 7 at 250 lookup entries or more, about the unmasked letters of both strands, word 8 at
  8,500 or more, words 4 to 6 always; below that a two-stage table of 6 or 7 letters, such as blastn-short with one
  24-nt primer, which never takes the bound), speed; in the strict set from the pull request that added it
  (perf/spd-rt-c3a, line SPD-RT item c3a, a port of the round-tiles experiment's 8-letter flank bound): on unless it is
  `0`) the word finder of such a table (`blastn/blast_engine/na_scan.rs` `scan_na_lookup` and the fold of
  `LOSAT_X_PAIRPARNA`, `x_pair_seed_na.rs` `fold_na_t`) asks, for each seed that would be extended (no off-diagonal hit
  found), whether its exact ungapped extension can reach its context's cutoff (`blastn/x_ungap_count.rs` `SeedBound`):
  the seed's word is a run of matches (the table's key is the whole word, its letters canonical), and the eight cells on
  each side, read as one bit each (a canonical letter against another base or a sentinel, or not) through a table of 256
  entries built once per query batch or chunk from the matrix (the largest prefix gain and the largest loss from a peak at
  each class's largest score, any reward and penalty), bound the walk's score; a seed below the cutoff gets the diagonal's insert of
  a failed extension without the walk. How the question is asked is `LOSAT_X_BNFLANKS` (below); with that at `0` it is a call per
  seed (`seed_rejected` of `na_scan.rs` and of `x_pair_seed_na.rs`, not inlined). The extension is a call that the loop
  keeps no value for (`extend_hit` of `na_scan.rs`, with the seed's context and the save of its hit; `extend_seed` of
  `x_pair_seed_na.rs`): in blastn-short with its default scores and in two-hit mode few seeds reach it, with `-task blastn -word_size 7` nearly
  all do. The other seeds' walks add the word's cells without reading them
  (`extend_counted_seed`, which takes the word from the bound). The bound rejects only where the raw ungapped X-drop is
  below 8 times the penalty (`x_limit`: 24 for 1/-3 and 2/-3, 8 for 1/-1, 40 for 4/-5); at the default X-drops that is
  blastn-short's 1/-3, rarely 2/-3, never 1/-1 or 4/-5, but a lower `-xdrop_ungap` brings the raw X-drop of 1/-1 or 4/-5
  below its limit and the bound then rejects there too. A seed within 8 letters of an end of the concatenated query
  buffer (the first context's start or the last one's end) or of the subject is extended; a seed next to an inner
  context boundary is bounded through the sentinel between the contexts (its cells are in the mismatch class). With `=0`
  there is no bound: every seed is walked, without a word, by the scan loop of today, which is not the loop from before
  the switch (compare speed with a build from before the switch, not with `=0`). Off under the trace lines and the debug window
  (each prints the extension's score); the debug counters count a rejected seed as a failed extension, and
  `LOSAT_TIMING`'s `ungapped_extend` calls drop by the rejected seeds (diagnostic lines only). No rule: it acts on every
  seed of these tables, so it records no `LOSAT_X_REACH` side; with `LOSAT_X_STATS` the line `[X_STATS] BNSEEDBOUND
  rejected=<seeds>` at exit counts the rejected seeds (none with `=0`, no line then). Tests: lib tests in
  `x_ungap_count_tests.rs` (the walk with the word against the ported loops, the bound (`SeedBound::rejects`) and
  `extend_counted_seed` against the ported walk for eight scoring pairs, words of 1 to 12 letters, every phase and end,
  X-drops past the limit, cutoffs at the score), `x_pair_seed_na_tests.rs` (the fold with the bound against the fold
  without it: hits and diagonal hash, unequal contexts, an invalid context); `tests/blastn_seed_bound.rs` compares
  reports with `=0` at 1 and 2 threads, and in two-hit mode (blastn-short `-window_size 40`, the diagonal hash and the
  array) at 1 thread, and reads the `X_STATS` line (more than none rejected in every case).
- `LOSAT_X_BNFLANKS=1` (BLASTN, the searches of `LOSAT_X_BNSEEDBOUND`, speed; in the strict set from the pull request that
  added it (perf/spd-rt-c3b, line SPD-RT item c3b, a port of the round-tiles experiment's scan of one subject word against
  all its query offsets): on unless it is `0`) the bound of a seed is asked in two steps, by the serial scan
  (`blastn/blast_engine/na_scan.rs` `word_hits`) and by the fold of `LOSAT_X_PAIRPARNA` (`x_pair_seed_na.rs` `context_left`)
  alike. The eight subject letters on each side of a word are unpacked once for the seeds of the word
  (`blastn/x_ungap_count.rs` `SeedBound::flanks`), and what a seed can reach on them (`reach`) is first held against
  thresholds that hold for every context: the largest X-drop with the smallest cutoff of the batch (`batch_rejects`,
  `ScanBatch::seed_batch`; of the subject where a database's sequences have cutoffs of their own). A seed they reject is
  one that its context's would, so its context is not looked up; for a seed they leave the context's own X-drop and
  cutoff decide (`context_rejects`), and a seed they leave too is extended. Where the smallest cutoff is not above the
  word's score the first step rejects nothing and the contexts decide; where no context can reject a seed nothing is unpacked.
  With `=0` each seed's context is looked up and its bound asked for the seed alone, both sides unpacked anew. The seeds
  rejected are the same either way. `=0` runs the loop of today, not the one from before the switch, and needs fewer
  instructions than that one: compare speed with a build from before the switch, not with
  `=0`. No rule and no `LOSAT_X_REACH` side: it acts on every seed that
  `LOSAT_X_BNSEEDBOUND` asks, and has no effect with that at `0`. With `LOSAT_X_STATS` the line `[X_STATS] BNFLANKS
  batch=<seeds> context=<seeds> extended=<seeds>` at exit counts the seeds rejected by each step and those extended.
  On the diagonal hash of a worker that searches database sequences or subjects without the one-thread table's history
  (`diag_spec.rs`) a rejected seed inserts as a failed extension does, so the check in ordinal order sees the same hits
  with the bound and without it. A sequence that this check searches again has its seeds in the counts each time, and one
  that it scans a second time those of the buckets in question, up to the first decision that differs (LOSAT_TIMING's
  counts take them back); `[X_STATS] DIAGSPEC second_scans=<n> again=<n>`, printed when there was one, counts these scans
  and the searches again, of every blastn search.
  Tests: lib tests in `x_ungap_count_tests.rs` (the batch's thresholds reject only what every context's do),
  `x_pair_seed_na_tests.rs` (the fold in both forms against the fold without a bound); `tests/blastn_seed_bound.rs`
  (reports and counts against `=0`, with contexts of unequal cutoffs, subjects shorter than a word and its letters,
  sequences with cutoffs of their own, and databases at 4 threads whose sequences are scanned a second time or searched
  again, against one thread too).
- `LOSAT_X_BNSORTINPLACE=1` (BLASTN, every task, memory; in the strict set from the pull request that added it
  (feature/rg-x-c4, line RG-X item C4): on unless it is `0`) a subject chunk's initial hits are sorted by score in
  place, with no scratch (`blastn/blast_engine/run.rs` `x_sort_ungapped_hits`): the gapped search's list, the
  `-ungapped` list and each query's list of `LOSAT_X_QGROUPPAR`. Each hit (`UngappedHit`, 32 bytes, its layout not
  switched) holds NCBI's score, `s_start`, `length` and concatenated-query `q_start` as two integer keys in
  `score_compare_match`'s order (`k1`, `k2`) and its place in the list (`ordinal`), set in the order the seed stage
  saved the hits just before the sort (before the grouping by query of `LOSAT_X_QGROUPPAR`); `sort_unstable` on
  `(k1, k2, ordinal)` then gives the one order of that total order, which is the order of NCBI's stable sort (glibc
  2.39's qsort) with the comparator. With `=0` the same hits are sorted by the stable sort with the comparator, its
  scratch as long as the list from `X_SORT` (`LOSAT_X_BNMAPPED`; `sort_by` for the query groups), as before. The
  scratch of that sort and the 44-byte hits it replaced held 88 bytes per hit at the sort, 32 now; at 16 threads a
  `-db` subject over 5 Mbp runs up to 16 of its chunks at once, each with its list and its sort. No rule: it acts on
  every sort, so it records no `LOSAT_X_REACH` side; with `LOSAT_X_STATS` the line
  `[X_STATS] BNSORTINPLACE sorts=<lists> hits=<hits>` at exit counts the lists sorted in place (none with `=0`, no
  line then). Tests: lib tests in `run_tests.rs` (the in-place sort against `=0`'s stable sorts on random lists with
  forced ties, the 32-byte hit's values against the 44-byte hit's and its keys against the comparator, the grouping by
  query, no scratch taken from a pool); `tests/blastn_sort_in_place.rs` compares reports with `=0` (megablast
  `-word_size 11` against a `-db` of a 5.5 Mbp genome in two chunks, at 1 and 4 threads, gapped and `-ungapped`, and
  per-query groups at 4 threads) and reads the `[X_STATS]` line. Evidence (ws node 1 timed, 16 cores, 2026-12-06/07,
  medians, against the dev the branch had merged and `=0` in the head's binary; reports equal across arms and NCBI
  2.17.0 on every row): megablast `-word_size 11` of BlobToolKit's badger (Meles meles) contig subset against the
  mMelMel3.1 genome `-db` at 16 threads max RSS 0.71x dev (NCBI 729,700 KiB: still 1.59x NCBI, dev 2.25x), wall 0.96x;
  at 8 threads 0.75x (1.26x NCBI), wall 0.96x; at 1 thread 0.74x (0.71x NCBI), wall 0.97x (n = 3); `-word_size 7` at
  16 threads 0.78x, wall 0.89x (n = 2 dev, 1 head; NCBI over 3,600 s); `-word_size 16` 0.98x, wall 0.99x, instructions
  0.99x; a pyani pair at 1 thread 0.95x, wall 0.99x, instructions 0.99x; Sakai against EDL933 `-subject` and the `r16`
  row within 0.2 % of dev in max RSS and instructions, wall 1.00x (n = 5; `=0` against dev spreads 0.7 % in RSS and
  0.4 % in instructions on these rows).
- `LOSAT_X_BNREAD=1` (BLASTN `-db`, every task, memory; in the strict set since 2026-12-26, from the pull request that
  added it (#2411, which holds its measurements): on unless it is `0`; acts on a database sequence whose stored
  bytes and ambiguity data pass 1,250,001 bytes: every one of more than 5,000,003 letters, and one near that length
  with ambiguity data) the preliminary stage reads a long sequence's bytes where its jobs need them instead of
  keeping the whole sequence and its ambiguity data. Its block reads the sequence's length only
  (`blastn/blast_engine/database.rs` `x_read_block`; where the stored bytes alone fit 1,250,001, all of them, without
  the ambiguity data), and each loop over its chunks reads one job's bytes at a time,
  1,250,001 at most for a full chunk, into one buffer of the shared pool (`database.rs` `StageWindow`; if that longer
  read fails, the chunk's own bytes are read alone). NCBI lends the mapped volume and each job sees its chunk
  (`seqsrc_seqdb.cpp:323-328, 375`; `blast_engine.c:243-250`). Every block check stays at the block, and a failed read
  of a chunk is its block's error; what fails differently is in
  `docs/decisions/OWNER_DECISIONS.d/2411.md`. `=0` reads every block whole, as before, and no chunk reads; blocks of
  several sequences and the other sequences are read as before at both values. The traceback, and the re-evaluation of
  an `-ungapped` search where the block does not hold all of the sequence, read only the last stored byte and the
  ambiguity data of a sequence of `LOSAT_X_BNTBRANGEMIN` bases or more (default 1,048,576) and decode its letters from
  the file in pieces of at most 64 KiB (`seqdb/volume.rs` `XListedLetters`; `database.rs` `x_read_listed`), as NCBI
  touches only the bytes it decodes (`seqdbvol.cpp:1540-1592`); `=0`, `LOSAT_X_BNDECODE=0`, WebAssembly and a damaged database's irregular offsets read
  the sequence whole. With `LOSAT_X_STATS=1`,
  `[X_STATS] BNREAD reads=<n> bufs_high=<n>` counts the preliminary stage's reads of chunks and the most of their
  buffers in use at once. Tests:
  `blast_engine/database_stage_read_tests.rs`, `tests/blastn_chunk_bytes.rs` and, for the traceback,
  `seqdb/volume_tests.rs`, `seqdb/damaged_files_tests.rs`, `tests/blastn_db_search.rs` and
  `tests/blastn_db_hard_long.rs`.
- `LOSAT_X_BNTBRANGE=1` (BLASTN `-db`, every task, memory and time; in the strict set from the pull request that added
  it (perf/bn-tb-range, evidence at the end of this entry): on unless it is `0`)
  the traceback of a database search (`blastn/blast_engine/database.rs` `traceback_listed`) decodes a sequence of
  1 Mi bases or more to BLASTNA only in the ranges of the HSPs the preliminary stage kept of it, as NCBI's partial fetch
  does: each HSP widened by 1024 bases on both sides within the sequence, sorted by start, and merged into the range
  before unless it starts more than 1024 bases after its end (`x_partial_ranges`; `BLAST_SetupPartialFetching`,
  blast_traceback.c:1320-1370, blast_seqsrc.c:467-519), with `FENCE_SENTRY` (201) before and after each range inside
  the sequence (`seqdb` `x_nucleotide_blastna_ranges`; `GetAmbigPartialSeq`, seqdbvol.cpp:1541-1600). The buffer holds
  pieces of the sequence, one after another (`seqdb::BasePieces`): the ranges and every letter that the alignment of a
  kept HSP can read (`traceback_hsp::x_trace_read_span`, below: about 3,000 letters and the rest of the query on each
  side). The offsets stay the whole sequence's; each call takes the piece it reads and that piece's first offset
  (`TracedLetters::piece_with`, `piece`), and one that no piece holds counts as a fence. The buffer is zeroed by the allocator (from
  1 MiB on it is mapped with 64-bit glibc, and its pages outside the ranges are never written). Before, it had the whole
  length: Wasm's dlmalloc writes every byte it gives, so there each thread of the traceback held a chromosome at one
  byte per base. The traceback kernels stop at a fence as NCBI's do; their
  fence branches count on the thread (`blastn/alignment/x_fence.rs`), every traceback call compares the count around
  it and marks the sequence (`BlastnSubjectRef::x_fenced`, also in the `LOSAT_X_QGROUPPAR` tasks; a call made ahead of
  the ordered loop returns `XSpecTraceback::Fenced`, and the loop marks the sequence when it takes that value, not for an
  HSP it finds contained, for which NCBI makes no call), the traceback loop makes no HSP once it is marked, and `traceback_listed` drops the ranges, decodes the
  sequence in wider ones and traces it again, once, from the same kept HSPs. The wider ranges are the same widening and
  merging of what the alignment of each kept HSP can read (`traceback_hsp::x_trace_read_span`): the HSP's span, 12 bases on each
  side of its seed, and the subject window that `AdjustSubjectRange` leaves for each diagonal its alignment can start
  on. So the alignments meet no fence on the second ranges. Only the re-evaluation's extension of an HSP over identical
  letters (`reevaluate_hsp_with_ambiguities_gapped`, blast_hits.c:617-638) can leave them; a fence that stops it is
  counted too (`BlastnSubjectRef::x_walk_fenced`), and the sequence is then decoded whole and traced once more, which
  `LOSAT_X_BNTBRANGELOG` counts. On the first ranges such a stop counts only where NCBI does not fetch in parts: where
  it does, its extension stops at the same fence and it keeps that result. NCBI traces the query lists of a sequence in
  turn, though, from the last query to the first, and only the first list that meets a fence and the later ones on
  the whole sequence: the lists before keep what its partial fetch gave. So where NCBI fetches in parts and the sequence has several
  lists, an extension on the second ranges that passes an end of the first ones is counted too
  (`BlastnSubjectRef::x_walk_ends`, `x_fence::x_walk_crosses`), and after such a count the lists are traced in turn as
  NCBI traces them, on the first ranges and then on the whole sequence. (NCBI has no wider ranges: it refetches the whole sequence and
  traces the list again from its copy, blast_traceback.c:307-310, 516-520, 1651-1688; LOSAT did so too before the
  second ranges.) An alignment or extension that met no fence read only decoded bytes, which are the
  whole decode's (the ambiguity runs applied in stored order, each to the ranges it overlaps), so it is the one of the
  whole decode. NCBI turns partial fetching on per database (longest sequence at least 5000, mean length at least 2048,
  seqsrc_seqdb.cpp:234-260); LOSAT decides per sequence (a shorter one is decoded whole: its BLASTNA is small). Since
  #2294 the ranges take the ambiguity runs that the test for damage read (decoded once). A damaged sequence, whose
  slices may not hold the whole sequence's letters (its ambiguity runs' offsets decrease, `na8_runs_descend`, or its
  ambiguity data are shorter than their count, `reach`; makeblastdb writes neither), takes the path of the switch `0`
  whatever its length: where NCBI fetches in parts (a gapped search of a database with partial fetching) NCBI's lists in
  turn on the slices, with data shorter than their count the error of the slices' decode where they end past the data
  (before any list), else the error of NCBI's read past them where a list meets a fence and else the check of the
  reports' reads (`BlastnDatabase::overruns`); elsewhere (`-ungapped`, or a database without partial fetching) the whole
  decode, or with data shorter than their count that error. Before #2294 a damaged sequence of 1 Mi bases or more took
  the ranges instead, its lists traced at once (with data shorter than their count without the check of the reports'
  reads): a fix toward NCBI on damaged databases. Test variables (not in the strict set, read once):
  `LOSAT_X_BNTBRANGEMIN=<bases>` the shortest sequence decoded in ranges (0 = every sequence; default 1,048,576),
  `LOSAT_X_BNTBRANGEPAD=<bases>` NCBI's 1024 (16 to 1,048,576: the start of a
  gapped alignment reads up to 11 bases on each side of the seed outside the kernels' fence tests), so that the tests
  meet fences; `LOSAT_X_BNTBRANGELOG=1` prints one line at exit: `sequences in ranges`, those `traced again` after a
  fence, the `bases` of the first, the bases `in ranges` and those the buffers `held`, the `bases traced again` (the lengths of
  the second), those `in retrace ranges` and `held again`, and the sequences `traced again whole`: those whose second trace did not stand, traced once more
  on the whole sequence, or list by list, where only the first fenced list and the later ones are. Tests: the unit tests of `database.rs` (NCBI's
  ranges; the decode in ranges against the whole decode on the `nucl_mv` fixture; a fenced sequence traced again on its
  reads; several lists in turn) and `traceback_hsp.rs` (the span holds every window), `purge_endpoints.rs` (an extension that a fence stops),
  `tests/blastn_db_search.rs` (four tasks on EDL933 with `LOSAT_X_BNTBRANGEPAD=16` against `LOSAT_X_BNTBRANGE=0`, and
  an extension past the second ranges and past the first, at either end of an HSP, and two queries in one batch in both orders) and `seqdb/volume.rs` (the runs over ranges against the
  whole decode with shuffled runs, offsets of 2^31 and more and runs past the end); the gate runs every BLASTN fixture, the `-db` fixtures
  at 1 and 4 threads, `check_losat` and the capture with `LOSAT_X_BNTBRANGEMIN=0` (all sequences in ranges, no
  sequence traced again) and with `LOSAT_X_BNTBRANGEPAD=16` too (279 of the 371 sequences of the `-db` fixtures met a
  fence and were traced again, whole at that time), all equal to NCBI 2.17.0's bytes; the shadow found no difference.
  `check_losat` searches `-subject` only, so it decodes nothing in ranges: a gate of the second trace needs `-db`
  searches with `traced again` above 0. That of the second ranges (2026-12-30): 144 `-db` searches in the four tasks at 1
  and 4 threads, with one and seven queries, on a database that NCBI fetches in parts and on one that it does not, at the
  default minimum and pad, with `LOSAT_X_BNTBRANGEMIN=0`, and with `LOSAT_X_BNTBRANGEPAD=16` too; every sequence of the
  last was traced again, none whole, all equal to NCBI 2.17.0's bytes.
  Measured on the workstation (v4-B session 14, `results/b16b/`; every output equal to NCBI 2.17.0's, the same with
  and without the switch). 1,500 D. melanogaster 2L cDNAs x the D. melanogaster genome `-db` (62 of its sequences of
  1 Mi bases or more traced by blastn, 1,236.6 M bases, 79.9 M of them in ranges; dc-megablast 10, 216.7 M, 5.0 M; no
  sequence traced again). Max RSS (node 0, untimed, v4-MEM's `mem_run.py`, rotated order, 3 runs each, `mem1.tsv`),
  median with / without the switch (NCBI): dc-megablast at 16 threads 129 / 281 MiB (188), at 8 threads 111 / 187 (193);
  blastn at 16 threads 205 / 331 (388), at 8 threads 146 / 273 (361); megablast and dc-megablast of 100 16S x 28,036 16S
  `-db` at 16 threads (no sequence of 1 Mi bases) 84 / 81 (139) and 66 / 66 (120). Time (node 1; 16 or 8 booked cores
  with their siblings idle, a 3 s warm-up before each run, alternating order, against `LOSAT_X_BNTBRANGE=0` with the
  same binary, `ab1.tsv`), per-pair median: dc-megablast at 16 threads x0.918 (8 pairs, 0.903-0.953), at 8 x0.904 (8,
  0.868-0.957); blastn at 16 x0.854 (6, 0.834-0.865), at 8 x0.866 (6, 0.861-0.886); megablast of the 16S cells at 16
  x0.995 (4, 0.979-1.017); again on the pull request's code (`ab2.tsv`): megablast of the D. melanogaster cells at
  16 threads x0.815 (8, 0.788-0.844; max RSS 263 against 313 MiB), at 8 x0.845 (6, 0.806-0.886; 263 against 308),
  dc-megablast at 16 x0.928 (6, 0.865-0.946). User-space instructions x0.958-0.968 (megablast x0.73): the whole
  sequences' decoding is gone.
- `LOSAT_X_DBIDXREAD=1` (every program's `-db`, memory; in the strict set since 2026-10-19 (perf/db-index-pread, evidence
  at the end of this entry): on unless it is `0`; it acts on every volume a program opens, with no rule of its own, so it
  is not recorded (`LOSAT_X_REACH`; class `always` since #2389)) the index file of each volume
  (`.pin` / `.nin`) stays open after the volume is opened, and the reader reads the ranges of its offset arrays that it
  needs by position (`seqdb/index.rs` `IndexFile::open`): a block's sequence (and ambiguity) offsets with one read when
  the block is read, a header's two offsets when a title is read, the offsets after a block's first sequence in windows
  of 1,024 entries and more when the next block is planned (the end of the volume first, one entry), and the block's
  offsets for BLASTP's diagonal offset of the next block. Without it the whole index file is read into a buffer when the
  volume is opened and the arrays are held until the end of the run: 4 bytes per sequence for the header offsets and 4
  for the sequence offsets (and 4 for the ambiguity offsets of a nucleotide volume), 296 MiB for UniRef50 (38.8 M
  sequences, five volumes) with a 133 MB buffer of the largest volume while it was checked. The open checked the arrays
  in both forms (ascending offsets, the protein sentinel bytes, the nucleotide ambiguity offsets inside their sequence's
  data), this one in one pass that read 1 MiB at a time, with the same errors in the same order, until line D2b
  (2026-11-26) dropped those checks from the open, as NCBI's constructor makes none of them (an offset out of order is
  handled where it is read); since line RG item T8k (2026-12-01) neither form checks at the open that the arrays lie
  inside the file either, as NCBI's constructor reads none of them: an entry past NCBI's mapping of the file is refused
  where it is read (`IndexFile::entries_at`), alike in both forms. The checks of every title that the block search of
  `LOSAT_X_BPQBLOCK` runs before it starts (and, until 2026-11-03, the report streaming of `LOSAT_X_RPTSTREAM` of
  blastn) read the headers in ranges of 1,024 sequences (one read of the index file and one read of the header file per
  MiB, `SeqDb::visit_deflines`) instead of two reads per sequence (blastn's check also read the ambiguity data of every
  sequence in such ranges until 2026-11-03, when the check and its readers `SeqDb::check_ambiguity` and
  `visit_ambiguity` were removed). Every value read is the one of the held arrays, so blocks, reports and errors do not
  change; a read of the index file that fails after the volume was opened is a LOSAT error of the read of the block (or
  title) that needs it. Until D2b, every range of the arrays read again after the open had to keep the order the open
  checked (the header and sequence offsets ascending, each ambiguity offset inside its sequence's data): an index file
  changed in place during a run was a database format error ("... differ from those checked at open (the file changed)")
  instead of a subtraction that underflows. Like NCBI (which keeps the index file mapped, `seqdbfile.hpp` `m_Lease`), a
  volume now holds three open files (index, header, sequence) instead of two (since wpub-db-names, 2026-12-21, the
  header file only where the volume has a hit). Evidence 2026-10-19 (perf/db-index-pread,
  ws node 0, untimed memory with `RssAnon` sampled every 0.2 s; `blastp -db` UniRef50 outfmt 6, every output equal to
  NCBI 2.17.0's): peak anonymous memory with the switch / dev 0797cc40 / NCBI: q1 n1 3.5 / 300 / 8.8 MiB, q1 n8
  18.5 / 315 / 72.6 MiB, q10 n8 44.4 / 340 / 99.6 MiB, q100 on volume `uniref50.04` n4 38.6 / 88.0 / 84.5 MiB, q100 on
  `uniref50.03` n8 104.5 / 222.8 / 133.5 MiB (max RSS q1 n8 24 / 379 MiB, NCBI 11.6 GiB with the mapped files); the
  same binary with `LOSAT_X_DBIDXREAD=0` 346 MiB on q1 n8. Timed (same binary on / off, 8 cores of node 0 with their
  siblings idle, warmed, order alternated): median ratio of wall time x1.005 (0.965-1.073, 8 pairs) OrthoFinder
  blastp-fast Species4 x BlastDBSpecies6, x1.000 (0.996-1.020, 8) Swiss-Prot q100, x1.004 (0.998-1.014, 8) megablast
  16S q100, x0.971 (0.940-1.003, 4) `uniref50.04` q100 (max RSS 53-56 against 104 MiB). Gates: ci_fast all programs
  with the switch, with `=0` and with `LOSAT_X_DEFAULT=0` (223 cases, 0 failures each); `-db` fixtures of every program
  at 1 and 4 threads under the shadow (0 differing, the exit line `identical` in every run that ends without an error).
- `LOSAT_X_BPLISTEDLEAN=1` (BLASTP `-db`, memory; in the strict set from the pull request that added it (perf/bp-db-tail,
  evidence at the end of this entry): on unless it is `0`; acts for every task
  with `-db`, in the search of all queries and in the blocks of `LOSAT_X_BPQBLOCK`, with no rule of its own, so it is not
  recorded (`LOSAT_X_REACH`; class `always` since #2389); with `LOSAT_TIMING`, one line per search, `[TIMING]
  x_bplistedlean: titles=lean` or, with `=0`, `titles=records`) the reports of a `-db` search read the letters of
  the listed subjects (every subject of the preliminary hit lists, `ListedSubjects`) from their stored residues and hold
  the titles of the reported subjects only (`blastp/blast_engine/database/x_listed_lean.rs`). Without it
  `ListedSubjects::read_titles` makes one record per listed subject, with its letters in ASCII and its title (empty for a
  subject in no final hit list), and the `stitle` field copies every title into an `Arc` (outfmt 0 did so too
  until #2553). With it the same titles are read in the same order with the same errors into one `Arc` per reported subject (the others share one
  empty title), outfmt 0 and `stitle` borrow them, and the two readers of letters (the recount of the HSPs with
  pyrrolysine, `recount_pyrrolysine_identities`, and the O of rendered rows, `restore_displayed_o`) read a stored residue
  as `ncbistdaa_to_ascii` gives it, which is how the records' letters are made (`blast_engine.rs` `ShownSubjects`), so
  reports and errors do not change. Evidence 2026-10-20 (perf/bp-db-tail, workstation,
  probe build): `blastp -db` UniRef50 q100 at 32 threads lists 70,701 subjects (50.8 MB of letters) for the first batch
  of 91 queries; the records added 41 MiB and the two title copies 10 MiB of anonymous memory in the main heap.
  Measured (head de4b6401, workstation): that run on / off in one job (node 1) peak RssAnon 286 / 337 MiB (max RSS
  282 / 327 MiB; NCBI 195 MiB), wall 538 / 543 s, the same output (= NCBI). Instructions (`perf stat` `:u`, 8 threads,
  on / off) x0.997 OrthoFinder blastp-fast Species4 x BlastDBSpecies6, x0.9995 Swiss-Prot q100 outfmt 6, x0.9993 the
  same with outfmt 0, x1.000 `uniref50.04` q100. Timed (same binary on / off, 8 cores of node 0 with their siblings
  idle, warmed, order alternated): median ratio of wall time x0.992 (0.977-1.016, 8 pairs) OrthoFinder, x0.999
  (0.980-1.008, 10) Swiss-Prot q100, x0.935 (0.878-1.034, 6) the same with outfmt 0, x1.000 (0.946-1.074, 8)
  `uniref50.04` q100; max RSS 123 / 166 MiB Swiss-Prot q100, 139 / 182 MiB with outfmt 0. Gates: `cargo test` (87
  binaries, 1,993 passed); ci_fast all programs with the switch, with `=0` and with `LOSAT_X_DEFAULT=0` (223 cases, 0
  failures each); blastp `-db` fixtures at 1 and 4 threads under the shadow (52 rows, 0 differing, the exit line
  `identical` in every run that ends without an error).
- BPREDODBSUBJ (graduated 2026-10-27, in the set since 2026-10-22 (perf/bp-redo-db-subjects, evidence at the end of
  this entry); no variable; always on; acts for every task with `-db`) (BLASTP `-db`, memory) the composition redo
  reads the subject of each match from the database when
  it redoes the match, as NCBI does (blast_kappa.c:1381-1385), instead of a copy of every listed subject made before the
  redo (`blastp/x_redo_subjects.rs`, `blastp/blast_engine/database/x_redo_db_subjects.rs`). The previous path,
  `ListedSubjects::read`, copied the residues of every subject of the preliminary hit lists, which the redo and the
  reports read; it is gone (a `cfg(test)` form of `read` remains for the unit tests of the titles).
  `ListedSubjects::x_list` keeps their ordinal ids and lengths (from the index; the estimate of
  `LOSAT_X_BPREDOLPT` reads the lengths), every redo path and the first Newton problems of the Newton lanes read a
  match's stored residues with `SeqDb::read_sequence` and drop them after the match (the Newton problems read ahead of
  the redo and the redo reads again: keeping the reads ahead for the redo raised the maximum resident set; the
  one-thread loop reads after the early termination test, as NCBI, and after the Newton problems; the parallel paths
  read the matches they compute ahead of the test's replay), a read that finds a pyrrolysine (O) sets the subject's
  flag, and after the redo `ListedSubjects::x_read_shown` reads the subjects of the final hit lists again for
  the reports. Where every report is tabular rows of the default fields or Seq-aligns, which read the letters only to
  recount the HSPs whose query or subject has a pyrrolysine (O), it keeps the residues of the subjects with an O (read
  again only where the flag is set: the redo read every final subject) and of the subjects of the HSPs whose query has
  one; otherwise those of every final subject; those of every listed subject when the reports make records
  (`LOSAT_X_BPLISTEDLEAN=0`); the others keep their lengths. The redo reads the same
  stored residues and the reports the same letters and lengths, so reports do not change. A reader error of the redo's
  reads is the error that the copy's read gave, reached in the redo and only for a subject that the redo reads; only a database
  changed after its preliminary read can fail there. The reports are held by the frozen NCBI `-db` fixtures
  (`db.o_stored.*` for stored O) and by `tests/blastp_redo_db_subjects.rs`, which compares the reports of every redo path and
  residue set with the one-thread search. Evidence 2026-10-21 (perf/bp-redo-db-subjects, head 90bb60f8, workstation; the same binary on / off in one job):
  `blastp -db` UniRef50 q100 at 32 threads (node 1, untimed) peak RssAnon 235 / 289 MiB (max RSS 229 / 280 MiB; NCBI
  195 MiB), wall 541 / 543 s, the same output (= NCBI); Swiss-Prot q100 peak RssAnon 91.5 / 121.0 MiB at 8 threads and
  101.4 / 130.1 MiB at 16 (medians of 2 pairs; NCBI 125 and 136 MiB). Instructions (`perf stat` `:u`, 8 threads, on /
  off) x1.0007 OrthoFinder blastp-fast Species4 x BlastDBSpecies6, x1.0002 Swiss-Prot q100 outfmt 6, x1.0003 the same
  with outfmt 0, x1.000 `uniref50.04` q100. Timed (8 cores of node 0 with their siblings idle, warmed, order
  alternated): median ratio of wall time x0.997 (0.991-1.001, 8 pairs) OrthoFinder, x0.995 (0.986-1.083, 10)
  Swiss-Prot q100, x1.002 (0.973-1.066, 8) `uniref50.04` q100; max RSS 94 / 123 MiB Swiss-Prot q100, 121 / 121 MiB
  OrthoFinder, 54 / 54 MiB `uniref50.04` q100 (untimed, 3 rounds: 54.6 / 52.8 MiB; keeping the reads ahead of the
  Newton problems for the redo read 61.9 MiB). Gates: `cargo test` (94 binaries, 2,065 passed); ci_fast all programs
  with the switch, with `=0` and with `LOSAT_X_DEFAULT=0` (223 cases, 0 failures each); blastp `-db` fixtures at 1 and
  4 threads under the shadow (59 rows, 0 differing, the exit line `identical` in every run that ends without an
  error).
- `LOSAT_X_BPREDOPAR=1` (BLASTP, speed; in the strict set since 2026-10-17 (perf/perfmb-default-bundle, evidence at the end of this entry): on unless it is `0`) the composition-based redo of a search with more than one thread and
  at least two matches splits its matches between the threads, as NCBI's `omp for` over its array of
  matches, in jobs of up to four consecutive matches of one query, instead of one job per query (or the
  matches of the only query with matches); the early termination test, the heap insertions and the error
  that ends the redo are then replayed on the calling thread in the order of the one-thread loop, on the
  same heaps (`blastp/x_redo_par.rs`, exactness argument in its header). The jobs run in windows of
  consecutive jobs, one `pool.install` each, that may end inside a query: at most 64 jobs per thread
  (`LOSAT_X_BPREDOPARWINDOW` below), so at most 4 x 64 x threads redone results are held before their
  replay (two budgets with a `-use_sw_tback` carry, below). A job builds its query's workspace once per window (`OnceLock`; a query that spans windows has it
  built again from the same inputs, a small cost that grows with the query's length) and its own
  parameters, prefetches the first Newton problems of its own matches with the Newton lanes (one vector
  of four, against the heaps as the window's start left them), and redoes its matches with per-worker
  scratch and the search's shared SEG store (`SEGSHARE`). A
  query's preliminary list is released after the replay of the window that holds its last match, as the
  one-thread loop releases it (BPPFREE, BPPCOMPACT). With E-values that are numbers the early
  termination test is monotone over the replay (once true for a match's E-value, true afterwards), so a
  match whose test is already true at its window's start is not computed; the replay tests it again and,
  where it is false (a NaN E-value in the heap can make it so), redoes the match on the calling thread
  with the code a job runs. A match can be ended at all only for a query whose
  batch's heaps can all be filled (with fresh heaps, the last query of a batch whose queries all have at
  least `max_target_seqs` matches) and with a best E-value above 5 x the cutoff; at a window's start, not
  when a query of its batch whose matches are all replayed has a heap that is not filled, nor among its
  query's next `max_target_seqs - n` matches (`n`: the lists its heap holds). A job with a match left open
  is at risk. A window holds at most cap(q) jobs at risk of a query q (it may hold jobs at risk of several
  queries): `threads` at first and after a window that dropped a computed match of q; otherwise cap(q)
  grows by q's jobs at risk that the window computed (doubling when it closed the window), up to the job
  budget. A computed match is dropped only in the window during which its batch's heaps fill, so at most
  one window drops matches of q, and it drops at most 4 x cap(q) of them, cap(q) <= threads + q's jobs at
  risk computed, and all used, before (the one-thread loop computes none); where q's batch's heaps never
  fill, q's windows are back to their budget after a number of windows logarithmic in q's work at risk.
  Since line RG X4-mt (2026-11-21) the path also runs the Smith-Waterman redo of `-use_sw_tback` (before, such
  a search ran the one-thread loop at every thread count): a job answers a match's heap test
  (`BlastCompo_HeapWouldInsert` before its first alignment) where the heap at the window's start makes the
  answer certain (a FALSE keeps the test's E-value and score; the replay asks the heap again with them
  and, where it answers TRUE, which only a NaN E-value in the heap can cause, redoes the match on the
  calling thread), and otherwise stops the match's redo at the test as on FALSE and leaves the test to the
  replay; a FALSE there keeps the job's result (NCBI's), a TRUE stops the replay and carries that match and
  the window's matches after it to the next window, which finishes the match (a continuation, which resumes
  the redo from the state its job kept at the test, so neither the composition adjustment nor the first
  round's score-only scan runs twice) and every carried match whose test is TRUE for certain, and the replay
  keeps each batch's status with the one-thread loop's own rule (core's `smith_waterman_match::SwBatchStatus`).
  A kept state (about 3.2 KB, most of it the adjusted matrix) lives from the job to FALSE or to the
  continuation's job, one per match a window holds with its carry: at most 2 x 4 x 64 x threads. A window with a carry
  takes at most a budget of new jobs, as one without, and the carried matches (in jobs of four) and the new
  jobs together are at most two budgets, so a window holds at most 2 x 4 x 64 x threads results before their
  replay, carried ones included, and a stop's serial work is linear in the carry (at most a window's; it
  reads no heap's root). One
  window drops results of q there too (a replay never stops within q after dropping a result of q), and
  cap(q) grows only by q's jobs at risk of a window whose replay passed all of q's matches in it, so each
  stopped window before it carries at most cap(q) new jobs at risk of q on to it: it drops at most
  4 x cap(q) x (1 + those stopped windows) results of q, and at most the 2 x 4 x 64 x threads results it
  holds. Evidence (head a988bc0f2, node 1 of the workstation, 8 cores, median of 3, `-db paja`, every output =
  NCBI 2.17.0 `-num_threads 1`): SicyWSV.faa 0.72 s at 8 threads against 4.36 s before (dev dab8ae2ae) and
  NCBI's 2.14 s; AP027131.faa 2.79 s against 20.52 s and 4.50 s; with `-max_target_seqs 1` and 5 0.67 /
  2.51 / 1.14 / 3.32 s (dev 3.60 / 17.05 / 4.32 / 20.01 s, NCBI 1.78 / 3.84 / 2.63 / 4.37 s); one thread
  unchanged (instructions x0.99998); max RSS at most 32.0 MiB (NCBI 74-94 MiB). UniRef50 (5 volumes,
  19 GB) with 100 human queries, `-max_target_seqs` 1 and 5, at 32 threads (head 4dba02449; no replay
  stops there, so no carry): 387 / 391 s against dev's 663 / 662 s and NCBI's 1,176 / 1,186 s, max RSS
  143 / 142 MiB (dev 249 / 245 MiB, NCBI 12,027 / 12,067 MiB with the volumes mapped); the same rows. With
  `LOSAT_TIMING=1` each search the path runs prints
  `[TIMING] x_bpredopar: matches=<n> jobs=<j> windows=<w> split=<s> ended=<e> skipped=<k> wasted=<x>
  par_s=<s> replay_s=<s>` (on one line; `split`: windows that end inside a query; `ended`: the matches the
  early termination test ended, as many as in the one-thread loop; `skipped`: those not computed;
  `wasted`: those computed and dropped; with `-use_sw_tback` the line ends with ` turned=<t>
  continued=<c> cont_stop=<a> cont_ahead=<b> cont_bound=<d> carried_max=<m>`:
  the matches whose heap test a job could not answer (its redo stopped at the test) and the replay
  answered FALSE (the job's result stands); the carried matches that a continuation in the next window
  finishes, by the reason why their test is TRUE (the stopped match itself, the exact look-ahead in a
  later query, the bound on the lists the heap holds); the most matches a replay carried). A redo that
  ends in an error prints the line
  too, with the counts of the windows replayed before the one that ended it. Diagnostics only, the output bytes do not change: the counters
  and traces of the redo count the `wasted` matches as well (`[TIMING] x_bpredofit: lists= hsps=`, the
  kappa range counters, `LOSAT_DEBUG_BLASTP_TRACE_HSP` lines), and `[X_STATS] NEWTONLANES` counts the
  prefetches of the jobs (four matches each, the one-thread loop prefetches 16 ahead). With
  the eight lanes (aarch64) a job's prefetch of at most four problems never fills eight lanes.
  Reason: the query-level redo waits for the largest query of a search (in the blocks of the human x yeast
  blastp-fast job with `LOSAT_X_BPQBLOCK=20000`, 33 % of a block's redo work at the median, 54 % at p90).
  Default ON since 2026-10-17 (perf/perfmb-default-bundle; workstation (2x Xeon Gold 6338, 16 physical cores of one
  node with their siblings idle, alternating rounds, every output the expected one; perf-mb
  `logs/defaultset_ws_report.md` unless named); a reduction is 1 - with / without the switch, the other switches of
  the candidate set on): blastp-fast of 23,879 human proteins against the yeast proteome at 16 threads -32.3 % wall
  with `-subject` (four rounds, -28.4..-39.3 %) and -19.5 % with `-db` (-13.1..-32.7 %), at 4 threads -7.0 / -4.1 %;
  exact blastp `-db` inside the rounds' spread (-7.2 %; rounds at a matched clock +4.3 %); one thread unchanged; max
  RSS -5 MiB.
- `LOSAT_X_BPREDOPARWINDOW=<jobs per thread>` (tuning variable of `LOSAT_X_BPREDOPAR`; not in the strict set,
  read once when the path first runs) the job budget of a window per thread, a positive integer. Unset or
  any other value (0, a negative number, not a number) gives 64, without a message, as the value switches of
  `utils/xswitch.rs` give their built-in value. The tests set 1 to make windows that end inside queries. The
  output does not depend on it.
- `LOSAT_X_BPREDOLPT=1` (BLASTP, speed; in the strict set since 2026-10-17 (perf/perfmb-default-bundle, evidence at the end of this entry): on unless it is `0`; acts only where `LOSAT_X_BPREDOPAR` runs,
  with more than one thread, for a window of two or more jobs) each window of the redo is computed in one
  `rayon::scope` of `min(threads, jobs)` tasks instead of a `par_iter` over its jobs (`blastp/x_redo_par.rs`,
  `x_compute_window_lpt`, exactness argument on it). Each task makes one set of scratch for its first job and
  takes the window's jobs one at a time from one counter, in the order of their estimated cost: the sum over
  the job's matches not ended before the window of query letters times subject letters, largest first, jobs of
  equal cost in index order. Each job's results go to its own slot, and the window's results are read by job
  index as without the switch, so the replay, the matches the early termination test ends and the error that
  ends the redo are those of the `par_iter` path. Without it, rayon's split of the jobs into halves and the
  spread of the last jobs' ends leave threads idle at the end of each window. Measured on the workstation
  (16 cores of one node, HT siblings idle; the human x yeast blastp-fast job at 16 threads with
  `LOSAT_X_BPSUBJRUN=1` and the redo and memory switches, without `LOSAT_X_BPLKPFLAT`; 4 alternating pairs,
  the same outputs): with the switch off the redo windows (`par_s` of the `[TIMING]` line) take 1.56 s of the
  7.84 s with `LOSAT_X_BPQBLOCK=50000` and 2.05 s of 10.60 s with 20,000; with it on, 7.84 -> 7.56 s
  (x0.964) and 10.60 -> 10.17 s (x0.960), the windows' time 1.56 -> 1.28 s and 2.05 -> 1.63 s; max RSS
  101.8-103.0 -> 99.9-102.6 MiB and 82.6-85.1 -> 80.5-81.9 MiB. (The idle time at the windows' ends that
  motivated it was measured before, on a build with `LOSAT_X_BPLKPFLAT=1`, #221, not on main, where the
  job takes 6.9 s / 8.9 s: 0.39 / 0.77 s, of which the largest single job explains 0.01 / 0.10 s;
  perf-mb-20261014 `logs/split2_report.md`.) With `LOSAT_TIMING=1` the `[TIMING] x_bpredopar:` line ends
  with ` lpt_windows=<w>`, the number of windows that ran with the switch (windows of one job and runs at
  one thread have none). Memory: one scratch per task instead of one per rayon work unit.
  Default ON since 2026-10-17 (perf/perfmb-default-bundle; workstation (2x Xeon Gold 6338, 16 physical cores of one
  node with their siblings idle, alternating rounds, every output the expected one; perf-mb
  `logs/defaultset_ws_report.md` unless named); a reduction is 1 - with / without the switch, the other switches of
  the candidate set on): blastp-fast of 23,879 human proteins against the yeast proteome (`-subject`) at 16 threads
  -8.6 % wall (four rounds at a matched clock, -3.8..-10.5 %), at 4 threads -1.3 %; with `-db` inside the rounds'
  spread (rounds at a matched clock -10.2 % blastp-fast, +1.3 % exact); max RSS within 3 MiB. It acts only with
  `LOSAT_X_BPREDOPAR`.
- BPREDOWINEXPAND (graduated 2026-10-27, in the set since 2026-10-22 (perf/bp-redo-window-expand, evidence at the
  end of this entry); no variable; always on; acts only where `LOSAT_X_BPREDOPAR` runs, with the compact lists of
  BPPCOMPACT) (BLASTP, memory) the redo in windows expands the compact preliminary lists as its windows reach them instead of
  the lists of all queries before the redo (`blastp/x_redo_par.rs`, `XExpandAhead`). Before each window the lists from
  the first one not expanded are expanded in query order, by the same `x_expand_hit_list`, until the queries expanded
  from the window's start hold more jobs than the window's budget (or every list is expanded); a query's jobs are its
  matches in jobs of up to four, counted from its compact list as from its expansion. A window holds at most its
  budget and then reads the next job (one query's), so the window and the first match after it lie within expanded
  lists (asserted after each window), and the windows, the replay, the matches ended and the lists released are those of the full
  expansion. The match counts that the early termination bound (`x_end_above`) and the choice of the path read are
  counted from the compact lists. Where the path does not run after all (fewer than two matches), every list is expanded before
  the other paths (the only expansion before the previous switch existed). The expanded lists held at a time are those of the queries of about one
  window (with `-use_sw_tback` also those of the queries of the matches that a stopped replay carries behind
  the window's start, fewer than two budgets' results, while the lists read ahead stay one budget's: about
  three budgets, two with the carry and one read ahead, with the lists of the first carried query and of the
  last query read ahead whole; unit test `a_carry_holds_the_expanded_lists_of_about_three_budgets`), and each query's
  compact list is freed
  when it is expanded.
  Evidence 2026-10-20 (v4-D12 s3 probe, workstation): in `blastp -db` UniRef50 q100 at 32 threads the expansion of all
  91 lists of the first query batch (194,347 HSPs of 168 bytes) added 31 MiB to the main heap before the redo, which
  ran in 10 windows. Measured (head 6ef84094, workstation, on / off in one job): that run (node 1, the branch merged
  with `LOSAT_X_BPLISTEDLEAN`'s pull request) peak RssAnon 268.0 / 286.2 MiB (max RSS 258.1 / 276.2 MiB; NCBI 195
  MiB), wall 539.7 / 539.9 s, the same output (= NCBI), the same 10 windows; the end-stage rise 67.9 / 86.6 MB. Less
  than the 31 MiB of the full expansion: with it, the allocations after the redo fitted into the memory that the
  released lists left in the main heap. Swiss-Prot q100 at 8 threads, max RSS (median of 3 pairs): 119.6 / 123.6 MiB
  merged as above, 139.6 / 139.6 MiB with outfmt 0, and 166.4 / 165.4 MiB on the branch alone (without the lean titles
  the ASCII records made after the redo reused the released lists' memory). Instructions (`perf stat` `:u`, 8 threads,
  on / off) x1.000011 OrthoFinder blastp-fast Species4 x BlastDBSpecies6, x0.999987 Swiss-Prot q100 outfmt 6,
  x0.999980 the same with outfmt 0, x0.999998 `uniref50.04` q100. Timed (same binary on / off, 8 cores of node 0 with
  their siblings idle, warmed, order alternated): median ratio of wall time x1.001 (0.958-1.048, 8 pairs)
  `uniref50.04` q100 (max RSS 49 / 53 MiB), x1.000 (0.986-1.010, 10) Swiss-Prot q100, x1.000 (0.995-1.003, 8)
  OrthoFinder. Gates (head 1273374d): `cargo test` (88 binaries, 2,018 passed); ci_fast all programs with the switch,
  with `=0` and with `LOSAT_X_DEFAULT=0` (223 cases, 0 failures each); blastp `-db` fixtures at 1 and 4 threads under
  the shadow (56 rows, 0 differing, the exit line `identical` in every run that ends without an error).
- `LOSAT_X_BPSEGWIN=<entries>` (BLASTP, memory; in the strict set from the pull request that added it (perf/bp-seg-win,
  evidence at the end of this entry), a value switch: an integer of 2 or more, else 4,096; `=0` turns it off; acts only
  where the redo runs in windows, `LOSAT_X_BPREDOPAR` (more than one thread and at least two matches)) after a window of
  the redo is computed, the search's store of SEG-masked subject ranges (`blastp/kappa.rs` `XSharedSubjectRanges`,
  SEGSHARE) is emptied when it holds that many entries or more (`blastp/x_redo_par.rs` `x_bp_seg_win`,
  `XSharedSubjectRanges::x_len` / `x_clear`) instead of holding every range the search masked until the redo ends; a
  smaller store is kept for the next windows, as without the switch. A later window that reaches a range again masks it
  again and computes its composition again (the SEG cache entry keeps it for the redo): an entry is a function of its key (the subject, the
  range and the SEG parameters), so it gets the same bytes, bias flag and composition, and reports do not change (lib
  test `windows_with_the_seg_store_emptied_after_each_equal_windows_with_one_store`: windows computed with the store
  emptied after each and with one store give the same results, every field; `tests/blastp_redo_memory.rs` with the
  default, `=2` and `=0`: the CI fixtures' stores stay below 4,096 entries, so they reach the emptying only with `=2`).
  In `blastp -db` q100 x `uniref50.03` at 8 threads the store held 68,795 ranges (12.6 MiB of letters) at the end of the
  first query block's redo, and emptying it masks 16 % more ranges there (v4-MF REPORT §6.4); with the rule the store
  there is emptied every few windows (the first block's 40 windows hold about 2,000 entries each: 78,501 SEG calls
  against 79,963 with `=2`), and its peak RssAnon does not differ from `=2`'s beyond the runs' spread (4,096 entries
  61.6 MiB, 1,024 entries 62.8, `=2` 63.6; median of 3 runs each, 60.9-64.5). The 177 WSSV proteins x the 86 PajaWSV
  proteins at 8 threads (2 windows) hold 86 entries, which the rule keeps: emptied after every window (`=2`) they free
  no memory (26.6 MiB either way, s12) and the SEG calls go from 89 to 174. Why the rule: emptying that store read x1.024
  wall (x1.012 user) against both switches `=0` on the workstation (v4-D12 s12, node 1, warmed 3 s, 20 rounds, `wait4`;
  in s12b's run x0.997 wall, x1.006 user against the default, which keeps it), so it is skipped where nothing comes
  back. Evidence 2026-10-25 (v4-D12 s12b, workstation, head 0bd4f0a4 on dev 51234c2a, every report identical and the
  same as NCBI's), with `LOSAT_X_BPLKDROP` below; peak RssAnon, untimed, node 0, median of 2 runs (q100) or 3 (WSSV),
  MiB, dev / both switches / both `=0`: q100 x `uniref50.03` at 8 threads 91.9 / **62.2** (5 runs, 60.9-64.0) / 92.5
  (NCBI 150), at 16 threads 105.3 / **95.0** / 106.9 (NCBI 155); WSSV x PajaWSV at 8 threads 26.3 / **24.6** / 26.7
  (NCBI 15.8), at 16 threads 34.1 / **31.0** / 34.1 (NCBI 19.6-20.0). Max RSS (max of `time` %M and VmHWM) q100 x
  `uniref50.03` 100.0 -> 71.4 MiB at 8 threads, 113.4 -> 103.2 at 16. Each switch alone (v4-D12 s12, head 9380a251 on
  dev 31f36ab0, the store emptied after every window, median of 2): q100 at 8 threads 71.8 (`LOSAT_X_BPSEGWIN` only) and
  85.8 (`LOSAT_X_BPLKDROP` only) against dev 92.7, at 16 threads 104.2 and 105.1 against 105.4. One thread does not run
  the redo in windows, and its peak is not in the redo: WSSV 12.5 MiB in every arm (NCBI 10.3), 3,000 human proteins x
  yeast (`-evalue 0.001`) 25.1 -> 24.6 (NCBI 12.2); `perf stat` `:u` (s12, node 0, median of 3, against dev):
  instructions x0.99996 WSSV, x1.00000 human x yeast. Timed (node 1, warmed 3 s, order alternated, against the dev
  binary): WSSV x PajaWSV at 8 threads x0.997 (0.953-1.096, 10/20 below 1; user x1.005; s12b, `wait4`); s12 (`time` %e,
  both switches emptying after every window): human x yeast x0.998 (0.992-1.010, 8 pairs) at 8 threads and x0.999
  (0.986-1.023, 8) at 16, q100 x `uniref50.03` x0.995 (0.993-1.004, 3) at 16, WSSV x PajaWSV x1.000 (0.938-1.000, 16) at
  16. Gates (s12b, 0bd4f0a4): `cargo test --all-features` (11 binaries, 2,534 passed); ci_fast all programs with the
  switches and with both `=0` (223 cases, 0 failures each) and blastp with `LOSAT_X_BPSEGWIN=2` (28 cases, 0 failures);
  blastp `-db` fixtures at 1 and 4 threads (162 rows, 0 differing); `switch_reach_check` 0 failures.
- `LOSAT_X_BPLKDROP=1` (BLASTP, memory; in the strict set from the pull request that added it (perf/bp-seg-win, evidence
  in the `LOSAT_X_BPSEGWIN` entry above): on unless it is `0`; acts for every task, with `-subject` and `-db`) the
  search's lookup table is dropped after the preliminary stage, before the composition-based redo
  (`blastp/blast_engine.rs` `x_lookup_after_prelim`), instead of at the search's end: nothing reads it after the
  preliminary stage. It is kept to the end, as without the switch, only where the search gives its vectors to a spare of
  the block search that a later block's build takes (`LOSAT_X_BPLKPFLAT`, `LOSAT_X_BPLKPAHEAD`,
  `blast_engine/x_lookup_ahead.rs` `XAheadBlock::x_table_taken_later`): in the block search of `LOSAT_X_BPQBLOCK` with
  more than one thread: for exact blastp, every block but the last two where the build ahead acts (block i's vectors go
  to the build of block i + 2, which starts when block i + 1's table is ready); for blastp-fast where the build
  ahead acts, none (block i's thread gives the table's vectors to the spare right after the preliminary stage,
  `XAheadBlock::after_prelim`, for Phase 2 of block i + 1's build, so the switch has nothing left to drop); and
  every block but the last where only
  `LOSAT_X_BPLKPFLAT` acts (the next block's own build takes them). So the builds reuse the vectors as before, and only
  the tables that nothing reuses leave early. Reports do not change (`tests/blastp_redo_memory.rs`, which also shows by
  `LOSAT_X_REACH` that a block search of several blocks keeps the tables of its first blocks).
- `LOSAT_X_BPLKREUSE=1` (BLASTP, memory; in the strict set from the pull request that added it (perf/bp-n1-lkreuse):
  on unless it is `0`; exact blastp (`-task blastp`, the table built in place), `-subject` and `-db`)
  in the block search of `LOSAT_X_BPQBLOCK` where no table is built ahead of its block (`LOSAT_X_BPLKPAHEAD` acts with
  more than one thread; so: one thread, Wasm without threads, or `LOSAT_X_BPLKPAHEAD=0`), each block's search gives its
  table's backbone, overflow and pv vectors back to the block search (`x_query_blocks::x_bp_aa_block_spare`) at its
  end, and the next block's build takes them (`lookup/x_lut_direct.rs` `XAaSpares::x_build_on_block_spare`): cleared
  and zero-filled to the new table's sizes, and a vector short of its size grows by a reallocation of its own
  allocation (`reserve_exact`), never by a new allocation and a free. Without the switch each block allocated its table
  and `LOSAT_X_BPLKDROP` freed it before the redo; glibc raises its dynamic mmap threshold to the size of a freed mapped
  allocation, so the next block's table (up to that size) went to the main heap, and the heap's free space stayed
  resident below what was allocated after it (`GLIBC_TUNABLES=glibc.malloc.mmap_threshold=131072`, which keeps the
  threshold fixed, gave about the same peak as the switch: 17.5 MiB below). A reallocation does not move the threshold
  (glibc grows a mapped allocation with `mremap`). With the switch the table of every block but the last is kept until
  its search's end, as where the build ahead takes it (`LOSAT_X_BPLKDROP`); the last block's is dropped before the redo.
  Reports do not change: the vectors taken are cleared and zero-filled to the new table's sizes before the build writes
  them, as a new table is (lib test `aa_block_spare_builds_each_block_on_the_vectors_given_back` compares each table
  with a fresh build; `tests/blastp_redo_memory.rs` compares reports with `=0` at 1 and 2 threads). Evidence 2026-10-26
  (v4-D12 s14, workstation, node 0, head 591e4fc4 on dev 70d75af5, every report identical and the same as NCBI's):
  peak RssAnon at one thread, MiB, switch / `=0`, 2 runs each (Swiss-Prot 1): 3,000 human proteins x yeast
  (`-evalue 0.001`, 23 blocks) **17.6, 18.6** / 25.1, 25.1 (NCBI 12.2; `=0` with the threshold held fixed 17.5); WSSV x
  PajaWSV (2 blocks) 12.5, 12.5 / 12.5, 12.5 (NCBI 10.3); Swiss-Prot q100 (2 blocks) 73.6 / 73.4. `perf stat` `:u`
  against `=0`, rounds rotated with an A/A arm (`=0` again), load 8-39: human x yeast 12 rounds instructions x1.000006
  (the zero fill), cycles x1.000 (0.961-1.060) where the A/A arm read x1.001 (0.939-1.034), x0.999-1.002 in the 4
  quietest rounds (load 8-16); WSSV 8 rounds instructions x0.999998, cycles x1.002 (0.986-1.008), A/A x0.999
  (0.985-1.010); minor faults 13.2k -> 5.2k (human x yeast).
- `LOSAT_X_BPIHPOOL=1` (BLASTP, memory, every task, `-subject` and `-db`; in the strict set from the pull request that
  added it (perf/bp-ih-pool, v4-D12 s21-s22, `DECISIONS` 62-63): on unless it is `0`) a subject's array of initial hits
  (`BlastpSubjectScratch::init_hsps`, the ungapped hits `blastp_save_init_hsp` saves) past NCBI's first array size lives
  in one pool shared by the threads (`blastp/blast_engine/x_ih_pool.rs`). NCBI starts each thread's list at
  `MIN_INIT_HITLIST_SIZE` (100) and doubles it with `realloc` (`blast_extend.c:221-224`, `336-341`); the list is reset,
  never shrunk, for each subject, so each thread keeps the largest array any of its subjects needed. The scratch did
  the same, and each worker's malloc arena also kept the arrays its vector outgrew, so the preliminary stage held the
  sum over the threads of each thread's largest (UniRef50 q100 at 32 threads: 53 MiB of capacity, of which a subject
  used at most 0.2 MiB at any time). With the switch on the scratch holds an array of 100; a subject that fills it
  continues in an array of twice the length from the pool (the smallest that holds it, or a new one) and the scratch's
  array goes to the pool; a pool array that fills is exchanged for a larger one from the pool, or doubled in place when
  the pool has none; at the subject's end the array goes back to the pool and the scratch takes an array of 100 from
  it. The hits, their order and every value are those of the scratch's own vector (lib tests
  `hits_through_the_pool_equal_the_scratch_vector`, `threads_sharing_the_pool_keep_their_own_hits`;
  `tests/blastp_ih_pool.rs` compares reports with `=0`: `-subject` and `-db`, 1 and 4 threads, a subject past 100,
  200 and 400 hits). At one thread the pool holds the largest array, as the scratch did. `LOSAT_TIMING=1` prints
  `[TIMING] x_bpihpool: pooled=<n>` per search (the arrays that continued through the pool). After a search's
  preliminary stage the pool's arrays are freed (`x_ih_pool::release`, next to the lookup table's drop), as the
  subject loop's scratches freed theirs; without that, Swiss-Prot q100 at one thread, whose peak comes after the
  preliminary stage, kept the largest array. The comparison before the push changes the code of the fused two-hit
  loop: `=0` runs the previous allocation path, not the dev base's instructions (x0.9954-0.9959 of them, as the default).
  Evidence 2026-10-28 (v4-D12 s22, workstation, heads 4bab83fa and fece4d68 (with `release`) on dev 4403cc12; arms default,
  `=0`, and the dev base built the same way; every report identical): peak RssAnon of UniRef50 q100 `-evalue 0.001`
  at 32 threads (node 1, 50 ms samples, runs alternated) 158.5, 160.0, 161.4, 162.1 MiB against `=0` 183.1, 185.1,
  189.3 MiB (wall 402.9-403.4 against 403.3-408.3 s); q100 against a third of UniRef50 at 16 threads (4 pairs side
  by side) 63.9-72.7 against 66.0-74.5 MiB; one thread (node 0, 2 ms samples) WSSV x PajaWSV `-db` 9,192-9,240
  against the dev base 9,188-9,228 KiB, `-subject` 9,004-9,008 against 9,008-9,012, 3,000 human x
  `BlastDBSpecies6` 13,240-13,264 against 13,264-13,300, Swiss-Prot q100 76,600-78,012 against 75,340-76,720 and
  `=0` 75,628-77,748 (its peak is the last 0.4 s, the output stage, and spreads as much in every arm). Time: one
  thread (`perf stat` `:u`, node 0, arms rotated) instructions default / `=0` x0.99998-1.00000, default / dev base
  x0.9953 (WSSV), x0.9959 (human), x0.9956 (Swiss-Prot); cycles default / dev base x0.996 and x1.003 (WSSV, 4 and 8
  rounds), x0.997 and x0.995 (human, 3 and 6), x0.995 and x0.995 (Swiss-Prot, 2 and 3); 16 threads (node 1 CPUs
  32-47 warmed, 8 rounds rotated with an A/A arm, head 4bab83fa) Swiss-Prot q100 wall x1.0000 (A/A x0.9992), cycles
  x1.0008 (A/A x0.9986), `bp_hsap` wall x1.0000 (A/A x1.0000), cycles x1.0004 (A/A x1.0017).
- `LOSAT_X_BPHITSFLAT=1` (BLASTP, memory, every task, `-subject` and `-db`; in the strict set from the pull request that
  added it (perf/bp-hits-flat, v4-D12 s26, `DECISIONS` 71-72): on unless it is `0`) a subject's preliminary HSPs go to
  their queries' compact lists through one array of their positions in query order (`blastp/blast_engine/x_hits_flat.rs`)
  instead of one vector per query kept in the subject scratch (`BlastpSubjectScratch::preliminary_hits_by_query`, cleared,
  never shrunk). NCBI makes the per-query lists for each subject (`calloc` of `num_queries` pointers and
  `Blast_HSPListNew` per query with HSPs, `hspfilter_collector.c:112-153`) and hands them to the hit lists, so a thread keeps
  nothing of them; the scratch kept, per query, the most HSPs that query had in any one subject of the thread, so the
  preliminary stage held, per thread, the sum over the queries of each query's largest list (UniRef50 q100 at 32 threads:
  14.0 MiB of capacity). With the switch a stable counting sort
  (`order_by_query`: counts, ends, filled from the last HSP back) puts the positions in query order, and each query's HSPs are
  read in place from the subject's list in the order of that list, the order the per-query vectors held them in
  (`x_build_compact_preliminary_hsp_list` takes an iterator); a thread keeps 4 bytes per HSP of its largest subject and 4 per
  query. The lists, their order and every value are unchanged (lib test `x_hits_flat_order_matches_the_per_query_vectors`:
  200 random subjects, 1-5 queries, a query index past `num_queries`).
  Evidence 2026-10-30 (v4-D12 s26, workstation, head e03234b2 on dev a46c6897c; arms default, `=0`, and the dev base
  built the same way, 8 rounds rotated, peak RssAnon from 2 ms samples; every report identical across arms): UniRef50
  q100 `-evalue 0.001` at 32 threads (node 1, membind 1) 129.8 [126.9-134.7] MiB against the dev base 143.1
  [141.7-144.2] and `=0` 142.5 [139.3-144.7] (9.4-15.4 MiB lower in 8 of 8 rounds; wall x0.9982 [0.9905-1.0066]); q100
  against a third of UniRef50 at 16 threads (two runs side by side, 12 slots): the highest sample of the preliminary plateau (30-110 s) 39.9
  [39.7-40.1] against 42.0 [41.8-42.1] and `=0` 42.0 [41.8-42.1], while the peak, set by the jump after that plateau
  (about 146-151 s), spreads over 64-81 MiB in every arm (69.9 against 69.1 and `=0` 66.9);
  3,000 human x `BlastDBSpecies6` at 16 threads 37.4 [37.1-37.5] against 37.4 [37.2-37.6]; one thread (node 0) human
  12.9 against 13.0, OrthoFinder Blast0_6 19.2 against 19.2 MiB. Census (probe exp/d12s26-treeprobe 5abfcfc3, UniRef50
  q100 at 32 threads): the per-query vectors held 14.0 MiB of capacity.
  Time: one thread (`perf stat` `:u`, node 0) instructions x1.0003 of the dev base in both cases (`=0` x1.0000), cycles human x0.9985 (`=0` x0.9970), Blast0_6 x0.9971
  (`=0` x0.9984); 16 threads (node 1 CPUs 32-47 warmed 3 s, 8 rounds) Swiss-Prot q100 instructions x1.0005, cycles
  x0.9980 (8 of 8 below 1; `=0` x0.9963), wall x0.9966; human instructions x1.0003, cycles x0.9972 (`=0` x0.9966), wall
  x0.9956.
- `LOSAT_X_BPTREECELLS=1` (BLASTP, memory, every task, `-subject` and `-db`; in the strict set from the pull request that
  added it (perf/bp-tree-cells, v4-D12 s28): on unless it is `0`) the grid index of blastp's preliminary interval tree
  takes at most 1 << 14 cells per subject (`X_BP_TREE_MAX_CELLS` in `blastp/blast_engine.rs`, through
  `BlastIntervalTree::reset_with_bounds_cells`) instead of the tree's own limit of 1 << 16 (`X_MAX_CELLS` in
  `blastn/interval_tree.rs`; blastn keeps it through the unchanged `reset_with_bounds`). The grid is LOSAT's side index
  of the tree (ITREEFAST); NCBI walks the tree (`BlastIntervalTreeContainsHSP`, `blast_itree.c`) and has no grid. The
  subject scratch keeps the tree, and the grid's per-cell heads (4 bytes each) stay as large as the largest grid the
  thread has needed, so the limit bounds them at 64 KiB per thread instead of 256 KiB. A grid that would exceed the
  limit gets cells twice as wide in both offsets, as often as needed; the cell of a start point still lists every leaf
  whose box holds that point, and the unchanged predicate tests them, so the index answers as before (lib test
  `x_side_indexes_agree_with_tree_walk_on_random_hsps` runs the grid at 1 << 16, 1 << 14 and 64 cells against the walk).
  Subjects whose grid had fewer than 1 << 14 cells keep the same grid (probe exp/d12s27-tree-hist, 8 threads, subjects
  with HSPs: human x `BlastDBSpecies6` 89.6 %, Swiss-Prot q100 98.0 %, UniRef50 q100 `-evalue 0.001` 87.95 %, q100
  against a third of UniRef50 100 %). Every report is unchanged.
  Evidence 2026-11-01 (v4-D12 s28, workstation, head b20c3448 on dev b94e9844f; arms default, `=0`, and the dev base
  built the same way, rotated, peak RssAnon from 2 ms samples; every report identical across arms): UniRef50 q100
  `-evalue 0.001` at 32 threads (node 1, membind 1, 8 rounds) 118.5 [116.2-119.9] MiB against the dev base 130.8
  [128.9-133.7] and `=0` 130.2 [128.6-133.2] (11.4-14.4 MiB lower in 8 of 8 rounds; wall x0.9973 [0.9926-1.0051]); q100
  against a third of UniRef50 at 16 threads (two runs side by side, 12 slots, no subject with HSPs above the limit in the
  probe): the highest sample of the preliminary plateau (30-110 s) 39.9 [39.8-40.1] against 39.9 [39.9-40.0] and `=0` 40.0
  [39.9-40.2], and the peak 69.6 [63.1-73.9] against 71.2 [63.9-86.0] and `=0` 69.5 [60.4-78.5], so no effect shows; 3,000 human x
  `BlastDBSpecies6` at 16 threads (8 rounds) 35.5 [35.3-35.6] against 37.7 [37.2-38.3] and `=0` 37.5 [37.2-37.9]
  (1.7-3.0 MiB lower in 8 of 8); one thread (node 0, 8 rounds) human 12.9 against 13.0, OrthoFinder Blast0_6 19.1
  against 19.3 MiB (8 of 8 lower in both).
  Time: one thread (`perf stat` `:u`, node 0, 8 rounds) instructions human x0.99997 of the dev base (`=0` x1.00000),
  Blast0_6 x0.99999 (`=0` x1.00001), cycles human x0.9943 (`=0` x0.9941), Blast0_6 x0.9985 (`=0` x0.9982); 16 threads
  (node 1 CPUs 32-47 warmed 3 s, 8 rounds) Swiss-Prot q100 instructions x1.0000, cycles x0.9961 (`=0` x0.9964), wall
  x0.9949; human instructions x0.99997, cycles x0.9966 (`=0` x0.9962), wall x0.9955. blastn's machine code does not
  change: the 729 functions of the two binaries named for blastn or the tree disassemble alike with addresses
  normalized (only a blastp closure and 3 `OnceLock` helpers differ); megablast Sakai x MG1655 at one thread: instructions
  within 1,200 of 4.52 G (the run-to-run spread).
- `LOSAT_X_BPLK16=1` (BLASTP, memory; in the strict set from the pull request that added it (perf/bp-lk16, v4-D12 s19-s20,
  `DECISIONS` 59-61): on unless it is `0`; recorded for `LOSAT_X_REACH` once per table, taken where the table has 16-bit
  hits): exact blastp's block tables (`-task blastp`, the table built
  in place) hold 16-bit hits in 8-byte cells where the block's lookup query is at most 65,535 letters
  (`BlastAaLookupTable<BackboneCell16>`, `lookup/backbone.rs`: `num_used: u16` and `entries: [u16; 3]`; a cell with more
  than three hits keeps its cursor in the overflow array as a `u32` over `entries[0]` (low) and `entries[1]` (high)).
  A block's lookup query is at most about 50,000 letters (`LOSAT_X_BPQBLOCK`), so every query offset and every cell's
  hit count (at most one hit per offset) fits 16 bits; the overflow array and the cells halve (one thread, ws:
  `bp_wssv` overflow 6.20 MiB, `bp_hsap` 8.56 MiB with 32-bit hits). The table holds exactly the hits of the table of
  32-bit hits in the same order, and the fused two-hit loop (`blastp/x_seed_fused.rs`, generic over the hit type
  `XHit`: `i32`, `u16`) reads them with one `vpmovzxwd ymm, m128` for a batch of eight and the same widening load for
  the tail of fewer than eight hits (the lanes past the hits are blended away as before). Every table of every other
  program, the `-window_size 0` search (its offset-pair scan reads the 32-bit table), the query chunks of a split
  batch, `-task blastp-fast`, the reference builder (`LOSAT_DIAGNOSTICS`) and a block above 65,535 letters keep the
  32-bit table. The 16-byte tail load of a `u16` hit list may read up to 14 bytes past the list; the table keeps two zero
  cells after its backbone and eight zero hits after its overflow array so that the load stays inside the allocation
  (the padding is in no count, `longest_chain` or presence bit). The spares of the block search keep the vectors of one
  width (`XAaSpares::give16`, `x_make_room` with the width); a spare of the other width is dropped, not reused.
  Lib tests: `table_of_u16_hits_equals_the_table_of_i32_hits` (short queries, a low-complexity query, the block at
  65,535 and 65,536 letters) and `spares_serve_the_builds_of_both_widths` compare the two tables cell by cell (same
  `num_used`, same hit list, same pv, `longest_chain` and fields; the padding is zero);
  `scans_of_the_table_of_u16_hits_equal_the_scans_of_the_table_of_i32_hits` compares every cell test and scan of the
  fused loop. The tables and loops of 32-bit hits are the generic instances for `BackboneCell`/`i32`, whose reads are the
  expressions the code had before; with the switch off, every program runs the instructions of the code before
  (`perf stat` instructions:u of the dev base and of `=0` x1.0000 on three blastp cases and a blastx one).
  Evidence (ws, binary 4bcbaf70 on dev 03528945 against `=0` and the dev base, reports identical; v4-D12 s20): peak
  RssAnon at one thread (node 0, samples every 2 ms) `bp_wssv` (WSSV x PajaWSV) `-subject` 8,976-8,980 against
  12,376-12,380 KiB, `-db` 9,208-9,212 against 12,608-12,612, `bp_hsap` (3,000 human x `BlastDBSpecies6`) 13,240-13,244
  against 17,852-17,860, Swiss-Prot q100 75,316 against 75,288 (its peak is the composition stage); UniRef50 q100
  `-evalue 0.001` at 32 threads (node 1) 181.8 against 191.9 MiB (wall 406.8 against 415.3 s); q100 against a third of
  UniRef50 at 16 threads (six pairs side by side): the search stage 42.8-43.1 against 47.4-47.8 MiB, the peak (the
  traceback stage, after the table is freed) 63.2-82.1 (median 70.9) against 67.1-72.6 (median 69.4), no difference
  in rank (sum 41, 39 expected), wider spread. Time: one thread (`perf stat` :u, node 0, A/A arm) `bp_hsap` cycles
  x0.973 (8 of 8 below 1; A/A x1.008), wall x0.980; Swiss-Prot q100 cycles x0.981 (4 of 4; A/A x0.996), wall x0.979;
  `bp_wssv` cycles x0.994 (8 of 8; A/A x1.003); instructions x0.9992, x0.9983, x1.0003; 16 threads (node 1 CPUs
  32-47 warmed, 16 rounds rotated with an A/A arm) Swiss-Prot q100 wall x0.991 (15 of 16; A/A x0.999), cycles x0.990
  (16 of 16), `bp_hsap` wall x0.980 (16 of 16; A/A x1.000), cycles x0.985.
- `LOSAT_X_BPDBWIDE=1` (BLASTP, every task, speed; in the strict set from the pull request that added it
  (perf/bp-db-wide, evidence at the end of this entry): on unless it is `0`; acts only where `LOSAT_X_BPDBKEEP`'s window
  runs: `-db`, more than one thread, and a database of more blocks than 8 per thread) the window of `LOSAT_X_BPDBKEEP` is 64 blocks per thread (`X_BPDBWIDE_BLOCKS_PER_THREAD`), and past the old 8
  per thread a block is taken only while at most 1 MiB per thread of results wait for the merge (`XWindow::full`,
  `blastp/blast_engine/database/x_db_window.rs`). The old window was shorter than the slow blocks at the start of a pass:
  UniRef50 is sorted longest first (up to 47,538 residues), and with blastp-fast a block of the first tenth took 39 ms at p99 and up to 1.2 s,
  against about 38 ms of the wall clock for 64 blocks at 8 threads and a median of 4.8 ms per block. Three rounds on 16
  idle cores of node 0 (`dropin-survey-20261029/BIGDB/s3/bpab/ab.tsv`, the same output in every arm), on / `=0` / dev:
  10 queries blastp-fast x UniRef50 at 16 threads 5.46 / 7.49 / 7.40 s, max RSS 45-47 / 42-43 / 41-44 MiB; 100 queries 48.4
  / 57.8 / 56.3 s, 123-126 / 113-116 / 113-117 MiB; at 8 threads 9.45 / 11.1 / 11.1 s and 88.5 / 95.5 / 95.5 s. Default
  blastp, where the waits are few, within the spread: 10 queries 73.7 / 74.9 / 71.1 s. A database of 7 proteomes (69 MB)
  blastp-fast 15.6 / 16.8 / 16.8 s, 164-166 / 155-169 / 165-172 MiB. NCBI: 14.4, 177.9 and 57.9 s for the three blastp-fast
  cases at 16 threads. One thread does not run the window.
- `LOSAT_X_BPDBKEEP=1` (BLASTP, memory; in the strict set from the pull request that added it (perf/bp-db-thresh):
  on unless it is `0`; class always, with no rule of its own: the preliminary stage of every BLASTP task with `-db`, at
  any thread count and, with #2397, in a build without threads too (before, that build took a new buffer per 1 MiB
  block); also the chains of
  every BLASTP lookup build, `-subject` too, and the reads of the index check and the title checks wherever a program
  opens a database) keeps glibc's dynamic mmap threshold at its first value (128 KiB) through the preliminary stage
  of a query block. glibc maps an allocation of 128 KiB or more and raises the threshold to the size of each mapped
  allocation that is freed (up to 32 MiB); after that, allocations below the threshold come from the thread arenas,
  and the space they leave there stays resident. Without the switch every task of a round made a search scratch
  (offset pairs 256 KiB, a diagonal table of up to 512 KiB) and read its block into a new buffer of up to 1 MiB, and
  freed both; before the stage the index check read 1 MiB at a time, the title checks read 1 MiB pieces and made a
  list of all ranges (397 KiB with UniRef50), and the lookup build freed its chains (448 KiB): each free raised the
  threshold. With the switch:
  (1) each worker of the pool keeps one scratch and one block buffer for the whole stage
  (`blastp/blast_engine/database/x_db_window.rs`; the one-thread loop, the only one of a build without threads, in
  `x_db_keep.rs`), and the blocks are cut to at most 96 KiB (`X_KEEP_BLOCK_BYTES`, at
  one thread too), so that a kept buffer stays in its worker's arena instead of a mapping of its own beside it (a
  block of 1 MiB or more, a protein of a million residues or more, takes a buffer of `X_BYTES` and gives it back,
  `SeqDb::x_read_block_into`, as BLASTN's blocks; the worker keeps its own buffer);
  (2) the workers take the blocks in ordinal order, in units (`XUnits`: as many blocks as fit one block's bytes and one
  of 4 parts per worker of the bytes left, at least one block: mostly one block of a whole database, many where a list
  such as `-seqidlist` leaves sequences out, which ends a block at each of them), and put each unit's results into a
  window of 8 units per worker (below, a block is a unit); the worker that ends the oldest block not yet merged merges
  it and the later blocks already ended, in ordinal order, and a worker takes block j only once the blocks before j - W are merged (W, the window).
  No round ends, where every worker waited for the round's last block and its merge: with 96 KiB blocks the rounds
  were 11 times as many (Swiss-Prot at 16 threads 2 -> 17, UniRef50 at 32 threads about 74 -> 794);
  (3) the index check (`seqdb/index.rs`) and the header pieces of the title checks read 64 KiB at a time, and
  BLASTP's title checks read each range from the index (`SeqDb::x_header_range`) instead of a list of all ranges;
  (4) the cells and chains of BLASTP's lookup build (`x_bp_build_direct`) come from allocations above 32 MiB
  (`utils/x_mapped.rs` `x_unthresholded_capacity`), which glibc maps whatever the threshold and whose free does not
  move it (the pages not written are not resident); the chains' slabs are cut from one such region while it has room
  (`tblastx/lookup/backbone.rs`), so a build reserves one region of address space per 32 MiB of chains, not one per
  256 KiB slab (64-bit Linux with glibc only; elsewhere the sizes are the plain ones).
  Reports do not change: each block is searched as a task of the rounds searches it, from the one-thread order's
  diagonal offset of its first sequence, and the blocks' results go to the hit lists in ordinal order; a failed
  search stops at the first error in ordinal order, and `x_db_cut.rs` returns the one-thread order's error. The
  waits end: the oldest block's search waits for nothing a waiting worker holds and runs no rayon work, and a panic
  stops the window (`x_db_window.rs` header). Lib tests `kept_scratches_and_buffers_give_the_search_without_them`,
  `the_window_waits_for_its_oldest_block_and_ends_on_a_panic` and
  `a_damaged_database_gives_the_one_thread_error_with_the_cut` compare the sequences, offsets, hit lists and errors
  with the rounds without the switch at 1-7 threads (at one thread in a build without threads), and
  `a_search_of_blocks_takes_the_kept_path_by_default` counts the stages of the default. Evidence 2026-10-27 (v4-D12 s18, workstation, node 1 with
  membind 1 at 16 and 32 threads, node 0 at one thread, binary f465af2d on dev f5326a59, every report identical and
  the same as NCBI's), switch / `=0`: peak RssAnon UniRef50 q100 `-evalue 0.001` `-db` at 32 threads **188.1 /
  212.1 MiB**, wall 411 / 425 s; `-db uniref50.03` at 16 threads **59.0, 59.2 / 95.7, 93.0 MiB**, wall 161.3, 161.6 /
  169.1, 169.4 s; WSSV x PajaWSV `-db` at one thread **12,452, 12,528 / 12,784, 12,780 KiB**; 3,000 human proteins x
  `BlastDBSpecies6` at one thread 17,792, 17,824 / 19,076, 18,068 KiB; Swiss-Prot q100 at one thread 75,040 /
  75,232 KiB. 16 threads, 16 rounds rotated with an A/A arm (`=0` again), CPUs warmed 3 s, load 16-47: Swiss-Prot
  q100 wall x0.943 (16 of 16 below 1; A/A x1.000), cycles:u x1.003, instructions x1.0001, minor faults x0.83;
  human x `BlastDBSpecies6` wall x0.979 (15 of 16; A/A x1.003), cycles:u x0.999. One thread `perf stat` `:u` (8 and
  4 rounds): instructions x0.9999 / x1.0000, cycles x0.999 / x1.003 where the A/A arm read x1.001 / x1.005. Forms
  measured on the way (v4-D12 s16-s18, same cases): kits with 1 MiB blocks, UniRef50 n32 234.9 against 210.6 MiB (a
  kept 1 MiB buffer is a mapping beside the arena); the fixes before the stage without kits, 210.2 against 209.0 (the
  first task's block free raises the threshold to 1 MiB); kits with 96 KiB blocks in rounds, 184.0-186.3 against
  206.6-209.2 MiB but Swiss-Prot n16 cycles:u x1.002-1.004 and wall x1.000-1.004; rounds of the cut's bytes,
  199.7 MiB and wall x0.949. The window holds about 3 MiB more than those rounds with UniRef50 at 32 threads (a
  worker, not the main thread, merges). A threshold held by `GLIBC_TUNABLES` (mmap and trim at 128 KiB, a diagnostic)
  gave 136 MiB with 144 times the minor faults.
- BPSEED (graduated 2026-10-26, in the set since 2026-10-14; no variable, no `[X_SHADOW] BPSEED` line; always on;
  `LOSAT_X_BPSEED_PREFETCH` became the constant 16) (BLASTP, speed) the two-hit seed
  stage with an amino-acid lookup table
  (`blastp/x_seed_fused.rs`, exactness argument in its header): the subject scan and the diagonal test in one
  loop that reads each lookup cell's list in place, in the reference's order, and hands only the hits that need
  the context check and the ungapped extension to the reference's code; the context of a candidate comes from a
  two-level table (a coarse table of at most 16,384 entries and a walk over the frame bases) instead of the
  binary search; the diagonal entry of a later hit of the cell is prefetched 16 hits
  ahead on x86_64 (not on aarch64, where the hint cost 1 to 3 % of the time on Neoverse N2 and V3: `X_DIAG_HINT`).
  Every two-hit blastp search runs it (`-window_size 0` keeps the offset-pair buffer of
  `blastp_for_each_offset_pair`, NCBI's one-hit word finder). Measured 2026-10-13 on the workstation
  (OrthoFinder-style job,
  fly x human, every 10th protein, one thread, medians of 6 rotating rounds under load): 51.4 s -> 34.2 s,
  output unchanged. The loop also covers the compressed lookup table of blastp-fast
  (`blastp/x_seed_fused_compressed.rs`, exactness argument in its header): the scan (NCBI's
  `s_BlastCompressedAaScanSubject` statements) lists the subject offsets whose word passes the PV test, then
  reads those cells in scan order, the backbone cell 8 cells ahead prefetched, and hands each cell's hits in
  NCBI's order (the backbone's offsets, then the overflow list from the cell filled last) to the same test and
  closure; the offset-pair array's rounds are not repeated (a resumed round reads the index the rolling scan has,
  as NCBI's reciprocal division is exact below the table size). Measured 2026-10-14 on the WSL machine (blastp-fast,
  2M query letters x 1M subject letters, `LOSAT_X_BPQBLOCK=20000` on both sides, one thread, 8 alternating pairs,
  load 7.5-10.9): `blastp_scan_ungapped` summed over the blocks 2.05 -> 1.40 s (median ratio 0.67), wall
  8.94 -> 8.22 s (0.89), output unchanged. The unit tests of `x_seed_fused.rs` compare the cell tests with the
  per-hit test, and the frozen NCBI fixtures hold the reports.
- `LOSAT_X_BPCLUT=1` (BLASTP `-task blastp-fast`, speed and memory; in the strict set since 2026-10-17, on by
  default together with `LOSAT_X_BPLKPFLAT`; conditional: with the switch on, the reference table is built only where the
  flat table declines, past its builder's bound on the appends (`XFlatBuild::TooLarge`); exact blastp builds no compressed
  table and records nothing since #2389) the compressed lookup table (`CompressedAaLookupTable`) is
  built flat in three passes (`tblastx/lookup/x_clut_direct.rs`, exactness argument in its header): a count pass
  makes the reference builder's appends, a query offset's in another order (the words of `add_word_hits`, the
  neighbors' last two letters taken as a prefix of the row of their pair, CLUTPAIRS) and records the cell of each
  append; a layout pass places each cell's hits in one slice of one array (an array of starts, and the reference's PV
  array and longest chain from the counts);
  a fill pass writes the hits in the order of their appends and then moves the hits of each cell of more than 5
  to NCBI's scan order (`x_emission_position`: the first three, the overflow cell filled last, then the older
  cells newest first). The overflow cells take as many banks as the words need, as the reference's (approved
  exception Q-BANK: no cap at NCBI's 1024 banks, no refusal). Each block of `LOSAT_X_BPQBLOCK` builds its own flat table. The scans read a cell as its slice:
  the fused loop (`blastp/x_seed_fused_clut.rs`) (`-window_size 0`: the offset-pair scan,
  `scan_subject`'s statements). The table holds 4 bytes per hit plus 4 per backbone cell (the
  reference builder's cells are NCBI's size: 24 bytes per backbone cell on every target, and 24 bytes
  per overflow cell of four offsets on a 64-bit target, 20 on wasm32), and its build holds another 4 bytes per hit.
  Measured 2026-10-14 on the WSL machine (blastp-fast, 2M query letters x 1M subject letters,
  `LOSAT_X_BPQBLOCK=20000` on both sides, one thread, 8 alternating pairs, load 5.9-8.2):
  `blastp_build_lookup` summed over the blocks 4.55 -> 2.27 s (median ratio 0.54), `blastp_scan_ungapped`
  1.41 -> 1.08 s (0.84), wall 8.21 -> 5.43 s (0.73), max RSS 77 -> 40 MB, output unchanged.
  With more than one thread (`-num_threads`) the search's thread pool builds the same table
  (`tblastx/lookup/x_clut_par.rs`, exactness argument in its header): the query offsets of each count range
  are cut into chunks in order, each chunk makes its appends (the serial count pass's statements) and sorts
  them stably by stripe (2^shift backbone cells, at least the largest PV shift); each stripe then reads its
  part of every chunk in chunk order, which gives each cell its offsets in the serial order, counts them,
  lays out its cells' starts from its first hit (the hits of the stripes before) and sets its PV words, and
  runs the serial fill and the move to NCBI's scan order on its cells. The overflow cells that each of
  NCBI's tables takes are counted per stripe and summed, and each table is tested at its end by the serial
  builder's rule (same refusal, same message). At one thread the serial builder runs, unchanged. The build
  holds 4 bytes per hit for the sorted appends, as the serial build's record of the appends.
  Measured 2026-10-14 on the WSL machine (i9-14900HX, 8 performance and 16 efficiency cores, shared with
  other sessions; same input, `LOSAT_X_BPQBLOCK=20000 LOSAT_X_BPCLUT=1` on both sides,
  with this change and the per-block set-up on the pool of `LOSAT_X_BPQBLOCK` below; alternating pairs,
  medians; load 15-32): wall at 1 / 4 / 8 / 16 threads 7.36 / 5.00 / 4.55 / 7.92 -> 7.19 / 2.74 / 2.33 /
  3.97 s (median pair ratios 0.98 / 0.55 / 0.51 / 0.49), `blastp_build_lookup` 3.04 / 3.07 / 3.00 / 4.91
  -> 3.03 / 1.03 / 0.86 / 1.41 s, max RSS 39 / 45 / 46 / 53 -> 42 / 42 / 45 / 63 MB, output unchanged.
  Measured 2026-10-14 on the workstation (Xeon Gold 6338, node 1, load about 40 from other jobs; human x
  yeast proteomes, `-subject`, `LOSAT_X_BPQBLOCK=20000`; binaries of that day, not the
  current ones): the table built serially (#181) -> on the pool (4d80432f) took wall 96.0 -> 92.5 s at 1
  thread, 62.7 -> 33.7 at 4, 57.5 -> 31.5 at 8 and 55.4 -> 26.2 at 16, max RSS 68 -> 71, 66 -> 72, 67 -> 78
  and 73 -> 83 MiB, every output the bytes of NCBI BLAST+ 2.17.0 `-subject`; the build alone 28.3 -> 27.0 s
  at 1 thread and 31.2 -> 5.9 s at 16. At one thread without and with the flat table (without -> with
  `BPCLUT`; four jobs run at once on four cores): human x yeast 110.9 -> 94.3 s and 103 -> 68 MB,
  Arabidopsis x zebrafish 366.9 -> 352.7 s and 96 -> 88 MB.
- BPCLUTSCANBF (graduated 2027-01-01; no variable, no previous path): the two-hit loop of `blastp-fast` (and of `blastp`
  with `-word_size` 5 to 7) lists the subject's words with hits in the flat compressed table without a branch on the presence bit
  (`tblastx/lookup/x_clut_direct.rs` `for_each_cell`, `x_list_pairs_lean`). The loop after the list:
  `LOSAT_X_BPFFILL`'s entry.
- CLUTPAIRS (graduated 2027-01-01; no variable, no previous path): the flat compressed tables of `LOSAT_X_BPCLUT`
  (blastp, blastx and tblastn) take the cells of a neighbouring word's two innermost positions from a row per pair of
  query letters, not from two loops (`tblastx/lookup/x_clut_direct.rs` `XPairTable`, `XPairRow`; positions w - 2 and
  w - 1 in `XWords::neighbors`, w - 3 and w - 2 in `neighbors_below_last`, which the waves of word sizes 6 and 7 run).
  With `LOSAT_X_STATS`, `main` prints `[X_STATS] CLUTPAIRS tables= rows= groups=` (tables made, rows made, groups of 16
  pairs made).
- `LOSAT_X_CLUTBLOCK=1` tblastn, blastx (speed; in the strict set from the pull request that added it, 2026-12-24,
  line SPD-TBN item C6; `=0` turns it off; class platform: x86-64 CPUs with AVX2 and POPCNT, since 2026-12-31
  little-endian aarch64 (NEON) and since 2027-01-01 wasm32 with simd128; `tblastx/lookup/x_clut_scan.rs`
  `XFlatCompressedLookup::x_scan_by_blocks`, `x_clut_scan_blocks.rs` `x_list_avx2`, `x_list_neon`, `x_list_wasm`) scans
  the flat compressed tables of word sizes 5 to 7 (`-task tblastn-fast` and `-task blastx-fast`, word size 5, and
  `-word_size` 5 to 7 of tblastn and blastx; tblastn's `x_scan_compressed_call`, BLASTX's `x_compressed_scan`) by blocks
  of 4,096 word starts instead of `scan_subject`'s loop. The structural cause: `scan_subject` handles one word start a step, a chain of a
  table load of the next letter, a reciprocal multiply for the index, a presence-bit load and a branch on it, so every
  start costs the chain's latency whether it has hits or not. The block lister lists eight starts a step (AVX2): the 16
  letters from the first start mapped to digits by two `pshufb` halves, each start's index formed from the digits
  (`maddubs`, `mullo`), the eight presence bits read by eight scalar loads (no gather: the workstation's Ice Lake
  cores run `vpgatherdd` slowly under the GDS microcode), and the starts with their bit compacted in order through a
  table of lanes per mask and stored with one store for the indexes and one for the offsets; then the listed cells'
  hits are copied by `scan_subject`'s copy (`x_copy_cell` of `x_clut_direct.rs`, one function for both), with its
  cache hints. The pairs, their order, the return value and `s_range` are those of `scan_subject` on every call: a
  full pair array stops the call at the first start not copied and the next call lists again from there (at most one
  block listed twice); a start is listed only when its word's letters are all in the alphabet, which is NCBI's skip;
  the last steps of a block read a 16-byte copy, so no load reads past the subject, and letters past the subject are
  read as 0, as `scan_subject` reads them (lib tests `the_listing_equals_the_starts_ncbi_tests`,
  `the_block_scan_equals_scan_subject_on_every_call`, word sizes 5 to 7, `i32` and `u16` tables, both presence shifts,
  masked and clamped ranges, arrays that stop a call in a block; `tests/compressed_clut_block.rs`: the reports and
  messages of `=0` at one and two threads, and the stats line). With `LOSAT_X_STATS`, `main` prints one line of its
  own at exit, `[X_STATS] CLUTBLOCK calls= by_blocks=`, when tblastn or blastx scanned a flat compressed table
  (`calls`: the calls of `x_scan_by_blocks`, the scans of those tables; `by_blocks`: the calls that ran by blocks, all
  of them on such CPUs by default, none with `=0` or on other CPUs; counted once per call);
  `the_default_scans_by_blocks_and_zero_does_not` reads it for `-task tblastn-fast` and `-task blastx-fast`. It holds
  for every input of these tables on such CPUs. Other CPUs run `scan_subject`: the portable
  form of the same lister (a scalar rolled index with a branch-free list) took x1.13 of dev's cycles on one protein x
  the human genome `-task tblastn-fast`, so it is not used. blastp-fast's scans of the same tables do not call it.
  On aarch64 the lister takes sixteen starts a step: the block's letters are first mapped to digits and to marks of
  the letters outside the alphabet (`tbx`), in two arrays; a step forms the indexes from unaligned loads of the digits
  (the pairs of digits in 8 bits), stores them at their starts' places, reads the sixteen presence bits by scalar
  loads and stores the offsets of the listed starts by the same table of positions per mask; the listed indexes are
  moved together after the block. A form with eight starts a step, as with AVX2, gave no time on one protein x a fly
  genome on Neoverse V3 (x1.01). Measured 2026-12-31 on GitHub's arm64 runners (Neoverse N2 and V3, one core, one
  thread, every output the same bytes as dev's; a second dev arm took x0.980 to x1.009 of the first, at `-word_size 6`
  x0.935 to x0.979), wall time of dev's: tblastn-fast one protein x the fly genome x0.655 to x0.697, 4 proteins x0.513
  to x0.647, 40 proteins x0.408 to x0.594; tblastn 4 proteins x the fly genome `-threshold 21`, `-word_size 6` x0.406
  to x0.436, `-word_size 7` x0.442 to x0.499; blastx-fast of 50 kb x0.606 to x0.714 and of 300 bases x0.855 to x0.876;
  max RSS x0.988 to x0.997.
  On wasm32 the lister takes sixteen starts a step in the same way: the digits come from two byte shuffles of the
  32-entry map, the pairs of digits are formed once for the block in an array of their own, and the presence bits are
  read by scalar loads; no cache hints are given there (`X_HINT`). The digits kept from the last call are used again
  where the table's 256 scaled letters (`i32`) are those they were made from. `x_same_matrix` compares them on wasm32
  in one XOR and OR pass over the letters: `==` of two arrays is wasi-libc's `memcmp` there, a loop over the 1,024
  bytes, which took more than the lister's gain on a 300-base query x SwissProt (a scan call per short subject).
  Measured 2027-01-01 on the workstation (the threaded WASI command under Node 26 with one search thread, one booked
  core, 3bd01c6b14 against its base 7fa0e376c2, a warm-up and 8 rounds, arms rotated, medians of the per-round ratios
  of wall time, every output the same bytes): tblastn-fast one protein x 69 Mb of the fly genome x0.731, 20 proteins
  x0.704, 20 proteins x zebrafish cDNAs x0.715, 300 E. coli proteins x E. coli x0.788; tblastn 20 proteins x the same
  69 Mb `-word_size 6 -threshold 21` x0.649, `-word_size 7 -threshold 23` x0.689; blastx-fast x SwissProt 300 bases
  x0.885, 2.1 kb x0.823, 10 kb x0.851, 400 resistance genes x the 4,300 proteins of E. coli `-db` x0.946, `-subject`
  x0.951. A second base arm took x0.997 to x1.006, `=0` x0.997 to x1.019; max RSS x0.976 to x1.016 (the second base
  arm x0.992 to x1.012).
  Measured 2026-12-24 on the workstation (2x Xeon Gold 6338, node 1, one core, `-num_threads 1`, a probe build with
  the forms as build-time arms against a dev build and a second dev build for the spread, a warm-up and 5 rounds, arms
  rotated; every output the same bytes as dev's, 66 rows): cycles of dev's x0.816 on one protein x the human genome
  `-task tblastn-fast`, x0.627 on 40 BUSCO proteins x yeast `-task tblastn-fast`, x0.954 with `-word_size 6 -threshold
  8`, x0.744 with `-word_size 7`, x0.721 with a masked subject (lower-case windows, `-lcase_masking`), x0.922 with
  `-window_size 0` (max RSS x1.026, 24,148 -> 24,780 KiB), x0.810 with `-matrix BLOSUM45`, x0.777 on BLASTX `-task
  blastx-fast` of a 50 kb genomic query x dmel proteins; the default tasks (word size 3, not reached) within the
  spread of the two dev builds (at most 0.71 %).
- `LOSAT_X_BPFFILL=1` (BLASTP `-task blastp-fast`, speed; in the strict set from the pull request that added it,
  2026-10-25, line v4-BPF K2-2; `=0` turns it off; acts where the serial builder makes the flat compressed table of
  `LOSAT_X_BPCLUT`: one thread, natively and in WebAssembly, and any thread count in builds without threads, such as
  the serial WebAssembly module; with two or more threads the pool builds the table, `tblastx/lookup/x_clut_par.rs`,
  already by stripes of cells) fills the table by buckets of 2^10 cells
  (`tblastx/lookup/x_clut_direct.rs` `x_try_build_flat_by_buckets`, exactness argument in that file's header):
  the appends are recorded as before but not counted while they are made; they are sorted by bucket, stably,
  into the slots of `hits` that the bucket's cells will take (each packed as the query offset above the cell's
  index in its bucket), and each bucket then counts its cells, lays out their starts, PV bits and statistics,
  places its appends at their cells' cursors and puts the cells of more than 5 offsets in the scan order, within
  4 KiB of counts and the bucket's slots. The count pass's random updates of 3 MB of counts and the fill pass's
  random writes into the starts and hits (48 cycles per append, 63 % of them stalls, line v4-BPF K1) become
  passes within the cache (about 30 cycles per append, of which the partition about 15; floor H about 6). The
  record of the appends serves as the buckets' scratch and is dropped where the count-and-fill builder drops it,
  the vectors are allocated in its order and the appends per query offset are dropped after the partition, so max
  RSS does not change. An append takes at most one overflow cell, so a table whose appends stay within NCBI's
  overflow capacity cannot be refused and its count is not needed while the appends are made; the bucket fill
  declines (the count-and-fill builder runs, `LOSAT_X_REACH`) a lookup table whose appends pass the capacity, a
  query of 2^22 letters or more given to one table (the packed offset; with `LOSAT_X_BPQBLOCK` a table holds one
  block of about 50,000 letters) and the word sizes other than 5, which `-task blastp-fast` does not take. The
  table is the count-and-fill builder's slot for slot (the lib test `x_bucket_fill_is_the_count_and_fill_build`
  compares them on random queries, tables and capacities; `tests/blastp_fast_fill_buckets.rs` the reports with
  `=0`'s). The function is out of line, so the count-and-fill builder keeps its code. Not taken (line v4-BPF K2-2
  probes, one core on the workstation): the histogram counted by the appends' sink (17 more instructions per
  append in the neighbor enumeration, which is no longer vectorized), the scan position computed in the fill with
  selects instead of the move over the cells of more than 5 offsets (x1.01-1.02 the cycles), and buckets of 2^8,
  2^12 or 2^14 cells (the same or slower); in WebAssembly (the serial WASI command in Node 26, one process, 3
  rounds) the probe took x0.88 the time of the 1/10 of the human proteins x the yeast proteome and x0.98-0.99 of the
  1/10 of the Arabidopsis proteins x the zebrafish proteome, with 2 MiB less linear memory. Timed 2026-10-25 on the
  workstation (node 0, one physical core, its HT sibling idle, warmed 3 s before every run, 8 rounds of the pairs in
  alternating order; other lines' gates ran on node 0, load 14-93, so the cycle and instruction counts are the
  firmer measure; dev 17a08882; every report identical between the arms; medians, `cycles:u`): OrthoFinder's 1/10
  of the human proteins x the yeast proteome (`-db`, `-evalue 0.001`) x0.865 (instructions x1.037), of the
  Arabidopsis proteins x the yeast proteome x0.908, of the yeast proteins x the yeast proteome x0.932, of the
  Arabidopsis proteins x the zebrafish proteome x0.969; once each, the whole human proteome x the yeast proteome
  68.64 -> 64.19 s (cycles x0.933) and the whole Arabidopsis proteome x the zebrafish proteome 233.20 -> 230.09 s
  (x0.989), max RSS 83.9 -> 83.9 MiB and 76.9 -> 76.8 MiB. Where a table is small the build is a few milliseconds
  and the instructions are dev's: UniRef50 volume 00 (`-db`, `-evalue 1e-5`) with 42 residues, 3 proteins and 10
  proteins x1.0000 (cycles x1.002-1.004), exact blastp (1/10 of the Arabidopsis proteins x the yeast proteome)
  x1.0000; `=0` runs dev's instructions (x1.0000, cycles x0.992-1.031 of dev's in the same rounds). With two or
  more threads the pool builds the table, by the bucket fill in parts (`x_bp_buckets_in_pool`, line RG item
  X-bxmem-r; `=0`: the count-and-fill builder in parts, `tblastx/lookup/x_clut_par.rs`). In the block search of
  `LOSAT_X_BPQBLOCK` (any thread count; line RG item X-bxmem-r case 3a) it also chooses how the compressed
  table's blocks close: on, each block's build records its entries, 4 bytes each, and closes the block at a
  query batch boundary where its words pass the bound of the count it replaces, four entries per backbone cell
  plus the largest batch (`tblastx/lookup/x_clut_block.rs`; with word sizes 6 and 7 the words of the letters
  past the first wave are counted, not written, in the batches whose words decide whether a later batch fits),
  and with `LOSAT_X_BPLKPAHEAD` (more than one thread) the next block's table is built ahead in two phases;
  `=0` closes the blocks before their build by a count of their words (`blastp/blast_engine.rs`
  `x_word_blocks`), each block builds its own table with the count-and-fill builder, and nothing is built
  ahead at any thread count. Before case 3a the next block's table was built ahead with either setting
  (`x_flat_ahead`, the count-and-fill builder); case 3a removed that build, so with more than one thread and two
  or more blocks `=0` is not the run before it: compare against a build from before case 3a there.
  With `LOSAT_X_STATS`, on, each block that a build closes prints `[X_STATS] BPCLUTBLOCK capped_fits=<m>
  carried_in=<i> records=<r> entries=<e> max_entries=<x> carried=<c>`: `capped_fits`, its batches past the
  count's bound that fit in the room left (each records into worker records of its own, so a block makes at most
  parts x (1 + m) worker records besides those it carries out); `carried_in`, the worker records carried in from
  the block before; `records`, the worker records its partition reads (the carried-in ones included, so the block
  made r - i + c), with `entries` entries (4 bytes each), the largest record `max_entries`; `carried`, the worker
  records it carries to the next block (their entries stay where they were written).
  In the strict set from its first pull request (no measured case slower; AGENTS.md "Speed-up switches").
  The loop after the list. Until 2026-11-02 three more strict-set switches, `LOSAT_X_BPFSEED`,
  `LOSAT_X_BPFSTAGE` and `LOSAT_X_BPFLEAN`, chose its form; they were folded into it (line SF S3, family
  bpf-seed-loop) and select nothing now: no variable is read, so `=0` and `=1` give the same run. What runs, in
  `blastp/x_seed_fused_clut.rs`: a subject where `XHitBf::fits` holds (`1 <= wordsize < window`, `0 <= diag_offset`
  and `diag_offset + length + 2 window < 2^30`) runs `x_scan_flat_lean` if `XFlatCompressedLookup::x_pairs_fit` holds (a subject of a word or more, which
  keeps its sentinel, with the 15-letter alphabet and words of 2 to 6 letters), else `x_scan_flat_fseed_loop`; a
  subject where `XHitBf::fits` fails runs `x_scan_flat_bf` (wasm32 too since 2026-11-18; until then it ran
  `x_scan_flat_bf` on every subject). With `LOSAT_X_STATS` (and the `xstats` feature) `main` prints
  `[X_STATS] BPFLAT lean=N fseed=N bf=N` at exit when one of them is not zero: the subjects that
  `x_scan_flat_lean` (a subject of a word or more), `x_scan_flat_fseed_loop` (a subject shorter than a
  word) and `x_scan_flat_bf` (past `XHitBf::fits`) scanned; `tests/blastp_fast_scan_bf.rs` reads it. `x_scan_flat_fseed_loop`
  gives each hit to blastp's branch-free two-hit test (`XHitBf::test`) first, a flag-1 entry or a candidate on to
  `x_test_hit`, and reads no diagonal entry ahead; `x_scan_flat_lean` makes the list two offsets per step in a loop
  of its own (`x_list_pairs_lean`, `x_pairs_loop`), stages each cell's hits in runs of 8 (`x_lean_copy`, 1,024
  places) and tests them in order in an out-of-line loop (`x_stage_test`), with the hits, their order, the tests,
  the entries and the calls of `x_scan_flat_fseed_loop`, so the report is the same as with the reference table
  (lib tests `the_flat_loop_is_the_fused_loop_on_the_reference_table`, `the_lean_loop_is_the_branch_free_test_loop`,
  `the_lean_loop_copies_the_last_cell_of_the_hits`, `the_fused_loop_takes_either_loop_with_the_same_outcomes`;
  `tests/blastp_fast_scan_bf.rs` the reports). Why they were folded: each `=0` was slower on every input measured
  (workstation, node 0, `cycles:u`): the branch-free test x0.90-0.96 on dense tables (#472: OrthoFinder's 1/10 of the
  Arabidopsis proteins x the zebrafish proteome x0.901, UniRef50 volume 00 `-db` 3 proteins x0.957, 10 proteins
  x0.912), the staged loop with the list two offsets per step x0.80-0.95 (#543: 3 proteins x0.795, 10 proteins x0.895),
  and the out-of-line steps and copy x0.98-0.99 and x0.82 on 3 proteins x UniRef50 (#551). WebAssembly kept
  `x_scan_flat_bf` until 2026-11-18 because there both had been slower (Node 26, serial WASI command, 3 rounds, 3
  proteins x UniRef50: the branch-free test x1.06-1.09, the staged loop x1.13-1.18); measured again on dev 7d968922d
  (Node 26.8.2, serial WASI command, rotating rounds in one process, a shared machine at load 35-81; blastp-fast `-evalue 0.001` against OrthoFinder's
  species 6, 6,600 proteins, every report identical), the same loops as natively took x0.80 the time of the whole
  search with 1,000 proteins of species 4 (15/15 rounds faster; 3.85 hits per listed cell), x0.78 with 3,000 (6/7)
  and x0.89-0.95 with 1 to 100 proteins and one of 1,806 residues, with x0.91-1.02 the instructions of the compiled
  code and x0.72 its mispredicted branches at 1,000 proteins (callgrind), so wasm32 takes them since then.
- `LOSAT_X_BPLKPFLAT=1` (BLASTP `-task blastp-fast`, speed; in the strict set since 2026-10-17, on by default
  together with `LOSAT_X_BPCLUT`; acts only where the search's pool builds the flat table of
  `LOSAT_X_BPCLUT`, with more than one thread) changes how that build is scheduled
  and where its vectors come from, not the table (`tblastx/lookup/x_clut_par.rs`, exactness argument in its
  header): (1) the appends pass and the stripes pass each run in one `rayon::scope` with one task per thread,
  each task taking the next chunk or stripe from one counter and storing its result at its index, instead of
  `par_iter`'s tree of joins (on the workstation at 16 threads its last wake-ups took 0.6-0.8 ms per pass); (2) in the block
  search of `LOSAT_X_BPQBLOCK` a block's table takes the `starts` and `hits` vectors of the previous block's
  table (kept by the block search, `blastp/x_query_blocks.rs` `XBlockSubjects`), cut or grown to their
  lengths and not zeroed (the build writes every entry it keeps before any is read), instead of a zeroed
  allocation per block; the query chunks of a split batch, which run inside their block's search and drop
  their tables there, take none, and a block whose appends pass the bound (`TooLarge`, the reference
  builder's table) drops them; (3) with `LOSAT_X_BPQBLOCK` the contexts' Karlin blocks (the values of
  `prepare_blosum62_lookup_query_for_word_size`, one `x_context_karlin` per context) are extra tasks of the
  appends pass, after its chunks, instead of a pass of their own on the pool; the contexts whose tasks did not
  run (where the build does not take these passes) are computed after the build by the thread that called
  it. The table's vectors are allocated by the thread that runs the build or recycled, never by the passes'
  tasks. Memory: one table's `starts` and `hits` are kept between blocks (at most the largest block's). At one
  thread nothing changes.
  Measured 2026-10-16 on the workstation (node 0 CPUs 0-15, medians of alternating rounds, every output hash
  as expected; binary 31d2bddf, a merge of this change and `LOSAT_X_BPSUBJRUN`, `LOSAT_X_BPCLUT` on in every
  arm; `logs/combo_ws_tables.md` of the perf-mb task): human x yeast `-subject`, `blastp-fast`,
  `LOSAT_X_BPSUBJRUN` off in both arms, off -> on: at 16 threads with blocks of 50,000 letters wall 8.713 ->
  7.787 s (0.893, 6 rounds), the lookup stage 2.812 -> 1.885 s, max RSS 103 -> 102 MiB; with blocks of 20,000
  letters 11.922 -> 10.236 s (0.858), RSS 85 -> 75 MiB; at 8 threads 13.445 -> 12.602 s (0.938, 4 rounds) and
  16.755 -> 15.498 s (0.928), RSS 101 -> 93 and 77 -> 67 MiB. With `LOSAT_X_BPSUBJRUN` on as well (both
  together vs both off): 0.784 (blocks of 50,000) and 0.741 (20,000) at 16 threads, 0.849 and 0.831 at 8.
  `-db` at 16 threads, both on vs both off: 0.950 (2 rounds). Exact `blastp` 1.012 (2 rounds; no compressed
  table). At one thread the serial build runs and the switch changes nothing.
  With `LOSAT_X_STATS` one line at exit when the pool built a table:
  `[X_STATS] BPLKPFLAT tables= recycled= recycled_hits=` (`tables`: flat tables the switch's pool build made
  (each search's, each query chunk's and, with `LOSAT_X_BPLKPAHEAD`, each build ahead); `recycled` /
  `recycled_hits`: builds whose `starts` / whose `hits` are the buffer of an earlier table, `hits` only where
  it had the room; with `LOSAT_X_BPLKPAHEAD` on, a build ahead counts when it takes the vectors that the
  block before it gave to the block search's one spare after its preliminary stage. Both counts test only the
  capacity of the spare's vectors, not where they came from). The unit tests of
  `x_clut_par.rs` build on recycled vectors and on vectors of garbage (`u32::MAX`, `i32::MIN`) and compare
  every table with the serial build's and the reference's; those of `x_query_blocks.rs` and
  `x_lookup_ahead.rs` compare the contexts made with the Karlin tasks.
- `LOSAT_X_BPLKPAHEAD=1` (BLASTP `-task blastp-fast`, and exact blastp since 2026-10-20 (perf/bp-lkp-exact), speed; in the strict set since 2026-10-17 (perf/perfmb-default-bundle, evidence at the end of this entry): on unless it is `0`; acts only in the block search of `LOSAT_X_BPQBLOCK`, with `-subject`
  or `-db`, with more than one thread: for blastp-fast where `LOSAT_X_BPLKPFLAT` acts on the pool's flat table
  of `LOSAT_X_BPCLUT` and `LOSAT_X_BPFFILL` is on (its record fill closes the blocks in their build; with
  `LOSAT_X_BPFFILL=0` nothing is built ahead and each block builds its own table); for exact blastp where its table is built in place
  (not with `LOSAT_DIAGNOSTICS`, whose reference
  builder prints its phases)) builds the next query block's query frames, lookup
  table and contexts during the block before it, as one task on the search's pool, instead of at the start
  of the next block's own search (`blastp/blast_engine/x_lookup_ahead.rs`, exactness argument in its
  header): the block loop runs each block's search in a `rayon::in_place_scope`, and the next block's build is
  spawned there, for exact blastp when the block's table is ready (at once when it was itself built ahead); the
  next block's search then takes the values instead of computing them. They are the values of the same calls
  (`blastp_query_frames`, `blastp_compressed_lookup`; exact blastp: `blastp_aa_lookup`, a leaf task without
  rayon) on the same records, batches and pool, so the reports do not change. A build ahead that fails, refuses, would
  need the reference builder (`TooLarge`) or (exact blastp) lacks the room in its vectors gives nothing, and the block builds inline, so an error is raised
  where it is without the switch; a panic of the build is kept and resumed where the block's search would start
  (with `panic = "abort"`, the release profile, it ends the process when it happens). blastp-fast: the build ahead
  is in two phases (`x_run_with_two_phase_ahead`, `x_bp_compressed_block_pass1` and
  `x_bp_compressed_block_finish`), both after the block's preliminary stage (since 2026-12-23; before, Phase 1
  started when the block's table was ready and its records were held through the block's whole scan: 300
  queries on swissprot at 8 threads, peak RSS 83-87 MB that way, 68-69 MB now). After the block's preliminary
  stage nothing reads the block's last table (where a batch of the block is split, the table of the batch's last
  query chunk), so the block's thread gives its vectors (`starts`, `hits`, PV array) to the block search's one
  spare (`x_bp_lookup_spare`, `XFlatSpare::give`; `x_release_hits` returns the pages of `hits` while the records
  are being made) and spawns one task beside the block's redo, traceback and output: Phase 1 (the next block's
  query frames and Karlin blocks, and the record fill, 4 bytes per entry, which in the block search
  (`LOSAT_X_BPQBLOCK`, with the defaults) also closes the block at a query batch boundary, so no counting pass
  runs before it), then Phase 2 (layout and fill of the table from the records) on the spare's vectors. Where
  the next block's entries need more room than the given `hits` and that room (1.25 times the entries, 4 bytes
  each) is below `X_MAPPED_BYTES`, Phase 2 runs only after the block's whole search, on the block's thread at
  the end of the scope, which sizes `hits` there; where that room is `X_MAPPED_BYTES` or more, Phase 2's pool
  task sizes `hits` in mapped pages. A block whose search gives no flat table builds nothing ahead. Memory: one
  flat table is alive at a time, the next block's records (4 bytes per entry, in `XSegmentPool` buffers kept
  off transparent huge pages on Linux) are made only after the block's scan, and the vectors of one table are
  recycled for the next. If Phase 1 or Phase 2 gives nothing, the next block builds inline. Exact
  blastp: one more table
  (backbone 0.44 MiB, overflow 6-8.5 MiB at 50,000-letter blocks, PV 3.5 KiB), on vectors the block search's
  thread allocates and recycles (`lookup/x_lut_direct.rs` `XAaSpares`: the same room rule for the overflow,
  with the block's words of the standard table and the 24 zero hits a table of 16-bit hits keeps after its
  overflow; each block's table is given back at the end of its search, unless a searched batch of the block is
  split: then it is freed before the chunks), with that thread's neighbour lists moved to the
  builds ahead (one set; given back to it before a block that builds its own table and at the last block). At
  one thread nothing changes.
  Measured 2026-10-16 on the workstation (node 0, 16 physical cores, siblings idle; Species4 hsap x Species6 scer
  blastp-fast `-subject`, #199's blastp switches + `LOSAT_X_BPCLUT` `LOSAT_X_BPREDOPAR` `LOSAT_X_BPLKPFLAT`
  `LOSAT_X_BPSUBJRUN` in every run; alternating pairs, medians; binary built from a local merge of this branch
  with main 61b2a124, for `LOSAT_X_BPSUBJRUN`): `LOSAT_X_BPQBLOCK=50000` 16 threads 6.858 -> 6.476 s
  (x0.944), max RSS 101.8-103.9 -> 125.9-128.1 MiB, `blastp_build_lookup` 1.89 -> 0.01 s; `=20000` 8.904 -> 8.139 s
  (x0.914), 75.4-77.1 -> 93.3-95.4 MiB; 8 threads x0.980 / x0.965. The second table is 21.4 MiB at 50,000-letter
  blocks (largest table: `hits` 18.4 MiB, `starts` 2.9 MiB, PV 0.1 MiB) and 13.2 MiB at 20,000 (largest
  `hits` 10.3 MiB), counted on the hsap x scer queries with 8 threads. That accounts for the 50,000 arm's +24 MiB
  (within about 3 MiB), but not for all of the 20,000 arm's +18 MiB (3.5-5 MiB more than one table) nor for
  `-db`'s +34 MiB without `LOSAT_X_BPDBCUT` (13 MiB more). The rest is not attributed by measurement; the most
  likely cause is the build's own transient buffers (up to 19 MiB of packed appends at 50,000 letters, frames,
  contexts), which now coincide with the current block's search peak (with `-db`, including the scan's
  per-thread blocks). `-db` (`BlastDBSpecies6`, 1 MiB database blocks) without `LOSAT_X_BPDBCUT`: 2 pairs
  inconclusive (pairs x1.143 and x0.987; the job has two speed modes; the scan runs 3 of 16 threads), max RSS
  93-95 -> 128-129 MiB. With `LOSAT_X_BPDBCUT=1` (binary from a local merge of this branch, main 61b2a124 and
  #231; `-db`, 16 threads, 4 alternating pairs): 7.072 -> 6.602 s (x0.932, pairs 0.928-0.937), `blastp_build_lookup`
  summed over the blocks 1.85 -> 0.015 s, max RSS 92.9-95.8 -> 116.4-120.6 MiB (+23 MiB), all outputs
  equal (sha f4ecd9f36f7f2ea1).
  Default ON since 2026-10-17 (perf/perfmb-default-bundle; workstation (2x Xeon Gold 6338, 16 physical cores of one
  node with their siblings idle, alternating rounds, every output the expected one; perf-mb
  `logs/defaultset_ws_report.md` unless named); a reduction is 1 - with / without the switch, the other switches of
  the candidate set on): blastp-fast of 23,879 human proteins against the yeast proteome (`-subject`) at 16 threads
  -6.1 % wall (all four rounds at a matched clock, -4.1..-14.6 %), at 4 threads -1.3 %; with `-db` and
  `LOSAT_X_BPDBCUT` x0.932 (four pairs, 0.928-0.937, perf-mb `logs/lkpdb_report.md`). Max RSS +23-28 MiB, below
  NCBI's (123 vs 328 MiB `-subject`, 116 vs 582 MiB `-db`). Exact blastp since 2026-10-20 (perf/bp-lkp-exact;
  workstation node 1, 16 physical cores, siblings idle, 3 s warm-up of the booked cores before each run,
  alternating pairs, medians, every output the same; `v4-B/results/lkpab/`): before, each block's table was
  built on the block's thread alone while the pool waited (about 14 ms per 50,000-letter block, 60 ms for the
  first with a cold neighbour memo: 0.37 s of 4.10 s for 3,000 human proteins x the yeast proteome at 16
  threads); with the switch only the first block builds its own (0.06 s). 3,000 human proteins x yeast
  (`-subject`, outfmt 6) 16 threads 4.105 -> 3.750 s (x0.914, 8 pairs 0.912-0.919), 8 threads 7.600 -> 7.285 s
  (x0.959, 8 pairs), 2 threads 28.81 -> 28.59 s (x0.992, 3 pairs); outfmt 0 at 16 threads 4.170 -> 3.820 s
  (x0.916, 8 pairs); the yeast proteome against its own `-db` 16 threads 21.10 -> 20.25 s (x0.959, 4 pairs),
  8 threads 36.46 -> 35.72 s (x0.980, 4 pairs); every switch-on run faster than every switch-off run of its
  case. Max RSS +3-5 MiB (16 threads 48.7-50.4 -> 53.2-55.0 MiB; NCBI 327 MiB). The builds ran on one pool
  thread, took as long as inline (median 13.9 ms) and ended at least 81 ms (median 145 ms) before the end of
  their block's search, so they did not overlap its report (the binary had #328's `LOSAT_X_PAIRWISEPAR`,
  which writes outfmt 0 on the pool) and the block never waited for one. Not measured: blastp-fast `-db` on a database that `LOSAT_X_BPDBCUT` leaves in 1 MiB blocks (at least 4 MiB per thread); the only pairs near it (the 2.9 MB database with the cut off) read x1.143 and x0.987 (perf-mb `logs/lkpahead_report.md`); a Swiss-Prot blastp-fast pair is in the pending workstation plan (`ws/defbundle_plan2.txt`).
  With `LOSAT_X_STATS` one line at exit when a counter is not zero: `[X_STATS] BPLKPAHEAD blocks= prebuilt=
  dropped=` (`blocks`: blocks searched where the switch acts; `prebuilt`: blocks that took values built ahead;
  `dropped`: builds ahead that gave none, whose blocks built inline; every block but the last starts one build
  once its own table is ready, if that table is a flat one or (exact blastp) one built in place, as it is
  unless the reference builder made it, so `prebuilt + dropped = blocks - 1`). A unit test of
  `x_lookup_ahead.rs` builds a block's values ahead and inline, for exact blastp and blastp-fast, and compares
  the query frames, the table and the contexts (the Karlin blocks bit for bit).
- `LOSAT_X_BPDIAG=1` (BLASTP, speed; in the strict set since 2026-10-17; `=0` turns it off; acts only in
  the fused loop) the two-hit
  diagonal test of the hits of one lookup cell in batches of eight instead of one after the other
  (`blastp/x_seed_fused.rs`, exactness argument in its header): for each hit the entry's new value and whether
  the hit is a candidate are computed without branches on the entry in AVX2 registers (the eight entries read
  with scalar loads, compared in i32 lanes, blended; a cell's last batch of fewer than eight hits takes a
  scalar batch), all eight entries are stored, then the candidates go to the context check and the extension
  in the cell's order. Exact because a cell lists a query offset at most once (`s_AddWordHits`; checked for
  both BLASTP builders by `x_lut_direct` test `every_cell_lists_a_query_offset_once`, and per batch by a
  `debug_assert`), so a batch's hits fall on distinct entries, and a candidate's entry is stored back unchanged
  before its call. The 31-bit truncation and the i32 wrapping are those of the per-hit test. Without AVX2 and POPCNT
  the switch takes `LOSAT_X_BPCELL128`'s 128-bit batches where they run (below) and else keeps the per-hit loop, because the scalar
  batch was slower than the per-hit loop on both machines (workstation 12.56 s against 11.59 s, local about
  7.3 s against 6.8 s); `LOSAT_X_BPDIAG_SIMD=0` forces the scalar batch (diagnostic; the tests use it). The
  AVX2 batch does not use the AVX2 gather: on the workstation (Xeon 6338, Gather Data Sampling microcode
  mitigation on) the gather was slower than eight scalar loads; locally both were equal. The batches prefetch
  nothing (the prefetch of 16 hits ahead is the per-hit loop's). With `LOSAT_TIMING=1`
  each search of a query set prints `[TIMING] x_bpdiag: mode=<avx2|avx2-defer|w128|scalar|per-hit> cells=<n>
  batched_hits=<m> candidates=<k>` (the path that ran, the cells tested in batches, their hits, those of them passed on; zeros with
  `per-hit`; with `w128` the cells of eight hits or more, with the other modes every cell with hits). Measured 2026-10-14 on the workstation (one pinned core, alternating, the other 8 exact switches
  and `LOSAT_X_BPQBLOCK=50000`, x human proteome by `-subject`, rows identical in every arm; `blastp_scan_ungapped`
  (wall) in s): human block 1 per-hit 11.59 (20.61), gather 10.17 (18.90), scalar loads 9.13 (17.86), scalar
  batch 12.56 (21.53); C. elegans block 5 per-hit 32.68 (70.68), gather 28.55 (66.16), scalar loads 26.45
  (64.62).
- `LOSAT_X_BPDEFER=1` (BLASTP, speed; in the strict set since 2026-10-17; `=0` turns it off; acts only
  where `LOSAT_X_BPDIAG`'s AVX2 batch runs, not with `LOSAT_X_BPDIAG_SIMD=0` or
  without AVX2) the candidates of a lookup cell are called after the cell's last batch instead of at the end
  of each batch (`blastp/x_seed_fused.rs` `x_cell_avx2_overlap`, exactness argument in its doc comment). It is
  the one AVX2 form for every standard lookup table (the compressed tables of word sizes 5 to 7,
  blastp-fast's default among them, have no AVX2 batches), also in psiblast and deltablast. The candidates go into a buffer (their lanes are moved to
  the front of the register, so the batch loop has no branch on them) and the closure is called for the
  buffer in order. A batch counts its candidates with `popcnt` (the AVX2 batches need AVX2 and POPCNT) and
  decides which entries to keep by one comparison for both kinds of entry; a subject whose offsets reach 2^30
  with the diagonal offset takes the per-hit loop (`XCellTest::in_range`). `=0` is the off arm: the batches
  call their candidates at once. With
  `LOSAT_TIMING=1` the `x_bpdiag` line names `mode=avx2-defer`, with the counts of the AVX2 batch. Measured
  2026-10-16, on the old form (batches of eight, then a scalar batch), on the
  workstation (perf stat, user-space cycles; the other nine blastp switches and `LOSAT_X_BPQBLOCK=50000` in
  both arms, x the subject proteome by `-subject`, one thread, outputs identical in every arm): on stage7's 49
  OrthoFinder jobs (every 10th query protein of each species x the whole subject proteome, 28 jobs side by
  side, both arms in one run) the summed cycles were 0.938 of the run without it (per job 0.925-0.965, median
  0.936) and the instructions 0.985; on one core in alternated pairs Blast0_6 0.920 (`blastp_scan_ungapped`
  45.0 -> 40.2 s), human block 1 0.950 and C. elegans block 5 0.963 (its gapped stages are over half of the
  job), with 13-18 % fewer branch mispredicts.
- BPMASKED (gone; no variable, nor for its cutoff). It chose a masked last batch for the tables of at least
  2.5 hits per used cell; `LOSAT_X_BPDEFER`'s entry above is now the one AVX2 form for every
  standard table. History, on the old form: Measured 2026-10-24 on the workstation (one pinned core, user-space cycles, medians of paired
  per-round ratios, every output identical in every arm), against `dev` before the switch: stage7 Blast6_6 and
  Blast0_6 (`-subject`, about 100 hits per used cell) x0.954 and x0.941 (the cell test 7.28 -> 6.32 cycles per
  hit), 300 yeast proteins x the fly proteome (`-db`) x0.955, 567 human proteins x Species4 x0.957, WSSV x
  PajaWSV x0.984 (its redo dominates), 3 proteins (2.60 hits per used cell) x UniRef50 volume 00 (`-db`) x0.933
  and x the fly proteome x0.989; the tables below the cutoff take the deferred calls and run as before: one
  42-residue (1.11) and one 357-residue protein (1.48) x UniRef50 volume 00 x1.006 and x1.000, 2 proteins
  (2.08) x the fly proteome x1.006 (0.982-1.024, a 0.55 s run). With the masked batch on every table
  (cutoff 0) against `LOSAT_X_BPMASKED=0` the first k of 10 UniRef50 query proteins against
  the fly proteome took x1.148 at 1.11 hits per used cell (x1.192 against UniRef50 volume 00), x1.123 at 1.48
  (x1.071), x1.020 at 2.08, x0.987 at 2.60, x0.924 at 4.52, x0.928 at 7.07 and x0.935 at 10.38 (x0.919 against
  UniRef50 volume 00), so the built-in cutoff lies between 2.08 and 2.60.
- `LOSAT_X_BPCELL128=1` (BLASTP, speed; in the strict set from the pull request that added it, 2026-11-18,
  class platform, on by default; `=0` turns it off, `=2` runs it in place of the AVX2 batches on any x86-64
  CPU with SSSE3, SSE4.1 and POPCNT, as a diagnostic for the tests; acts where `LOSAT_X_BPDIAG` is on and its
  AVX2 batches do not run: the WebAssembly build (simd128) and x86-64 with SSSE3, SSE4.1 and POPCNT but no
  AVX2; on every standard lookup table) blastp's fused loop tests a lookup cell's hits in a form chosen by
  their number only (`blastp/x_seed_fused.rs` `x_cell_w128`; exactness argument in its module header and at
  `x_cell_w128_batches`): fewer than eight one after the other, with `LOSAT_X_BPHITBF`'s branch-free test
  (where the per-hit loop takes it) or `x_test_hit`; eight or more in batches of eight, each the test of eight
  lanes of `LOSAT_X_BXCROSS128`'s kernel (`XCrossW128`, every lane at the cell's subject offset). A batch's
  candidates are called in lane order before the next batch; where hits are left after the last full batch,
  one more batch ends at the cell's last hit and overlaps it, and the candidates of these two are called after
  both. With `LOSAT_TIMING=1` the `x_bpdiag` line names `mode=w128`; its `cells=`, `batched_hits=` and
  `candidates=` cover the cells of eight hits or more only, the ones tested in batches (the hits of the smaller
  cells and their candidates are not counted: counting them costs time on sparse tables), where every other batch mode
  counts every cell with hits. The form before this one took only the tables with at
  least 2.5 hits per used cell and tested the fewer than eight hits after a cell's last batch one after the
  other. That form was measured 2026-11-18 on the local machine (WSL2, no hardware counters; v4-W W2
  s4): the serial WASI command under Node 26.8.2 (V8 TurboFan, `--no-liftoff --single-threaded`), the
  instructions of the compiled module under callgrind against `dev` c648413ac, outputs identical in every
  arm, query sets of Species4 x Species6 (`-subject`, `-evalue 0.001`): 1,000 proteins (122 hits per used
  cell) 0.821 (138.3 -> 113.6 G) with 23 % fewer simulated branch mispredicts, 100 proteins (118) 0.842, 10
  (14.7) 0.889, 3 (6.37) 0.940, 1 (3.72) 0.968, single proteins at 3.10 and 2.52 hits 1.013 and 1.002 (5-7 %
  more simulated mispredicts from 3.10 to 6.37); below the cutoff the per-hit loop as before (2.42: 1.001;
  with every table batched a prototype build gave 2.42 1.014, 1.97 1.012, 1.25 1.024). Wall time
  of the same commands in one Node process (rotating rounds, load 20-45): 100 proteins x0.83-0.88 of `dev`
  for the prototype forms tried, 7/7 rounds faster. Native AVX2 code is unchanged (machine code compared function by
  function with `dev`); natively with `=2` (SSE) the 100-protein case runs 1.07 of the AVX2 default's
  instructions. The present form was measured 2026-12-30 against `0ae38bc3b4`, the commit before it, with the
  former form (workstation, one core, medians of same-round ratios; outputs identical, and in 45 more settings with output): WebAssembly in one Node
  process, wall time, one protein against Species6 (yeast) 0.962-0.983 (four queries), 3 proteins 0.991, 10 0.989, 100
  0.993, 1,000 0.999, against the fly proteome 50 residues 0.997 and 350 0.916; natively with `=2`, cycles, against
  the fly proteome 0.922-0.952 for 50 to 6,000 residues, and 0.978 for an OrthoFinder query set against Species6 (instructions 1.002).
- BPSCANBF (graduated 2026-10-26, in the set since 2026-10-17; no variable; always on) (BLASTP, speed; acts in
  the fused loop on the standard lookup table; the compressed table keeps
  its scan) blastp's fused loop finds the lookup cells with hits by the
  branch-free cell mode of BXSCANBF (graduated 2026-10-26; blastx always takes it) (`blastp/x_seed_fused.rs` `x_scan_cells_bf`: the positions of
  256 words listed with tblastn's `x_block_candidates`, the list advanced by the presence bit, and the listed
  cells passed to the cell test in position order), in every cell-test mode (`LOSAT_X_BPDIAG`'s AVX2 batch
  with or without `LOSAT_X_BPDEFER`, its scalar batch, the per-hit test). The cells, their order and their
  hit lists are the presence-test loop's (the tests of BXSCANBF), so the report does not change.
  The instance (`x_scan_two_hit_bf`) is out of line and calls the cell test through a closure of
  its own type, as it did while the loop with the branch was a second instance (with one closure type the
  cell test had two callers, the compiler no longer inlined it, and that instance ran 1.9-6 % more
  instructions); the loop with the branch is gone for the standard table, and `x_scan_two_hit_in_with::<false, _>`
  serves blastx's loop and the tests.
  Timed 2026-10-17 on the workstation (perf-si-20261012 session SCANBF-1, node 1, one binary without and
  with the switch and the build without it, in turn; one output hash per case, NCBI BLAST+ 2.17.0's
  included where run): one 357-residue human protein against UniRef50 2026_03 volume 00 (`-db`, 2,178,834
  sequences, 3.0 G residues, `-evalue 1e-5`) 0.75 at one thread (69.70 -> 52.42 s; NCBI 71.67 s) and 0.76
  at 8 (9.19 -> 6.94 s; NCBI 9.76 s), branch misses 2.64 G -> 1.44 G, cycles 220 G -> 165-171 G; a
  42-residue protein against the same volume 0.64 at one thread (21.03 -> 13.40 s, cycles 65.2 G -> 41.0
  G; NCBI 11.17 s). With many query proteins the presence bit is set at most words and the branch is
  predicted: 567 human proteins x the human proteome (an OrthoFinder job's first block, `-subject`,
  `-evalue 0.001`) 1.00 at one thread, every 10th Arabidopsis protein (2,763) x the yeast proteome 1.00,
  10 proteins x volume 00 at 8 threads 0.995. In the strict set from its first pull request (no measured
  case slower; Owner decision of 2026-10-17 that the branch-free scans join the set once each shows no
  loss, and plan v4's rule that a switch that wins everywhere joins in the pull request that adds it).
- `LOSAT_X_BPHITBF=1` (BLASTP, speed; in the strict set from the pull request that added it, 2026-10-20;
  `=0` turns it off) the per-hit loop of the fused seed loop (`blastp/x_seed_fused.rs` `x_cell_per_hit`, the
  loop without `LOSAT_X_BPDIAG`'s batches: the default where neither its AVX2 batches nor
  `LOSAT_X_BPCELL128`'s 128-bit ones run, aarch64 and x86-64 without SSSE3, SSE4.1 or POPCNT;
  `LOSAT_X_BPCELL128` takes the test for a cell of fewer than eight hits; exactness argument in the module header) takes the two outcomes most hits of a flag-0 entry end in, too far
  (`diff >= window`: `last_hit = s + diag_offset`) and overlap (`diff < wordsize`: nothing), without a branch,
  in doubled arithmetic: with the packed entry `raw`, `d2 = 2 (s + diag_offset) - (raw <<
  1)` is twice the reference's `diff` (a cleared entry holds `-window`), a candidate is `(d2 - 2 wordsize) as
  u32 < 2 (window - wordsize)`, and the entry's next value is selected. A flag-1 entry or a candidate goes on
  to `x_test_hit`. The loop also reads ahead (16 hits, x86-64) in a loop of its own over the
  hits that have a later hit, without a bound check per hit. Acts per subject where `1 <= wordsize < window`,
  `0 <= diag_offset` and `diag_offset + length + 2 window < 2^30` (otherwise the loop without the test runs: a
  window equal to the word size, or a subject of about 2^29 letters or a `-window_size` near 2^29). The
  AVX2 batches of `LOSAT_X_BPDIAG` (the x86-64 default) and blastp-fast's loop on the reference compressed
  table keep their own tests; blastp-fast's loop on the flat table takes the test wherever the rule above holds, on
  every target, also with `LOSAT_X_BPHITBF=0` (`x_scan_flat_fseed_loop`). With `LOSAT_X_BPDIAG=0` 72-74 % of the
  hits of WSSV x PajaWSV and of 300 yeast proteins x the fly proteome are too far, 18.6-18.8 % overlap, 2.5-3.7 % meet a flag-1 entry and 4.7-5.3 %
  are candidates (v4-A10 probe bp1). With `LOSAT_X_STATS` (and the `xstats` feature) `main` prints
  `[X_STATS] BPHITBF subjects=N` at exit when N is not zero (N: the subjects this loop scanned).
  Measured 2026-10-20 on the workstation (node 0, one physical core, its HT sibling idle, warmed 3 s before
  every run, arm order reversed every other round, one warm-up round + 4 rounds, medians of the per-round
  ratios against dev 23b4ef09, the binary before the switch; other lines' gates ran on node 0 meanwhile, load
  12-27, so the cycle and instruction counts are the firmer measure; every report identical between the
  arms). With `LOSAT_X_BPDIAG=0` (the per-hit loop on every subject, as on aarch64): 30 yeast proteins x the
  fly proteome (`-db`, `-evalue 1e-5`) x0.824 (5.40 -> 4.45 s; cycles x0.823, instructions x0.988,
  mispredicted branches x0.546); WSSV x PajaWSV (`-subject`) x0.966 (cycles x0.965, instructions x0.993,
  mispredicted branches x0.768). At 8 threads (node 1, CPUs 32-39, their HT siblings idle, the same form, 4
  rounds): x0.835 (0.730 -> 0.611 s; cycles x0.825, instructions x0.988, mispredicted branches x0.548) and
  x0.974 (0.195 -> 0.191 s; cycles x0.959, instructions x0.993); `=0` x0.995-0.997, the default x0.995, both
  with instructions x1.0000. By default with AVX2 the batches take every subject: x0.996-1.002,
  instructions x1.0000. With `=0` the instruction counts equal those of the binary before the switch
  (x1.0000-1.0001, with and without `LOSAT_X_BPDIAG=0`). On WebAssembly (LOSAT Web's serial reactor, ABI v2,
  under Node 26 in one process: an instance per arm, the default and `=0` alternating, one warm-up search +
  8 rounds, on one booked workstation core): AP027131 x AP027133 proteins x0.977 (19.51 -> 19.11 s, 7 of 8
  rounds below 1), WSSV x PajaWSV x0.991 (6 of 8), the same output bytes.
- BPUNGAP (graduated 2026-10-26, in the set since 2026-10-14; no variable, no `[X_SHADOW] BPUNGAP` line; always
  on) (BLASTP and BLASTX one-hit and two-hit BLOSUM62 ungapped extension, speed) the word loop and the
  X-drop walks of `s_BlastAaExtendLeft` / `s_BlastAaExtendRight` read the scores from one flat 32 x 32 byte
  table (`q << 5 | s`; the sentinel's `BLAST_SCORE_MIN` stored as -128) with raw-pointer walks over the
  positions the reference indexes, NCBI's statements and exit tests unchanged (`blastp/x_ungapped_fast.rs`,
  exactness argument in its header). Acts in `extend_one_hit_blosum62` / `extend_two_hit_blosum62` (TBLASTN
  calls the matrix-generic functions; its word finder takes the same walks under `LOSAT_X_TBNUNGAP`); a
  dropoff outside 1..=127, a word size outside 1..=11 or a residue code >= 32 run the reference
  (`extend_one_hit_impl` / `extend_two_hit_impl`). The unit tests of `x_ungapped_fast.rs` compare the walks
  with the reference functions on random inputs, boundaries, ties, very long walks and sentinels in words.
- `LOSAT_X_BPUNGAPSENT=1` (BLASTP, speed; in the strict set from the pull request that added it, 2026-10-23;
  `=0` turns it off) the two-hit ungapped extension of blastp's fused seed loops
  (`blastp/x_ungapped_sent.rs`, exactness argument in its header): a closure of its own, with the extension
  inlined, takes the candidates of every lookup table (the table of single letters of either width, and,
  since #2081, the compressed tables of blastp-fast and `-word_size` 5 to 7) for
  every word size (1 to 7; word size 3, the default, as an instance with the word loop's length a constant,
  `two_hit_of::<3>`, the others with it read at run time, `two_hit`), and the candidates of the scans of ranges
  (`-lcase_masking` subjects with lower case, database sequences with `-db_soft_mask` masks, and
  `-db_hard_mask` sequences kept apart because their masks overlap or are out of order, or that follow one:
  `x_soft_subject::x_scan_two_hit_ranges`, `two_hit` at every word size). The checks `x_ungapped_fast.rs` makes on every
  call are made once: residue codes below 32 and every context's X-drop in 1..=127 for a query block, a
  sentinel at each end for a subject (whose codes are NCBIstdaa's, below 28, from where it is made: the FASTA
  encoder writes no other, and the check of a database block, `database::prepare_search_block`, refuses a block
  with another byte). The walks have no
  bound test: the query block is copied with a sentinel added at each end (2 bytes more than the block), the
  subject buffer has its own, and a step
  on a sentinel (-128 in the byte table) stops the walk at the step where the reference's bound stops it, with
  the same best, length and stop. The word loop is the reference's loop of the word size and the walks take
  two steps a loop. The left walk is taken up one letter before the word, with the score, the best and the
  lengths that the word loop's sums give for its steps inside the word: the walk does not read the word again,
  and its first position does not wait for the word's best. Only a word whose scores fall by the X-drop, where
  the reference's walk may stop inside it, is read again and takes the walk from the word's best down. BLASTX's
  extension, `LOSAT_X_BXUNGAPSENT`, is the same function. A block with an X-drop outside 1..=127 (an
  `-xdrop_ungap` whose raw X-drop exceeds 127:
  about 58 bits with BLOSUM62, about 42 with BLOSUM45), a code >= 32 or more letters than its matrix's bound
  (`i32::MAX / 16` with BLOSUM62, `i32::MAX / 32` with another matrix), a block of another matrix whose word
  is longer than the matrix's table takes (`127 / M` letters for its largest score `M`, the check of
  `x_ungapped_fast::two_hit_of`; every matrix LOSAT reads takes 7) run the matrix's closure without the
  sentinel walks (`extend_two_hit_blosum62` with BLOSUM62, `extend_two_hit_table` with another matrix): those
  are the bounds where the sentinel stop is exact. A negative window (search strategies) and `-window_size 0` run the one-hit
  extension, not the two-hit closures. BLASTX has its
  own switch, `LOSAT_X_BXUNGAPSENT`; its reference extension is `extend_two_hit_blosum62`, or with another
  matrix (item SC6b of line NP) `extend_two_hit` with that matrix.
  Measured 2026-10-23 on the workstation (node 1, CPU 40 for one thread and CPUs 40-47 for eight, their HT siblings
  idle, warmed 3 s before every run, arm order reversed every other round, one warm-up round + 8 rounds at one
  thread and 2 rounds at eight, medians of the per-round ratios against dev 7cfec941, the binary before the switch;
  every report identical between the arms and equal to NCBI BLAST+ 2.17.0's). OrthoFinder jobs of 7 species at one
  thread (`-subject`, `-evalue 0.001`): Blast0_6 x0.880 (54.55 -> 48.05 s, 8 of 8 rounds below 1; cycles x0.880,
  instructions x0.748), Blast6_6 x0.903 (18.33 -> 16.57 s; cycles x0.903); WSSV x PajaWSV x0.978 (cycles x0.977);
  5,000 x 5,000 UniRef50 proteins (`-db`, `-evalue 0.001`, 8 threads) x0.897 (239.7 -> 214.9 s; cycles x0.891). In
  Blast0_6 the extension went from 249 to 177 cycles per candidate (288 million candidates; its share of the dev
  binary's cycles 41.5 % in `perf record`). With `=0` the instruction counts equal the binary's before the switch
  (x1.0000-1.0002) at x0.996-0.998 of its time. Max RSS within the spread of repeated runs of one binary. On
  WebAssembly (LOSAT Web's serial reactor, ABI v2, under Node 26 in one process: an instance per arm, the default
  and `=0` alternating, one warm-up search + 8 rounds, on one booked workstation core): WSSV x PajaWSV x0.984 (7 of
  8 rounds below 1), AP027131 x AP027133 proteins x0.991 (18.96 -> 18.86 s, 6 of 8), the same output bytes.
- LINKSORT (graduated 2026-10-22, in the set since 2026-10-14; no variable, no `LOSAT_X_LINKSORTSHADOW`;
  always on) (TBLASTX, speed) the index sorts of the in-place HSP list path (`tblastx/x_link_sort.rs`,
  exactness argument in its header).
  Two changes, both of how an index order is computed, not of the order: (1) the linking call sorts its
  output order once, stably, with `s_FwdCompareHSPsTransl` and ties by `s_RevCompareHSPsTransl`, where it
  sorted twice (a stable sort by B followed by a stable sort by A is one stable sort by "A, then B"); this
  also saves a sort at one thread. (2) An index sort of 32,768 indices or more runs as rayon's stable
  parallel sort (`par_sort_by`) when its call may use the search pool: the two sorts of a linking call
  under the call's `allow_parallel`, as its per-group linking; the other HSP sorts (the score sorts after
  each frame, which with `LOSAT_X_TBXKMERGE` only the reference frame loop makes, after the first
  linking call and after the re-evaluation) when the calling thread is a worker
  of a rayon pool, which in a search started by the command line or the Web adapter it is exactly when
  `-num_threads` is 2 or more (the header names the one case this repository's code does not show: a
  program that calls a one-thread search from a thread of its own rayon pool). A stable sort with a
  comparator that is a total preorder has one result, so the index order is the same at any number of
  threads; the comparators are NCBI's four, each a lexicographic comparison of integer fields. With one thread, in a
  build without the `parallel` feature and on wasm32 without `wasm-threads` every sort is the serial
  one (`sort_serial`: stable, its scratch mapped from 1 MiB on). The old statements in `x_hsp_inplace.rs` (an index `sort_by` and two stable
  sorts) and the shadow went; the reference linking body of `LOSAT_DEBUG_CUTOFFS` / `LOSAT_DIAGNOSTICS`
  keeps its own two sorts of references.
  `LOSAT_X_STATS=1` prints
  `[X_STATS] LINKSORT sorts= indices= parallel_sorts= parallel_indices= composite_sorts=`
  (index sorts through the path and their lengths added; those that ran on the pool; final sorts made as
  one). With several subjects on a pool, a thread that waits for the parts of its sort can run another
  subject meanwhile, as it can while it waits for its linking groups, so the `sort`, `final_sorts`,
  `merge` and `reap` times of `LOSAT_TIMING` can then hold time of another subject. Measured once on
  2026-10-13 (medians of three alternating runs before and after, one binary, a loaded
  machine; `[TIMING] x_link1` and `x_subject`, seconds, before -> after): AP027131 x AP027133 (genetic
  code 4, 338,859 HSPs in the first linking call) at 8 threads `sort` 0.085 -> 0.039, `final_sorts`
  0.067 -> 0.009, `reap` 0.073 -> 0.045, `merge` 0.167 -> 0.156, and at one thread `final_sorts`
  0.060 -> 0.035 (the other sorts are the serial statement there); NZ_CP006932 against itself (516,395
  HSPs) at 8 threads `sort` 0.139 -> 0.075, `final_sorts` 0.100 -> 0.014, `reap` 0.098 -> 0.068, and at
  one thread `final_sorts` 0.105 -> 0.047. Max RSS did not change (164 -> 161 and 242 -> 243 MiB at 8
  threads, one run each). What is left of `sort` and `reap` includes the move of the records into the
  sorted order, which stays on one thread. In a search of 200 short subjects no list reached 32,768 HSPs
  and no sort went to the pool.
- `LOSAT_X_TBXKMERGE=1` (TBLASTX, speed; in the strict set since 2026-10-18, on by default; acts where
  the PAIRPAR unit path runs the units, class `always` with #2451: in every unit-path batch, not recorded by
  `LOSAT_X_REACH`; `=0` runs the old path) the merge of a subject's unit lists (`XPairPar::merge_subject`,
  `tblastx/x_kmerge.rs`, exactness argument in its header) without its full sorts: each unit sorts its own
  list in its task on the pool (a compact list between the copy it returns and the task's scratch
  vector, so the sort allocates nothing); a chunk's init list is the k-way merge of its units' lists, ties
  to the lower unit, where it was the stable sort of their concatenation; the conversion's final sort
  (`Blast_HSPListSortByScore`) is a stable sort of each run of HSPs equal in score, subject start and
  subject end (the list leaves the init sort in that order; a list that is not falls back to the full
  sort); each frame list is merged into the subject's list by a backward two-way merge, where it was
  appended and the whole list sorted. A stable sort with a comparator that is a lexicographic comparison of
  integer fields has one result, so the list is the same element for element. `LOSAT_X_STATS=1` prints,
  whenever the switch is on (zeros where no unit path runs),
  `[X_STATS] TBXKMERGE subjects= chunks= tie_runs= k1_fallback= frame_unsorted=` (the two fallbacks have
  stayed 0). `LOSAT/tests/tblastx_kmerge.rs` runs it at 1-16 threads, with the units' full lists
  and on tied HSPs of two queries, at three chunks per subject frame too. Measured on the
  workstation (node 1, 16 cores with idle siblings, dev 79fab14e against the switch, alternating pairs,
  reports identical): `[TIMING] x_pairpar` merge at 16 threads (the units' own sorts are counted in
  `units` now) 2.30 -> 0.92 s for AP027131+AP027132+AP027133 x AP027133+AP027078+AP027131 (code 4),
  0.13 -> 0.05 s for AP027131 x AP027133, 0.22 -> 0.09 s for NZ_CP006932 x itself, 5.82 -> 1.66 s for
  Sakai x MG1655 (code 11); wall time, medians: the first 11.81 -> 11.68 s at 16 threads (5 pairs, ranges
  apart) and 17.29 -> 16.86 s at 8 (3 pairs), AP027131 x AP027133 2.59 -> 2.48 s at 8 (5 pairs), Sakai x
  MG1655 137 -> 124 s at 16 (3 pairs, a loaded node: 115-141 s); with the units sorting by
  `slice::sort_by` (otherwise the same) NZ_CP006932 x itself 6.35 -> 6.21 s and 6.84 -> 6.70 s at 16 and
  8 threads, and at one thread (3 pairs) x0.991, x0.982 and x0.995 for the first three inputs. Max RSS
  in the same runs: Sakai x MG1655 1,967 -> 1,945 MiB at 16 threads (2,008 with `slice::sort_by`, whose
  buffers the 16 tasks held at once), the first input 592 -> 540 and 439 -> 434 MiB, AP027131 x AP027133
  117 -> 120 MiB at 8 threads (NCBI 233 MiB at one thread). The switch-off build runs 0.001 % more
  instructions than dev (`perf stat`, one thread).
  The unit test `compact_check` in `x_pair_par.rs` compares the k-merge with the plain merge (both are the unit
  path); unit path against frame loop is checked by `tests/tblastx_unit_gate.rs` and through the frozen NCBI bytes of
  the fast fixtures (with #2451 the units run at every thread count, and the frame loop only for the batches
  of a gate or the guard).
- `LOSAT_X_TBXPIPE=1` (TBLASTX, speed; in the strict set since 2026-10-19, on by default; acts only with
  two or more threads in a native build and two or more query batches, and
  not with debugging output (`LOSAT_DEBUG*`, `LOSAT_TRACE_HSP` (diagnostic build), `LOSAT_DIAGNOSTICS`,
  `LOSAT_WASI_THREADS_DEBUG`, the stage dumps (diagnostic build)); in a default build any `LOSAT_DEBUG*`
  variable still keeps the pipe off (prefix scan in `x_pipe_wanted`), while the other diagnostic-build
  variables are ignored)
  the next query batch starts when the batch before has ended its seed stage, while that batch still
  links its subjects (`tblastx/x_batch_pipe.rs`, exactness argument in its header). With `LOSAT_X_TBXNEXT`
  every subject of a batch starts at once and its units fill the pool, so after a batch's last unit only
  its subjects' chains are left (merge, both linking calls, the re-evaluation): on AP027131+AP027132+AP027133
  x AP027133+AP027078+AP027131 (code 4, three batches) at 16 threads that was 3.6 s of 11.2 s with 13 of
  16 threads waiting. The batch loop of `run_in_pool` is unchanged (checks, errors, writes, their order);
  it takes each batch's result from the pipe, which searched it when the loop reached it or started it at
  the seed-stage end of the batch before (the last subject's dispatch point 5, where
  the seed release has freed that batch's tables), on the same pool. Admission: the next batch starts
  early only while the batches past their seed-stage end hold at most 4,194,304 HSPs
  (`LOSAT_X_TBXPIPEHSPS=<n>` changes it, for tests); otherwise when the loop reaches it, as before. While a
  later batch may run (the batch is not the last one and its held HSPs are within the limit), a batch links
  each subject's HSPs on the subject's own thread instead of on the pool: a thread that waits in a pool
  call runs any job of the pool (rayon), so a linking call on the pool could wait inside another batch's
  whole subject chain and hold its own batch's end back (16 threads below: 9.54 s instead of 8.59 s). The
  last batch, and a batch over the limit, links on the pool as before. A
  batch's `LOSAT_TIMING` block is printed when the loop takes the batch. `LOSAT_X_STATS=1` prints
  `[X_STATS] TBXPIPE planned= taken= early= loop= waited= key_mismatch= max_held_hsps=`.
  On the workstation (16 CPUs of one socket, medians of alternating runs, reports equal), the three
  batches above took 8.59 s with it and 10.51 s without at 16 threads (peak memory 558 / 559 MiB), 14.00 /
  15.60 s at 8 (456 / 434 MiB) and 24.69 / 26.02 s at 4 (365 / 327 MiB); two batches (AP027131+AP027132 x
  AP027133+AP027078) 3.84 / 4.17 s at 16 (294 / 330 MiB). One-batch inputs (MelaMJNV x 9 MJNV genomes at
  16 threads, a one-genome pair at 8) are equal in time and memory. The memory cost is the next batch's
  tables and HSPs while the batch before links (up to +38 MiB at 4 threads here).
- `LOSAT_X_TBXBOARD=1` (TBLASTX, speed; in the strict set from the pull request that added it,
  2026-10-27; `=0` turns it off; acts in a native build with two or more threads on every query batch: one
  subject, or several in `LOSAT_X_TBXNEXT`'s loop (with `LOSAT_X_TBXNEXT=0` a batch of several subjects
  runs as before); no size or count rule) one work board per search
  (`tblastx/x_work_board.rs`, exactness argument in its header) hands out the batch's pure work items:
  every linking call's groups (`x_link_slices.rs` `x_link_board`), the chunk sorts and merges of a chain's
  stable sorts of at least the parallel size (`x_link_sort.rs` `x_board_sort`), a subject's frame merges
  (`x_kmerge.rs`), and the subjects' units (`x_pair_par.rs` `run_units`). A thread that takes from the
  whole board (one of the subject loop without a subject, or one that waits for a batch) takes groups,
  sorts and merges of any batch first, then units by batch and subject index (a batch without the unit
  path has only groups, merges and sorts). A subject's thread puts its units on its seat of the board,
  one per thread and used again by its next subject without an allocation or a lock (with #2451), so
  that threads which come to help take units at once, also while the owner is inside one (a batch's only
  subject also spawns up to threads - 1 helper jobs that take its units), takes its own units only, then
  blocks until the units others took have run (taking groups and earlier subjects' units first left it
  blocked on its own units that others had taken: slower than without the board on 18,838 subjects of
  100 bp at 16 threads); a thread of the subject loop without a subject takes items until the batch's
  units are all taken, and sleeps (a condition variable, 1 ms at most) while nothing is left to take and a
  subject has not yet put its units on the board; a chain's thread does the same with its groups and sorts,
  with `rayon::spawn` helper jobs that take one group of any set each and are spawned one after the other
  (at most one queued per board). An
  item makes no pool call and waits for nothing (the windows of a subject's frames, `LOSAT_X_TBXFRAMEPAR`, which
  go on the board too, take only the two short locks that hand them out, always in the same order), so a thread
  that waits for the items others took blocks outside the pool, and no subject's chain runs nested inside an
  item (the caller of a batch's subject loop still waits for its broadcast in the pool, as before):
  before, the chain of a batch that was not the last one (`LOSAT_X_TBXPIPE`'s pipe chains, which link
  without the pool) linked its groups one after the other on one thread, and on
  AP027131+AP027132+AP027133 x AP027133+AP027078+AP027131 at 16 threads
  the search ended with batch 0's self pair (AP027131 x AP027131: groups of 165,637, 161,243, 131,690 and
  122,349 HSPs) linking on one thread after every unit had run. Its units run the same function on the
  same unit and are kept by unit index, groups are disjoint slices whose kernels read their group only, a
  stable sort has one order (equal chunks sorted with `sort_serial`, then two-way merges that take the left
  element on ties), and frames are put together in frame order as before, so every list is the same. With
  `LOSAT_X_TBXPIPE`, the next batch starts when every unit of the batch before has been taken (not at its
  seed-stage end) while the HSPs held by the batches past their seed stage are below TBXPIPE's limit,
  builds its tables and waits at a gate before its subjects until the batch before has ended its seed
  stage and the held HSPs leave room, or every unit of the batch before has run and the records those
  units returned (a bound on the HSPs that batch keeps) fit beside the held HSPs, or the batch before
  returned, taking board items meanwhile; the pipe loop waits for a batch by taking board items. A wait
  outside the pool also runs this thread's own pool jobs and its part of a `rayon::broadcast`
  (`rayon::yield_local`): a broadcast (a later batch's subject loop) ends only after every thread ran its
  part. wasm32 (LOSAT Web) keeps the previous loop (plan v4 line W).
  Memory: the groups of one linking call are linked at once (as the pool path already did), so the
  kernels' per-HSP arrays (at most 210 bytes per HSP, in one block, `link_group`) of a self pair's four large groups are
  live together instead of one at a time; and the next batch's tables are built while the batch
  before's last units run, so two batches' tables are held for that time. A frame's
  converted list gets glibc's mapped capacity from 1 MiB on (`x_kmerge.rs` `x_frame_capacity`):
  any of the search's threads now merges a frame, and a 1-32 MiB list freed in a thread's arena stayed
  resident there (without it the three genomes below peaked at +161 MiB over dev at 16 threads). The
  capacity is on every path, also at one thread and with `=0`: the three genomes at one thread take the
  same time with 14 MiB less memory. On the workstation (node 1, 16 CPUs of one socket, 3 s warm-up per
  run, medians of 8 rounds in rotated order with dev and `=0` in the same run, 2 ms VmHWM, every report
  identical; dev = dev + `TBXFEWGROUPS`, 2026-10-31; the times and peaks below are with / without) the three
  genomes took 4.81 / 5.79 s at 16 threads (x0.831; one round at 32: 3.47 / 4.75 s), 8.69 / 9.33 s at 8 and,
  on one node-0 core, 70.5 / 70.0 s at 1 with 1.00008 x the instructions; the same queries as a database
  (`-db`) 4.82 / 5.82 s at 16; the three queries x AP027133 4.54 / 8.23 s at 16; the 18,838 pieces 4.82 /
  5.03 s at 16 and 9.14 / 9.84 s at 8; MelaMJNV x 9 MJNV genomes 1.402 / 1.411 s at 8 and 2.500 / 2.538 s at
  4; AP027131 x AP027133 1.175 / 1.182 s at 16; the Autographivirales set of ViPTreeGen (BLOSUM45, 40
  genomes, `-db`) 6.70 / 6.65 s at 8 (x1.006, the one row above dev: x1.013 in a second run with
  1.003 x the instructions, not found in a profile of the stages); Begomovirus.40 0.29 / 0.28 s at 8
  (runs spread +-15 %). Peak memory (MiB): the three genomes 578 / 536 at 16 (one round at 32: 777 / 657),
  420 / 473 at 8 and 158 / 172 at 1; as a database 574 / 562 at 16; the three queries x AP027133 248 / 237 at
  16; the 18,838 pieces 136 / 133 at 16 and 117 / 116 at 8; MelaMJNV x 9 genomes 128 / 132 and 98 / 105 at 8
  and 4; AP027131 x AP027133 124 / 124 at 16; Autographivirales 50 / 57 at 8; Begomovirus 27 / 26 at 8.
- `LOSAT_X_TBXRPTPAR=1` (TBLASTX, speed; in the strict set from the pull request that added it,
  2026-10-19, on by default; acts only with two or more threads on a pool (native, or Wasm with threads))
  the report stage after the last query batch (`write_tblastx_outputs`) runs its per-HSP work on the
  search's pool (`tblastx/x_rpt_par.rs`, exactness argument in its header): the displayed identities
  (each HSP's codons translated again), the outfmt 0 rows (translated again, masks lowercased; also the
  Web adapter's hit records), the Seq-aligns' engine counts (outfmt 8 and 12, in chunks of the HSP
  list joined in order) and the outfmt 6 / 7 rows of a query with more than 1,024 rows, formatted
  into one buffer per 1,024 rows by the pool's threads, in windows of 4 chunks per thread that the loop's
  thread writes in order before the next window (warnings, outfmt 7 headers and the last line stay on the
  loop's thread). Each value is the serial function of one HSP or row; the list and row order are the
  serial order. With the Web adapter's format observer the rows stay serial. Without it the whole stage
  ran on one thread while the pool waited: on AP027131+AP027132+AP027133 x AP027133+AP027078+AP027131
  (code 4) at 16 threads (ws, dev d7e13f99) the stage took 1.31 s of 8.6 s with outfmt 6 (identities 0.99 s,
  rows 0.17 s, final order 0.15 s) and 3.37 s of 10.6 s with outfmt 0 (outfmt 0 rows 1.80 s, formatting
  0.41 s), the same at 8 threads. The final order, the outfmt 0 text and the writes stay on the loop's
  thread. On the workstation (16 CPUs of one socket, 3 s warm-up per run, medians of alternating runs,
  every report identical; off = `LOSAT_X_TBXRPTPAR=0`), the three genomes above took 7.38 s with it and
  8.39 s without at 16 threads with outfmt 6 (stage 0.25 / 1.31 s), 7.88 / 10.48 s with outfmt 0 (stage
  0.78 / 3.39 s), 12.59 / 13.65 s at 8 threads and 23.42 / 24.05 s at 4; MelaMJNV x 9 MJNV genomes at 16
  threads 1.16 / 1.44 s (outfmt 6) and 1.29 / 1.84 s (outfmt 0); AP027131 x AP027133 at 8 threads 1.96 /
  2.07 s and 2.05 / 2.35 s, at 1 thread 10.43 / 10.41 s (the serial stage). Peak memory is equal within the
  runs' spread (three genomes at 16 threads 529 / 527 MiB with outfmt 6, 485 / 568 with outfmt 0).
- TBXMASKSEEK (graduated 2026-10-27, in the set from the pull request that added it, 2026-10-24; no variable; always
  on; the scan of every range stays as the reference of the unit test) (TBLASTX, the outfmt 0 rows and the hit
  records of LOSAT Web; speed) `PairwiseRows` keeps the shown SEG masks of each
  query frame sorted by start, with the running maximum of their ends (`FrameMasks`, `tblastx/report.rs`), and
  `lowercase_query_row` starts the scan of a row at the first range whose end, or the end of a range before it,
  reaches the row (`partition_point`) and stops at the first range that starts after the row. A letter is lowercase
  when a range of the row's frame covers it, in any order of the ranges, so the rows are the same. Before, every row
  scanned all ranges of its frame: in LOSAT Web `PairwiseRows::hit` took 334 M of the 21.6 G cycles of TBLASTX
  AP027131 x AP027133 (genetic code 4), 33 M with the switch. With outfmt 6 no row is made and the switch does not
  act. Workstation, the same binary with `=0` and without, outfmt 0, alternating order (2026-10-24, outputs
  identical in every run): AP027131 x AP027133 at one thread x0.983 of the time (cycles x0.982, instructions
  x0.976; 8 rounds), MelaMJNV x PemoMJNVA x0.993 (cycles x0.993); eight threads (eight cores, siblings idle, 16
  rounds) x0.990 and x0.986 (cycles x0.981 and x0.995). LOSAT Web (Node, serial reactor, 8 rounds in one process,
  the same reactor with `=0`): the whole search x0.987 and x0.992 of the cycles (instructions x0.969 and x0.995).
- LINKSLICES (graduated 2026-10-22, in the set since 2026-10-15; no variable, no `LOSAT_X_LINKSLICESSHADOW`;
  always on) (TBLASTX, memory) the linking call of the in-place HSP list path links its groups as disjoint
  sub-slices of the one sorted list (`tblastx/x_link_slices.rs`, exactness argument in its header). The
  earlier form cut the sorted list into one Vec per group, linked each and copied the linked groups into a
  new list of the whole size, so the list existed twice while the new one was filled (AP027131 x AP027133,
  genetic code 4: 49 MiB twice in the first linking call, where the heap of that search peaks). The groups
  are the same runs (the same start test, `group_starts`), each kernel writes fields of its own records in
  place and changes no order, and the list after the kernels is the reference's concatenated list, record
  for record; no second list is made. The kernels, their arguments, the per-thread scratch and the pool
  condition (`allow_parallel` and more than one group) are the reference's; `LOSAT_LINKING_LEGACY` and the
  linking traces link each group's copy with the literal port and write it back, since that port returns its
  group in the same order and length. The cut, `link_one_group`, the assembly, the shadow and its
  `[X_SHADOW] LINKSLICES` line went; the reference linking body of `LOSAT_DEBUG_CUTOFFS` /
  `LOSAT_DIAGNOSTICS` keeps its push grouping. `LOSAT_TIMING=1`: `assemble` of the `x_link1` / `x_link2` lines
  is about zero. `LOSAT_X_STATS=1` prints
  `[X_STATS] LINKSLICES linkings= groups= parallel_linkings= legacy_fallbacks=` (linking calls
  linked as slices, their groups, those on the pool, and calls handed back to a cut, which never
  happens: always 0). Measured once on 2026-10-13 (one binary, a loaded machine): massif of AP027131 x
  AP027133 at one thread, heap requested, 107.3 MiB at the peak in the first linking call with the cut;
  with the slices that call reaches 77.3 MiB and the search peaks at 102.4 MiB at the end of the seed
  stage, as with the cut. Max RSS (medians of three alternating runs, cut -> slices): that pair 110 ->
  111 MiB at one thread and 162 -> 163 at eight (its RSS peak is in the seed stage); NZ_CP006932
  against itself 142 -> 132 at one thread and 242 -> 222 at eight. `groups` 0.011 -> 0.002 s and
  `assemble` 0.010 -> 0.000 s in the first linking call of the pair at one thread.
- `LOSAT_X_BPQBLOCK=<letters>` (BLASTP, memory and speed; in the strict set since 2026-10-14, a value switch:
  a positive number of letters, built-in 50,000; `=0` turns it off) the queries are searched in blocks of whole query batches
  (`blastp/x_query_blocks.rs`, exactness argument in its header): a block closes at the first batch end where
  its letters reach the value, and each block is a search of its own (its lookup table, its diagonal table,
  its hit lists) whose rows are written before the next block is searched, as NCBI searches and reports one
  batch at a time. Both lookup tables take it: the default one, and the compressed one of `-task blastp-fast`
  (word size 5), whose table each block builds for its own batches. Taken only where a block's report is its rows: one output of outfmt 0, 5, 6, 7, 8, 9, 11, 12, 13, 14, 15 or
  16, or a `run_local` call with several outputs, hit records or an observer (no `-db`; no outfmt 11 or 13 to 16 in
  such a call), no `-query_loc`, every batch read, more than one block, no subject whose tabular ID the reference path rejects, and none of the
  reference path's other refusals that come before its rows (a `-window_size` whose diagonal table with all
  queries passes 2^30, or a query split that LOSAT rejects); otherwise the search of all queries.
  With `-db` the same: each block's call checks the subjects it reports (their definition lines, Seq-ids, taxids
  and the prefetch's lookups) before its own first byte. Where a check refuses, the blocks end, the run goes back to
  its start and the search of all queries (`=0`) writes the output, whose first writes the blocks made (decision
  X-166-1, X-168-1), so a run is refused only where `=0` refuses it, with its
  error, after the rows of the blocks before (decision X-98-1, the form of Q-F1-REFUSAL = A). The report's stream,
  the strategy file's and standard error keep a journal of what they took since the run's start, as a count and a
  running hash, and of their failed writes (`report/left_out.rs`). The writes that `=0` makes again go to the
  journals and end as they did, a failed one at the same byte, so messages, files and exit status of a run that `=0`
  writes are those of `=0` also after a failed write (decision X-171-3); where the bytes differ the output takes nothing more and the run
  ends with a LOSAT internal error. NCBI's failure of a batch after the
  reports of the batches before (a definition line that does not read, a search space past `Int8`, a setup count
  LOSAT refuses; with `-db` or `-subject`, `-use_sw_tback`'s failed or endless redo) is written as the search of all queries writes it: the run is taken back to the block's start
  (the taxonomy run, the header reads and the load texts) and the block's batches before the failed one are
  searched again as one call. An empty database takes the search of all queries, and so does psiblast's one round
  in outfmt 13 to 16 against a database in which a sequence has parsed Seq-ids or a taxonomy database whose
  lookups can be refused (`x_handed_on_loads`).
  Refusals by format with `-subject`, checked before the first block with the writers' own functions; where one
  applies, the search of all queries runs and refuses (or completes) exactly as it does:
  outfmt 0 needs every shown subject title writable (not a title of punctuation that NCBI's `x_CleanAndCompress`
  reads past the end of); outfmt 5 needs the database name and every query's definition line and message id
  writable and every `-subject` record's names (conservative: the writer refuses only a subject with hits); the
  fallbacks include a refusable `-subject` title on a subject without hits and a query id that would fail in a
  message never written. Outfmt 13 to 16 add the XML's checks; outfmt 13 and 14
  write a side file per query and the master with the last block (an unopenable side file n stops the run at
  report n as before, rc 1; a write error on it is rc 6, DECISIONS 35); outfmt 11 (one BLAST archive document per
  NCBI batch) and 13 to 16 are taken only in a call of one output without hit records and observer (Owner-delegated
  2026-10-22 and 2026-10-23: their run-level frame and carry were verified for that shape only).
  A `run_local` call needs every output to be a writer of the caller, no `-db`, and an observer only with the hit
  records; the title and name checks of every kind of report among the outputs run before the first block, the
  records are handed over once after the last block (each `q_idx` moved by the block's first query), the observer's
  HSP indices are moved past the blocks before, and a run that fails in a later block hands over no records. A
  `-subject` search takes the block path only when no subject's tabular ID fails; the IDs are then made
  once for all blocks (`blast_engine/x_subject_meta.rs`, freed when the block search ends); the titles are read in the
  records (`report/subject_titles.rs`).
  Evidence of the block search against the search of all queries (every report identical; ws, 2026-10-19 to
  2026-10-23, medians; the outfmt 15 / 16 and 11 rows local, WSL): sp4 3000 x Species6 (`-subject`) outfmt 0 at 16 threads 4.43 against 6.55 s, peak 36-58
  against 217-350 MiB; the yeast proteome against its own `-db` outfmt 0 24.63 against 34.40 s, peak 36-58 against
  662-1,266 MiB; bp_hsap `-db` outfmt 8 / 9 / 12 at 1 / 16 threads 32 / 48.6 MiB against 212.8 / 351.9 (NCBI 74-76 /
  131-151), wall x0.81-0.83 at 1 thread and x0.64-0.66 at 16; 3000 x 6,600-protein Species6 `-db` outfmt 15 / 16 at
  1 / 4 threads 25.7 / 37.6 MiB against 219.7 / 259.9, user time x0.87; outfmt 11 (2,200 queries of 120 letters, one
  thread) 23.2 against 53.9 MiB (NCBI 71.2); in `run_local` (the Web build's search, one Node process, 8 alternating
  rounds) NZ_CP006932's proteome (199,959 letters, four blocks) against itself 24.42 against 24.60 s at 1 thread
  and 6.51 against 6.56 s at 4; against 89 SicyWSV proteins x0.931-0.939 at 4 threads. A subject set made once for
  all blocks: human x yeast blastp-fast `-subject` (254 blocks of 50,000 letters) at 16 threads x0.952 of the
  per-block form. The per-format switches `LOSAT_X_BPQBLOCKFMT`, `SA`, `XML`, `XML2`, `WEB` and `LOSAT_X_BPSUBJMETA`
  were folded into this one on 2026-10-31 (structural line S3): they only cut the block search off (`LOSAT_X_BPSUBJMETA` made the IDs and titles once per block instead).
  The output file is created when the first block's rows are written; a run that fails in a later block leaves
  the rows of the blocks before.
  With `LOSAT_TIMING=1` each block prints its own `[TIMING]` lines.
  The block search's set-up uses its thread pool (no value changes): with `LOSAT_X_BPCLUT=0` or
  `LOSAT_X_BPFFILL=0`, the count of the query batches' words that closes the blocks of the compressed table
  runs on the pool before the first block (groups of consecutive batches, one counter per group; when it fails
  nothing has been written and the search of all queries runs; with `LOSAT_X_BPCLUT` and `LOSAT_X_BPFFILL` on,
  each block's build closes it, so no count runs before); the subject
  set is coded once for all blocks (`blastinput/coded_subjects.rs`); and with the
  compressed table and more than one thread, the contexts' Karlin blocks of each block are computed on the
  pool's threads (`tblastx/lookup/backbone.rs` `x_prepare_blosum62_lookup_query_in_pool`: each context's
  block reads only its own letters, `x_context_karlin`).
- `LOSAT_X_BPQSLOTS` (two query blocks of `-task blastp-fast` searched at a time on the pool, `blastp/x_query_slots.rs`) was
  removed on 2026-10-28 (Owner): at 16 threads on the workstation it saved 7.0 % of the time and raised the max RSS by
  9.1 % (136 -> 150 MiB), which breaks the rule that the rise in max RSS in percent must not exceed the time saved in
  percent. A run ignores the variable and searches the blocks of `LOSAT_X_BPQBLOCK` one at a time, as it did with
  `LOSAT_X_BPQSLOTS=0`; the reports are unchanged. The entry and its evidence are in the history of this file
  (dev b1af130b).
- BPSTRIPEFILL (graduated 2027-01-01; no variable, no previous path): the one-latch stripes pass of the flat compressed
  lookup table (`LOSAT_X_BPLKPFLAT`; BLASTX's builds in parts) reads each stripe's parts of the query chunks once
  (`tblastx/lookup/x_clut_par.rs` `x_stripe_fill`); rayon's pass (`LOSAT_X_BPLKPFLAT=0`) keeps `x_stripe_build`. This
  builder runs only where the bucket fill does not build the table (`LOSAT_X_BPFFILL=0`, or too many query letters in one
  table).
- `LOSAT_X_BPRECOUNTO=1` (BLASTP, speed; in the strict set from the pull request that added it, 2026-10-28, on unless
  it is `0`; acts on every blastp report's recount of the shown letters) tests each query's letters for a pyrrolysine (O), and
  each subject's for an O or a gap character (`-`), once per call of `recount_shown_identities` (`blastp/blast_engine.rs`
  `x_tested_once`), not once per HSP: the recount reads only the HSPs whose query or subject has one (or every HSP of
  a search that read other letters than the query record's), and the test reads all the letters of a sequence
  without one (the subject's when the query has none), so a query with many HSPs, or a subject in many of
  them, was read again for each. The answers are those of the tests (the sequences do not change during the call);
  memory: one byte per query and per subject up to the largest index asked. The recount runs on the search's thread
  after the redo, between the query blocks of `LOSAT_X_BPQBLOCK`, where the pool waited for it: line BPF s12
  (`REPORT.md` §17) found it in 86 of the 270 samples of that thread in the dips of the human x yeast
  `-task blastp-fast` search at 16 threads (about 0.15 s of 4.8 s). ws node 1 (2026-11-17, 16 cores, siblings idle, 8 rounds of
  dev 7e795fac4 / this build with `=0` / this build, arm order rotating, max RSS in the same runs), `-task blastp-fast
  -outfmt 6 -evalue 0.001 -num_threads 16`: human x yeast `-subject` 4.501 / 4.500 / 4.370 s (x0.971 of dev, 8/8 rounds
  faster), its first 3,000 queries 0.433 / 0.430 / 0.425 s (x0.978, 8/8), the same pair `-db` 4.809 / 4.824 / 4.753 s
  (x0.988, 8/8), Arabidopsis x zebrafish `-db` 15.960 / 16.000 / 15.686 s (x0.983, 8/8); the median per-round max RSS
  difference to dev +1.0, +0.3, -0.3 and +0.6 MiB (106, 76, 98, 96 MiB); outputs identical in every run.
- `LOSAT_X_BNTABPAR=1` (BLASTN, all tasks, every tabular report (outfmt 6, 7, 10 and 20, the default fields or
  any field list), two or more threads, speed; in the strict set since 2026-10-24 (perf/bn-tab-par, evidence at the
  end of this entry; its reach widened from outfmt 6 / 7 with the default fields to every field list by PAUD-D1B,
  2026-12-13, with no second switch: Owner-delegated, P3, rejected: a second switch `LOSAT_X_BNFIELDPAR` beside this
  one): on unless it is `0`, and `=0` runs the serial writer for every tabular report) the rows of a report are
  formatted on the search's pool by one writer (`blastn/x_tab_par.rs`: `write_output` for the default fields, called
  from `post_process_hits_and_write` in `blastn/blast_engine/run.rs`, and `write_tabular` for a field list, called
  from `write_custom_tabular` there). One cut rule, by bytes: the rows are cut into pieces of the report's consecutive
  rows across queries (the first query of a piece may have begun in the piece before, the last may go on in the next,
  those between are whole; a piece takes one row at least of each query part where the query has one left, and a query
  without rows is a part of no row), each of about 36,864 estimated bytes (a piece ends with the row that reaches them,
  or at the end of the query that does; a row is estimated at the bytes of its query's and its subject's fields (the two
  ids for the default fields; for a field list the query's ids and every field of the subject, its ids and their lists,
  its length, titles and taxonomy, at their real bytes in its rows, with the posts of its lookups where it posts them:
  `SubjectRows::of`, `RowFields`), 72 bytes for 12 fields, scaled by the number of fields, and each byte of a delimiter
  longer than one (`RowBytes::of_spec`), + the HSP's length for each of `qseq`, `sseq` and `btop`; `btop` writes at most
  two bytes a column, less than one where the columns that differ are two identities apart; the piece in which a query
  begins counts, in a report with header lines (outfmt 7), them and the query's title, and 32 bytes for each post at its
  queries' starts (where the report has warnings) and ends (the query's last flush)), the pieces are taken in windows
  that count at least 147,456 bytes per thread, each piece at its estimated bytes, those posts and 544 (`PIECE_COST`,
  what it holds besides them; `Piece::cost`), each piece of a window is formatted into a buffer of its own (the default
  fields by `write_query_header` and `write_hsp_rows`, the two parts of the serial function of one query,
  `write_query_rows`, `blastn/hsp.rs`; a field list by the serial writer's own function of a query's lines,
  `TabularLines::write_query_lines`, for a part of the query, `blastn/tabular.rs`), and the thread of the batch loop
  replays the window's pieces in order, before the next window is formatted: a piece's bytes between two of its posts in
  the writes that formatted them, and at each post what the serial writer makes there (a query's warnings at its start,
  its last flush at its end, and the acts that its rows make besides writing: the read of a subject and of a definition
  line, the taxonomy lookups whose texts the warnings write, an end of the run by an exception or a row that stops),
  made on that thread as the serial writer makes them (for a field list by its sink, `SerialLines`); the last line stays
  on that thread. The `qcovs` / `qcovus` coverages of a query in more than one piece are made once per query, on the
  pool, before the window in which it begins. Same bytes: a query's parts in the pieces in order are the one part of its
  lines that the serial writer writes for it (`QueryPart::WHOLE`), formatted by the same function; a piece holds its
  queries' parts in order and the acts between their writes as posts in the order made; and the serial writer is those
  calls in query order. Where: the search's pool, which `write_reports` gets in the batch loop and after it; no rule on
  sizes, threads (but the pool of two or more) or options, only correctness fallbacks to the serial writer: the Web
  adapter's format observer (both writers); for the default fields the BLASTN trace, a subject whose load throws or
  whose id fails, and a `-db` HSP starting left of its query's record; for a field list a subject whose lookups do not
  all find what they ask (`SubjectRows::of`, which asks `SubjectValues::finds_every_lookup` once for each distinct
  subject, and once for each query whose report shows a query Bioseq for it, on the pool before the report). Memory: the
  formatted bytes of one window (147,456 bytes x threads, less 544 and the posts at its queries' starts and ends for
  each of its pieces: about 4.4 MiB at 32 threads with ~100-byte rows in queries of about 33 rows), also for one query
  of many rows or many queries without rows, and the ends of their writes, reserved by rows so that their buffer does
  not grow: 29 bytes a row of the default fields, the most writes such a row makes (24 to 29, a byte each but for a
  write of 128 bytes or more; `DEFAULT_ROW_WRITES` of `report/outfmt6.rs`, derived from `write_hit_fields_bytes`), and
  14 for a query's outfmt 7 header lines (`HEADER_ENDS`), two bytes a row of a field list. At worst a window writes 3.5
  times its estimate (numbers and the strand are counted at six bytes with their delimiter and write at most 20
  characters and the delimiter); a piece's buffer starts at its estimate and doubles as it grows, so it holds at most 4
  times it, and the piece's other blocks, but for the ends and the posts, at most `PIECE_COST` (544 B on a 64-bit
  target, 2 x 64 + 336 + 32 + 32 + 16: its `Piece` twice for the growth of the window's `Vec`, its `PieceLines`, and the
  least chunks of glibc's malloc beyond its bytes, for its ends, and beyond its posts' bytes, which `PieceLines::new`
  reserves exactly), which the window counts for each piece (a window of fewer than four pieces holds room for four in
  each of its two `Vec`s, at most ~1.6 KB, still within 4 times what it counts) (PAUD-D1B, 2026-12-25: Owner-delegated,
  P3, rejected: docs and a measurement only): whatever its pieces, a window holds at most 4 times what it counts, ~0.56
  MiB per thread, ~18 MiB at 32 threads, and 4 times the window's last piece. Every piece but the report's last reaches
  36,864 B with its posts (a piece runs on from one query to the next; PAUD-D1B, 2026-12-25: Owner-delegated, P2 / P3 /
  P4, rejected: fewer allocations per piece of one query, a per-PR P4 exception, flushes as cuts in the piece's buffer),
  so that a window holds at most four pieces a thread and one more and 544 is less than 1.5 % of what each counts:
  queries of few rows share their pieces, and what such a query holds besides its rows' bytes and the ends of its writes
  are its posts, 32 B at its end (its flush) and, where the report has warnings, 32 at its start, which its piece's
  estimate counts and `PieceLines::new` reserves exactly (in outfmt 6 a run of queries without rows makes a piece of
  1,152 of them, 576 with warnings). Besides, the posts of rows: with warnings, a row of a report with taxonomy names
  (`checks_taxdb`, `has_singular_names`) whose rows look taxids up posts its lookups, one `(WriteMark, Post)` of 32 B in
  `PieceLines::posts` and 4 B for each taxid in `PieceLines::lookups`, which the row's estimate counts
  (`PieceLines::lookup_bytes`; PAUD-D1B, 2026-12-25: Owner-delegated, P3, rejected: a bound for subjects of one taxid
  only), each `Vec` at most twice its part of the estimate through its growth in a piece of two such rows or more; for
  `-outfmt "6 sskingdoms"` a row of `Bacteria` of a subject of one taxid is estimated at 50 B and holds 88 to 124 B (1.8
  to 2.5 times), about 0.25 to 0.35 MiB per thread, one of a subject of 20 taxids 126 B and 240 to 352 B (1.9 to 2.8
  times), about 0.27 to 0.39 MiB per thread, and whatever the taxids, in a piece of two rows or more, less than 3 times
  its estimate (at most ~0.42 MiB per thread); a piece that holds one such row (for example the report's last) holds besides at most the least blocks of its `Vec`s (four elements each, 144 and 32 B).
  `SubjectRead` (once for each subject of a query whose reads write texts) and `TitleRead` (a row whose read of a
  definition line posts) add 32 B each to `posts`, which the estimate does not count. All memory only. `LOSAT_X_REACH`
  records the decision once per report call of at least one query (`switch_reach_expected.tsv`: conditional). Tests:
  `x_tab_par` unit tests (random hit lists, outfmt 6 and 7, with and without the epilog, warnings, 2 / 3 / 8 threads,
  several byte cuts, a query larger than a window, pieces across queries (many one-row queries with warnings, the text
  of a subject's read in a piece's later query, a run that ends in a piece's later query): the serial writer's report,
  flushes and warnings in the same order; every row in exactly one piece, in order, with the byte estimate; six field
  lists (std 12, `qcovs` / `qcovus` / `qcovhsp` / `stitle`, `qseq` / `sseq` / `btop`, outfmt 10 / 20) and the fallbacks
  of the field writer; a format observer keeps the serial writer), integration test `blastn_tab_par` (default vs `=0`
  reports equal, the new side reached). The evidence below is of the first form
  (outfmt 6 / 7 with the default fields, pieces of up to 512 rows, windows of at least 2,048 rows
  per thread); the byte cut and the field lists are timed in PAUD-D1B's pull request. Premise (2026-10-24, v4-D s12):
  31,168 cDNAs x 3 Mb `-task blastn` `-outfmt 6` (1.02 M rows) with `LOSAT_X_QBATCHPAR=0` (the batch loop, now the
  only form) on ws spent 0.88 s in the report calls at 8, 16 and 32 threads alike (`[TIMING] common` output 0.879 /
  0.886 / 0.884 s), on one thread while the pool waited; local perf: 87 % of the call in `write_hit_fields_bytes`.
  Evidence (2026-10-24, ws node 1, ratios per round, median): window v4ds13-w2, this code (216ede53) vs dev 499cd95d,
  106 runs, one sha per case: AB with `LOSAT_X_QBATCHPAR=0` x0.929 / 0.882 / 0.866 at 8 / 16 / 32 threads (10.83 ->
  10.12, 7.18 -> 6.33, 5.70 -> 4.93 s; `=0` 0.998 / 0.985 / 0.993 of dev), C5 (5,000 cDNAs) loop n16 x0.884, `-db`
  (C5's queries x the 3 Mb database) n16 x0.887, A1 (1,775 cDNAs, blastn, by default) n16 x0.909, AB by default
  (slots, removed on 2026-10-28: serial) 1.000; cycles and instructions per run equal (0.996-1.011); max RSS AB loop
  n32 124 -> 127 MiB; `[TIMING] common` output AB loop 0.904 / 0.936 / 0.947 -> 0.241 / 0.230 / 0.219 s. Window
  v4ds13-w1 (the first version, one buffer per query, 10f8aa9e vs dev 7a731a15, 370 runs): the same AB / C5 loop
  ratios (x0.932 / 0.892 / 0.869, x0.917 / 0.892 / 0.877), A1 by default x0.933 / 0.904 / 0.862, M1 / D1 by default
  0.96-1.01, `-db` loop n16 x0.904, and the defaults with slots (G2, MB, C5, AD, AB at 8 / 16 / 32 threads) 0.96-1.01.
- `LOSAT_X_ARCHPACK=1` (the nucleotide Bioseqs of the BLAST archive, the search strategy file and blast_formatter's
  located queries: the queries and the `-subject` subjects of the BLAST archive, outfmt 11, of BLASTN, BLASTX,
  TBLASTN, TBLASTX and RPSTBLASTN; the same Bioseqs of the search strategy file, `-export_search_strategy`, at any
  outfmt; and blast_formatter's outfmt 11 Bioseqs of the query locations that a database holds,
  `blast_formatter/loader_bioseq.rs`; not blastdbcmd's Bioseqs, which copy the database's stored bytes, nor the
  Bioseqs of an archive that blast_formatter writes again as it read them; speed; in the strict set from the pull
  request that added it, 2026-12-05; `=0` runs the previous path: one letter at a time, as on dev before it; always
  on, no rule on sizes, threads or options; `report/archive/bioseq.rs` `pack_nucleotides_by_four`,
  `pack_ncbi4na_by_table`): the `Seq-data` of a nucleotide Bioseq tested every letter for A, C, G or T through a
  `match` on its upper case and then packed it with a division and a shift per letter into a zeroed vector (`ncbi4na`
  likewise), about 57 instructions a letter. Now one pass tests the letters without a branch (bit 5 cleared, four
  compares), and a sequence of A, C, G and T only (`ncbi2na`) is packed four letters a byte from the little-endian
  word of the four (bits 1-2 XOR bits 2-3 of each letter are its code, one multiply gathers the four codes); a
  sequence with any other letter (`ncbi4na`: N, the other IUPAC codes, `-`) is packed two letters a byte through a
  256-entry table. The test pass reads every letter where the old one stopped at the first letter that is not A, C, G
  or T, so a long sequence whose first letters hold an N reads its letters once more than before; even then the whole
  is faster (the 2 Mbp ncbi4na record below, x0.670). The same bytes for every input (unit test
  `the_packing_by_four_gives_the_packing_by_letter`: every byte at every place of lengths 1 to 9, random sequences;
  `tests/archive_seq_data.rs` compares the archives and the strategy files of BLASTN and TBLASTX with `=0`'s, and with
  the `xstats` feature the `[X_STATS] ARCHPACK ncbi2na=N ncbi4na=M` line, the letters packed four a byte and those
  packed through the table, shows both above 0 by default and is absent with `=0`; blast_formatter's run ends before
  the exit reports and prints no such line, so the unit test `the_default_packs_by_four_and_through_the_table` shows
  its loader's `pack_ncbi4na` going through the table). Gain: searches that write long nucleotide sequences into the
  archive or the strategy file take less time, up to about half with a multi-Mbp `-subject`; small searches take the
  same time, and those that write no nucleotide Bioseq the same instructions; memory does not change. Evidence, line
  WUX-3a, release builds of dev d0499698ea with and without the change, 1 thread (the archive and the strategy file
  are written by one thread). ws wall time, medians of 11 interleaved runs, pinned (node 0), dev / head / head with
  `=0`, outfmt 11 unless named: BLASTN with a 5 Mbp random A/C/G/T `-subject` (5,000,001 letters) 0.101 / 0.052 /
  0.101 s (x0.515), the same at outfmt 6 with `-export_search_strategy` 0.121 / 0.063 / 0.120 s (x0.519), TBLASTN
  with that sequence 0.125 / 0.074 / 0.125 s (x0.589), TBLASTX with it 0.417 / 0.364 / 0.419 s (x0.873), BLASTN with a
  2,000,003-letter ncbi4na subject (an N at letter 5, N runs, an IUPAC code every ~1 kbp) 0.070 / 0.047 / 0.070 s
  (x0.670), the 10,000 queries x 100 letters vs 203 subjects 0.309 / 0.286 / 0.305 s (x0.926), and at outfmt 6 with
  `-export_search_strategy` 0.330 / 0.307 / 0.330 s (x0.931); small BLASTN `-subject` runs, BLASTX `-subject`,
  RPSTBLASTN and `-db` BLASTN with `-lcase_masking` 0.97-1.02 within dev's own spread. `perf stat` instructions of the
  same runs: head below dev in all 13 cases (x0.528-x0.9998), `=0` x0.9999-1.0019 of dev (the three 25 ms BLASTN runs
  about 6,000-7,000 instructions more). Max RSS (GNU time) head = dev in 10 of 13; the 10,000 queries at outfmt 6 with
  the strategy file 0.2 % lower (88,084 -> 87,880 KiB); BLASTN genome +4 KiB and its outfmt 6 strategy run 22,640 ->
  23,236 KiB are levels that all three arms take from run to run; RssAnon and RssFile of `-db` BLASTN `-lcase_masking`
  (/proc peaks) equal in all three arms. callgrind Ir, the 10,000 queries, outfmt 11 1,984,371,431 -> 1,901,207,980
  (x0.958; the archive's part, outfmt 11 minus outfmt 6, 478.5 M -> 395.3 M, x0.826); outfmt 6 unchanged (+4,472);
  `=0` 1,984,490,714. The searches that write no nucleotide Bioseq (BLASTP, PSI-BLAST, `-db` TBLASTN) 1.000 in
  instructions within the spread between runs of one binary. Measured again against the dev merged into the branch
  (ws, dev 9db9c19a3e vs eb6a835a21, 8 of these cases, medians of 11 runs): instructions x0.528-1.000, wall time
  x0.47-1.002, the archive and strategy file bytes the same.
- `LOSAT_X_PSIARCH=1` (psiblast's BLAST archive, outfmt 11, beside its other formats in one call of the library's
  `api::run` (`run_collect`), which asks several formats of a search at once; speed; in the strict set from the pull
  request that added it, 2026-12-07; `=0` runs the previous path: the archive has a search of its own, so the call
  runs two psiblast searches with all their rounds; conditional: it acts where a format that cuts after the PSSM comes
  before the archive and outfmt 18 is not asked, and at rounds where outfmt 18 comes before the archive, in a search,
  at any number of rounds since #2097 (the Owner's answer of
  2026-12-15, Q-PSIARCH-ROUNDS=A; it was one round, `-num_iterations 1`, before), that has no `-phi_pattern` and is
  not one round of a FASTA query with `-save_pssm_after_last_round` (its PSSM is made after the round with no
  boundary check; the PSSM files of rounds were a term too until 2026-12-26), not of `-subject` with `-in_pssm` or
  `-in_msa` (after outfmt 18 a search that the rule refuses, one round that saves its PSSM too, stops its archive,
  which runs alone: below), and also after formats 0 to 4 with `-num_descriptions`, `-line_length`, `-sorthits` or `-sorthsps` (#2014 removed the clause that kept the
  archive's own search there, the Owner's answer of 2026-12-10); `algorithm/blastp/args.rs`
  `BlastpArgs::archive_joins` (the rule and its `x_reach!` mark, asked once per call where the archive follows such a
  format) and `BlastpApp::search_cuts`, `blast_engine/report_prep.rs` `UncutLists`): psiblast's formats other than
  XML and JSON cut a copy of each round's hit lists to the shown number of subjects after the round's PSSM is made,
  while the archive writes the lists before that cut, so the library searched the archive apart: a second psiblast
  search with all its rounds, about twice the instructions and the wall time of the run (+95.6 % to +99.6 %
  instructions, wall x1.9-2.0, measured for the Web's archive in WUX-3). Now the archive joins the search of a format
  before it that cuts after the PSSM: that search keeps a copy of the round's lists taken just before the cut,
  recounts and shifts it as it does the cut lists, and the archive writes the copy; the copy is dropped when the
  round's reports are written. The search's first format decides its reads of the subjects (the prefetch, the reads
  of the PSSM), so the archive keeps a search of its own where they can change what it writes: where it is the call's
  first format; with one round that saves its PSSM; with `-phi_pattern` (the PHI-BLAST round is written of the lists that the first
  format reads); with `-subject` and `-in_pssm` or `-in_msa` (that archive is an error, which in the joined search
  would stop the other formats); and where the organism report (outfmt 18) is asked (that search keeps the lists whole
  already). At more than one round (#2097), and at one round that saves its PSSM (#2437), an archive after
  outfmt 18 in its search is treated as a joined archive: the PSSMs that follow are made of the
  report's reads, so it takes the same check at each round boundary under the rule, and where the rule refuses (one round that saves its PSSM, `-phi_pattern`, `-subject` with `-in_pssm` or
  `-in_msa`) it stays in
  the report's search (the one grouping of the library's `api::run::search_groups`, the Web adapter's and the
  engine's check) but is stopped before round 1, writing nothing (`BlastpArgs::archive_share`,
  `ArchiveShare::Alone`), and the archive's run alone below writes it whole: the report is written whole before the
  archive's error of a `-subject` search, and a call that writes a PSSM file is one search, whose PSSM file is the
  report's. `=0` keeps it in the report's search, written of the report's reads. The first format also decides
  the formatting handler's warnings, which differ by format with `-num_descriptions`, `-line_length`, `-sorthits` and
  `-sorthsps`, but the archive saves those of `-outfmt 11` alone whichever format comes first
  (`blastinput::report_counts::HandlerLines`, #2014), so they are not a term of the rule; nor is the hit list size of
  formats 0 to 4, which the formats of one search share (`api::run::search_groups` groups the formats by it). XML and
  JSON (outfmt 5, 13 to 16), which cut before the PSSM and so change the next round, stay apart as before. The Web
  adapter groups its formats by the same producer (`web_adapter::search_groups`) and writes the archive beside every
  search (stream 13, STREAM_ARCHIVE), so its psiblast archive joins where this rule allows (D-M2097-2). At more than
  one round (#2097) the archive shares round 1 always. At each round boundary a reads-independence check, made from
  the reads the PSSM makes and without a search,
  decides whether the archive-alone run would read the same subjects and make the same PSSM; it says "same" only where
  that is proven (it errs towards "may differ"), and it does for the common databases (with and without
  `-parse_seqids`, with taxids, nr, swissprot). An archive whose own run reads other letters for that PSSM than the
  first format's (`RoundOutcome::apart`, whose other formats search the later rounds apart) "may differ" at that boundary
  whatever the check says, before the messages and the files of the first format's PSSM
  (`psi_round::archives_at_boundary`; #2437, before which it went on and took them). The check runs for every archive that shares the reads of its search's
  first format at rounds under the rule (`BlastpArgs::archive_share`, the one owner of that fact for
  `api::alone::joined_archives_of`, which the library's calls and LOSAT Web's ask, and the round driver), whatever
  the archive's refusal, and for no other archive (one
  first in its search, `=0`); the refusal decides only what follows "may differ". When it says "may differ" the joined
  archive stops at that boundary (`ArchiveDiverged`, a refusal of that format alone, `FormatRefusal::FailsAlone`: the
  other formats go on; an archive that fails the call, `FailsCall`, which only a caller that shares the search without
  the library's grouping could give it, fails the call there), and the caller (`api::run`, `run_collect`,
  LOSAT Web's `search`, each through `api/alone.rs`) runs the archive alone as one more search and skips the bytes
  the joined archive already
  wrote (they are those of the archive-alone run), so its bytes are those of `=0`'s archive. That run is the archive's
  call alone: none of the call's other formats (their reads would walk its PSSM's loads out of their order), and the
  PSSM files it would write are dropped (`api::alone::rerun_command`), so a call's PSSM files are those of its
  first search; that call costs what the
  call of two searches cost. Where both settings write a call, its bytes are the same; a call that `=0` refuses
  because LOSAT cannot decide the order of its PSSM's loads may be written joined, where the archive's own reads do
  not depend on that order. With `-subject` the archive shares round 1 and fails alone at round 2 with the archive's
  own error (`Empty reference for CSearchDatabase.`): the other formats go on, and the call ends with that error where
  `=0` runs the archive's own search, after the searches of the formats before it (a search of psiblast's XML, XML2 or
  JSON between them still runs; `api::alone::archive_end_group`); the archive's run alone after a boundary goes there
  too. An error of the shared search ends the call before the archive's run alone, unless the archive stands before the
  failing format in the call (`SpanCalls::after_step`): a stopped archive then keeps the first bytes of its own run
  (`api::run::Failed`). A PSSM file that cannot be written always ends it so, `-out_ascii_pssm` after the other
  reports, `-out_pssm` where NCBI stops or, for a file that fails only at its close, at the run's end (LOSAT Web's
  run fails whole).
  Where several joined archives of a search fail, the call's error is the first to fail, as with `=0`, whose
  archives' own search stops there (`FormatRefusal::take_refusal`, `api::alone::joined_ends`). One round of a FASTA
  query that saves its PSSM, `-phi_pattern` and `-subject` with `-in_pssm` or `-in_msa` keep the archive's own search as
  before (after outfmt 18, its run alone after the report's search: at rounds, and since #2437 at one round that saves
  its PSSM, `BlastpArgs::makes_subjects_pssm`). The CLI writes
  one format per run and does not change. The holders' recount of the walk is not run again on the copy: the archive
  reads only
  the identities and positives of the first recount, which a second one never overwrites. The same bytes in every
  report: `tests/psiblast_archive_join.rs` (a member of the blastp suite) runs `run_collect` with the formats [6, 11],
  [0, 6, 7, 11] and [7, 11, 0], with `-line_length 80` [0, 11] and [6, 11], `-sorthits 1` [2, 11] and `-sorthsps 1`
  [4, 6, 11], at `-num_iterations` 1 and 3,
  `-max_target_seqs 2` (the cut drops subjects: the joined archive holds more alignments than the table's rows), with
  a query whose reader posts the first format writes, by default and with `=0` (each in a child process), and
  compares every report, the diagnostics, the hit records, the rounds and the statistics; it also shows the grouping
  on each side of the rule and the sides that `LOSAT_X_REACH` records (a joined call, a call of three rounds). At
  rounds it also runs [0, 18, 11] and [1, 18, 11] on two small lists of databases whose sequences share a Seq-align id,
  where the archive stops at round 1's boundary and runs alone (each format as alone, through `run` and
  `run_collect`), and the archive after outfmt 6, 0
  and 18 with `-out_pssm`, `-out_ascii_pssm` or both, with `-save_each_pssm` and `-save_pssm_after_last_round`, at one to
  three rounds, whole or stopped at a boundary (the first format and the PSSM files as that format alone writes them,
  once; the archive as alone). The
  library's unit tests (`api/run_tests.rs`) compare each report of such calls with its format's alone with
  `-line_length` and `-sorthits` after formats 0 and 6, with `-line_length`, `-sorthits`, `-sorthsps` and
  `-num_descriptions` after each format 0 to 4 (the archive is the one of `-outfmt 11` alone), at two rounds, with
  `-subject` at three rounds where the
  archive fails (outfmt 6 is written whole), with `-in_pssm` and `-in_msa` against `-subject` at one round (the
  archive fails apart), with `-query_loc` against a database and with `-query_loc` and `-subject_loc` against
  `-subject` (joined: the copy is shifted), with several queries on two threads, and with `-phi_pattern`. A call
  of `run` that fails keeps in its writers what was written before the error: where the joined search fails at a
  later query batch on a refusal that only the first format's reads make, the archive's writer holds the archives
  of the batches before it, where `=0` leaves it empty (its search never starts); the error is the same, and
  `run_collect` returns no report on either side. A call that writes a PSSM file is refused where its formats take two
  searches (`api::run`, `pssm_file_option`: with `=0`, and where the rule refuses the archive); where the archive
  joins, and after outfmt 18, it is one search, whose PSSM files are the first format's, and the archive's
  run alone writes none.
  Gain at the pull request that added the switch (one round only then): a call at one round that asks the archive
  after format 0, 6 or 7 runs one search instead of two: about half the instructions and wall time; the calls that did
  not join (more rounds, no archive) took dev's instructions:u (within 0.005 %) and wall time (within 1 %); the
  numbers of #2097 for more rounds are in its pull request. Memory: the copy of one round's lists, from its cut to the end of its reports;
  max RSS 100 % (1/1.0) of dev in every case measured (medians of 21 runs), the joined ones included, up to 995
  subjects (pdbaa with `-evalue 1000 -max_target_seqs 20000`): the copy does not raise the peak there; larger lists
  were not measured. Evidence: line WUX-3a M2, release builds of the native Web adapter harness (formats from
  `WUX3_FORMATS`, the emit counts bytes) at dev 86f19d2f3a and at the change merged with it (f85c3b2103), made on ws
  in one tree path; psiblast with the formats 0, 6, 7 and 11, 1 thread; arms dev / head / head with `=0`. Every
  stream, stderr, exit code and written file equal in 39 cases of the serial build and 13 of the parallel build at 4
  threads. Callgrind Ir at one round: `prot_q.fa -db protdb` 1,626.9 M -> 864.5 M (x0.531), pdbaa 4,533.2 M ->
  2,288.6 M (x0.505); at three rounds (no join then) 15,103.9 / 15,104.0 M and 17,658.1 / 17,657.8 M (x1.000); `=0` within 0.04 % of dev.
  Wall time on ws (one pinned core of node 0, median of 5 interleaved runs): 0.220 / 0.110 / 0.220 s and 0.450 / 0.230
  / 0.450 s; three rounds 1.680 / 1.670 / 1.680 s and 1.690 / 1.690 / 1.690 s. Max RSS: 19,456 / 19,456 / 19,456 KiB
  and 17,408 / 17,408 / 17,408 KiB; the 995 subjects 21,504 / 21,504 / 22,528 KiB at 1.460 / 0.740 / 1.450 s (one
  pinned CPU, median of 21).
- `LOSAT_X_PSSMCELL=1` (the PSSM lookup table: psiblast's searches with a PSSM (the rounds after the first, `-in_pssm`,
  `-in_msa`) and `-phi_pattern` (its empty table), deltablast, tblastn `-in_pssm`, and makeprofiledb's `.loo`; speed and
  memory; in the strict set from the pull request that added it, 2026-12-25; always on; `=0` builds dev's table):
  `ThinBackbone` (`algorithm/pssm_search/lookup.rs`) keeps the hits of each word index in the final table's 16-byte
  cells (`XCellHits`, NCBI's large backbone `AaLookupBackboneCell`): the first `AA_HITS_PER_CELL` (3) in the cell's
  entries as they come; the fourth moves them and itself to the word's chain in `blocks`, one array of blocks appended
  as chains need them, and the word's later hits go to the next free slot of the chain's last block. Block `j` of a
  chain (from 0) has 16 slots for `j` = 0 and 1, doubled every second block up to 128 (512 bytes, the bound of a chain's
  free slots); every block but the first starts with 2 slots holding the start of the chain's previous block. During the
  build the cell of a chain holds, in its cursor, the slot of the chain's next hit, in its third entry the low 32 bits
  of the end of the chain's last block (a block is shorter than 2^32 slots, so equal low halves mean the block is full)
  and, in its count, 4 plus the last block's `j`: a hit costs one compare on the count and one on the slot before its
  store. A block keeps its place in the arena and a chain is never copied as it grows: no `realloc` per chain, which
  cost about a quarter of makeprofiledb `-threshold -5` with `=0` (callgrind, `grow_one` and the allocator). `finalize`
  keeps the cells as the table's backbone (no second backbone) and moves the chains into the overflow array in index
  order, the order of `BlastAaLookupFinalize`'s loop (blast_aalookup.c:327-360), so every count, entry, cursor, overflow
  offset, presence bit and the longest chain are those of the chains. With `=0`
  (`WordHits::Chains`) the build keeps one `Vec<i32>` per word index (28,540 headers of 24 bytes = 669 KiB at word size
  3, one heap block per word with a hit) and `finalize` copies them into a new 446 KiB backbone, as NCBI's thin backbone
  does. The form takes every input: no rule picks a side. Both sides share the recursion that finds the words
  (`add_pssm_word_hits_core`), which hands the index of the letters chosen so far down its levels instead of computing
  the whole word's index for every hit. Tests: the unit tests of `algorithm/pssm_search/lookup_tests.rs` compare both
  builders cell by cell on random PSSMs (thresholds, seeds, an empty PSSM, a makeprofiledb-sized build of many profiles
  with long chains) and the cells against a chain-per-word model; `LOSAT/tests/pssm_cell_build.rs` runs psiblast
  (`-num_iterations 2`, `-phi_pattern`), deltablast, tblastn `-in_pssm` and makeprofiledb by default and with `=0`
  (stdout, stderr, exit code and written files equal) and reads `LOSAT_X_STATS`: `[X_STATS] PSSMCELL tables=N chains=M`
  (the tables built from their cells, and their words of more than three hits; no line with `=0`). The line covers
  psiblast, deltablast, tblastn `-in_pssm` and `-phi_pattern`: makeprofiledb exits before the run's end reports and
  never prints it; its `.loo` goes through the same `ThinBackbone::new` (`makeprofiledb/rps_files.rs`) and is shown by
  the unit test `pssm_cells_and_chains_give_equal_makeprofiledb_tables` and by the integration test's byte comparison of
  the written files. Gain: the P4 table of the pull request.
- `LOSAT_X_PAIRWISEPAR=1` (BLASTN, TBLASTX, BLASTP, speed; in the strict set from the pull request that added it,
  2026-10-19, on by default; acts only with two or more threads on a pool (native, or Wasm with threads)) the pairwise
  report (outfmt 0) of BLASTN (every task, `-subject` and `-db`), TBLASTX and BLASTP is formatted on the search's pool
  (`report/x_pairwise_par.rs`, exactness argument in its header). The three writers of `report/pairwise.rs` have one
  shape: after the prolog, per query its warnings, its head (header, then "No hits found" and the footer, or the
  description table), the alignments of the first `-num_alignments` subjects and its footer; the epilog after the last.
  With the switch the queries are taken in windows of about 1 MiB of estimated text per thread; the pool groups each
  window's hits by subject and formats each query's head, runs of about 256 KiB of its alignments (cut between HSPs,
  also within one subject's) and its footer into one buffer each, in chunks of the same estimated size; the loop's
  thread writes a chunk's buffers in the serial order, each query's warnings before its head, before the next chunk is
  formatted. BLASTN's and BLASTP's outfmt 0 rows (`pairwise_hits`, `build_pairwise_hits`) are made on the pool too, in
  the list order (the first error in that order). Each piece is the serial writer's calls on the same arguments, into a
  buffer instead of the writer; a piece that fails has its bytes up to the failure written, then the error. The serial
  writer stays: `LOSAT_X_PAIRWISEPAR=0`, one thread, a format observer (the Web adapter's; text only). Without it the writers ran on the loop's thread while the pool waited: megablast 100 queries x 16S rRNA
  (`-subject`, 12 NCBI query batches, `LOSAT_X_RPTSTREAM` writes each batch's reports after its search) spent 1.4-2.0 s
  of 7-10 s there at 8 and 16 threads, TBLASTX's outfmt 0 text 0.41 s of the three genomes below at 16 threads. On the
  workstation (16 CPUs of one socket, 3 s warm-up per run, medians of alternating runs, every report identical; off =
  `LOSAT_X_PAIRWISEPAR=0`): megablast 100 queries x 16S 4.96 / 6.41 s at 16 threads, 9.36 / 10.70 s at 8, 67.46 /
  67.45 s at 1; TBLASTX AP027131+AP027132+AP027133 x AP027133+AP027078+AP027131 (code 4) 7.67 / 7.99 s at 16 threads,
  12.95 / 13.23 s at 8; MelaMJNV x 9 MJNV genomes 1.23 / 1.30 s at 16; AP027131 x AP027133 2.01 / 2.07 s at 8;
  BLASTP 3,000 proteins x Species6 (`-subject`) 4.59 / 4.85 s at 16 threads and 7.71 / 7.89 s at 8, the
  yeast proteome against its own `-db` 23.13 / 25.72 s at 16 and 37.32 / 39.59 s at 8 (in `LOSAT_X_BPQBLOCK`'s
  blocks), equal at 1; BLASTN cDNA 31,168 x 3 Mb, where `LOSAT_X_QBATCHPAR`'s slots ran (removed on 2026-10-28; the switch did not act), 6.26 / 6.24 s.
  Peak memory: a window's text is at most 1 MiB of estimate per thread plus one piece; megablast 85-87 / 89-94 MiB at
  16 threads and 91-93 / 78-81 MiB at 8 (the pool threads' glibc arenas keep the freed buffers), TBLASTX and BLASTP within the
  runs' spread (BLASTP 40-51 / 42-53 MiB).
- BPPFREE (graduated 2026-10-26, in the set since 2026-10-14; no variable; always on) (BLASTP, memory) the
  preliminary hit lists hold no more than their HSPs need
  (`blastp/x_prelim_free.rs`, exactness argument in its header): a subject's HSP list for a query gives back
  the room of the HSPs that the preliminary E-value reaped, and the composition-based redo frees each
  query's preliminary list after its redo (the serial redo query by query, the windows of `x_redo_par.rs`
  after the replay of the window that holds the list's last match), as NCBI's redo frees each list it has
  redone. The match-parallel and query-parallel redo paths keep the lists until they end. No value changes, so
  there was no shadow. With
  `LOSAT_TIMING=1` each search of a query set prints `[TIMING] x_bppfree: freed_lists=<n>`. Measured once
  (C. elegans block of 150 proteins, 50,869 letters, x human proteome, one thread, max RSS): 153,744 ->
  117,968 kB (NCBI -db 109,080 in the same run).
- BPPCOMPACT (graduated 2026-10-26, in the set since 2026-10-14; no variable, no `LOSAT_X_BPPCOMPACT=shadow`,
  no `[X_SHADOW] BPPCOMPACT` line; always on) (BLASTP, memory) the subject
  scan keeps each preliminary HSP as a 64-byte element (the
  `BlastpPreliminaryHsp` and its E-value) instead of a 168-byte `BlastpHsp`, in the same hit-list helpers
  made generic over the element (`blastp/x_prelim_compact.rs`, exactness argument in its header); the redo
  reads lists of full HSPs rebuilt from them: the one-thread redo rebuilds each query's list when it
  reaches it and drops it after its redo, a search with more than one thread rebuilds all lists before the
  redo (or, where `LOSAT_X_BPREDOPAR` runs, window by window), query chunks hand on rebuilt lists; with `-db`
  the compact lists are listed and renamed to ranks (`ListedSubjects::read`). The unit test
  `hit_list_helpers_keep_the_same_lists_on_both_types` compares the hit-list helpers on both element types.
  With `LOSAT_TIMING=1` each search of a query
  set prints `[TIMING] x_bppcompact: expanded_lists=<n>`.
- `LOSAT_X_ARCHDUST=1` (the BLAST archive, outfmt 11, of BLASTN; speed; in the strict set from the pull request
  that added it (feature/wux3a-archive-dust, evidence at the end of this entry); `=0` runs the previous path: DUST
  made again for every query when the reports are written, WindowMasker with `-window_masker_db`, as on dev before
  it; always on, no rule on sizes, threads or options; read only where the archive is written
  (`write_reports_untimed`): the search itself is dev's and keeps or passes nothing new;
  `algorithm/blastn/archive.rs` `search_masks_serve`, `dust_again`, `DustMasks`): each query's `LCaseMask` in the
  archive holds its DUST masks (with `-window_masker_db` its WindowMasker masks) joined with its record's lower
  case (`-lcase_masking`) and its repeat hits (`-filtering_db`). `write_reports_untimed` made the DUST masks again
  for every query after the search, although the set-up of the query's batch had made them from the same letters
  with the same options. Now the archive reads the masks that the search made (`coordination::query_masks`:
  DUST's, joined with the lower case of the searched letters and with the repeat hits) wherever they give the same
  `LCaseMask`: the archive joins the record's lower case and the repeat hits to the masks anyway, and what the
  search joined lies inside them, so joining it again changes nothing. That holds for every query except, with
  `-lcase_masking` and without `-window_masker_db`, a query whose searched letters are not its own record's: a
  repeated id with `-parse_deflines` (the search reads the earlier record's letters, `RecordSource::own_runs`) and
  a record cut to a `-query_loc` range without its whole letters (no `RecordSource::uncut`: a record without a
  source, which a library caller can pass; the command line keeps the source for the archive). For those queries
  only, DUST runs again as `=0` runs it for every query (`dust_again`), and the archive reads those masks in
  their place (`DustMasks::of`). Memory: the archive reads the search's masks where they are (no copy, nothing
  kept longer); dev's DUST masks of every query, made when the reports are written (24 bytes a query and 16 a
  mask), remain only for the queries made again. The same `LCaseMask` for every input (unit tests in
  `algorithm/blastn/archive_tests.rs`: `the_search_masks_give_the_archive_masks_with_the_lower_case` (lower case
  inside, over the ends of, next to, one letter from and far from DUST's runs, whole and cut to a `-query_loc`
  range, both strands, other DUST parameters and `-dust no`), `..._with_the_repeat_hits` (`-filtering_db`'s repeat
  with lower case and DUST runs less than 5 letters from it, cut next to it, with and without `-lcase_masking`),
  `..._at_random` (random records, lower case, ranges and repeat hits); `the_search_masks_are_not_the_archives_of_a_repeated_or_bare_cut_query`
  shows the two exceptions; `the_archive_reads_the_search_masks_where_they_serve_and_dust_made_again_elsewhere`
  compares each query's `LCaseMask` with `=0`'s, 1 and 2 threads; `tests/archive_dust.rs` compares the archives
  with `=0`'s: `-query_loc`, several batches, a batch with no valid context, query chunks, 2 threads,
  `-soft_masking false`, `-ungapped`, `-window_masker_db`, `-filtering_db`, `-parse_deflines` with a repeated id,
  written to standard output, to `-out` and, with `LOSAT_X_RPTSTREAM=0`, after the batch loop).
  With the `xstats` feature and `LOSAT_X_STATS`, `[X_STATS] ARCHDUST queries=N again=M` at exit: the queries whose
  archive masks the search made, and those among them whose DUST masks the reports made again; no line with `=0`.
  Evidence: release builds of dev 12dceeba79 and of the change merged with it (47ea1e442c), made on ws in the
  same tree path, 1 thread, line WUX-3a; BLASTN `-subject` 10,000 queries x 100 letters vs 203 subjects; four
  arms: dev, a second copy of dev's binary (the same bytes), the change, and the change with `=0`. Callgrind Ir:
  outfmt 11 1,901.5 M -> 1,785.6 M (x0.939; the archive's part 395.6 M -> 279.7 M), with `-lcase_masking`
  2,081.5 M -> 1,966.3 M (x0.945), with `-filtering_db` 3,459.1 M -> 3,333.2 M (x0.964); outfmt 6 (no archive)
  1,505.94 M on both (2,149 fewer: LOSAT's own lines +5, the C library -2,154; dev's copy differs from dev by 39,707);
  `=0` within 0.02 % of dev. Wall time on ws (node 1, one pinned CPU, median of 11, the four arms interleaved):
  0.255 -> 0.247 s (x0.968), 0.296 -> 0.286 s (x0.967), 0.498 -> 0.489 s (x0.983), outfmt 6 0.221 -> 0.220 s.
  Memory: the live heap at the peak (valgrind DHAT) is the same in all four arms to the byte and the block,
  110,823,723 bytes with `-filtering_db` and 109,828,981 with `-lcase_masking`; the change allocates 2.8 to 2.9 MB
  (about 11,000 blocks) less over the run. Max RSS on ws (median of 11, KiB; dev / dev's copy / the change / `=0`):
  86,732 / 86,736 / 86,740 / 86,092; `-lcase_masking` 88,064 on all four; outfmt 6 83,276 / 83,228 / 83,596 /
  83,228; `-filtering_db` 92,708 / 93,424 / 94,444 / 96,464, and with glibc's mmap threshold pinned at 128 KiB
  90,704 / 90,704 / 90,708 / 91,720. The `-filtering_db` row has two levels of max RSS (about 93,000 and 97,000 KiB),
  and which one a run reaches changes with the length of the `-out` path: over 24 lengths, 2 runs each, dev
  reached the upper level at 14 of 24 lengths, its copy at none, the change at none and `=0` (dev's code) at all
  24; means 95,245 / 93,242 / 93,376 / 96,847 KiB. The same bytes reach different levels, so the level follows
  the binary's file and the run's strings, not the change. With the live heap at the peak equal (DHAT: `-filtering_db`
  110,823,723 B, `-lcase_masking` 109,828,981 B, outfmt 6 106,325,174 B, the same in every arm run) and 2.8 to 2.9 MB
  less allocated over the run on the two archive rows, the rows fall under the standing kind Q-6E-HEAP=A (Owner
  2026-12-05); the sign of the max RSS difference flips with the length of the `-out` path.
- `LOSAT_X_BNSTREAM=1` (BLASTN, all tasks, `-subject` with two or more threads, memory; in the strict set
  since 2026-10-16, on by default) the threads claim the subjects
  of a query batch one at a time in OID order and one of them (the owner) hands the results to the hit lists in
  OID order while the others go on with the next subjects; a thread claims a subject only while it is fewer
  than `threads x 64` subjects past the last one handed over, so at most that many subjects' results wait
  (`x_bnstream::search_in_order`, called from `SubjectPasses::search_subjects` in `blastn/blast_engine/subject_passes.rs`; each
  thread runs its loop as one `rayon::broadcast` job, so that a thread waiting inside a nested parallel stage
  of a search never starts a second loop, and since 2026-10-23 no subject is searched before every thread
  has started its loop: rayon runs a thread's own broadcast job inside a wait for a nested job too, so a
  thread that had taken a nested job of a search before its loop started ran the loop above that job and the
  pass hung, rarely, on a loaded host; the ignored probe `probe_b17_many_passes_with_a_nested_first_item` of
  `x_bnstream.rs`, 20,000 passes on more threads than CPUs, hung in 12 of 12 runs before and in none of 12
  after), in both passes: the preliminary HSPs to the preliminary hit lists
  (`PrelimHitCollector`, which keeps those of at most `prelim_hitlist_size` subjects per query) and the
  traceback's HSPs to the final hit lists (`update_hitlists_with_subject_hits`). Without it two or more threads
  search every subject of the batch and then hand all results over, so the HSPs of every subject are held at
  once. The hit lists take the subjects one at a time in OID order either way, as NCBI's
  `Blast_HitListUpdate` takes one HSP list at a time, so the report is the same. One thread always hands each subject over as soon as it is searched (no
  switch). No value changes, so there is no shadow; `LOSAT/tests/blastn_subject_stream.rs` compares the
  reports of one thread and of two and four threads with and without the switch.
  Measured 2026-10-14 on the WSL machine (megablast, 100 16S queries against 28,036 16S subjects, 8 threads,
  output unchanged): max RSS with the blastna and packing changes of #187 and #188 applied, one run each in one
  series, 207.6 MiB without the switch and 145.3 MiB with it (NCBI BLAST+ 2.17.0 `-db` 115.6 MiB); time on this
  branch, 8 alternating pairs (load 5-19), a median of 8.09 s without and 8.91 s with it (pair ratio median 1.13,
  1.04-1.25), and 0.39 / 0.47 s with one query. Blocks of 256 or 1,024 subjects per thread were not faster within
  the noise (6 rounds each: ratios 1.23 and 1.14 against 1.19 for 64), and 1,024 kept 160 MiB. That form
  searched blocks of `threads x 64` subjects and handed a block over before the next started; on the
  workstation (2026-10-15, 8 pairs) it took 1.11 times the wall time, the threads idle at ~110 block ends of
  ~10 ms each, which the window above removes. The window, on the same workstation (2026-10-16, node 0
  pinned, rounds of four arms in rotating order, output unchanged): 8 threads, 8 rounds, wall time 0.944 of the
  default (pair ratios 0.900-0.957; the block form 1.103), max RSS 202 -> 141 MiB; 16 threads, 4 rounds, 0.882
  (0.834-0.890; block form 1.145), 211 -> 145 MiB; one query at 8 threads 0.998, 79 -> 67 MiB. It is faster than
  the default, probably because the hand-over runs while the threads search instead of after them and fewer
  results are held (not measured separately).
  Since the pull request that added `LOSAT_X_BNPACKPAR` (2026-12-27) the window's two counters that are written for
  every subject, `next` and `handed`, have cache lines of their own (`Padded`; no switch). Before, the place of the window on
  the stack decided which fields shared their lines. 300,000 subjects of 120 nt x one cDNA, dev 8800cad38b against that
  pull request, medians of 5 rounds on the workstation: the search phase 157 -> 103 ms at 8 threads and 174 -> 98 ms at 16,
  wall 0.45 -> 0.40 and 0.47 -> 0.39 s, one thread 0.34 s in both.
- `LOSAT_X_BNSTORE=1` (BLASTN, all tasks, `-subject` without `-subject_loc`, memory; in the strict set since
  2026-10-18 (perf/bn-memory-rules, evidence at the end of this entry): on unless it is `0`)
  each subject record's letters are packed as
  soon as the reader has read it (`sequence/packed_subject.rs`, the module of `LOSAT_X_TBNSTORE`: ncbi2na 4 bases
  per byte with the remainder count in the last byte, the runs of letters other than `ACGT` as ncbi4na codes, the
  lower-case intervals), so the letters of the whole set are never held; the records keep their deflines. The
  search reads each form from `SubjectLetters` (`blastn/x_subject_store.rs`): the length, the lower-case intervals
  (`-lcase_masking`), the packed bases of the preliminary stage (those of the packed subject, not a second copy;
  the bytes of `encode_subject_ncbi2na_packed`), the blastna letters of a subject in the traceback
  (`blastna_into`) and the upper-case letters of each outfmt 0 row (`letters_into`), each the bytes the record's
  letters give (the comparison tests of `packed_subject.rs`). A subject range keeps the letters (the records
  are cut before the search), and so does a set with a byte that has no ncbi4na code (the CLI reader admits
  none); the library entry `run_local` (and LOSAT Web) reads the caller's records. With `LOSAT_X_STATS=1` a
  `[X_STATS] BNSTORE subjects= stored_bytes= blastna_made= rows_made=` line gives the subjects held packed, the
  bytes of their packed forms, the times the traceback made blastna letters and the report rows made from them
  (with `-db`, `rows_made` also counts the rows made from the reported sequences' stored data, which the reports
  hold in the same packed form; `subjects` stays 0); `LOSAT/tests/blastn_subject_store.rs` compares reports and messages with and without the switch and reads it.
  Measured 2026-10-15 on the WSL machine (megablast against 28,036 16S subjects, 40.6 Mb; max RSS, one run each
  in one series, the same output in every run): one thread, one query 68.0 -> 30.5 MiB (NCBI BLAST+ 2.17.0 `-db`
  42.0), a query without hits 67.2 -> 29.4 (34.6), 100 queries 135.3 -> 97.7 (95.8); 8 threads, one query 81.1 ->
  44.7, 34.8 with `LOSAT_X_BNSTREAM` (43.8), 100 queries 206.7 -> 170.8, 108.9 with `LOSAT_X_BNSTREAM` (145.0 with it
  alone; NCBI 115.0). One 5.5 Mb subject (Sakai x MG1655, 8 threads) keeps its peak (196.2 -> 194.3; NCBI 152.8):
  there the query's copies dominate, not the subject.
  Time: 100 queries at one thread, 4 alternating pairs (load 6-12), pair ratio median 1.06 (0.87-1.11).
  Stays opt-in (2026-10-17, perf/perfmb-default-bundle). Workstation pairs of 2026-10-18 (perf-mb
  `ws/defbundle_plan2.txt`, the `+BNSTORE` arm against that bundle's new default, 16 physical cores of one node,
  rotated rounds; NCBI BLAST+ 2.17.0 `-db` in brackets): megablast of 16S, one query, at 1 / 8 threads time 0.998 /
  1.000 and max RSS 64 -> 27 / 64 -> 26 MiB [86 / 82]; 100 queries 1.000 / 1.000, 86 -> 47 / 90 -> 54 MiB [140 /
  146]; Sakai x MG1655 at 8 threads 0.997, 145 -> 141 MiB [194]. So with the bundle's other switches (RPTSTREAM's
  streamed reports) the 16S cells are below NCBI `-db` without it too, and it lowers them by a further 37-39 MiB at
  no time cost. On dc-megablast of 1,775 cDNAs against 3 Mb of chromosome 2L it lost time: 1.033 (1.010-1.057 per
  round) at 4 threads and 1.187 (1.098-1.355) at 8, searches of 0.6 s (1.000 at 1 thread, 0.998 at 16); on the other
  dc-megablast and blastn cells its ratios lay on both sides of 1 (0.78-1.16), inside those cells' round spread. So
  it stayed opt-in then (2-3 rounds per cell; no rule separating the cells was tried).
  Default ON since 2026-10-18 (perf/bn-memory-rules; workstation, 16 physical cores of one node with their siblings
  idle, a warm-up and 6-8 rounds per cell with the arms rotated, max RSS of both arms in the same window, cycles:u by
  `perf stat`; v4-D `results/d10_w1_summary.md`, `d10_w2_summary.md`): the dc-megablast loss did not reproduce, 1.006
  (0.935-1.057) at 4 threads and 0.997 (0.917-1.047) at 8 in 8 rounds with equal cycles, so the old figures were the
  cell's round spread (the same old window's 3,492-cDNA cell read 0.78 / 0.88); blastn of the 1,775 cDNAs at 16
  threads 1.014 (0.961-1.041) and, on the candidate, 1.001 (0.835-1.244), cycles within 3 %; megablast of 16S, one
  query at one thread 0.999 at -38.0 MiB (26.0 MiB), 100 queries at 8 threads 0.999 at -38.2 MiB. It saves memory
  wherever subjects are held (-3 to -38 MiB) and never adds any, and no measured cell loses time, so it has no rule.
- `LOSAT_X_BNPACKPAR=1` (BLASTN, every task, a subject set whose records keep their letters, speed; in the strict set
  from the pull request that added it, 2026-12-22 (perf/spd-wasm-w4bn); `=0` packs in one serial loop) packs the
  records of such a set (the library entry `run_local` and LOSAT Web, which register letters; on the command line
  `-subject` with `-subject_loc`, with `-outfmt 11` or `-export_search_strategy`, or with `LOSAT_X_BNSTORE=0`) on the
  threads of the run's search pool (`blastn/x_subject_store.rs` `x_pack_records`, called by
  `PreparedSubjects::pack_letters`, just before `run_in_pool`). The records are cut into at most 8 x threads + 1
  pieces of consecutive records (`pieces`: a piece ends with the record that brings its bytes to an eighth of a
  thread's share). The calling thread allocates, at `1` and at `0`, a buffer for the packed bytes of each piece and an
  array of the records' places (`PackedRecords`; the serial loop before it gave each record a `Vec`), and each piece
  is packed into its own buffer. So different threads can take the long records at the head of a genome's file, short
  records travel together, and no thread allocates. Two earlier forms of the pull request were slower than the serial
  loop in threaded WebAssembly. One allocation and one pool job per record: 300,000 records of 120 nt, Encode 39 ->
  108 ms at 8 threads, 41 -> 149 ms at 16 (the likely cause, not sampled, is the allocator's one lock there). One
  buffer for the set: the D. melanogaster genome, Encode 129 -> 141-217 ms at 8 threads and 129 -> 38-292 ms at 16
  (eight runs each, different from run to run), because several threads each packed a chromosome in one call that V8
  kept in its baseline code, whose loops write one tier-up counter for all threads; with `--liftoff-only` (no counter)
  or `--no-liftoff` the same module was not slower. `pack_groups` (`core/blast_encoding.rs`) is therefore a call per
  65,536 letters on wasm32, and the later calls run the optimized code. With that buffer (34 MiB) the peak RSS was
  22-30 MiB above dev's, likely as it fitted no part of the heap that reading the records left free. Cause removed:
  the thread that starts the search packed every record one after another before the first query batch; no other
  thread worked meanwhile (in the library and LOSAT Web the run's pool waited, on the command line it had not
  started). In the Web engine, a 493 nt cDNA against the D. melanogaster genome of 1,870 records, 144 Mb: 25.8 % of
  the run at one thread and 27.2-29.8 % at 8 threads. Each record's bytes are a function of that record alone (its
  ambiguous letters resolved by a `CRandom` seeded with its length, as NCBI's `s_Ncbi4naToNcbi2na`), so the thread and
  the order change no byte. The form holds for every such set at every thread count (no rule; a search of one thread
  has no pool, so its caller packs the records one after another); it gains least where one record holds most of the
  letters (bounded by that record: chromosome 3R is 22 % of the D. melanogaster genome's bases). `LOSAT_TIMING`'s
  Encode phase measures the same span; with `LOSAT_X_STATS=1` a `[X_STATS] BNPACKPAR pool_records= serial_records=`
  line gives the records packed on a pool and on the caller's thread. Tests: the lib tests
  `blastn::x_subject_store::tests` (`pool_packing_equals_the_serial_loop`: empty sets and records, every length
  remainder, random records with and without N runs, IUPAC codes and lower case, one record of 300,001 letters among
  small ones, at 1, 2, 3 and 8 threads with the switch on and off, against the serial loop;
  `the_pieces_are_the_set_cut_by_its_bytes`: the pieces hold every record once and in order, each buffer is as long as
  its records' bytes, and they are as many and as large as the rule says, at 1 to 500 threads;
  `packing_runs_on_the_pool_threads`: the records are packed on at least two workers of a pool of three, and never on
  a pool with the switch off or at one thread; `a_genomes_first_records_are_packed_on_several_threads`: of seven long
  records before 1,800 short ones, the first two are packed at the same time;
  `the_word_counts_read_the_packed_records`: the word counts of `limit_lookup` from the packed records are those from
  the letters) and `LOSAT/tests/blastn_subject_pack_par.rs` (three frozen NCBI BLAST+ reports, `-outfmt 11`,
  `-subject_loc` and `-task blastn` with `LOSAT_X_BNSTORE=0`, at one and four threads, the default and `=0`, with the
  counters; `run_local` at three threads against NCBI's report and the CLI's with `=0`).
  Evidence: the shares above (measured by line WPUB with a clocked engine on the workstation, dev d7e38b38e8, warm). This
  form against dev 8800cad38b (workstation, 2026-12-27, 16 cores alone, medians of 3 or 5 rounds, output unchanged; 1 / 8 /
  16 threads): that genome x one cDNA, native wall 0.44 -> 0.43, 0.41 -> 0.34, 0.41 -> 0.35 s, Wasm 1.22 -> 1.20,
  1.08 -> 1.00, 1.07 -> 1.00 s, Encode in Wasm 130 -> 108, 129 -> 33, 128 -> 34 ms, peak RSS in Wasm 319 -> 322,
  414 -> 419, 494 -> 513 MiB; 300,000 records of 120 nt, Wasm wall 1.12 -> 1.12, 1.06 -> 0.97, 1.15 -> 1.04 s (with
  `=0` 1.12, 0.98 and 1.05 s: most of it comes from the window's change at `LOSAT_X_BNSTREAM` and from the pieces'
  buffers, not from packing on the threads).
- SEEDRELEASE (graduated 2026-10-22, in the set since 2026-10-13; no variable; always on) (TBLASTX, memory)
  the tables that only the scan reads are freed before the HSP list of the batch's last subject is merged
  and linked, which is where the heap of a large search peaks
  (`tblastx/x_seed_release.rs`, exactness argument in its header). A query batch keeps its tables in two
  holders, each reached only through one stage per subject: the unit path (PAIRPAR) with its group
  tables, whose stage ends when the subject's units have run, before their lists are merged (the unit path
  runs as two calls for this, `run_subject_units` and `merge_subject` in `x_pair_par.rs`, the same statements
  in the same order); and the batch's lookup table, whose stage ends after the seed stage. The end of the
  batch's last stage of a holder frees it. The worker's diagonal table, which only the reference frame loop
  reads, is not created when the unit path takes the batch, and is otherwise dropped by
  the worker that ended the last lookup stage. The earlier off state, in which the holders kept the tables
  until the batch had been searched, went with the variable. Measured once on AP027131 x AP027133 (genetic
  code 4, one thread, bytes requested under massif), before -> after: the end of the units 110.4 -> 102.4
  MiB, the merge of their lists 155.8 -> 81.0 MiB, the first linking call 167.6 -> 107.3 MiB, which is the
  peak of the run in both; max RSS in one run each 167 -> 110 MiB at one thread and 221 -> 163 MiB at eight.
  Known limits: the gain is for the last subject of a batch (the only one of a pairwise search), since
  earlier subjects are merged and linked while later ones still need the tables; and with
  where PAIRLUT's fallback builds the groups from the full table the batch's full lookup table,
  which the frame loop names, stays alive through the merge, so that path keeps the higher seed-stage
  peak. `LOSAT_X_STATS=1` prints
  `[X_STATS] SEEDRELEASE batches= tables_released= unit_tables_released= batches_without_worker_table= worker_tables_released=`
  (batches searched; batches whose lookup table a stage end released; batches whose unit path a stage end
  released; batches whose workers held no diagonal table; worker tables dropped at the release). There is no
  shadow switch: the release changes no value and no order of computation, only when three allocations are
  freed, so there is no second result to compare. A read after a release is excluded by ownership instead:
  a stage is the only way to its tables and ending it consumes it (the compiler rejects a later use), the
  merge after the units stage is a function that cannot name a group table, an open stage keeps its tables
  alive, a subject that arrives after a release stops the run, and an assertion stops a frame loop that
  would run without the worker's table (`LOSAT/tests/tblastx_seed_release.rs` reads the counters).
- `LOSAT_X_SEEDCOMPACT=1` (TBLASTX, memory; in the strict set since 2026-10-17, on by default) the seed
  stage of the unit path (PAIRPAR) and its merge hold fewer and exactly sized lists
  (`tblastx/x_pair_par.rs`, exactness argument in the section above
  `XUnitHsp`). Without it each unit keeps its saved init HSPs as `InitHSP`s (72 bytes on 64-bit targets) in a
  list grown by doubling, the lists of all units of a subject live until its merge, and the merge converts
  each chunk's list into a list grown by doubling and copies the first chunk's list into the empty frame
  list. With it a unit keeps each init HSP as a 28-byte record, NCBI's own record (`BlastUngappedData` and
  the seed offsets: query and subject starts, length, score, the two seed offsets) and the context index,
  built in a per-thread vector that is kept across units and copied out at its exact length; the merge
  expands the records of a chunk's units, in unit order, into the same `InitHSP`s (the other fields come from
  the unit's subject frame, the context and the subject), converts the chunk's list into a list reserved at
  its length (`get_ungapped_hsp_list_into`, the body of `get_ungapped_hsp_list`), and moves the first
  chunk's list into the empty frame list (what `merge_tblastx_subject_chunk_hits` computes for an empty
  list, without its copy). No value, order or sort changes. With the switch off the statements of the unit
  path run as before, after one read of the mode per subject (`x_hit` and the unit scan are generic over
  the list they save into and compiled once for each). It acts only where the unit path runs (the
  scan loop is untouched). There is no shadow variable of its own: the unit test `compact_check` in
  `x_pair_par.rs` compares the unit path's `combined_ungapped_hits`, made from the compact lists, with
  the one made from the full lists (both are the unit path), and the per-unit hits with
  `masked_reference`; unit path against frame loop is checked by `tests/tblastx_unit_gate.rs` and
  through the frozen NCBI bytes at 1 and 4 threads. With #2451 the class is `always`: it acts in every
  unit-path batch, `LOSAT_X_REACH` does not record it, and `=0` runs the old path. `LOSAT_X_STATS=1` prints, whenever the
  switch is on, `[X_STATS] SEEDCOMPACT subjects= units= records= bytes_saved=` (subjects and units merged
  from compact lists, records expanded, and records x (size of `InitHSP` - 28): the bytes the unit
  outputs no longer request; all 0 where no unit path runs). `LOSAT/tests/tblastx_seed_compact.rs` reads
  the counters. Measured once on 2026-10-17 (WSL machine under load, one binary, max RSS from `wait4`, means
  of three alternating runs without -> with the switch, every report the frozen one): AP027131 x AP027133
  (genetic code 4) 111.0 -> 88.7 MiB at one thread and 164.0 -> 154.5 at eight; NZ_CP006932 against itself
  132.2 -> 123.9 and 226.3 -> 215.1 (at eight threads the peak is then the first linking call). The medians
  of `units`, `merge` (`[TIMING] x_pairpar`) and `search_total` moved within the run-to-run spread of that
  machine; the probe build measured the same memory on the workstation (-22.6, -7.5, -8.1 and -9.4 MiB).
- `LOSAT_X_SEEDUNMAP=1` (TBLASTX, memory; Linux with glibc only, at two or more threads, and only where
  transparent huge pages are not "always"; in the strict set since 2026-10-17, on by default from the change
  that added it, under the Owner's rule of 2026-10-17 that a speed-up or memory reduction lands on by default)
  three blocks of the unit path (PAIRPAR) on the search pool get a capacity that glibc always maps,
  so that they are returned to the system when they are dropped (`tblastx/x_pair_par.rs`, the section above
  `X_MAPPED_BYTES`): the unit diagonal table and the record vector of `LOSAT_X_SEEDCOMPACT` that each taker
  of a subject's units keeps, and the copy of a unit's records that lives until the subject's merge. glibc
  raises its mmap threshold to the size of each mapped block that is freed (up to 32 MiB; SEG's buffer and the
  pair lookup's group tables are such blocks) and its trim threshold to twice that, so without the switch these
  blocks come from the worker threads' arenas, which keep their freed tops through the linking call, where the
  search peaks (10-14 % of the max RSS at 8 threads). With it, for a unit whose query-group span and subject
  chunk both have at least 65,536 letters (`x_unit_mapped`), the split's table and record vector are replaced
  by empty ones with a capacity of 32 MiB and 4 KiB (above glibc's largest dynamic threshold) unless they have
  that much room, and a copy of at least 128 KiB gets that capacity; the pages beyond their length are never
  touched and are not resident. Three rules keep today's capacities where mapping costs more than it returns.
  (1) Both sides long: a mapped table is new pages at every split, about one page fault per 1,024 cells of its
  width (span + chunk), while the unit's scan grows with span x chunk, so the cost per work is about
  1 / span + 1 / chunk. With an earlier rule (the chunk at least a quarter of the table), 200 queries of about
  3 kb from AP027131 against AP027133 (genetic code 4, 8 threads; 50 query batches, group spans of about 4,000
  letters, chunks of 202,000) mapped 1,748 tables: sys time 0.05-0.2 -> 0.4-0.7 s, wall x1.05-1.07; MelaMJNV
  against AP027133 in six pieces (span about 96,000, chunks about 33,000) mapped 159 (sys 0.034 -> 0.070 s); and
  AP027131 against 200 contigs of about 3 kb took x1.07 of the time with every table mapped. Under the two-side
  rule none of these three maps; AP027131 x AP027133 (span about 220,000, chunk 202,000), NZ_CP006932 against
  itself (219,000 / 219,000) and MelaMJNV x PemoMJNVA (96,000 / 98,000) do. (2) Transparent huge pages: where
  the kernel gives anonymous mappings huge pages by default (`/sys/kernel/mm/transparent_hugepage/enabled`
  "[always]": WSL2's kernel and the RHEL family's default), the mapped 32 MiB regions get 2 MiB pages on first
  touch, so blocks of 0.1-0.5 MiB are resident as 2 MiB (WSL2, 8 threads, 5 alternating pairs: the 200 queries
  above 53-56 -> 60-67 MiB of max RSS, AP027131 x AP027133 137-140 -> 124-145, higher in 4 of 5 pairs; the same
  binary with THP disabled for the process by prctl PR_SET_THP_DISABLE: 52 -> 44, 135 -> 122 and NZ_CP006932
  185 -> 168 MiB, lower in 5 of 5). So the switch acts only where that file selects "[madvise]" or "[never]" or
  `/proc/self/status` says `THP_enabled: 0`, read once per process; on machines with THP "always" (WSL2, the
  RHEL family's default) or where the file cannot be read it does nothing. (3) One thread: the units then run
  on the calling thread, whose blocks come from glibc's main arena, which glibc trims, so nothing is retained
  there and mapping only costs (AP027131 x AP027133: 77 -> 78 MiB and 2,800 more page faults when mapped); that
  serial path keeps today's capacities. No value, order or sort changes: the table still has at least
  the unit's width, the record vector is still cleared for every unit and filled by the same pushes, and the
  copy holds the records in their order; the merge reads the lengths and the elements of the copies, never
  their capacity. With `LOSAT_X_SEEDCOMPACT=0` only the table acts; with the switch off, at one thread, with THP
  "always" and off Linux with glibc, every capacity is as before. There is no shadow variable: only capacities
  change, so there is no second result to compare. `LOSAT_X_STATS=1` prints, whenever the switch is on,
  `[X_STATS] SEEDUNMAP active= diag= records= copies=` (`active` 1 where the switch acts in the process: Linux
  with glibc and the THP condition; then the blocks given the mapped capacity at the three places, all 0 at one
  thread, where no unit path runs, where the rule never holds, and where the switch does not act).
  `LOSAT/tests/tblastx_seed_unmap.rs` reads the line. On the workstation (THP "[madvise]", so the switch acts;
  8 rounds alternating with `LOSAT_X_SEEDUNMAP=0`, one warm-up per block, every report the frozen one or the
  case's first run), the max RSS at 8 threads went from 128 to 118 MiB on AP027131 x AP027133, from 176 to 163 MiB
  on NZ_CP006932 against itself and from 41 to 37 MiB on MelaMJNV x PemoMJNVA (lower in 8 of 8 rounds each), with
  the time x1.006, x1.000 and x1.001 (median of the per-round ratios); MelaMJNV against AP027133 in six pieces
  (44 MiB), the 200 queries (46 MiB) and AP027131 against 200 contigs (84 MiB) keep the arena and did not change;
  nothing changed at one thread.

- TBXFRAMES (graduated 2026-10-26, in the set since 2026-10-17; no variable; always on) (TBLASTX, memory) a
  subject's frames are made when they are read and only as long
  as they are read (`Subjects::x_preliminary_frames` / `x_letter_frames` in `tblastx/subjects.rs`,
  `x_generate_frames_in_windows` in `tblastx/translation.rs`). Before, `process_subject` made, before
  the seed stage, the six frames of the subject's letters and, for a subject with ambiguous bases, the six
  frames of the bases the preliminary stage translates, each from a whole copy of its sequence and of its
  reverse complement, and kept both sets to the end of the subject (a stored sequence with ambiguity codes:
  about 7 bytes per base at once); that code went with the variable, and `Subjects::with_search_bases` and
  `preliminary_subject_bases`, which made those whole sequences, stay as the reference of the unit tests
  (`cfg(test)`). Now only the preliminary frames are made before the seed stage, in
  one pass over windows of 196,608 letters (a record's ambiguous letters resolved window by window from the
  one `CRandom` of its length, in letter order, which draws what `preliminary_subject_bases` draws; a stored
  sequence's 2-bit codes read directly) through a table of the residues of the 4,096 codons of ncbi4na masks
  (`GeneticCode::get` reads a codon only through the masks of its letters); they are freed after the seed
  stage, before the first linking call; and a subject with ambiguous bases gets the frames of its letters
  (the re-evaluation's) only when HSPs are left for the re-evaluation, as NCBI translates the ncbi4na
  subject there (blast_hits.c:2650-2653). The seed stage's HSP lists and the first linking call read only
  the number and lengths of the frames, which both sets share, so they take the preliminary frames. Same
  frames by construction (unit tests compare every frame with `generate_frames`, and the methods with
  `with_search_bases`, for records and stored sequences with runs); `LOSAT/tests/tblastx_subject_next.rs`
  compares whole reports. Measured on the workstation (node 0, CPUs 8-15, one thread, medians of 3
  alternating pairs, reports identical): 3 fruit fly transcripts x the fruit fly genome database (1,870
  sequences, N runs) 11.59 -> 9.75 s (NCBI `-db` 10.05 s), max RSS 257 -> 107 MiB (NCBI 162 MiB); the same
  with the genome FASTA as `-subject` 12.96 -> 11.39 s, 328 -> 217 MiB; 10 transcripts x the zebrafish cDNA
  database 62.74 -> 61.62 s, 46 -> 45 MiB.
- `LOSAT_X_TBXFRAMEPAR=1` (TBLASTX, speed; in the strict set from the pull request that added it, 2026-12-26
  (perf/spd-wasm-w4tbx); `=0` makes the frames in the one pass before it) makes a subject's six frames in windows on
  the threads of the run (`tblastx/translation.rs` `x_subject_frames`, `x_frames_on_pool`; the preliminary frames and
  the letters' frames of `tblastx/subjects.rs`). Cause removed: one thread translated the whole subject before the
  subject's units went to the pool, while the other threads waited (in the Web engine, a 493 nt cDNA against the
  4.6 Mb MG1655 genome: 16.2 % of the run at one thread and 28.6-36.2 % at 8 threads).
  Windows: a window holds 196,608 codon starts and reads the two letters after them; the residues of its codon starts
  have indices of their own in each frame, so the windows run in any order on any thread and give the frames of the
  one pass. A thread takes the next window's residues from what is left of the six frames, so the split allocates
  nothing for a record.
  Threads (`x_each_on_pool`): in a native search with threads the windows go to the search's board
  (`LOSAT_X_TBXBOARD`), before any unit, because a thread of the subject loop that has no subject left takes items
  from the board only; without a board (LOSAT Web, `LOSAT_X_TBXBOARD=0`) they are jobs of the pool; a search of one
  thread makes them one after another, and an only window stays on its thread.
  Codons: the two residues of a codon (forward and reverse complement) are read with one table read per letter
  (`x_codon_words`) in place of two. On wasm32 the codons of one residue class in a window are a call of their own
  (`x_translate_codons`), as are the loops over a record's letters and draws, so that V8's optimized code is used from
  an early call on (the reason is at `LOSAT_X_BNPACKPAR`).
  Ambiguous letters of a record that keeps its letters draw from one `CRandom` in letter order, as NCBI does
  (blast_objmgr_tools.cpp:427-474). The letters that draw are counted per window on the same threads, in the one walk
  that also tells whether the record has a letter other than A, C, G and T. The windows are taken in order, and each
  starts with the generator's state at its first letter: the state that the window before hands on when its letters
  are resolved, or, when it is still at work, that window's own start advanced by the number of its letters that draw
  (`XResolvedWindows`). So a thread that makes every window takes no draw twice but those of the two letters past a
  window's end, and no draw is stored.
  Memory beyond the frames: one window of letters (192 KiB) per thread that translates letters (the preliminary
  frames of a subject of 2-bit bases need none, `LOSAT_X_TBXPACKXLATE`), allocated once and kept to the end of the
  run (the pool's threads end with it: the command's one search, or all the searches of a library or Web call; the
  calling thread frees its own at the end of its search), and one number per window of a record of two or more windows
  that keeps its letters.
  The form holds for every subject at every thread count (no rule). The windows help one long subject, several
  subjects while a thread of the loop has no subject of its own, and LOSAT Web. They do not help at one thread, for
  subjects of one window (up to 196,610 bases), while every thread searches a subject of its own, or where the search
  of a long query takes most of the run.
  `LOSAT_TIMING`'s translate phase measures the same span; with `LOSAT_X_STATS=1` a `[X_STATS] TBXFRAMEPAR
  board_sets= pool_sets= caller_sets= one_pass_sets=` line gives the sets of frames made in windows on the board (a set
  of one window, which stays on its thread, counts there too), in
  windows as jobs of the pool, in windows by a search of one thread, and in the one pass.
  Tests: the lib tests of `tblastx::translation` (`frames_on_the_pool_are_the_frames_of_the_one_pass`: lengths 0 to 10
  and around the window borders, every IUPAC code, three genetic codes; `codon_words_give_the_residues_of_every_byte`;
  `windows_run_on_the_pool_threads`; `windows_of_the_subjects_of_a_loop_run_on_its_threads`) and of
  `tblastx::subjects` (`record_frames_on_the_pool_are_those_of_the_one_pass`,
  `windows_resolve_the_same_bases_in_every_order`, `letters_are_counted_as_they_draw`, `skipped_draws_are_draws`,
  `fills_give_the_pool_form_the_frames_of_the_one_pass`), and `LOSAT/tests/tblastx_frame_par.rs` (a frozen NCBI
  BLAST+ report of a subject of two windows; two such subjects, with and without the board; a subject with N blocks
  and IUPAC codes read by `-subject`, `-db`, `-lcase_masking`, `-outfmt 11` and `LOSAT_X_TBXSTORE=0`; the default and
  `=0` at one and four threads, with the counters).
  Evidence: the shares above (measured by line WPUB with a clocked engine on the workstation); against dev on the
  workstation, a short query x the EDL933 genome (`-subject`, `-db`, `-lcase_masking`, `-outfmt 11`) runs 17-20 %
  fewer instructions at one thread, 14-17 % at 4 and 13-15 % at 8, a query set x MG1655 at 4 threads 1.6 % fewer, a
  database of short records the same, the peak RSS of all within the spread of two equal builds; the wall and peak
  RSS at 1, 8 and 16 threads are in the pull request's tables.
- `LOSAT_X_TBXPACKXLATE=1` (TBLASTX, speed; in the strict set from the pull request that added it, 2026-12-30
  (perf/spd-tbn-c8); `=0` makes the letters of the bases first, as before) translates a subject held as 2-bit bases
  (every `-db` sequence; every `-subject` record packed as read, `LOSAT_X_TBXSTORE`) from its packed bytes, as NCBI
  does (blast_util.c:1071-1074,1080-1090), inside the windows of `LOSAT_X_TBXFRAMEPAR` (`tblastx/translation.rs`
  `x_stored_frames`, `XWindowLetters::packed`). Cause removed: each window was unpacked into one letter per base, and
  each codon was then read back from three letters. The kernel is the one of TBLASTN's packed subjects, moved to
  `tblastx/x_packed_translate.rs` for both programs: one table of 64 residues per strand, 32 codons at a time with AVX2
  (`LOSAT_X_TBNXLATESIMD`), 16 with 128 bits (`LOSAT_X_TBNXLATE128`; aarch64: 64), else eight from one word. A window is a multiple
  of 12 codon starts, so it begins at the first base of a byte and at the first frame.
  The form holds for every 2-bit subject, at any length, genetic code and thread count (no rule); an ambiguous base is
  read as resolved, as in the letters before. A FASTA subject that keeps its letters is translated from them:
  `-subject` with `-lcase_masking`, `-outfmt 11`, `-export_search_strategy` or `LOSAT_X_TBXSTORE=0`, and the FASTA
  subjects of a library or Web search; a `-db` sequence is read from its bytes with any of these options. The frames of
  the letters that the re-evaluation reads again (after ambiguity runs or with `-db_hard_mask`: a masked or ambiguous
  letter is read as such there, X unless every base it allows gives one residue) are translated from letters too.
  `LOSAT_X_TBXFRAMEPAR=0` keeps its one pass over the letters.
  Memory: the preliminary frames need no window of letters (192 KiB per thread); a thread allocates it only when it
  makes the frames of letters.
  With `LOSAT_X_STATS=1` the `[X_STATS] TBNXLATESIMD codons_vector= codons_scalar=` line counts the codons (TBLASTX
  prints it only when it read packed bytes, so not with `=0`).
  Tests: the lib tests of `tblastx::x_packed_translate` (the codon tables of every genetic code; every loop from any
  byte, on both strands and on one), of `tblastx::translation` (`packed_windows_give_the_frames_of_the_letters`: every
  genetic code, lengths 0 to 400 and around the steps of the loops and the window borders, one and four threads;
  `a_packed_window_is_a_multiple_of_twelve`) and of `tblastx::subjects` (`hard_masked_streams_give_the_frames_of_the_stored_bases`,
  `streamed_sequences_give_the_frames_of_the_copy`, `stored_records_give_the_frames_of_their_records`), and
  `LOSAT/tests/tblastx_pack_xlate.rs` (frozen NCBI BLAST+ reports of `-db`, and the rows of one with `-subject`; N blocks and IUPAC codes;
  `-db_gencode` 4 and 11; the default and `=0` at one and four threads, with the counter).
  Evidence: the pull request's tables (time and peak RSS against dev at 1 and 16 threads).
- `LOSAT_X_TBXRESOLVE=1` (TBLASTX, speed; in the strict set from the pull request that added it, 2026-10-24;
  `=0` turns it off) the preliminary frames of a `-subject` (or `run_local`) record with a letter other than A,
  C, G and T (`Subjects::x_preliminary_frames`) read the base of each letter of one
  base (`A`, `C`, `G`, `T`, `U`, either case) from a table (`tblastx/subjects.rs`, `ONE_BASE`), and only the other
  letters go through `ncbi4na_of` and `resolve_ncbi4na_base`. Before, every letter of such a record went through
  both. NCBI draws from `CRandom` only for an ncbi4na value outside `ctable` (not 1, 2, 4 or 8;
  blast_objmgr_tools.cpp:441-450), so the draws and the bases are those of the letter-by-letter walk (a lib test
  compares every cell of the table with the resolve and every frame of both walks). Class always, with no rule of
  its own (since #2430; `LOSAT_X_REACH` no longer records it): a record of A, C, G and T only copies its letters on
  either side, and a `-db` sequence is read from its stored codes. With `LOSAT_X_STATS` the run prints the records
  resolved each way, counted once per query batch: `[X_STATS] TBXRESOLVE table= letters=`.
  Found by the gate-gap audit's `-subject` packing item (line G, 2026-10-24): with the fruit fly genome FASTA as
  `-subject`, `translate` took 2.31 s against 0.91 s for the same genome as `-db` (`LOSAT_TIMING`, 3 transcripts,
  one thread), and `resolve_ncbi4na_base` plus its caller were 15 % of the cycles. Measured on the workstation
  (node 0 CPUs 16-23, HT siblings idle, cores warmed 3 s, one warm-up round + 3 rounds, arm order rotating,
  medians of the per-round ratios against the dev binary before the switch, bf92a834; reports and max RSS
  identical; load 14-30): 3 fruit fly transcripts x the fruit fly genome FASTA (`-subject`, 1,870 records) 1 thread
  9.72 -> 8.31 s (cycles x0.855, instructions x0.948), 8 threads 1.52 -> 1.28 s (cycles x0.835); the genome as
  `-db` 8.22 -> 8.15 s (cycles x0.992, instructions x1.000). With `=0`: cycles x1.000-1.001 of the dev binary.
  WebAssembly (serial WASI command, one Node process, CPU 20, 3 rounds, against `=0`): the fruit fly genome FASTA
  as `-subject` 13.17 -> 11.38 s (x0.864), linear memory equal (206 MiB). Since `LOSAT_X_TBXSTORE`
  (2026-10-25) the command line searches its records packed: the switch acts on `run_local`'s records (LOSAT Web,
  the library) and with `LOSAT_X_TBXSTORE=0`.
- `LOSAT_X_TBXSTORE=1` (TBLASTX, memory; in the strict set from the pull request that added it, 2026-10-25;
  `=0` turns it off) the records of `-subject` are packed as they are read (`blastinput/x_packed_subjects.rs`,
  `x_read_packed_subjects`, shared with `LOSAT_X_TBNSTORE`: a record is cut to `-subject_loc` first; at two or
  more threads a second thread packs while the reader reads, natively), the records keep their deflines and no
  letters, and the search reads the stores as it reads a database's sequences (`Subjects::Stored`): the
  preliminary frames from the packed bases (NCBI's compressed subject: an ambiguous base resolved by
  `CRandom(length)`, the bases `x_record_frames` gives a record), the letter frames and the report rows
  from the stored letters (`report::SubjectLetters::Stored`, ordinals `0..n`); the numbers of the subject set, the
  warnings of records without letters and the outfmt 0 prolog read the stores' lengths. Before, the letters of
  the whole set (one byte per base) were held for the whole run. Conditional: `run_local` (LOSAT Web, the
  library) keeps its records, and a set with a byte without an ncbi4na code keeps every record's letters (the
  CLI reader gives none, it reads `U` as `T`: the reference side is a gap of the reach table). The same pull
  request made the packing and the stored windows faster for every caller, with no switch (the switch alone
  cost time, below, and a fix that costs time lands only with its recovery): `PackedNucleotide::
  from_subject_letters` packs blocks of 32 letters of one case at a time (the check vectorized, four letters by
  one multiplication), and `bases_into` / `letters_to` make a window's letters with one table read per packed
  byte. The lib tests `every_form_is_the_one_made_from_the_letters` (the packed bytes against
  `encode_subject_ncbi2na_packed`, `bases_into` against `codes_into`, letters and intervals, with block-shaped
  cases: one case per block, case changes and other letters inside and between blocks, N runs across blocks,
  every length around a block) pin them. Measured on the workstation (node 0 CPUs 16-23, HT siblings idle, cores warmed 3 s, one warm-up round +
  3 rounds, arm order rotating, medians of the per-round ratios against `=0` of the same binary; reports
  identical; load 21-35): 3 fruit fly transcripts x the fruit fly genome FASTA (`-subject`, 1,870 records) 1
  thread max RSS 218 -> 114 MiB (the genome as `-db`: 107 MiB), cycles x0.990, wall x0.984; 8 threads 409 ->
  316 MiB, cycles x0.992, wall x0.992; x the fruit fly cDNA FASTA (31,168 records) 1 thread 105 -> 43 MiB,
  cycles x0.985; 8 threads 106 -> 46 MiB, cycles x0.992; the genome as `-db` against the dev binary cycles
  x0.985 (the stored windows). Without the faster packing the switch cost cycles x1.016 (1 thread) and x1.019
  (8 threads, wall up to x1.13: the packing thread was slower than the reader) for the same memory. With
  `LOSAT_TIMING` the packing is in `read_fasta`. WebAssembly (serial WASI command, one Node process, a fresh
  instance per search, CPU 20, one warm-up round + 3 rounds against `=0`; output identical): the fruit fly
  genome FASTA as `-subject` 11.01 -> 10.82 s (x0.981), linear memory 206 -> 128 MiB.

Scheduling (each value computed by one thread with the original function; order of output kept):

- AHEAD, GREEDYSPEC (graduated 2026-10-22; no variables, no `LOSAT_X_AHEADSHADOW`; class
  conditional, the names stay in `GRADUATED` for the reach table) blastn/megablast ordered
  gapped-extension and traceback loops: helpers compute the next elements' alignments ahead, the
  tree is read and written in the original order by one thread (`utils/xahead.rs`; the window is
  the constant `WINDOW`, 16). The rule stays: a parallel search (2+ threads) without
  `LOSAT_DEBUG_COORDS` whose aligner is the dynamic-programming one (`config.use_dp`) or, for
  GREEDYSPEC, megablast's greedy one; and the ordered loop only where `LOSAT_X_QGROUPPAR` leaves
  it. GREEDYSPEC is the megablast greedy traceback in that schedule; `LOSAT_X_SPECBATCH` tunes the batch.
- PAIRPAR, blastn/megablast half (graduated 2026-10-22; no variable, no `LOSAT_X_PAIRPARSHADOW`;
  class conditional, the name stays in `GRADUATED` for the reach table; it was in the strict set; the
  TBLASTX half is below) one query-subject pair on a pool of 2+ threads. (1) The megablast lookup
  table is filled by the pool threads: every thread reads the whole query in order and applies the
  update only to the words whose cell lies in its blocks of `2^max(11, pv_array_bts)` cells, so each
  cell gets its words in the original order (`blastn/x_mb_lookup_par.rs`; not with database word
  counts or `BLEMIR_DEBUG`; the serial `in_pool == false` branch of the fill stays for the unit
  tests). (2) The one-hit seed stage of a subject chunk with the diagonal hash (query block over 8000
  letters, `window_size` 0, `scan_range` 0, contiguous megablast table, unmasked subject, one
  subject at a time on the owner (several one at a time under `LOSAT_X_BNFEWSUBJ`), no small-query
  word extension, no debug or trace): the subject scan grid is cut into strips that the pool threads
  scan (lookup chains and word extension), and the owner thread folds the strips in scan order
  through a copy of the diagonal-hash code (`blastn/blast_engine/x_pair_seed.rs`). Anything else
  runs the original code. The shadow (lookup tables and,
  per chunk, the hit list and the whole diagonal hash compared with the original code, with its
  `[X_PAIRPARSHADOW]` summary line) went with the variable, with the second build of the megablast
  table that was the only run-time comparison of MBLUTONCE and MBLUTPREFAULT, the one-hit
  comparison of PAIRPARFOLD and the `max_level` check of DIAGLV for this path; their `=0`
  comparisons in the tests remain. With
  `LOSAT_TIMING` a `[TIMING] x_pairpar_seed` line gives the strips, seeds and the owner's fold, scan
  and wait time.
- Private copies of the megablast fill's counters (`blastn/x_mb_lookup_par.rs`; used by the read-once fill of
  `LOSAT_X_MBLUTONCE` below; the fill of PAIRPAR itself updates the shared arrays). A switch that gave the
  PAIRPAR fill the same copies with `LOSAT_X_MBLUTONCE=0` was removed because it never acted in a default
  run; its code and tests went with it, and the output of every path that remains is unchanged. The counters of
  the longest chain (`helper_array`, one per 2048 cells) and the presence vector (`pv_array`) are counted and set by
  each thread in private copies, a whole number of 64-byte lines per thread in one buffer of the calling thread (each
  thread zeroes its own lines first), and each thread adds its own blocks' counters (`saturating_add`) and ORs its own
  blocks' presence-vector words into the tables (`flush_private`). The blocks of PAIRPAR's plan are dealt
  round robin, so a line of `helper_array` held the counters of up to 16 threads and a line of `pv_array` the words of
  up to 8 (`pv_array_bts` 10): false sharing. A counter or presence-vector word lies inside one block, so only its
  owner ever changes it, from 0, with the loop's increments and bits; those values, `longest_chain`, `hashtable` and
  `next_pos` are the loop's. Memory: per thread `ceil(hashsize / 32768)` + `ceil(pv_size / 16)` lines of 64 bytes (160
  or 96 KiB at `lut_word_length` 12, 136 or 72 KiB at 11, by `pv_array_bts`), all written, so a fill of P threads
  holds P times that: at `lut_word_length` 12 2.5 / 1.5 MiB at 16 threads, 20 / 12 MiB at 128 and 40 / 24 MiB at 255
  (the parts are at most 255), at 11 2.1 / 1.1, 17 / 9 and 34 / 18 MiB. On Linux with glibc the buffer is kept for the
  next fill and never freed: freeing it after each fill made glibc raise its mmap threshold to its size, after which
  the search's other allocations of up to that size stayed in malloc's arenas (megablast of 31,168 cDNAs at 64
  threads: max RSS 263-305 MiB against 221-225). Each buffer is made with a capacity of at least 32 MiB + 4 KiB, above
  glibc's largest dynamic threshold (the rule of `LOSAT_X_TBNSTORE`'s frames), so glibc maps it, freeing one never
  moves the threshold, and only the lines the fills wrote are resident; a kept buffer too small for a fill (only above
  32 MiB of copies, 205 threads or more at 160 KiB) is freed and a new one made, never grown (std reallocates a
  64-byte-aligned block by allocating, copying and freeing, which moves the threshold). The lock of the kept buffers
  is only tried (`try_lock`), never waited for: a fill that finds it taken uses a new buffer, which it keeps only if
  the lock is free at its end. On other targets (macOS, Windows, musl, wasm32) the buffer has the fill's size and is
  freed at the end of the fill (their allocators return large blocks themselves). With `LOSAT_TIMING` `main` prints
  `[TIMING] x_mb_lookup_build: <s>s (builds=<n> parallel=<n> once=<n>)` when a megablast table was built (the summed
  wall time of the builds, not the shadow's second build;
  `parallel=` counts the builds filled on a pool) and `[TIMING] x_mb_lookup_split: alloc= loop= pool_fill= chain=`
  (the allocation, the fill by the loop or on the pool with the re-threading of `ascending_cells`, and the longest
  chain; seconds, summed).
- `LOSAT_X_MBLUTONCE=1` (BLASTN megablast and blastn wherever PAIRPAR fills the contiguous megablast lookup
  table on a pool of two threads or more: `-subject` and `-db`, also with the database word counts of `limit_lookup`
  (library only; since 2026-12-13 its readers leave out each word whose count reaches the limit before they write it,
  as the loop does, where PAIRPAR's own fill and `=0` leave such a table to the loop), not with `BLEMIR_DEBUG`; in the
  strict set since 2026-10-18 (perf/bn-memory-rules, evidence at the end of this entry, "Default ON"): on unless it
  is `0`) each
  query position of that fill is read once (`blastn/x_mb_lookup_once.rs`, the first
  dispatch of `x_mb_lookup_par::fill`): the positions the loop reads form one stream cut into chunks of
  `min(2^19, P << 15)` positions (P the fill's threads), each chunk cut into one span per thread; per chunk each thread reads the words of its span with the
  loop's statements (entering a range up to `lut_word_length - 1` positions early) into a region of its own, copies
  them stably into a second region grouped by the owner of their cell (the blocks of PAIRPAR's plan), each
  owner then applies the words of its cells in reading order into the private copies (above) and keeps
  each cell's previous head, and each reader writes `next_pos` of its words from the kept heads (in the same job as
  its read of the next chunk; two `rayon::scope`s per chunk, a last one that links the last chunk and adds the copies
  in). Each cell gets the loop's words in the loop's order, so `hashtable`, `next_pos`, `pv_array`, `helper_array` and
  `longest_chain` are the loop's; for blastn (`ascending_cells`) the chunks, readers and words are taken in reverse,
  the order of the loop's re-threading, so its per-thread word lists are no longer needed. Instead of every thread
  reading every word (0.65 s of each thread's time at 16 threads on megablast of 31,168 cDNAs), each word is read once
  and written to `next_pos` by the thread that read it. Memory: one arena per fill, P regions of `2 x ceil(ceil(c / P)
  / 8)` lines of 64 bytes and P rows of `ceil((P + 1) / 16)` lines, `c` the smaller of the chunk and the positions
  read: at most `16 x (c + 8 P)` bytes plus the rows, about P x 0.5 MiB up to 16 threads (2.0 MiB at 4, 8.0 MiB at
  16) and 8.0 MiB at 16 to 64 threads (8.3 MiB at 255) for a query of 2^19 positions or more, less for smaller
  queries. That is per fill, not per process: fills that run at the same time each hold their own arena. Until
  2026-10-18 the chunk was 2^19 positions at every thread count and k concurrent fills (the slots of
  `LOSAT_X_QBATCHPAR`, removed on 2026-10-28) held about k x 8 MiB (three E. coli genomes against LC738868 at 16
  threads, 3 slots: +25 MiB against the loop's fill). On Linux with glibc the arena's capacity is at least 32 MiB + 4 KiB (the rule of `LOSAT_X_TBNSTORE`'s
  frames), so glibc maps it and unmaps it at the end of the fill without moving its mmap threshold and only the
  written part is resident; elsewhere (wasm32 included) it has its exact size and is freed at the end of the fill. The
  ranges of the stream are a list of one 48-byte entry per unmasked range read (0.1-0.3 MB for the megablast tables of
  31,168 cDNAs), freed with the fill; the private copies are those above, one set per thread of each fill
  (kept from fill to fill on glibc). With the `wasm-threads` feature the fill runs on the search pool (it builds no
  pool); without it, or without `parallel`, the loop runs. Until 2026-10-22 the shadow of PAIRPAR
  (`LOSAT_X_PAIRPARSHADOW=1`) made the second build of its comparison with the read-once fill and `main` printed `[X_SHADOW]
  MBLUTONCE tables= cells= diffs=0 identical`; it went with that variable, and the read-once fill is now compared with the
  loop's by the `=0` runs of `LOSAT/tests/blastn_mb_lookup_once.rs` and by its unit tests. With `LOSAT_TIMING` `[TIMING] x_mb_lookup_build` counts `once=<n>` (the builds the
  read-once fill made), and `[TIMING] x_mb_lookup_once:
  fills= chunks= read_wall= read_max= read_sum= read_late= update_... last_... prefault_... arena= prefault_rounds=
  prefault_touches= prefault_advised=` gives, per phase summed over the chunks of the search's fills, the calling
  worker's wall time, the longest job, the jobs' summed time and the latest start (`read`: the read and the links of
  the chunk before; `update`: the owners' updates; `last`: the last links and the copies' flush; `prefault`: the
  prefault round of `LOSAT_X_MBLUTPREFAULT`), the largest arena (MiB), and the fills that ran that round, the
  zeros it wrote and the 2 MiB regions it advised.
  Measured 2026-10-18 on the workstation (da08ced7, the same release code; 16 physical cores of node 1 with their
  siblings idle for 2-16 threads, 32 with their siblings for 64; a warm-up, then 3-5 rounds of wall runs and 1-2 of
  `LOSAT_TIMING` runs per cell, arms rotated: base without the switch, the switch, a since-removed switch alone
  (private copies in the PAIRPAR fill), and the switch with chunks of 2^18; every output had its expected sha256; perf-mb `logs/mbonce_ws_table_mbonce2_a.md` and
  `_b.md`), switch / base: megablast of 31,168 cDNAs (37 tables) fill 0.64 / 0.54 / 0.52 / 0.39 per round at 2 / 4 /
  16 / 64 threads (2.99 -> 1.92, 2.23 -> 1.21, 1.50 -> 0.79 and 1.71 -> 0.66 s), search 0.838 / 0.816 / 0.849 / 0.826;
  with the slots of `LOSAT_X_QBATCHPAR` (removed on 2026-10-28; the dsw candidate set) 0.843 at 16 threads, and 0.837 / 0.888 with 4 / 8
  slots at 64; megablast of 1,775 cDNAs fill 0.49, search 0.882 (16 threads); blastn of 31,168 cDNAs fill 0.43, search
  0.967; blastn of 1,775 cDNAs fill 0.59, search 1.064 (0.77-1.30 per round, the spread of its 1.9 s searches;
  the removed switch alone 0.988, 0.79-1.19); the three E. coli genomes against LC738868 fill 0.55, search 1.021
  (0.84-1.04). Max RSS medians base -> switch (MiB; NCBI BLAST+ 2.17.0 at one thread in brackets): 31,168 cDNAs 250.1
  -> 259.0, 249.2 -> 255.6, 244.5 -> 254.6 and 222.4 -> 253.2 at 2 / 4 / 16 / 64 threads [358.5], with 4 / 8 slots at
  64 threads 580 -> 622 and 1,026 -> 1,050 (wide ranges); 1,775 cDNAs by megablast 126.5 -> 126.5 [198.7] and by
  blastn 141.1 -> 145.3 [143.5]; blastn of 31,168 cDNAs 571.5 -> 576.0; E. coli 143.4 -> 153.3 [185.1]. The fill's
  system time rose (31,168 cDNAs at 64 threads 22.8 -> 29.0 s summed). Chunks of 2^18 (an arena of 4 MiB): fill 0.60
  against 0.52 at 16 threads and 0.36 against 0.39 at 64, max RSS 1-8 MiB below the switch's. So the switch wins time
  where megablast fills large tables (search 0.82-0.89 at 2-64 threads), ties on blastn and on the E. coli input, and
  costs max RSS: 0 to +10 MiB at 2-16 threads and +31 MiB at 64, above NCBI's for blastn of 1,775 cDNAs at 16 threads
  (145.3 against 143.5). It stayed off by default then (no rule separating the RSS cost was tried).
  Default ON since 2026-10-18 (perf/bn-memory-rules; workstation, physical cores of one node with their siblings
  idle (32 cores and their siblings for 64 threads), a warm-up and 4-8 rounds per cell with the arms rotated, max RSS
  of both arms in the same window, cycles:u by `perf stat`; v4-D `results/d10_w1_summary.md`, `d10_w2_summary.md`,
  `d10_w3c_summary.md`; switch / without, wall per round, and max RSS difference): with the 2^19 chunk megablast of
  1,775 cDNAs 0.783 at 16 threads and 0.764 at 4, of 31,168 cDNAs 0.818 (16), E. coli 0.823 (16) but +25.2 MiB
  (three slots of 8 MiB arenas), blastn of 1,775 cDNAs 0.973 (16) and 0.958 (4), of 31,168 cDNAs 0.996 (16); with the
  chunk by workers (`min(2^19, P << 15)`): E. coli 0.836 at +4.1 MiB (16), 0.827 at +17.8 MiB (32) and 0.823 at +24.4
  MiB (64), megablast of 31,168 cDNAs 0.870 at +4.1 MiB (16) and 0.876 at +22.7 MiB (64), of 1,775 cDNAs 0.835 at
  +1.2 MiB (4), blastn of 1,775 cDNAs 0.954 at +1.1 MiB (4). No measured cell loses time (64 threads included, where
  the removed private-copies switch lost on few-table inputs), and every cell of these windows with an NCBI figure stays below
  NCBI's max RSS (blastn of 1,775 cDNAs at 16 threads 113.0 MiB with the switch, NCBI 143.5 at one thread); the
  chunk size changes no table element (the unit tests fill with chunks of 1 to 2^19 positions).
- `LOSAT_X_MBLUTPREFAULT=1` (BLASTN wherever the read-once fill of `LOSAT_X_MBLUTONCE` builds the contiguous megablast
  lookup table; in the strict set since 2026-10-19 (perf/mb-fill-prefault): on unless it is `0`) a prefault round:
  before the fill updates its first cell, its threads write 0 to one element of pages of the table that the fill writes
  (`blastn/x_mb_lookup_once.rs`, module documentation). The update reads a cell before it writes it, so without the
  round a fresh page is first mapped to the kernel's zero page and then copied on write, which flushes its entry from
  the TLBs of every other CPU running the search; written first, it takes one fault and no flush. Each element written
  holds the 0 it was allocated with (the table is zeroed, NCBI's `calloc`), so every array and every report is what it
  is without the round. The saving rests on Linux's zero page and copy-on-write; the timing evidence is Linux only.
  The marks: the readers mark the 4 KiB page of each word's cell in the first chunk of the processing order, then in the
  next chunks (their positions read a second time, without the fill's writes) until every 2 MiB region (512 pages by
  address) that lies whole inside the table has half of its pages marked or no chunk is left. Marks are only added, so a
  region that has reached the half stays there, and the choice made for each whole region is the one that the marks of
  the whole fill give. The regions at the table's ends are judged on the table's own pages in them and the marks so far.
  The choice: in a region marked at half or more the round touches the marked pages. Under transparent huge pages (THP
  `always`, or `madvise` with `GLIBC_TUNABLES=glibc.malloc.hugetlb=1`) its first write there can map the whole 2 MiB,
  which then holds no more pages that the fill does not write than pages it writes (at an end of the table also pages
  beyond it). A region marked below half is first advised `MADV_NOHUGEPAGE` (`select_advice`; one call per run of
  adjacent regions, made while no thread of the fill runs), so that its marked pages come in at 4 KiB. A region with no
  marked page is neither advised nor touched. The advice is given on 64-bit Linux with glibc in a table of 32 MiB and a
  page or more (every table of 4^12 cells), which glibc maps whatever its mmap threshold; the advice on a smaller block
  could outlive the table. Elsewhere the marked pages are touched without it, so on Linux a region written below half
  can map its whole 2 MiB there under THP.
  A fresh table that `LOSAT_X_MBLUTKEEP` may give a later build of the batch loop (every build of the loop but its last)
  is not advised: a later build of no fewer cells zeroes the whole table, so the advice saves no memory then, and the
  advised regions would stay at 4 KiB pages, which is slower. The later tables can also all be smaller, and then this
  one can hold the search's peak; so only the first chunk marks it, and where that chunk has at least 8 positions per
  page of the table (`prefault_gate`: 98,304 for 4^12 cells of 3 bytes, the first chunk of 3 threads; 131,072 for cells
  of 4 bytes, that of 4 threads) the round touches the marked pages, as before #2290; with fewer it touches only those
  in regions marked at half or more. A kept table runs no round.
  Until #2290 that count decided whether the round ran at all, and the round touched every page of the first chunk's
  words: on 300 kb of a 60 bp unit at 4 threads under THP `always` (the fill writes 4,690 of the table's 12,289 pages)
  it raised max RSS from 33.3 to 65.0 MiB (WSL, 6 of 6 rounds; line PAUD, D1b). The forms tried and not taken are in
  `docs/decisions/OWNER_DECISIONS.d/2290.md`. The present form against dev 39a38dfeeb (ws A/B pfab8, 23 rows with and
  without huge pages, 14 runs per cell) is in the text of #2290.
  Memory: the readers' marks, one bit per page per reader on whole cache lines (for a 4^12 table 1,600 bytes per reader
  with cells of 3 bytes, 25 KiB at 16 threads, and 2,112 with cells of 4 bytes), and their OR (one row); one row more in
  a table that a later build may take whose first chunk is below `prefault_gate`; freed with the fill. With
  `LOSAT_TIMING` `[TIMING] x_mb_lookup_once` adds `prefault_wall= prefault_max= prefault_sum= prefault_late=` (the
  marking of the later chunks and the round, as the other phases) and `prefault_rounds= prefault_touches=
  prefault_advised=` (fills that ran it, zeros written, 2 MiB regions advised). (Until 2026-10-22 the shadow of
  `LOSAT_X_PAIRPARSHADOW` built its read-once table with the round and compared every element.)
  Evidence. Line R's R5 (workstation, Linux 6.8, THP `madvise`, `v4-R/REPORT_R5.md`): the fills of three E. coli
  genomes (65 records) against LC738868 at 64 threads made 102,000 such copies-on-write, 6.4 million TLB shootdowns
  to the search's CPUs; a probe that wrote every page before the fill removed them (2) and took whole runs to
  0.73-0.94 of the read-once fill's time at 16-64 threads. The round as it was until #2290, on the i9 (2026-10-19, ws
  unreachable; WSL2,
  8 alternating pairs per cell in one run, load 4-6, every report of a cell identical, the cDNAs' equal to NCBI
  BLAST+ 2.17.0's; v4-D `results/i9_ab*_summary.md`), round / without, wall per round, and max RSS (MiB): E. coli x
  LC738868 0.69 at 4 threads (141 -> 141), 0.64 at 8 (228 -> 241), 0.61 at 16 (330 -> 349), 0.63 at 32 (332 -> 354),
  0.73 at 16 with `LOSAT_X_QBATCHPAR=0` (the batch loop, now the only form; 148 -> 148); MG1655 x LC738868 (one table) 0.88 at 16 (129 -> 129) and
  0.93 at 32 (130 -> 130); megablast of 31,168 D. melanogaster cDNAs against 3 Mb of chromosome 2L 0.79 at 8 (382 ->
  383), 0.78 at 16 (620 -> 604), 0.78 at 32 (856 -> 830), 0.86 at 16 and 0.92 at 32 with `LOSAT_X_QBATCHPAR=0` (258 -> 257, 262 -> 264);
  1.00 at one thread (no pool fill). The search's system time fell in every cell (0.25 -> 0.08 s on MG1655 at 16 threads, 6.29 -> 2.43 on the cDNAs at 32). Max RSS moved only where
  `LOSAT_X_QBATCHPAR`'s slots (removed on 2026-10-28) filled tables side by side (+13 to +21 MiB on E. coli at 8-32 threads, -26 to +1 on the
  cDNAs, spreads of 20-40 MiB): the round brings a slot's table to full residence at the start of its fill instead
  of during it, within the batch memory the slots already admit. Those cells are above NCBI's max RSS without the
  round too (NCBI with `-subject` does not split by queries and stays at 183 MiB for E. coli and 356 for the cDNAs at
  1-16 threads), because of the slots, not of the round. On this WSL machine (THP `always`) megablast of 5 kb to 4.6
  Mb of MG1655 against LC738868 at 8 threads kept its max RSS within 0.4 MiB of the fill without the round, at 0.57-0.86
  of the time from 150 kb on.
- `LOSAT_X_MBONCEBAR=1` (BLASTN wherever the read-once fill of `LOSAT_X_MBLUTONCE` builds the contiguous megablast
  lookup table on a pool; in the strict set since its PR (perf/paud-d1b-mboncebar): on unless it is `0`) the fill's
  phases as one `rayon::broadcast` (`blastn/x_mb_lookup_once.rs`, module documentation "One broadcast"): on a pool of
  exactly as many threads as the fill's parts (2 to 255) thread `i` runs job `i` of every phase (per chunk the links of
  the chunk before and the reading, the prefault round where it runs, the owners' updates; then the last links and
  the flush) and passes a spin barrier of the pool's threads where the scopes joined (`x_dc_csr::barrier_broadcast`,
  the form of the CSR builds of `LOSAT_X_DCCSR` / `LOSAT_X_BNCSR`). With `=0` each phase of each chunk is one
  `rayon::scope`, whose last job starts about 0.19 ms late (the pool's sleeping workers wake; 950 scopes in 26 builds
  of megablast of SISTR's alleles at 16 threads, 0.157 s of their 0.40 s pool fill, perf audit 2026-12-09 D1b). The
  OR of the readers' prefault marks, which the calling thread makes between two scopes, is made by the broadcast's
  threads in shares between two barriers. The jobs, their order and what each touches are the same in both forms, so
  every array and every report is the same; the barrier orders each phase's writes before the next phase as the join
  did. The barrier needs every pool thread: the fill runs on the search thread before its batch is scanned, with
  nothing else queued on the pool, a thread waiting in a join takes its broadcast job before it steals (rayon), and no
  job waits for anything but the barrier; a job that panics poisons it (unwinding builds). Reach: the broadcast's side
  where the fill runs on a pool of its parts; the reference side at one thread or with no pool (the loop), and with
  `=0`. Memory: none (the same arena); with the prefault round the OR row is allocated before the broadcast instead of
  between two scopes. With `LOSAT_TIMING` `[TIMING] x_mb_lookup_once` counts each phase from the end of the one
  before it (the barrier opens at its last arrival); the round's times include the OR of the marks.
- `LOSAT_X_MB24=1` (BLASTN megablast, the contiguous megablast table of `build_mb_lookup` with 4^12 cells; memory; in the
  strict set from the pull request that added it, 2026-10-26 (perf/mb-narrow); `=0` builds the 4-byte table) keeps the
  table's head table (`hashtable`) and chains (`next_pos`) with elements of 3 bytes instead of 4 (`blastn/x_mb_narrow.rs`,
  argument in its header). NCBI's `Int4` arrays (`blast_nalookup.c:1262`, `:979`) hold 1-based query offsets, all below
  2^24 when `next_pos` has at most 2^24 elements, so element `i` is the low 24 bits of the little-endian `u32` at byte
  `3 i` of a `Vec<u32>` (`(3 n + 4) / 4` words for `n` elements, so the 4-byte read of the last one stays inside): the
  heads of a 4^12 table take 48 MiB instead of 64 and the chains 3 bytes a query position instead of 4 (Sakai's both
  strands, 11.0 M positions: 31.5 MiB instead of 42). Where: a table of 4^12 cells (megablast of a query batch of about
  300,000 table entries or more), newest first (not the blastn task's re-threaded order), without database word counts or
  `BLEMIR_DEBUG`, `next_pos` of at most 2^24 elements (a batch of up to about 16.7 M positions of both strands), queries
  whose offsets ascend without overlap and no inverted mask; the smaller tables, the blastn task and larger batches keep
  the 4-byte table. Every fill applies the same updates in the same order in an instance of its own (`H24`): the serial
  fills (`LOSAT_X_MBFILL`'s prefetch and batch queues, `x_fill_mb_queued`) read a head as 4 bytes and write it back with
  the next cell's byte, and write a link as one 4-byte store whose fourth byte, the next element's first, is not written
  yet (the words come in increasing order of offset); the pool fills (PAIRPAR's and `LOSAT_X_MBLUTONCE`'s) read and write
  every element as exactly its 3 bytes, since the next cell or offset may be another worker's; the prefault round of
  `LOSAT_X_MBLUTPREFAULT` marks the pages of a cell's first and last byte (12,289 pages of a 4^12 table). The heads are the batch loop's kept table (`LOSAT_X_MBLUTKEEP`) read as bytes: a build
  takes its first 12,582,913 words; after a 4-byte 4^12 build in the same loop the keep holds the 64 MiB table, and the
  3-byte builds use its start. The readers (`for_each_hit`, `contains_hit`, `count_hits`) find a 3-byte table behind the
  bounds check of the head that already sends the CSR tables of `LOSAT_X_BNCSR` elsewhere, so the scans of 4-byte tables
  run the same instructions (`=0` against `dev`: x1.0001-1.0010 instructions; the blastn task, 4-byte tables only,
  x1.0000). Evidence (workstation; one node 0 core with its HT sibling idle, or node 1
  CPUs 32-47 with theirs, membind to the node, cores warmed 3 s before each run; arms rotated every round; `dev`
  ce281c9a, outputs identical in every arm; peak `RssAnon` and max RSS = max(`%M`, a 10 ms `VmHWM` sample)): megablast of
  E. coli Sakai against MG1655 at one thread `RssAnon` 126.5 -> 99.9 MiB (max RSS 131.6 -> 105.4), wall x1.004 of `=0`
  in 16 rounds (x0.954 in 8 rounds under `LOSAT_TIMING`: the build x0.92, the search x0.96), `cycles:u` x1.01-1.035
  (instructions x1.021: the 3-byte stores and reads, about 9 a word), system time 0.08 -> 0.06 s; at 16 threads
  `-subject` 129.4 -> 102.4 MiB (132.7 -> 102.2), wall x0.995, `-db` 129.6 -> 102.3 (131.3 -> 99.7), wall x0.987; megablast of 31,168 D. melanogaster cDNAs against dmel_dna_3M (37 batches, 18 of
  them 4^12 tables) at one thread 156.2 -> 130.6 MiB (163.0 -> 137.1), wall x0.993, `cycles:u` x1.037, system time 0.45 ->
  0.13 s (minor faults 232 k -> 64 k), and with `-db` at 16 threads 174.7 -> 169.6 MiB (177.2 -> 173.1), wall x0.993;
  blastn of the cDNAs against MG1655 (no 3-byte table) wall x0.988. Wasm (the serial WASI command in Node 26.8.2, all arms'
  modules in one process, a fresh instance per search, 8 rounds; two node 0 cores): the linear memory of Sakai against
  MG1655 133.1 -> 106.4 MiB, x0.995 of the time, of the cDNAs 234.3 -> 208.8 MiB, x0.992.
- `LOSAT_X_MBCSR=1` (BLASTN megablast, the contiguous tables of 4^12 cells with a packed head, `-subject` and `-db`, any
  thread count; speed and memory; in the strict set from the pull request that added it, 2026-10-30
  (perf/mb-csr12): on unless it is `0`) lays those tables out as CSR with a packed head (`blastn/x_bn_csr.rs`, `x_in_scope`), as
  `LOSAT_X_BNCSR` and `LOSAT_X_BNCSRPACK` do for 4^8 to 4^11 cells, when the subjects' letters are at least 8 times the
  positions of the word loop plus the cells (`X_MB12_LETTERS_PER_POSITION`). The scan then reads a word's presence bits and its run
  through the prefetch ring instead of one miss per head and per chain element on `next_pos`, which took 45 % of the
  cycles of draft200 x one volume of ref_prok_rep_genomes (4 Gnt) at one thread. The rule keeps the chains' cheaper
  fill for small subjects: without it Sakai x MG1655 was ×1.34 and draft200 x an 8.7 MB database ×1.69 (the CSR's build
  costs 13-22 ns more per position and about 40 ms per build, its scan saves about 3.2 ns per subject letter). v4-R R11 measured only a 5 Mb
  subject and found no gain. Evidence (ws, one core of node 0, three rounds, the same reports): draft200 x that volume
  ×0.72 of `=0` with max RSS ×0.90, 235 contigs x 1.5 Gnt of plasmids ×0.74 with ×0.86, Meles x 129 Mb of nt ×0.81 with
  ×0.92; below the rule the same as `=0`. WebAssembly takes these tables since 2026-12-29 (perf/spd-wasm-mbcsr), under the
  same rule; until then a platform condition kept its chains, from before the ring brought a group of words in with loads
  where there is no prefetch instruction. Evidence (ws, node 1, the threaded command in Node, three rounds, dev 244d7c8fd6
  against fca3788708, the same reports): draft200 x that volume 9.19 -> 6.07 s at 8 threads and 5.47 -> 3.59 s at 16,
  max RSS x0.98-0.99; draft200 x 120 Mb x0.80 at 1 thread, x0.84 at 16; just above the rule, 416 kb x 25 Mb x0.93 and
  x0.92, 160 kb x 25 Mb x0.95 at 1 thread, max RSS x0.85-0.88 at 1 thread and x0.94-1.03 at 16. The linear memory at the
  end of these searches is 18-48 MiB larger (160 kb x 25 Mb at 1 thread 59.6 -> 94.7 MiB, the volume at 16 threads 312
  -> 360): a packed build takes 64 MiB of room for its offsets (most of it untouched), 16 MiB or more for its counts and
  runs and 4 MiB of bits, where 3-byte chains (`LOSAT_X_MB24`) take 48 MiB and 3 bytes a position.
  `LOSAT/tests/blastn_mb_csr.rs` checks both sides of the rule on whole searches, and the `megablast-csr` case of
  `LOSAT/tests/check_wasm_threading.py` (nightly, release readiness) one above it in WebAssembly.
- `LOSAT_X_MBHITPF=1` (BLASTN, every task, x86_64 and aarch64, the loop over the offset pairs of `search_query_batch`, not the seed
  stage of `LOSAT_X_PAIRPAR`; speed; in the strict set from the pull request that added it, 2026-10-30 (perf/mb-csr12): on unless it is `0`) prefetches the query line of
  the hit 16 places on (`x_mb_hit_prefetch`, `X_HIT_AHEAD`). A hit's first extension reads the query at a place its
  lookup cell chose, which took about 20 % of the cycles of draft200 x one volume of ref_prok_rep_genomes at one thread.
  Evidence (ws, one core of node 0, four rounds, the same reports, max RSS equal): that case ×0.922, 235 contigs x
  1.5 Gnt of plasmids ×0.942, Meles x 129 Mb of nt ×0.945, Sakai x MG1655 ×0.982. Prefetching the hit's diagonal cell as
  well gave ×1.000 and was dropped. It has no rule of its own (it acts wherever that loop runs), so it is not recorded
  (`LOSAT_X_REACH`; class `always` since #2294).
- `LOSAT_X_MBFILL=1` (BLASTN megablast and blastn, the one-thread fill of `build_mb_lookup`: the contiguous megablast
  table and the two-stage blastn table; speed; in the strict set from the pull request that added it, 2026-10-23; `=0`
  runs the queued loop `x_fill_mb_queued`) reads the words of the fill run by run
  (`blastn/x_mb_fill.rs`, argument in its header): the first `lut_word_length - 1` bases of each run of unambiguous bases
  build the code, every later base of the run ends a word, and the words are NCBI's words in NCBI's order; each update
  (`blast_nalookup.c:1081-1091`, the same statements) is applied 64 words after a prefetch of its cell (the queued loop's
  `Delay` queue was 16 deep). The loop over a run is a function of its own, so the tables and the queue stay in
  registers; the indexes are checked once per build instead of per word, and the presence bit comes from a table, so the
  shift by `pv_array_bts` keeps `cl` (x86-64 without BMI2). Where: a
  table built off a pool of two threads or more (PAIRPAR's pool fill takes the others), without database word counts
  (`limit_lookup`, which the command line does not offer). wasm32 has no prefetch instruction, so there the queue is a
  batch (since 2026-10-24, perf/mb-fill-wasm): 64 words are collected, their cells read in one loop (the cache misses
  overlap), then the words applied in order, as the queued loop's `Batch` queue does; aarch64 took that batch from
  2026-12-29 on and takes the prefetch since perf/spd-arm-hints (Linux arm64, one core, wall against dev 0c0bd23bd4 with
  every hint of that change, the same reports: megablast of Sakai x EDL933 x0.87-0.89 on Neoverse N2, x0.87 on V3;
  dc-megablast x0.79-0.85 and x0.80; blastn x0.71-0.75 and x0.89).
  R10 (line R, megablast Sakai x MG1655 at one thread): the queued loop spent 0.190 s, about 87 instructions
  and 42 cycles a word, on 10.9 M words (NCBI 45.5 cycles); the loop shape of R10's probe (a closure and a
  queue 32 deep) gained 11 ms, and a branch-free update of the presence bit and helper counter lost here as in R10
  (megablast of the cDNAs below x1.004: about 21 more instructions a word for few saved misses).
  Measured 2026-10-23 on the workstation (node 1, one pinned core, HT sibling idle, warmed 3 s; 5 rounds, the arm order
  reversed every other round; `perf stat` cycles against the binary before, `dev` ceaef53e; outputs and max RSS
  identical in every arm): megablast of Sakai against MG1655 x0.906 (0.683 -> 0.623 s; the fill 0.189 -> 0.131 s under
  `LOSAT_TIMING`, 9 % fewer instructions), of 31,168 D. melanogaster cDNAs against dmel_dna_3M x0.874 (5.73 -> 5.06 s,
  37 table builds), of Sakai with every 20th letter N (runs of 19 letters, 8 words a run) x0.907, blastn of the cDNAs
  against MG1655 x0.985 (91 two-stage builds); megablast of Sakai at 8 threads (pool fill) x1.001. `=0` x0.976-0.999
  of the binary before (0.2-2.4 % fewer instructions: the queued loop sits behind the dispatch now).
  Measured on wasm32 2026-10-24 (the serial WASI command in Node 26.8.2, every arm's module in one process, a fresh
  instance per search, 8 rounds, the arm order rotating; `LOSAT_TIMING`; against `dev` b1f09848; outputs identical):
  on the workstation (node 0, two pinned cores, HT siblings idle) megablast of Sakai against MG1655 x0.957 (1.403 ->
  1.340 s; the fill 0.237 -> 0.182 s), of the 31,168 cDNAs against dmel_dna_3M x0.891 (8.37 -> 7.46 s; the fill 3.15
  -> 2.22 s), of Sakai with every 20th letter N x0.924, of 21,994 150-letter pieces of Sakai against MG1655 x0.975;
  `=0` x0.987-0.994. On this WSL i9 (a client CPU, loaded) the fill of the same loop read x0.74-0.84 of the queued
  loop's in every case. Applying each word at once, or batching only the first 64 words of a run, was faster on the
  workstation for long runs (the cDNAs x0.82) but slower than the queued loop on the i9 (short runs x1.24, Sakai x1.07),
  so wasm32 takes the batch. The machine code of the x86_64 loops is unchanged.
- `LOSAT_X_MBLUTKEEP=1` (BLASTN megablast, blastn and dc-megablast: the array of one element per cell of a batch's
  lookup table, the contiguous megablast table's `hashtable` of `build_mb_lookup` and since perf/bn-keep-cells a CSR
  table's `offsets` and a one-template discontiguous table's chain heads; in the strict set since 2026-10-19
  (perf/mb-lut-keep, evidence at the end of this entry): on unless it is `0`)
  the batch loop keeps the table's `hashtable` from one query batch to the next
  (`blastn/x_mb_lut_keep.rs`). NCBI allocates each batch's table zeroed (`calloc`, `blast_nalookup.c:1262`) and frees it
  with the batch (`sfree`, `:1376`); a 4^12-cell table is 64 MiB, which glibc maps per batch and unmaps at the batch's
  end, so each batch faulted the table's pages in again (or in the prefault round of `LOSAT_X_MBLUTPREFAULT`) and each
  free unmapped them and flushed their TLB entries on every CPU of the search. With the switch the loop holds the
  longest table built so far, and every next build takes its table through the keep: it writes 0 to its own cells, the
  start of the kept table (on the search pool when the build runs on a pool of two threads or more), and uses them as
  its table, and a longer build frees the kept one first and allocates its table zeroed (`calloc`, as the loop's first
  build does), which the keep takes back: the keep's growth,
  with no copy (no kept value is read again: every cell of a build's table is 0 before its fill). NCBI's
  `CBatchSizeMixer` alternates full batches with small probe batches (megablast of 31,168 cDNAs: 18 tables of 4^12
  cells, 19 of 4^8 or 4^11), so a probe batch's table is the start of the kept one, and no build allocates a second
  table beside it. A probe batch zeroes its own cells only and the rest of a full batch's cells wait for the next build that uses them
  (megablast of 1,775 cDNAs builds tables of 4^11, 4^8 and 4^12 cells; zeroing the whole 4^11 start for the 4^8 build
  cost 1.7 % of the run at one thread). The prefault round does not run on a kept table (its pages are mapped; the round
  writes zeros over zeros): the zeroing writes every cell of the build, also those past the start that builds wrote,
  which a packed CSR of `LOSAT_X_BNCSRPACK` leaves unwritten (a fill that read such a page first mapped the zero page
  and copied it on its write, one TLB flush of every CPU of the search per page). The fill finds every cell of its
  table at 0, as in a fresh one, and every reader takes cells below the table's size, so every array and every report
  is what it is without the switch; `next_pos`, `pv_array` and the counters are allocated as before. Where: only the
  batch loop of `run_in_pool`, for the batches it searches itself and the query chunks of a split batch. Not the
  discontiguous tables of two templates, the PAIRPAR sub-lookups or the tests. It has no rule of its own (every build of
  the loop goes through the keep, a longer one by the growth above), so it is not recorded (`LOSAT_X_REACH`; class
  `always` since #2294).
  Memory: between batches the loop holds the longest table instead of freeing it; a probe batch's peak with it stays
  below the full batch's. Since perf/bn-keep-cells the keep also serves the tables that have no `hashtable`: a build
  laid out as CSR (`LOSAT_X_BNCSR`, `LOSAT_X_DCCSR`) builds its `offsets` (one element per cell and one or two more) in
  the kept table (`Keep::take_buffer`; the build writes 0 to every element it uses before counting into it) and gives
  it back when the batch drops the CSR, where it freed the kept table before; a one-template discontiguous table takes
  its chain heads from the keep as the megablast table does. These arrays depend on the table's cells only (4^11 or
  4^12), so one kept table serves the CSR builds of `CBatchSizeMixer`'s full batches and the chain builds of its probe
  batches (dc-megablast of 31,168 cDNAs: 18 CSR and 19 chain builds of 4^11 cells); a fresh table has two elements more
  than its cells for a later CSR. Why: glibc raises its mmap threshold to the size of a mapped block it frees (up to
  32 MiB); a 16 MiB array freed after each batch put it up after the first batch, the heap then took the batches' other
  buffers and the free space in its arena stayed resident (the dc-megablast above at one thread: anonymous RSS 84-92
  MiB depending on the build, against 80.8 for the memory floor of plan v4 line MF). With `LOSAT_TIMING` `[TIMING]
  x_mb_lut_keep: kept= fresh= csr= zero=` gives the loop's builds of a `hashtable` or chain heads on the kept table, its
  builds (of either layout) on a fresh one (none kept, or the kept one too short, freed first), its CSR builds on the
  kept table and the time spent zeroing (also in `x_mb_lookup_split`'s `alloc=`). The keep holds room, not values (since
  2026-12-29, perf/spd-wasm-mbcsr): the first build of a packed head (`LOSAT_X_BNCSRPACK`) gets room for a whole table
  that nothing has written, where it got a zeroed table before; glibc maps such zeros, but WebAssembly's allocator writes
  them (16 MiB at 4^11 cells; it would be 64 at 4^12, which WebAssembly packs since the same change).
  Evidence. Premise probe (v4-D `results/d10d2_probe1_summary.md`, workstation node 1, `LOSAT_X_QBATCHPAR=0`): megablast
  of 31,168 D. melanogaster
  cDNAs against 3 Mb of chromosome 2L at 16 threads spent 0.141 s unmapping the batches' tables at their ends (serial,
  outside `[TIMING] total`) and 0.060 s in prefault rounds; keeping the table took 0.038 s of zeroing instead, with
  instructions:u -0.4 %, system time 2.24 -> 1.30 s, page faults 558K -> 268K and TLB shootdowns 152K -> 53K. Speed
  (workstation node 1, windows v4d9-w2 and v4d9-w3 against dev 80405895 and 9bc7c3cb, `results/d10d2_w2_summary.md` and
  `d10d2_w3_summary.md`, medians of rounds in alternating order on warmed CPUs): in the batch loop
  (`LOSAT_X_QBATCHPAR=0`, against dev's loop) megablast of 100-250 kb E. coli pieces against LC738868 took 0.84-0.85 of
  the time at 8-32 threads and 0.80-0.82 at one thread, megablast of the 31,168 cDNAs 0.85-0.88 at 8-32 threads and
  0.90-0.91 at one, blastn and dc-megablast of cDNAs 0.97-1.02; by default (`LOSAT_X_QBATCHPAR`'s slots, removed on
  2026-10-28, which the switch left alone, at 8-32 threads) 0.97-1.02; megablast of 1,775 cDNAs (the loop by default) 1.00 at one thread and
  1.02-1.03 at 8 and 16 threads, within the rounds' spread (0.97-1.09) with the same page faults, TLB shootdowns, user
  and system time as dev. Max RSS: the same (the 31,168 cDNAs in the loop 236 MiB against 249). Evidence of
  perf/bn-keep-cells (CSR `offsets` and discontiguous chain heads; workstation, 2026-10-27, against dev c780af86, plan
  v4 line D sessions 20-22; the cDNAs against the first 3 Mb of chromosome 2L `-subject`, one sha per cell): one thread
  on a node-0 core, 6 rounds in rotated order, median of the per-round ratios: dc-megablast of the 31,168 cDNAs peak
  `RssAnon` 91.0 -> 79.4 MiB (the floor 80.8), time x0.997 (0.958-1.026), minor faults 192 K -> 183 K; blastn of them
  62.1 -> 60.2 MiB, x1.003 (0.977-1.028), system time 0.41 -> 0.55 s and minor faults 146 K -> 231 K: glibc's threshold
  now stops at 7.7 MB (a batch's CSR positions, freed once), its trim threshold at twice that, and the batches' scratch
  freed at the top of the heap (the CSR positions, hit vectors, interval trees, sort buffers) goes back to the system
  17 times and faults in again (`brk` 52 -> 188 calls); blastn of 5,000 cDNAs 54.5 -> 57.9 MiB (dev's own builds
  52-60), x0.985; megablast of the 31,168 cDNAs and of E. coli Sakai against MG1655 unchanged (130.6 and 100.0 MiB,
  x1.002 and x1.001). At 16 and 32 threads (node 1, 6 rounds): with `-subject` QBATCHPAR's slots (removed on 2026-10-28) ran and the keep did
  not act (dc-megablast, blastn and megablast of the 31,168 cDNAs, blastn of 5,000: x1.001-1.023, cycles x1.001-1.002,
  the same peaks); with `-db` the loop keeps (dc-megablast of the 31,168 cDNAs at 16 threads `RssAnon` 138 -> 131 MiB,
  x0.993; blastn of 5,000 88 -> 87, x0.994).
- `LOSAT_X_CSRQSKEEP=1` (BLASTN dc-megablast, where a one-template lookup table laid out as CSR (`LOSAT_X_DCCSR`)
  takes its `offsets` through the batch loop's keep (`LOSAT_X_MBLUTKEEP`); in the strict set from the pull request that
  added it, #1554, 2026-11-24: `LOSAT_X_CSRQSKEEP=0` turns it off) keeps the CSR's second array, `qs` (one element per word of
  the batch's table), in the keep with the kept table (`blastn/x_mb_lut_keep.rs`, argument in its header). NCBI
  allocates each batch's chains (`next_pos`, `blast_nalookup.c:685` and `:979`), which `qs` stands for, and frees them
  with the table (`:1377`); a CSR build allocated `qs` per batch and the batch freed it with the CSR. For the
  dc-megablast of 31,168 D. melanogaster cDNAs a full batch's `qs` is 37 MB, above glibc's largest mmap threshold (32
  MiB), so each build mapped it, faulted its pages in during the place pass (at one thread 91 % of the search's page
  faults were in `x_dc_csr::build`) and unmapped it at the batch's end. Now a discontiguous CSR whose `offsets` goes back
  to the keep gives its `qs` back too when it is dropped (`x_dc_csr::Csr::x_kept_with_qs`; the keep holds the one with
  the most room, one with less is freed with its CSR), and the next such build takes it, emptied, where it allocated
  `qs` before (`x_mb_lut_keep::qs_buffer`, one form since #2294, in `x_dc_csr::build`, `x_disc_lookup_par::csr_on_pool`
  and `csr_on_pool_steps`); a kept `qs` with less room than the build's is freed first and the build allocates its own
  (the keep's growth, as `Keep::take_buffer` does with a table too short: the build writes every element it uses, so
  nothing is copied). The query chunks of a split batch build their tables through the
  keep as batches do, so a chunk's CSR takes the `qs` of the chunk before, also in a search of one batch that NCBI
  splits (about 10 Mb of query or more at dc-megablast's chunks of 5,000,000 letters, or a smaller `CHUNK_SIZE`). No
  build follows the loop's last tables, so once they are built (`search_query_batch`, where
  `BatchStage::x_last_tables`: the last batch, or the last query chunk of a split last batch) the keep frees the `qs`
  it holds and takes none back (`Keep::close_qs`): a last CSR, which took the kept `qs`, frees its `qs` with its table,
  where and when it did before the switch, and a last table of chains is scanned without the kept `qs`; a search of
  one batch that is not split runs as before the switch. A run that stops at a batch closes the keep before it writes
  the reports of the batches before (`run_in_pool`). The switch has no rule
  of its own (`docs/decisions/SWITCH_APPROVALS.md` class (ii)): it runs wherever a CSR of `LOSAT_X_DCCSR` takes its
  `offsets` through the keep. The contiguous CSR builds (`LOSAT_X_BNCSR`: `x_bn_csr`, `x_mb_lookup_once`) keep their own `qs`
  (`Csr::x_kept`): their CSR tables have 4^11 cells or fewer (at 4^12 only `LOSAT_X_MBCSR`'s side beside a large
  subject) while megablast's full batches have 4^12, so in a loop the CSR batches are the small ones, and a kept `qs`
  (4 MiB for a packed head of 4^11 cells) idled through the full batches' scans, where the peak is, while a `qs` that
  small comes back from glibc's heap without faults anyway. Measured with them (2026-11-23, line FD, workstation node
  1, dev 5541322b2 against its merge 141e00ebc, the cDNAs above against 3 Mb of the D. melanogaster genome,
  `-subject`): megablast at 16 threads 0.757 s against 0.748 s with VmHWM +2.90 % (137,004 against 133,146 KiB; `=0`
  +0.10 %), at one thread 3.935 s against 3.916 s with max RSS +2.5 %; blastn at 16 threads 4.718 s against 4.651 s
  (VmHWM -1.6 %), so no gain for more memory. The discontiguous CSR batches are the full ones (`LOSAT_X_DCCSR`'s size
  rule) and the probe batches chains, so the kept `qs` goes from one full batch to the next (numbers below).
  Every discontiguous build writes each element of `qs` that it uses before it reads one (its place pass writes each
  place `0 .. words` once), so a kept `qs` is not zeroed and the CSR is the fresh build's: every array and every report
  is what it is without the switch. Memory: no build allocates a `qs` beside the kept one; between a CSR's drop and the
  next CSR build the loop holds the `qs` it freed there before (through a batch's traceback, as the kept table, through
  the chain builds and scans of `CBatchSizeMixer`'s probe batches, and through the next batch's set-up and table build;
  in the loop's last batch a CSR build takes it and a build of chains is followed by `Keep::close_qs`, so the last scan
  and traceback run without it), and a smaller batch's CSR uses the largest kept `qs` (the resident pages that earlier
  builds wrote). `[TIMING] x_mb_lut_keep: ... qs_kept= qs_fresh= qs_idle= qs_last=` counts the discontiguous CSR
  builds through the keep that took the kept `qs`, those that allocated theirs (none kept, or too small), the kept `qs`
  that `Keep::close_qs` freed (the last tables are chains, or the run stopped at a batch) and the CSRs that freed their
  own `qs` because the keep was closed before they were dropped (the last CSR); all four are 0 with `=0`. The unit tests
  of `x_mb_lut_keep_tests.rs` (a kept `qs` taken, one too small freed, `close_qs`, a release that leaves the `qs` to
  the close, `=0`), `csrs_through_the_keep_share_its_qs` and
  `a_csr_kept_without_its_qs_frees_it` (`x_dc_csr_tests.rs`), and each discontiguous CSR build's test on a kept `qs` of
  stale values with exactly the room the fresh build allocated and with one element less
  (`x_dc_csr::x_assert_same_on_a_kept_qs`: the same arrays, the kept buffer taken or freed) check it, and
  `LOSAT/tests/blastn_csr_qs_keep.rs` compares the reports and the standard error (but its `[TIMING]` lines) with
  `=0`'s for dc-megablast (a last batch laid out as CSR, and a last batch of chains) and megablast (the reference side:
  no `qs` kept) of several query batches at 1 and 4 threads (the pool's build at 4) and checks the counters. A probe of line FD (commit e79ea6298, one process-wide `qs` instead of the keep's;
  workstation node 1, the cDNAs above against 3 Mb, `-subject`, outfmt 6) took 1.251 s against 1.319 s at 16 threads
  (x0.948, cycles equal) and x0.983 at one, max RSS +0.4 % and -0.06 %.
  Evidence (2026-11-24, line FD, workstation node 1, 16 cores, memory bound to the node; dev 9be4c0c5f, its merge
  7ed7a66d1 and the merge with `=0` in one run, rotated, medians; reports identical in every arm): dc-megablast of the
  31,168 cDNAs against 3 Mb of the D. melanogaster genome (`-subject`, outfmt 6) at 16 threads 1.216 s against 1.285 s
  (x0.946; VmHWM sampled every 2 ms over 8 rounds 120,170 against 119,592 KiB, +0.48 %), at 8 threads 2.085 s against
  2.167 s (x0.962, VmHWM +0.29 %), at one thread 12.801 s against 12.978 s (x0.986); 5,000 of the cDNAs at 16 threads
  0.246 s against 0.256 s (x0.961, VmHWM +0.58 %); MG1655 against AP027131 (no CSR batch loop) x0.993 at 16 threads
  (VmHWM -0.37 %) and x0.987 at one; blastn and megablast of the 31,168 cDNAs (contiguous builds, dev's code) x0.997
  and x1.007 at 16 threads, x0.995 and x0.997 at one, blastn's VmHWM -0.52 %, megablast's peak about 133 or 160 MB per
  run in every arm. `=0` stays within the runs' range of dev in every case.
- `LOSAT_X_BNHITGROUP=1` (BLASTN, speed, every task, `-subject` and `-db`; in the strict set from the pull request that
  added it (feature/manyq-reads): on unless it is `0`) the preliminary stage's collector (`blastn/blast_engine/run.rs`
  `PrelimHitCollector::x_add_grouped`) keeps one list per query, made at the first subject with an HSP, and visits only
  the queries of a subject's HSPs. `=0` runs `add_per_query`, which made those lists anew for every subject with an HSP
  and visited them all, as NCBI's `hsp_list_array` (`hspfilter_collector.c:105-153`): a 24-byte cell and a visit per
  query x subject, on the thread that takes the subjects in OID order. With reads against a database of many subjects
  (1e6 x 150 nt x 16S, 28,036 subjects, about 33,000 queries per batch) that was 53 % of the cycles at 8 threads and held
  the search's wall time. A query's hit list does not read another's and the HSPs of a query keep their order, so that the
  lists are the same (lib test `grouped_hit_lists_equal_the_lists_per_query`; `tests/blastn_hit_group.rs` compares reports
  with `=0`: `-subject` and `-db`, 1 and 4 threads, blastn-short and megablast).
  Evidence 2026-10-30 (workstation; dev 5ce40a9e0 / 13f17367e / that head with `=0` in one window, sampled VmHWM, one sha
  per case): megablast of ENA DRR1003646 reads against 16S `-db` at 16 threads, 1e6 reads 37.47 -> 5.34 s (x0.146; NCBI
  12.76 s in the same window) with VmHWM x0.9997 (537.8 -> 536.4 MiB; NCBI 5,132), 1e5 x0.174 and x1.008, 1e4 x0.520 and
  x0.999; at one thread 1e6 x0.466, instructions:u x0.359. No gain and no loss where a batch holds few queries per subject:
  QIIME-form amplicons 1e5 at 16 threads x0.996 (518.7 -> 516.6 s, one pair), VmHWM x0.9995; cDNAs against 3 Mb
  (blastn, megablast, dc-megablast, `-subject`) and one query against a genome at one thread instructions:u x0.99997-1.00003.
  The one control with a VmHWM above dev past 0.5 %: 5,000 cDNAs, blastn at 16 threads x1.010 (`=0` x1.007, the binary's placement);
  16 pairs with `MALLOC_MMAP_THRESHOLD_=131072` x0.9997.
  From the pull request of perf/paud-d1b-qvola1 on, it also covers the final hit lists:
  `update_hitlists_with_subject_hits` puts a subject's final HSPs (one list of every query, `SubjectHits::Mixed`) in
  lists for the queries of its HSPs alone (`x_update_grouped`). Both sites split a subject's hits with one owner,
  `XQuerySlots::split`, on the batch's scratch (the collector's, and the one that `traceback_pass` keeps): O(h + t) for
  h HSPs over t queries. NCBI's traceback likewise puts a subject's lists into the hit lists one list at a time, a list
  per query of the subject (`blast_traceback.c:1632-1708`). `=0` runs `update_per_query`, LOSAT's former split of the
  joined list: a count and a list per query of the batch, each visited, for every listed subject with a final HSP, on
  the thread that adds them (1e6 reads x 16S `-db` at 16 threads: 36,577 listed subjects x about 33,000 queries). Each
  query's list holds the same HSPs in the same order with the same reservation; the queries are visited in the order of
  their first HSP, which changes no list, as a query's hit list takes its own HSP lists alone (lib test
  `hit_lists_of_a_subject_s_queries_equal_the_lists_per_query` compares every field of the hit lists).
  `=0` reverts both sites, the collector and the final hit lists: from that pull request on, no setting runs the path of
  the dev before it (the collector grouped, the final hit lists per query).
  Evidence 2026-12-26 (workstation, 16 threads, A/B qvab5: dev 0589cb9b55 against the branch at aa28755d96, medians of
  3 rounds, one sha per case): megablast of 1e6 150 nt reads against 16S `-db` (`16s_all`) 8.95 -> 5.02 s (x0.561)
  with max RSS 382.2 -> 368.7 MiB, `=0` 32.68 s; 1e7 reads (one round) 86.2 -> 47.9 s (x0.556) with max RSS 827.8 ->
  849.7 MiB.
  The switch graduates no earlier than this site's own lifetime: 7 days on `dev` after that pull request merges, and
  two full-set platform-checks runs after it reaches `main` (AGENTS.md, Speed-up switches, Lifetime).
- `LOSAT_X_BNHLGROW=1` (BLASTN, memory, every task, `-subject` and `-db`; in the strict set from the pull request that
  added it (perf/bn-hl-grow): on unless it is `0`) a hit list's array (`blastn/hsp.rs` `HitList`, the preliminary
  stage's lists per query and the final ones) is no longer reserved to NCBI's array size when a list comes
  (`kStartValue` = 100 lists, then doubled, `blast_hits.c:3219-3240`): it doubles from 4 as lists come and never holds
  more room than that size (`HitList::x_room_for_one`, `reserve_exact`). NCBI's array holds pointers (800 bytes for
  100), LOSAT's holds the lists themselves (40 bytes each), so a search of many short queries with few subjects each
  kept about 4 KB per query and per hit list (blastn-short of 30,000 reads: 114 MiB at one thread; v4-MF's arm
  MF_HLCAP). `hsplist_current`, the number `Blast_HitListUpdate` compares with the count, is NCBI's as before; only
  the capacity changes, and nothing but `push` reads it, so reports do not change (lib test
  `hit_list_array_grows_as_lists_come_within_ncbi_array_size`; `tests/blastn_hl_grow.rs` compares reports with `=0`:
  `-subject` and `-db`, 1 and 4 threads, lists past 100 subjects and lists cut by `-max_target_seqs 50`). An array
  that its owner fills without `update` is left to `push`, as before. Evidence 2026-10-26 (v4-D12 s15, workstation,
  head bfbc83c6 on dev ce281c9a; 30,000 reads of 24 letters against dmel_dna_3M, `-task blastn-short -evalue 0.001`,
  every report identical and the same as NCBI's): peak RssAnon, MiB, switch / `=0`: one thread (node 0, 2 runs) 99.2,
  99.4 / 185.4, 187.3 (NCBI 328.7); max RSS (largest VmHWM sample, node 1, 3 runs, median) `-subject` 16 threads 198.8
  / 304.6, 32 threads 334.4 / 436.8, 48 threads 433.5 / 536.4 (NCBI `-subject` 389.3, one thread: NCBI does not thread
  a subject search); `-db` (2 runs) 32 threads 296.6, 301.3 / 408.9, 391.5 (NCBI 444.3), 48 threads 396.4, 397.0 /
  493.4, 502.0 (NCBI 493.7). Time: one thread, `perf stat` `:u` against `=0`, 4 rounds rotated with an A/A arm (`=0`
  again): instructions x0.99998, cycles x0.9993 (0.986-1.012) where the A/A arm read x0.9970 (0.984-1.010), minor
  faults 94.1k -> 40.6k, system time 0.15 -> 0.07 s; 16 threads (node 1, CPUs warmed 3 s before each run), 20 pairs in
  alternating order: wall x0.961 (median; geometric mean x0.962; 20 of 20 pairs below 1), minor faults 115k -> 60k.
- BNLUTDROP (graduated 2026-10-27, in the set since 2026-10-24 (perf/mb-lut-drop, evidence at the end of this
  entry); no variable; always on) (BLASTN, every task, `-subject` and `-db`) a query batch drops its lookup tables
  when its preliminary stage ends, before its traceback (`blastn/blast_engine/x_lut_drop.rs`), where NCBI's traceback
  stage drops its table (`m_LookupTable.Reset(NULL)`, `traceback_stage.cpp:208-211`); before it graduated the tables
  lived until the batch returned. The traceback reads the HSPs that the preliminary stage kept and does not scan, and the
  tables are passed to `search_subject` by the preliminary stage's calls only (`None` in the traceback's), so the
  compiler shows that no traceback reads them; the values taken from them before the scan (the offset array size, the
  shape of the subject search) are plain numbers. A `LOSAT_X_MBLUTKEEP` table goes back to the batch loop's keep when
  the tables drop, as at the batch's end before (zeroed and taken by the next build as before); what the traceback no
  longer holds is the rest: the chains (`next_pos`, 4 bytes a position of both strands), the PV array, and every table
  that is not kept (the discontiguous tables). A batch split into query
  chunks has no table of its own (its chunks drop theirs when their calls return after their preliminary stage). With
  `LOSAT_TIMING` `[TIMING] x_bn_lut_drop: batches=` gives the number of batches that dropped their tables before their
  traceback. Evidence (workstation node 1, 16 cores with their HT siblings idle, membind 1, cores warmed 3 s before each run; dev
  a1fb63f9 against 82176dc4, 4-6 pairs in alternating order; outputs identical; peak `RssAnon` and max RSS = max(`%M`, a
  10 ms `VmHWM` sample)): megablast of E. coli Sakai against MG1655 `-subject` 135.7 -> 131.3 MiB at one thread and
  142.5 -> 136.7 at 16, `-db` 135.0 -> 130.6 and 142.6 -> 133.7 (the peak moves from the traceback to the scan; NCBI's
  anonymous memory 155.3 and 133.9, plan v4 line MF); megablast of 31,168 D. melanogaster cDNAs against dmel_dna_3M (37
  batches) at 16 threads 579.2 -> 552.1, blastn of the cDNAs 741.2 -> 705.7 and dc-megablast 392.4 -> 390.9 (16 threads,
  `LOSAT_X_QBATCHPAR`'s slots, removed on 2026-10-28, whose tables were not kept). One case reads higher: the cDNAs' megablast at one thread
  217.5 -> 219.7 (the batch loop with the keep). It is glibc's dynamic mmap threshold (freeing a mapped block of up to 32
  MiB raises it): the chains of a batch are freed before its traceback instead of after, so the threshold rises one
  traceback earlier and that traceback's medium buffers stay in the heap; with the threshold fixed
  (`MALLOC_MMAP_THRESHOLD_=131072`) the run reads 217.2 -> 217.0, and `LOSAT_X_BNLUTDROP=0` reads 217.5 as dev. Time:
  wall x0.997-1.001, cycles:u x0.991-1.000 and instructions:u x0.999-1.000 in every case.
- `LOSAT_X_BNQPACK=1` (BLASTN, every task, `-subject` and `-db`; in the strict set since 2026-10-25
  (perf/mb-query-pack, evidence at the end of this entry): on unless it is `0`) the query records read before the
  search go into a store that the batch loop takes each batch out of (`blastn/blast_engine/x_query_drop.rs`,
  `x_query_stream::Queries::Taken`), their letters packed as the reader reads them (`sequence/packed_letters.rs`: 2-bit
  codes, the runs of other bytes, the lowercase mask as intervals), made again when the loop takes the batch and
  dropped once the batch has encoded them and its query chunks have cut theirs (`record.sequence = Vec::new()`, as
  `LOSAT_X_BNSTORE` does with the subjects'); with `=0` there is no store: every record keeps its letters until the
  search ends. Since 2026-11-01 (line SF S3, family bn-query-read) this one switch holds what two did: `LOSAT_X_BNQDROP`
  (the store and the drop; in the strict set from 2026-10-25) and this switch (the packing, only for a query file of at
  least two of the task's largest batches and not for standard input); below two batches packing reads the same time
  with less memory, so small files and `-query -` are packed too. Evidence of the fold (workstation, 2026-11-01; dev
  afe173946 against the fold, 8 pairs in alternating order at one thread on node 0 and at 16 on node 1, max RSS = 2 ms
  `VmHWM`; outputs identical in every arm and equal to NCBI's `-num_threads 1`): of the files packed now, megablast of
  9.5 MB of cDNAs max RSS x0.955 at one thread (x0.979 at 16), 20 MB of them from standard input x0.922 (x0.926),
  dc-megablast of 4 and 9.5 MB x0.976 and x0.949 (x0.989, x0.954), blastn of 1 and 1.9 MB x0.988 and x0.967 (x0.991,
  x1.008), one record (E. coli Sakai) and 100 queries against 16S x0.999-1.001 (x1.001, x1.022: 70-76 MiB in every arm
  at 16 threads, the store of those queries is 0.15 MB); time x0.994-1.004 at one thread and x0.981-1.018 at 16; user
  instructions at one thread x1.0003-1.0054 (after the merge of dev 803b3c23e). Earlier evidence of the drop alone
  (perf/mb-query-letters, 2026-10-25): megablast of E. coli Sakai against MG1655 `RssAnon` 131.6 -> 126.4 MiB at one
  thread and 135.2 -> 129.9 at 16, 31,168 cDNAs at one thread 219.7 -> 215.3 MiB, time x0.98-1.00, outputs identical.
  The rule (class conditional, `x_reach!("LOSAT_X_BNQPACK", store_rule_acts)` recorded in `search_cli`): every output
  format shows no query letter (`BlastnOutputFormat::reads_query_letters`: outfmt 6, 7, 8, 9, 12 and SAM without `SQ`,
  whose `SQ` without `SR` line RG item X7-1 compares with a query that NCBI finds for the subject, 2026-11-28; a custom
  tabular report without the alignment rows), no `-query_loc`, no caller takes the hits' records, and the
  records are read before the search (`LOSAT_X_QSTREAM` not acting; not `run_local`, whose caller holds its records);
  the formats that show a query's letters and `-query_loc` keep the records whole. A batch split into query chunks cuts
  them from the records' letters, so it drops them after its chunks, before its traceback. The records keep their IDs,
  titles and messages, and every length read later comes from the lengths taken before (`query_lengths` in the
  traceback, the searched lengths for an invalid query's message and the Seq-aligns). With `LOSAT_TIMING`
  `[TIMING] x_bn_q_drop: batches= records= letters=` gives the batches, records and letters dropped. The packing: NCBI
  reads its batches one at a time (`GetNextSeqBatch`); LOSAT reads all records first (it needs every length before
  the first batch), so their letters, touched while the file was read, stayed with the process to the end of the
  search: dropping each batch's letters after its encoding (the drop) freed pages the heap kept for later
  allocations. Memory only; no NCBI counterpart. The reader packs each nucleotide record in place of the copy of its
  buffer (`FastaInputSource::x_pack_letters`; `U` read as `T` first, the mask kept as intervals), so no record's
  letters are held after its reading; a record keeps its letters where the store and its place in the list would take
  no fewer heap bytes than they do (a short record, many other runs; glibc's chunk sizes), and records with gap lines
  or of proteins are never packed. The batch loop makes a batch's letters again when it takes the batch
  (`Store::take`, by the search pool's threads with two threads or more), before any reader of them (WindowMasker,
  DUST, the encoding): the letters are the reader's, byte for byte. Packing reads 32 letters at a time with AVX2
  where the CPU has it (checked at run time) and 8 in a `u64` elsewhere; the letters are made 32 at a time with AVX2,
  else 4 from a table per packed byte. With `LOSAT_TIMING`
  `[TIMING] x_bn_q_pack: records= letters= bytes= unpack_s=` gives the records packed, their letters, the bytes held
  for them and the time spent making their letters again. `[TIMING] x_bn_q_find_kept: records= letters=` gives the
  records that a run with `-subject` records found as queries (line RG-XT item X7-6) keeps of the batches taken out of
  the store for a later batch's finds (those whose ids the scope relates to a `-subject` record), and their letters.
  Evidence (workstation, outputs identical; peak `RssAnon` of
  a 10 ms sample, max RSS = max(%M, VmHWM)): megablast of 31,168 D. melanogaster cDNAs (89.3 Mb, 37 batches) against
  3 Mb, `-subject` at one thread (node 0 core 28 with its sibling idle, 8 pairs against dev 83b9673b, alternating
  order, load 9-11): `RssAnon` 215.3 -> 156.7 MiB, max RSS 221.9 -> 163.5, wall x0.997 (7 of 8 faster), `cycles:u`
  x1.002, `instructions:u` x1.005, minor faults -15.0k (the reading takes 0.152 s against 0.163); again after the
  review's change (records that save no heap bytes keep their letters), under a load of 93-106: 215.3 -> 156.2 MiB,
  wall x1.002 (3 of 8), `cycles:u` x1.003, `instructions:u` x1.005; `-db` at 16 threads (node 1, CPUs 32-47, 8 pairs,
  load 20): `RssAnon` 234.4 -> 175.3 MiB, max RSS 235.5 -> 177.8, wall median x1.001 (geometric mean x0.995, 4 of 8
  faster, every pair within 0.96-1.03), `instructions:u` x1.004, `cycles:u` x1.009 (the pool's threads woken to make
  each batch's letters again: 13 ms on the loop's thread at one thread); megablast of the 5.5 Mb Sakai genome (one
  batch, not packed then): `instructions:u` x1.000. The 22.3 MB of packed letters replace 89.3 MB. Before the reader
  packed in place of its copy, packing after it with `PackedNucleotide` cost x1.020 (one thread) and x1.098 (`-db`,
  16 threads) of the time (plan v4 line A10 session 19).
- `LOSAT_X_BNQSLOTS` (REMOVED on 2026-10-28 with `LOSAT_X_QBATCHPAR`, whose slots it served; see the `LOSAT_X_QBATCHPAR`
  entry below). The `LOSAT_X_BNQPACK` store (once `LOSAT_X_BNQDROP`) no longer lends a batch to anything.
- `LOSAT_X_BNQPARTS=1` (BLASTN, every task; speed and memory; in the strict set from the pull request that added it,
  2026-11-02, on unless it is `0`; acts wherever the `LOSAT_X_BNQPACK` store acts, whose rule decides its sides) holds
  the store in parts (`blastn/blast_engine/x_query_drop.rs` `Part`): each part is one buffer of its records' titles,
  reader messages and packed letters (`sequence/packed_letters.rs` `PackedLetters::append_to`, `unpack_from`; the
  letters themselves where the reader did not pack them, in their own vector from 64 KiB, moved in and out instead of
  copied) and a table of where each record ends, and the loop makes a
  batch's records again from their parts when it takes the batch, by the search pool's threads with two or more (the
  local ID from the record's position, `Query_<n>`; an ID `-parse_deflines` read and the archive's source wait beside
  the part). Each record the reader makes is dropped as soon as it is copied into its part, so its allocations are
  reused by the next record. The parts are read by the search's threads (scoped helpers before the pool exists,
  `x_query_scan_par.rs` `store_parts`) where `LOSAT_X_QSTREAM`'s first reading would be cut into parts at record
  starts (two threads or more on unix with the `parallel` feature, a regular file of `LOSAT_X_QSCANPARMIN` bytes or more,
  4 MiB, no `\r` or `>?` in it, each part read to its end), and also not where a record of a part after the first has
  a reader message (its text may name a line, counted from the part's start), a record's local ID is not its reader's
  counter's, `-parse_deflines` (its records with ids take no number of the reader's counter, and its reader adds every record to the search's scope of ids) or the archive; elsewhere the
  search's reader reads the file into parts of at most 1 MiB (`read_parts`; a part is closed before a record that
  would pass the mark). A complete part gives back the room it did not take, so the commit charge follows what is
  held where memory is not overcommitted (Windows). Before, the reader kept every record (an
  ID, a title and a packed store on the heap each, 104 bytes of record and 40 of position beside them) on the
  calling thread before the pool existed, and the end of the search freed them on one thread. Why the records are the
  same: a part's records are its reader's (the part reading of `x_query_scan_par.rs`, whose header has the argument);
  the buffer gives each record's bytes back as they were written, and the local ID a reader's counter gives its
  `n`th record is `Query_<n>` (checked for every record kept: one whose ID is not that is kept beside its part with its
  ID). No search value changes; no floating-point operation is involved. With `LOSAT_X_STATS`, `[X_STATS] BNQPARTS
  records= parts= in_parts=` (in_parts: read on the search's threads). Evidence (workstation, 2026-11-02, line SF S1
  s5, outputs identical in every run; 16 threads on node 1, 8 pairs against the dev build, medians of the pair ratios;
  one thread on node 0, peak VmHWM sampled): 1,000,000 reads of 150 letters against the 16S database (megablast,
  `-evalue 1e-5 -max_target_seqs 5`) at 16 threads 3.74 against 4.67 s (x0.800), VmHWM 347 against 538 MiB; at one
  thread 21.02 against 20.91 s (x1.005, the dev copy x1.005) and 294 against 501 MiB; 100,000 reads x0.816 at 16
  threads; 31,168 D. melanogaster cDNAs against 3 Mb at 16 threads x0.845 (`-subject`) and x0.832 (`-db`), 20 MB of
  them x0.876 (VmHWM x1.009); every pair faster at 16 threads (at most x0.929); one thread x0.987-x1.005 with VmHWM
  x0.59-x0.99. At one thread the reads case faults 2.5 times as often (sys +0.55 s, user -0.45 s): freeing the taken
  parts moves glibc's dynamic mmap and trim thresholds (fixed thresholds give dev's count). Parts of 64 KiB, which stay
  in the heap, cut the faults below dev's but took 23 MiB more for x0.995, so the parts stay at 1 MiB.
  Since 2026-11-03 megablast, as the other tasks, reads a file of twice its largest batch or more batch by batch
  (`LOSAT_X_QSTREAM`, below) where `LOSAT_X_RPTSTREAM` may write the reports batch by batch, so the megablast cases
  above take the store only where that switch does not act.
- `LOSAT_X_GREEDYROWFUSE=1` (BLASTN megablast, the distances of the non-affine greedy alignment that `x_greedy_row`
  runs: every traceback, and the score-only calls the fused loop GREEDYFUSE declines; speed; in the strict set from
  the pull request that added it, 2026-10-24; `=0` runs the three passes) runs one distance in two passes per block of
  256 diagonals instead of three, on every CPU and target (class always; x86_64 CPUs with AVX2, BMI1, BMI2 and LZCNT
  run a build of their own, and only they ran the two passes until 2026-12-31)
  (`blastn/alignment/x_greedy_row_fuse.rs`, argument in its header). Pass 1 also keeps each diagonal's eight-byte load
  offsets and whether either lies outside its sequence; the eight-byte slide test, which pass 2 ran as a vector loop
  over the block (in the AVX2 build its lanes went back and forth between vector and general registers: line F s5,
  probe P6), runs as scalar code inside the pass over the diagonals, for the surviving diagonals only. The same cells,
  state and `x_greedy_cell_slow` calls in the same order; the unit tests compare the two forms, in the plain builds
  and in the AVX2 ones, on random single distances and on whole traceback alignments. With `LOSAT_X_STATS`, once a
  greedy row ran, `[X_STATS] GREEDYROWFUSE kernel=fused|avx2|plain fused_rows=N` gives the form every row of the
  process took (`avx2`, `plain`: the three passes) and the rows of the two passes (counted only with the variable).
  Measured 2026-10-24 on the workstation against `dev` 375afb0a (outputs and max RSS identical in every arm; `perf
  stat` counts `:u`): at one thread (node 0, one pinned core, HT sibling idle, warmed 3 s; 3 rounds, the arm order
  reversed every other round; Sakai x MG1655 also 16 rounds on node 1) megablast of Sakai against MG1655 cycles
  x0.900-0.908 (pairs 0.894-0.913), instructions x0.964, wall 0.623 -> 0.567 s; of Sakai with every 100th letter N
  x0.908 (instructions x0.966); of 100 16S rRNAs against the 28,036 of `16s_all` (`-db`) x0.988 (instructions x0.995);
  of 31,168 D. melanogaster cDNAs against dmel_dna_3M equal to `=0` (instructions x0.998; greedy rows are a small part
  of that search). At 8 threads (node 1, 16 rounds) Sakai against MG1655 cycles x0.915 (0.909-0.918), wall 0.282 ->
  0.274 s; at 16 threads cycles x0.920 (0.907-0.941), wall 0.259 -> 0.252 s. `=0` read x1.000-1.009 of `dev` (cycles;
  instructions x1.001-1.002: the dispatcher). Kernel, AVX2 build (P6 on 7e73ec9c): 17.5 -> 12.3 cycles per cell of the
  band. Measured 2026-12-31 on GitHub's arm64 Linux runners against `dev` 191f0dc702 (one core, 20 rounds, outputs
  identical, max RSS x0.98-1.00): megablast of Sakai against EDL933 cycles x0.923-0.936 on Neoverse-N2 and x0.958 on
  V3 (wall x0.937-0.950, x0.969; instructions x0.929), with `-outfmt 0` x0.942-0.950 and x0.961; AP027131 against
  AP027133 x0.982-0.989; a 50 kb query against the fly genome, which runs no greedy row, x0.997-1.004; `=0`
  x0.991-1.008. Wall against `=0`, Sakai against MG1655 and against EDL933 with `-outfmt 0`: WebAssembly in Node 24
  x0.941-0.945 and x0.945-0.953, an x86-64 build whose greedy rows take no AVX2 path (its other kernels do)
  x0.913-0.914 and x0.933-0.956.
- `LOSAT_X_DISCLUTPAR=1` (BLASTN `-task dc-megablast`, and megablast given `-template_type`,
  `-template_length` and `-word_size` 11 or 12; `-subject` and `-db`; in the strict set since 2026-10-17,
  default ON: `LOSAT_X_DISCLUTPAR=0` turns it off; evidence below, "Default ON") the
  discontiguous megablast lookup tables
  (`lookup.rs` `build_disc_mb_lookup`, NCBI `s_FillDiscMBTable`: `hashtable`, `next_pos` and the counters
  of the longest chain, and with two templates `hashtable2`, `next_pos2` and their counters, both
  templates sharing one presence vector) are filled by the threads of the search pool
  (`blastn/x_disc_lookup_par.rs`). The words are read in chunks of 524,288 positions, each in three
  phases on the pool: (A) the chunk's positions are cut into one span per thread, and each thread
  reads the words of its span with the loop's statements (entering a range up to `template_length - 1`
  positions early, so the words and their template indices are the loop's) and sorts them into
  buckets by the owner of their cell (blocks of `2^max(11, pv_array_bts)` cells dealt round robin, the
  plan of PAIRPAR's megablast table); (B) each owner applies the loop's update to the words of
  its cells span by span, so each cell gets its words in the original order, and keeps each word's
  previous head; (C) each thread writes `next_pos` (and `next_pos2`) of the words of its span from the
  kept heads. Each presence-vector word is written by one owner (a presence bit is only ever set);
  each owner counts the chains of its cells (the counters of the longest chain) in a private copy of
  the counters on cache lines of its own, which the calling thread adds into the counters after the
  last chunk (the same wrapping increments of each counter by its one owner, and nothing reads the
  counters before the longest chain); and `longest_chain` is computed afterwards by the original code.
  Each bucket's header sits on a 64-byte line of its own (so the counter lines and the header lines
  are not shared between threads; the presence-vector words of two neighbouring blocks still share a
  line, which costs nothing measurable). The buckets hold one
  8-byte entry per word of the current chunk and template; before each chunk a bucket gives back the
  room it grew above four times its share of a chunk, so the buckets of one template reserve at most
  24 MiB plus 608 bytes x threads^2 (544 of entries and the 64-byte header) whatever the input; the
  private counters take threads x 8 KiB per template at word size 11 (threads x 32 KiB at 12). Measured (unit test, chunks of 524,288
  positions): 8 MiB per template on random letters at 4, 16 and 64 threads; 16 / 15 / 12 MiB on
  blocks of unmasked short repeats (each chunk's words on the cells of one or two owners, changing
  from chunk to chunk), where buckets that kept their room reserved 16 / 32 / 48 MiB (up to 2 x
  threads x 4 MiB); on (a) below 6.0 MiB at 4 threads and 7.8 MiB at 16. It acts only where a LOSAT search pool
  of two threads or more is current: the search's pool (never rayon's global pool); with one thread, a
  build without the `parallel` feature or WebAssembly without `wasm-threads` the original loop runs.
  With `LOSAT_TIMING` (any switch state) `main` prints `[TIMING] disc_lookup_build: <s>s
  (builds=<n> parallel=<n>)` when a table was built: the summed wall time of the builds (allocation,
  fill and longest chain) and how many were filled on a pool. A second line, `[TIMING]
  disc_lookup_split: alloc= loop= pool_fill= chain= chunks= read_wall= read_max= read_sum= read_late=
  update_... link_... buckets_peak= x_prefault_wall= x_prefault_max= x_prefault_sum= x_prefault_late=
  x_prefault_rounds= x_prefault_touches=`, splits the same builds: the allocation, the fill by the
  original loop, the fill on the pool (its prefault rounds included) and the longest chain (seconds,
  summed); for the pool fills their chunks and, per phase (read = A, update = B,
  link = C) summed over the chunks, the calling worker's wall time, the longest job, the jobs' summed
  time and the latest job start; the most the buckets of one fill reserved; and the same four times of
  the prefault rounds (below), their number and the zeros they wrote (one per page). The jobs' times
  are taken only with `LOSAT_TIMING`. Measured with #252's fill (before
  the false-sharing fix below) on the workstation (2x Xeon
  Gold 6338, powersave, 16 idle physical cores of one node with the siblings idle, `numactl --membind`;
  `-outfmt 6`, subject 3 Mb of D. melanogaster 2L, `LOSAT_X_PAIRPARDISC=1`; off runs carry an unread
  `LOSAT_X_PADDISCLUTPAR=1`; build times from `LOSAT_TIMING` runs, walls from runs without it),
  medians of alternating off/on pairs: (a) 1,775 cDNAs (5.0 Mb; one big query batch and two small
  ones), 16 threads: build 0.206 -> 0.089 s, wall 2.173 -> 2.050 s (on/off 0.943, 8 pairs); (b) 3,492
  cDNAs (two big batches), 16 threads: build 0.378 -> 0.158 s, wall 4.640 -> 4.433 s (0.955, 6 pairs);
  (a) at 4 threads: build 0.21 s either way, wall 2.184 -> 2.180 s (1.00, 6 pairs; in the machine's fast
  phase the build took 0.140 s without and 0.204 s with the switch). A first version in which every
  thread read every word and wrote `next_pos` itself built (a) in 0.127 s at 16 threads. Max RSS within
  the pairs 91-96 MiB on / 91-93 off for (a) at 16 threads, 104-107 / 105-107 for (b). At 4 threads
  the build was not faster. The split line on the workstation (fix round 1, node 0 CPUs 16-31, (a),
  three tables in 21 chunks, medians of 4 `LOSAT_TIMING` runs per variant; the 4-thread runs were all
  in the fast phase, 1.75-1.80 GHz, the 16-thread runs all in the slow phase, 1.28-1.38 GHz) shows
  where the time goes. 4 threads: the loop 0.204 s; the pool fill 0.224 s = phases A / B / C 0.081 /
  0.133 / 0.014 s of wall, longest jobs 0.077 / 0.130 / 0.009 s, jobs' summed time 0.238 / 0.497 /
  0.033 s. 16 threads: the loop 0.219 s; the pool fill 0.086 s = 0.017 / 0.061 / 0.009 s, longest
  jobs 0.011 / 0.057 / 0.005 s, summed 0.159 / 0.853 / 0.061 s. So the joins cost little: the latest
  job start is 0.0024-0.0033 s per phase summed over the 21 chunks, and the walls exceed the longest
  jobs by 0.011 s (4 threads) and 0.013 s (16 threads) in all, about 0.2 ms per join. The time is in
  the jobs' own run time (mostly stalls, as the cause below shows), whose sum is 3.8 times (4
  threads) and 4.9 times (16 threads) the loop's whole fill; phase B (the owners' updates) alone sums to 2.4 and 3.9 times the loop, with balanced jobs
  (longest / mean 1.04 and 1.08); at 4 threads phase A is also costly (the longest reader 1.29 times
  the mean). The runs with the switch also have more system time (0.22 against 0.15 s at 4 threads,
  0.90 against 0.60 s at 16). Fewer joins would save at most the 0.01 s above. Fix round
  1's bucket bound costs nothing measurable: (a) at 16 threads, 4 rounds old (24c714fd) / new
  (b1e3df69) / off, all slow phase: walls 2.056 / 2.055 / 2.174 s (new/old 1.000, 0.999-1.001; new/off
  0.945), max RSS 91.3-95.3 / 91.3-94.3 / 88.9-92.9 MiB; (b) at 16 threads one round in a common phase
  4.419 / 4.419 s (the other mixed the phases). Every output equals the sha256 of the run without the
  switch.
  The cause was false
  sharing (perf-mb-20261014 `logs/disclutcause_report.md`: hardware counters inside the fill and
  per-thread `getrusage` per phase, on probes of a scratch branch): in phase B the 4-byte counters of
  `helper_array`, one per block of 2048 cells with the blocks dealt round robin, put 16 owners (16
  threads) or 4 (4 threads) on each 64-byte line, and every word on a non-empty cell wrote one; in
  phase A the 24-byte bucket headers of neighbouring readers shared lines, and every push stores the
  length. That gave 3.2-4.5 million HITM loads (loads served by a line another core had modified)
  and as many RFOs (stores that had to take a line from another core) per fill of (a), 6.4-9.0
  million of each for (b), against at most a few thousand in the loop, about 80 % of them in phase B.
  The 3.8 and 4.9 times are the jobs' summed time, mostly stalls, not work: the instructions were
  1.46-1.6 times the loop's, and with all jobs on one thread the fill took 0.215 s against the
  loop's 0.213 s with the same cycles. Remote memory was no cause and the first-touch page faults
  (the loop's count, dearer with many threads at once) a secondary one (pre-faulting the tables is a
  separate, smaller follow-up).
  The fix (padded bucket headers, private counters, added once after the last chunk; the counter
  lines and the bucket-header lines are no longer shared, while the presence-vector words of two
  neighbouring blocks still share a line, which the cause report measured to cost nothing: 1.1-2.4
  million HITM loads left, no time): on the
  workstation (node 1 CPUs 32-47 with the siblings idle, `numactl --membind 1`, `LOSAT_X_PAIRPARDISC=1`;
  off = the fixed binary without the switch, #252 = dev 0b7335ce with it, fix = c33d2e2a with it; per
  input and thread count a warm-up, then rounds of the three in rotated order, 4 at 4 and 16 threads, 2
  at 2 and 8 for the fill and 6 for the wall; fill = the split line's `loop` or `pool_fill` of
  `LOSAT_TIMING` runs, wall from runs without it; every output has its sha256, (a) 749453559dfae63b,
  (b) 6c12337933ef66fe) the fill took, off / #252 / fix, (a) 0.141 / 0.196 / 0.090 s at 2 threads,
  0.171 / 0.197 / 0.083 s at 4, 0.203 / 0.127 / 0.060 s at 8, 0.201 / 0.082 / 0.049 s at 16; (b)
  0.259 / 0.366 / 0.155, 0.368 / 0.375 / 0.151, 0.374 / 0.231 / 0.100, 0.310 / 0.154 / 0.083 s (fix /
  #252 0.40-0.59, fix / off 0.24-0.64; medians over all runs). The machine's one-thread speed flips
  between runs (powersave; walls of one configuration 1.4 or 2.2 s for (a)), and the loop's fill
  follows it while the pool fills hardly do: (a) at 4 threads, off 0.139 s in the fast mode and 0.204 s in
  the slow one, fix 0.083 and 0.085 s; (b) at 16 threads, off 0.249 and 0.373 s, fix 0.083 s (slow).
  Within one speed mode (`logs/disclutfix_ws_table.md`) fix / off is 0.22-0.64 and fix / #252
  0.39-0.59 for every input and thread count, so the switch beats the loop from 2 threads on in every
  mode, and it needs no thread threshold. Walls are compared within one speed mode as well (runs
  within 10 % of the group's slowest; at 2 threads, where (a) has a fast and a slow mode, the fast
  one, and for (b) all runs): (a) at 2 / 4 / 8 / 16 threads 1.446 / 1.508 / 1.386,
  2.203 / 2.200 / 2.070, 2.190 / 2.112 / 2.044, 2.190 / 2.062 / 2.027 s; (b) 3.037 / 3.130 / 2.925,
  4.030 / 4.045 / 3.854, 4.244 / 4.173 / 4.044, 4.486 / 4.393 / 4.309 s: fix / #252 0.92-0.98, fix / off
  0.93-0.96, about the fills' differences. Max RSS medians of the arms at most 2.5 MiB above the loop's
  and within 1 MiB of #252's (88-109 MiB).
  The prefault round (2026-10-17, perf-mb-20261014 `logs/disclutfault_report.md`): phase B reads a
  cell (and a presence-vector word) before it writes it, so on a page the process had not touched the
  kernel mapped its zero page and then copied it at the write: two faults, and a TLB shootdown to the
  other CPUs of the search (on the workstation one thread touching 4,096 fresh pages took 8,193 faults
  and 13-18 ms reading first, 4,063 faults and 7 ms writing first). Now, between phases A and B of a
  table's first chunk, the readers having marked the pages of their words' cells and presence-vector
  words, one job per page (the owner of the block of the page's middle element) writes 0 to the
  page's middle element, for the pages of the whole 2 MiB regions (512 pages by address) that lie
  within the table and that the chunk writes in full; the later chunks run without marks or round
  (and the readers then run a copy of the loop without the marking code). It runs only when the first
  chunk has at least 8 positions per page of the table (`PREFAULT_RULE`). The writes store 0 over the
  0 the element was allocated with (nothing has been written before the first chunk's update), only
  on pages the fill writes anyway, so the tables and reports do not change, and neither does max RSS,
  with 4 KiB pages or with transparent huge pages: a huge page the round maps holds only pages the
  fill writes. That is the reason for whole regions: a first version touched every page the chunk
  wrote, and on a host with THP `enabled=always` (this WSL machine, with free 2 MiB blocks; the
  workstation runs `madvise`) its first writes mapped whole 2 MiB pages where the fill's first reads
  map the huge zero page and then only the 4 KiB pages written: dc-megablast of 1,000 letters at 4
  threads took 23 MiB against 17 MiB for the fill without the round at word size 11 and 134 against
  18 MiB at word size 12 with two templates, and 2.8 MiB more remained at word size 12 even with 160
  positions per page (some pages of every region stay unwritten on real sequence), so no size
  threshold alone bounded it. With whole regions, max RSS on that host equalled #263's fill (and the
  loop's, apart from the buckets) at every size measured, 1 kb to 1.3 Mb, word sizes 11 and 12
  (perf-mb `logs/disclutfault_rss_*.md`). On those test genomes no region was written in full, so the
  round touched nothing there; on the workstation's cDNA batches the first version touched every page
  of the tables, and whole regions keep part of its gains there (measured 2026-10-18, "Default ON"
  below). `next_pos` (written without a read) is not touched, which measured
  faster (1,775 cDNAs, fill over #263's: 0.79 at 16 threads and 0.91 at 4 with the cells alone, 0.89
  and 1.01 with `next_pos` as well). The timing evidence is Linux only: the saving rests on Linux's
  shared zero page and copy-on-write; on other systems the round is exact and maps no extra memory,
  but its gain is unmeasured. The unit tests check, for every partitioned build, that each zero went
  over 0, that there was one round at most, and that the pages touched are exactly the first chunk's
  pages of the accepted regions, array by array.
  Default ON (2026-10-17, Owner rule of 21:50: speed-ups land in the strict set in their PR). On the
  workstation (node 1, 16 idle physical cores with the siblings idle, `numactl --membind 1`; the rest of
  the dsw `cand` env, `LOSAT_X_PAIRPARDISC`, `QBATCHPAR` (removed on 2026-10-28), `DIAGLV`, `PAIRPARFOLD` and `QDUSTPAR`, in
  every arm; off = the head with `LOSAT_X_DISCLUTPAR=0`, dev = 7a5a7f87 with the switch (#263's fill),
  head = 1a05a8a2 by default, the first version of the round; rotated rounds after a warm-up, 4 at 2 and 4 threads, 3 at 8 and 16, 2
  at 1; every output had its sha256) the fill took, off / dev / head: (a) 1,775 cDNAs 0.140 / 0.089
  / 0.080 s at 2 threads, 0.170 / 0.081 / 0.071 at 4, 0.205 / 0.066 / 0.055 at 8, 0.204 / 0.051 /
  0.043 at 16; (b) 3,492 cDNAs 0.264 / 0.151 / 0.149, 0.287 / 0.168 / 0.152, 0.354 / 0.149 / 0.142,
  0.375 / 0.091 / 0.080; 31,168 cDNAs (37 batches, summed over them) 2.19 / 1.21 / 1.24 s at 4 threads
  and 2.72 / 1.13 / 1.11 at 16; 3 cDNAs (5 kB) 0.011 / 0.010 / 0.004 at 4 and 0.011 / 0.008 / 0.003
  at 16. The search took head / off 0.90-0.93 (2 threads), 0.89 / 0.93 (4), 0.76 / 0.86 (8), 0.68 /
  0.69 (16) for (a) / (b), 0.95 and 0.85-0.88 for 31,168 cDNAs at 4 and 16 threads, 0.86-0.90 and
  0.87 for 3 cDNAs, and 1.00 at 1 thread, where the loop runs either way (head / off 1.001 and
  1.005); against dev 0.96-0.99 at 8 and 16 threads and 0.97-1.06 at 2 and 4 (inside the rounds'
  spread, 0.99-1.12). So the switch wins wherever it runs and needs no
  thread or size rule. The prefault cut the TLB shootdowns received by the search's CPUs from 108,000
  / 110,000 / 301,000 to 100 / 1,000 / 5,300 per run at 16 threads ((a) / (b) / 31,168 cDNAs), the
  minor faults by 7,400-33,000 and the system time by 0.15-0.23 s. Max RSS of head within the run's
  spread of dev's and off's (-7.6 to +6.6 MiB at 31,168 cDNAs, at most 3.1 MiB elsewhere) and below
  NCBI BLAST+ 2.17.0 `-db` of an earlier window (31,168 cDNAs 305 against 437 MiB at 4 threads and 497
  against 700 at 16; (b) 176 against 199 at 4). At 31,168 cDNAs and 4 threads the fill of 1a05a8a2 was
  1.02 of dev's, its open loss: its reader loop with the mark tests took 7-11 % longer in phase A in
  every cell, also where nothing was marked; the current code runs the marking loop only in a
  table's first chunk and a copy without the marking code elsewhere, which removed that loss. The final
  form (whole regions, the size gate and first-chunk marking; 2026-10-18, the same setup and arms with
  head = that code; perf-mb `logs/disclutfault_ws_table_e7143dfc.md`) took, fill off / dev / head: (a)
  0.136 / 0.086 / 0.084 s at 2 threads, 0.138 / 0.068 / 0.066 at 4, 0.203 / 0.061 / 0.059 at 8, 0.202 /
  0.050 / 0.050 at 16; (b) 0.257 / 0.152 / 0.148, 0.283 / 0.168 / 0.153, 0.290 / 0.128 / 0.122, 0.364 /
  0.085 / 0.084; 31,168 cDNAs 2.18 / 1.22 / 1.20 s at 4 threads and 2.70 / 1.15 / 1.08 at 16; 3 cDNAs
  0.011 / 0.010 / 0.011 at 4 and 0.011 / 0.008 / 0.007 at 16 (the size gate keeps the round from
  running there). Head over dev per round for (a), (b) and 31,168 cDNAs: fill 0.91-0.99 at 2-8 threads
  and 0.93-1.00 at 16 ((a) at 16 threads 1.00, rounds 0.92-1.04), search 0.97-1.02 (inside the spread),
  max RSS -2.9 to +2.3 MiB. TLB shootdowns per run at 16 threads, dev / head: 108,000 / 68,000 ((a)),
  111,000 / 73,000 ((b)), 261,000 / 112,000 (31,168 cDNAs). Whole regions leave the pages of partly
  written regions to the fill's own faults, so the final round removes fewer shootdowns than the first
  version (100 / 1,000 / 5,300) and gains less over #263's fill (the first version: 0.83-0.99, 1.02 at
  31,168 cDNAs and 4 threads). Apart from 3 cDNAs at 4 threads, fill 1.07 per round (0.7 ms; the round
  does not run there; search 0.94), it loses nowhere measured, so it needs no rule. Default ON for the switch itself
  rests on its margin over the loop (the previous default), which no version of the round changes much. Tests: the
  unit tests of `x_disc_lookup_par.rs` (partitioned and pool fills equal the original loop for every template type,
  length and word size, one and two templates, 1-20 parts, chunks of 1 to 5,000 positions and random
  layouts of queries and masks, pools of 1, 2, 3, 5, 8 and 16 threads, a 2.6 M-position query in the
  default chunks on pools; the template indices read only the last `template_length` bases; the owners
  run on at least two workers of a 3-thread pool; a test names a change in any one array or the
  longest chain; the buckets' bound; the private counters give the loop's counters on pools of 2, 3, 5
  and 16 threads also from start values that the increments wrap past u32::MAX, with blocks whose
  counters wrap and blocks whose counters stay zero, and at least two owners' private copies hold
  counts before the flush (a fill that counted into one shared copy would be just as exact but bring
  the false sharing back); the bucket headers and the counter copies are
  whole 64-byte lines) and `LOSAT/tests/blastn_disc_lookup_par.rs`
  (off / on equal at 1 and 4 threads, `-subject` and `-db`, one and two templates, with
  `LOSAT_X_PAIRPARDISC` and split query chunks, megablast with and without a
  template, the timing and split lines, and AP027131 against NZ_CP006932 with one and two templates,
  whose tables span two chunks).
- `LOSAT_X_DCCSR=1` (BLASTN `-task dc-megablast` with one template, `coding` or `optimal`, and megablast
  given `-template_type`, `-template_length` and `-word_size` 11 or 12; `-subject` and `-db`, any thread count;
  in the strict set from the pull request that added it, 2026-10-21: `LOSAT_X_DCCSR=0`
  turns it off) lays out the first template's chains of a discontiguous megablast table as CSR
  (`blastn/x_dc_csr.rs`, argument in its header): `offsets[cell] .. offsets[cell + 1]` of `qs` holds the
  cell's 1-based query offsets in the chain's order (newest first), built from the fill's own words by a
  count pass, a running sum (which also makes the fill's presence vector and longest-chain counters from
  the counts) and a place pass, instead of NCBI's `hashtable` / `next_pos` (`s_FillDiscMBTable`), which
  are then not allocated: `qs` has one element per word where `next_pos` had one per query position, so
  the table takes no more memory. Only tables whose word loop reads at least a quarter as many positions
  as the table has cells (1,048,576 at word size 11) get it; smaller ones, such as NCBI's one-query
  batches, keep the chains, which fit the caches there. Two-template tables (`coding_and_optimal`) keep
  their chains. With a search pool of two threads or more (where `LOSAT_X_DISCLUTPAR`'s fill would run)
  the table is built on the pool (`x_disc_lookup_par::csr`): the fill's readers put the words into the
  owners' buckets, once to count and once to place, and each thread owns a contiguous run of cell blocks;
  the whole build is one `rayon::broadcast` whose threads pass a spin barrier between the reading and the
  owners' work of each chunk (one `rayon::scope` per phase and chunk started its last job about 0.15 ms
  late each time; v4-R R16). The scans read a word's run instead of walking its chain: the reference scan (with
  `LOSAT_X_BNDCONE=0` one thread, and the subject and chunk tasks of a pool; and the cases outside the stages of
  `LOSAT_X_PAIRPARDISC`), and with `LOSAT_X_DCEMITHOIST=0` those stages' strip scan (by default it goes in blocks of
  words, `x_dc_emit.rs`), put the words through a FIFO of 32 words that prefetches each word's `offsets` element on entry and the first and last cache line of
  its run 16 words later (x86_64 and aarch64; on wasm32 loads bring them in, 8 words together; elsewhere the FIFO only
  delays the words); the words, pairs and their
  order are the chain walk's. The masked-word test of `s_TypeOfWord` (`contains_hit`) searches the run.
  The `[TIMING] disc_lookup_build` interval includes the CSR builds (in `loop` or `pool_fill` of
  `disc_lookup_split`; its phase times count the chain fills only), and `[TIMING] disc_lookup_csr:
  builds= parallel= words=` counts them. The unit test `the_runs_are_the_chains_with_the_fills_presence_vector_and_counters`
  compares every cell's run with its chain (and that it decreases), the presence vector, the counters and
  the longest chain, and a pool build with the serial one.
  Evidence (ws, node 1 timed, dev 7bea6267 against perf/dc-csr 8b8b3f51, medians; v4-A15 ab2 / ab3): 31,168
  dmel cDNAs against 3 Mb of dmel genome with `-subject`, 16 threads 2.619 -> 1.847 s (x0.705, cycles:u 101.7 ->
  69.1 G), 8 threads x0.733, 1 thread x0.788; the same queries against that genome as `-db`, 16 threads x0.796;
  1,775 cDNAs x0.86 (16 threads) and x0.80 (1 thread); 236 cDNAs (one table at 0.31 of the cells, just above the
  size rule) x0.92-0.96 at 1, 8 and 16 threads; 100 16S queries against a 16S `-db` (small tables, chains in
  both arms) x1.003. `=0` is dev's (x0.998); instructions of megablast and blastn at one thread move by at most
  0.04 %. Peak RSS with `MALLOC_ARENA_MAX=1`: 374 against 386 MiB (`-subject`, 16 threads) and 113 against
  115 MiB (`-db`); with the default arenas both arms vary between about 130 and 144 MiB on `-db`.
- `LOSAT_X_DCEMITHOIST=1` (BLASTN `-task dc-megablast`, and megablast given template options, wherever the strips
  scan runs: the stages of `LOSAT_X_PAIRPARDISC` and `LOSAT_X_PAIRPARDISCARR`, every form of the table (chains of one
  or two templates, and `LOSAT_X_DCCSR`'s CSR), any thread count, with or without `LOSAT_X_PAIRPARFOLD`'s partitions
  and `LOSAT_X_SEEDPIECE`'s pieces; in the strict set from the pull request that added it, 2026-11-26, for the CSR
  alone, and since #2552 for every form: `LOSAT_X_DCEMITHOIST=0` turns it off) scans a strip in blocks of
  64 words (`blast_engine/x_dc_emit.rs`). The words come in groups, the four (eight with both templates) that end in
  one byte of the subject, their cells computed for four bytes at a time (`disc_lookup::disc_scan_groups`, one instance
  per template or pair, chosen once per strip), so a subject of 24 letters makes one step. The buffers are made where a
  strip first has a word with its presence bit, so with a few short queries most strips
  of a few letters fill none. One test per
  group asks whether any of its words has its presence bit; if so, all of them are written to a buffer, each with its
  place and cell, and their bits move the buffer's end without a further branch. So a group without a hit costs one
  branch that is predicted (a few short queries, where nearly every group is one), and a group with hits none per
  word. A buffer with 64 words or more goes through three loops: prefetch the cells; read the heads and
  prefetch the pairs, dropping empty cells without a branch; walk the pairs into the seed list, whose end stays in
  registers (`SeedOut::x_push_all`). The forms of the table differ only in how a cell gives its pairs (`Cells`), so
  there is one pair loop. A word of the second template has bit 31 of its cell set, so the buffer keeps the
  order of the reference (first template, second template, next place). A seed's query context is not looked up at
  the scan: the fold looks it up where it reads it (`seed_context`), which the fold in registers
  (`LOSAT_X_DCFOLDREG`) does only for a seed it extends. The bounds test of `seed_of_pair` cannot fail for a word of
  a discontiguous table: the table holds only words whose whole template lies in one query (`fill_disc_mb_tables`),
  the tested word is not longer than the template, and a strip's last word ends a template before the scan range's
  end. A piece's cut keeps the element it stopped at (`Cells::stop`) and goes on there (`Cells::resume`).
  With `=0` a CSR takes `scan_strip_disc_csr` with `seed_of_pair` for every pair, and chains take the
  prefetch queue of heads and a call per word (`x_disc_word_pairs`). `[TIMING] x_dc_emit_hoist: strips=` counts the
  strips scanned in blocks.
  Tests: `x_dc_emit_tests.rs` compares the block scan's seeds, in order, and a piece's stops with those of `=0`'s scan
  on chains and on CSR tables, for every template, one and both, words of 11 and 12 letters, masked queries and
  subjects, a query exactly as long as the template, strips of 0 to 200 words around one and two blocks, pieces of 1 to
  1,000 seeds, strips of up to 20 groups, strips that start and end at each place of a byte (inside one group too), a
  group's only word at each place, and scan ranges that end past the subject's letters; `disc_lookup_tests.rs` compares the groups with the
  scan's words for every template, on ranges of 0 to 21 groups; `LOSAT/tests/blastn_dc_emit_hoist.rs` compares
  whole reports and `strips=` with `=0`'s on a CSR table and on chains of one and two templates at 1 and 4 threads.
  Evidence (2026-12-28 and 2026-12-29, workstation; every output equal between the arms, and NCBI's in the first two
  sets). 16 threads, node 1, medians of 5 rounds, the seed stage with the word-by-word scan against the blocks (NCBI
  2.17.0 once, but 5 rounds of the first): 100 D. melanogaster cDNAs against the zebrafish genome 2.20 -> 1.11 s (NCBI 3.18
  s), with both templates 5.19 -> 3.10 s (7.21 s), 2,000 mouse cDNAs against it (CSR) 5.60 -> 4.18 s (32.02 s), 4,000 zebrafish
  cDNAs against 100,000 human cDNAs (CSR) 2.89 -> 2.21 s (22.63 s), the 100 cDNAs against the zebrafish cDNAs 0.22 -> 0.13 s
  (0.35 s); max RSS -2.4 % to +2.0 %. One thread, the first search: instructions x0.783 (244.5 -> 191.5 G). Together with
  the subject tasks of `LOSAT_X_BNDCONE` against dev `7109218365`, instructions, two rounds: tandem arrays of 3 Mb at 8
  threads x0.70 and x0.79, of 12 Mb x0.70, the 4,000 cDNAs at 4 threads x0.41, a synthetic `-db` of many sequences at
  4 threads x0.41.
  The runs above are of the form that wrote every word to the buffer, with no test per group. It was slower than dev for
  a few short queries, where nearly no word has its presence bit and the branch it removed was predicted. The groups
  against that form and dev `17229522c7` (2026-12-30, one core of node 1, 1 thread, medians of 4 rounds, outputs equal),
  D. melanogaster cDNAs against the zebrafish genome, cycles and instructions against dev (that form's in brackets):
  1 cDNA x0.80 and x0.75 (x1.18, x1.22), 3 x0.80 and x0.75 (x1.11, x1.21), 10 x0.79 and x0.74 (x1.01, x1.16), 30 x0.76
  and x0.71 (x0.78, x1.04), 1 with both templates x0.55 and x0.50 (x1.10, x1.10). At 16 threads, cycles against that
  form, medians of 3 rounds: the 100 cDNAs x0.95, with both templates x0.84, the 2,000 mouse cDNAs x0.98, the 4,000
  zebrafish cDNAs x0.99, the zebrafish cDNAs x1.00.
  Those groups were worked out 16 at a time in buffers zeroed for every strip, which cost x1.05 to x1.36 of dev's cycles
  where the subjects have 24 to 150 letters. With four groups a step, and the buffers made at a strip's first word with a
  presence bit, instructions against dev (2026-12-31, 1 thread, outputs equal; the 16-group form's in brackets), one cDNA
  against 200,000 subjects of 24 letters x0.83 (x1.38), 36 x0.87 (x1.21), 60 x0.78 (x1.00), 100 x0.83 (x0.98), 150 x0.80
  (x0.94), 100,000 of 300 letters x0.79 (x0.84); against the zebrafish genome 1 and 3 cDNAs x0.77 (x0.75), 1 with both
  templates x0.54 (x0.50); `-window_size 0`, which does not use the scan, x1.00.
  The accumulators go into the cells' loop as values and are shifted there. A form that wrote the 16 shifted
  accumulators to memory one by one, for the loop to load as vectors, ran as many instructions but had 467 M loads that
  waited for those writes (`ld_blocks.store_forward`, 1 cDNA against the genome; 0.05 M now) and x1.2 of the 16-group
  form's cycles.
  The form before both, for the CSR alone (one loop per run of a word and per form of the context index):
  Evidence (2026-11-26, workstation node 1, 16 cores, memory bound to the node; dev `f4a7370af` including
  `LOSAT_X_DCFOLDREG`, its merge default ON, and `=0` in one lease, rotated, matched binary/output path lengths,
  medians; reports byte-identical across all arms and rounds): dc-megablast of 31,168 D. melanogaster cDNAs
  against 3 Mb of its genome (`-subject`, outfmt 6, sha1 `f129806fc5bfa034`, 8 rounds each) at 1 thread 9.213 s
  against 9.750 s (x0.945, -5.50 %, range 9.164-9.228 vs 9.722-9.807 s, cycles x0.943, instructions x0.926; 2 ms
  VmHWM +0.10 %, 94,602 vs 94,506 KiB, RssAnon +0.00 %), at 8 threads 1.693 s against 1.732 s (x0.977, -2.25 %,
  cycles x0.973, instructions x0.941; VmHWM -0.21 %, 111,502 vs 111,734 KiB, RssAnon -0.06 %), at 16 threads
  1.022 s against 1.050 s (x0.973, -2.67 %, cycles x0.973, instructions x0.941; VmHWM +0.20 %, 121,488 vs
  121,244 KiB, RssAnon +0.08 %); 5,000 cDNAs at 16 threads (16 rounds) 0.221 s against 0.224 s (x0.987, -1.34 %,
  cycles x0.974, instructions x0.942; VmHWM -0.15 %, 113,142 vs 113,312 KiB, RssAnon -0.23 %); MG1655 against
  AP027131 at 1 thread (16 rounds) 0.290 s against 0.296 s (x0.980, -2.03 %, cycles x0.976, instructions x0.969;
  VmHWM -0.29 %, 78,930 vs 79,158 KiB, RssAnon +0.01 %) and at 16 threads (24 rounds) 0.140 s against 0.141 s
  (x0.993, -0.71 %, cycles x0.977, instructions x0.974; VmHWM +0.09 %, 90,890 vs 90,804 KiB, RssAnon -0.01 %,
  `=0` VmHWM +0.14 %). Contiguous `-task megablast` (`CtxO1::get` consolidated through `x_view()`) on MG1655
  against AP027131: 1 thread (16 rounds) 0.210 vs 0.210 s (x0.998, cycles x1.000, instructions x1.000; VmHWM
  +0.19 %, RssAnon +0.01 %); 16 threads (24 rounds) 0.157 vs 0.159 s (x0.987, instructions x0.999; VmHWM +0.10 %,
  RssAnon +0.00 %). `=0` took x1.000 to x1.014 of dev's time on dc-megablast.
- `LOSAT_X_DCFOLDREG=1` (BLASTN `-task dc-megablast`, and megablast given template options, wherever
  `LOSAT_X_DCLATEST`'s maps fold runs; in the strict set from the pull request that added it, 2026-11-26:
  `LOSAT_X_DCFOLDREG=0` turns it off) runs the map fold in `blast_engine/x_dc_fold_reg.rs`
  (`fold_two_hit_reg`, `#[inline(never)]`) instead of `fold_two_hit_on` on `Latest`. `fold_two_hit_on` reloaded
  the map's buckets and shift on every seed, kept `top` and `entries` in memory across every insert, built the
  `is_seed_masked` closure and tested `two_hits` and `x_tow` per seed, and looked up the query context before the
  miss/reject tests. Now `latest::Hot` holds the buckets `Vec`, `shift`, `top` and `entries` in locals (giving
  them back before cold paths and on `Drop`), `TOW` (`LOSAT_X_FOLDLEAN` with `word_length == lut_word_length`) is a
  const generic, a miss inserts directly through `Hot::put_new` with `LvSeeds::bound_in` (no range check, as
  `latest_bound` checked the chunk's range once), and the query context is read only on the cold `extend` path (or
  in `word_of` when `LOSAT_X_FOLDLEAN=0`). Every decision, insert and hit is identical in order. `[TIMING]
  x_dc_latest:` adds `reg_calls=` counting calls of `fold_two_hit_reg`. The unit tests
  `the_fold_in_registers_makes_the_steps_of_the_fold_on_the_map` and
  `the_fold_in_registers_makes_the_steps_of_the_fold_on_the_map_at_its_edges` compare every retrieve/insert event,
  map state, hit and count with `=0` across all four `(PT, LEAN)` instances, and `LOSAT/tests/blastn_dc_latest.rs`
  (`dc_fold_reg_subjects`, `dc_fold_reg_db_several_subjects`) checks whole reports and `reg_calls=` against
  `=0`.
  Evidence (2026-11-26, workstation node 1, 16 cores, memory bound to the node; dev 5341bbc90, its merge
  and the merge with `=0` in one run, rotated, medians; reports byte-identical in every arm): dc-megablast of
  31,168 D. melanogaster cDNAs against 3 Mb of its genome (`-subject`, outfmt 6, sha1 `f129806fc5bfa034`) at one
  thread 9.685 s against 10.781 s (x0.898, range 9.642-9.688 vs 10.772-10.818 s, cycles x0.895, instructions
  x0.885), at 16 threads 1.039 s against 1.130 s (x0.920, cycles x0.908, instructions x0.888), at 8 threads
  1.732 s against 1.894 s (x0.915, cycles x0.898, instructions x0.888); 5,000 of the cDNAs at 16 threads 0.223 s
  against 0.233 s (x0.957, cycles x0.911); MG1655 against AP027131 0.298 s against 0.313 s at one thread (x0.952,
  cycles x0.946) and 0.138 s against 0.137 s at 16 threads (cycles x0.974, instructions x0.944). VmHWM sampled
  every 2 ms: +0.53 % (121,538 against 120,896 KiB, 8 rounds) at 16 threads, +0.53 % for 5,000 cDNAs, -0.12 % for
  MG1655 at 16 threads, and +0.85 % (94,248 against 93,452 KiB, 3 rounds) at one thread (all well below the
  wall-time reductions). `=0` took x0.983 to x1.005 of dev's time (cycles x0.994 to x1.006).
- `LOSAT_X_DCLATEST=1` (BLASTN `-task dc-megablast`, and megablast given template options, wherever
  `LOSAT_X_PAIRPARDISC`'s stage of the diagonal hash runs: a query block over 8000 letters, a subject searched
  by its owner on two threads or more, or, with `LOSAT_X_BNDCONE`, one thread (since #2552 also a subject or
  chunk task of the pool, or a subject of several that are searched in order on one table), masked or not, with or without
  `LOSAT_X_PAIRPARFOLD`'s partitions, except in a `-db_soft_mask` search where a sequence has masks out of order; in the strict set from the pull request that added it, 2026-11-24: `LOSAT_X_DCLATEST=0` turns
  it off) folds the stage's seeds into a map of each diagonal's latest insert (`blast_engine/x_dc_latest.rs`,
  argument in its header) instead of NCBI's diagonal hash (512 buckets of chains whose stale cells later
  inserts of the bucket take over). A seed reads its own diagonal only (`scan_range` is 0 in the scope),
  and an entry whose level lies below the seed's level bound (`LOSAT_X_DIAGLV`'s `x_diag_lv::LvSeeds`)
  decides as no entry; the map returns each diagonal's latest insert while it is live and only dead
  entries otherwise, and NCBI's chains do the same, since their take-over window (w + 1 in the scope: a
  negative Delta is set to 0 in the two-hit branch every unrejected seed takes) takes over dead cells only.
  So every seed makes NCBI's decisions and inserts. The map: buckets of one cache line (seven slots of
  diagonal and level, the slots' saved flags and the bucket's stash bound in the eighth lane, compared at
  once: two 128-bit compares on x86_64 and on wasm32 with simd128), a home bucket from the diagonal's
  Fibonacci hash, a stash for a full home bucket, and the buckets doubled when the
  stash is full while they are fewer than twice the entries (keeping the live entries); the fold brings in
  the home bucket of the seed 8 places ahead (x86_64 and aarch64, `utils/x_hint.rs`). Each partition folds into its own map,
  so the partitioned stage no longer copies the stage's table into every partition at its start nor writes
  the partitions' chains back at its merge (the hits only); without partitions the owner keeps one map.
  The maps live in the subject scratch from chunk to chunk: NCBI moves the hash offset past every level of
  a chunk after it, so every entry is dead at the next chunk, and a map whose largest level is not below
  the next stage's first bound (only after the offset's clear at `INT4_MAX / 4`, where NCBI empties its
  table) is emptied. The chunk's diagonal hash is neither read nor changed by the stage, so
  `LOSAT_X_DIAGLV2`'s memo is not made there (its strips path runs with `-db_soft_mask` on masks out of order,
  whose chunks go to the chains, and with `LOSAT_X_DCLATEST=0`); the
  reference fold outside the stage keeps the chains. The strips stage's chains take their window once per chunk
  without NCBI's step to 0 (`diag_hash_insert_window`: 2w - wl + 1 below the word length wl), so with
  `-window_size` w in the band 2w + 2 < wl (w at most 6, 7 or 9 for templates 16, 18 or 21) they can drop
  live cells and reject other seeds than NCBI and the map; below the word length no dc-megablast seed is
  extended, so only `[TIMING] x_pairpardisc_seed: skipped=` can differ there. The maps need the seeds' subject
  positions never to decrease within a stage (`put` asserts it in debug builds). A subject of `-db` with
  `-db_soft_mask` keeps its stored masks' order in its soft ranges (`core/subject_split.rs`), which can step
  back (edge1's s5: masks 600-699 before 100-199 give the ranges 0-599, an inverted one and 200-1199), and NCBI
  scans them in that order; which cells its chains still hold after the step back depends on the order of
  their take-overs, also on the dead cells that earlier subjects left, so where a sequence that
  the search reads has masks out of the order of their start, every chunk of the search goes to the chains, those
  whose ranges ascend too (`prelim_subject.rs` `ranges_can_step_back`, decided once for the search by the check of
  the masks before the first subject, `ResolvedMask::check_losat_limits`; `LOSAT_X_REACH` records the reference side), on every
  path that folds on the maps (the owner's map, the partitions', one thread or many). Such a search takes its
  sequences and their chunks in order at any thread count (`ScanBatch::one_table`). `[TIMING] x_dc_latest:
  stages= back= grows= buckets= reg_calls=` counts the stages folded on the maps, the chunks sent to the chains
  because the search's ranges can step back, the maps' growths, their largest size and the calls of the fold with the map
  in registers (`LOSAT_X_DCFOLDREG`, above). The unit tests of `x_dc_latest.rs`
  check the map against a model of the latest inserts over stages, clears, crowded buckets and growths,
  and against the chains with NCBI's window (every window) and LOSAT's (outside the band);
  `the_fold_on_the_map_makes_the_decisions_of_the_chains` compares the folds' decisions and inserts seed
  by seed, `disc_two_hit_stage_on_maps_gives_the_hits_of_the_chains` the stage's hits on the owner's map
  and 2 to 16 partitions over five chunks through the offset's clear,
  `a_chunk_whose_ranges_step_back_goes_to_the_chains` the decision and the folds on ranges out of order (and at
  the rule's edges, touching ranges and a short range out of order, on the maps), and
  `LOSAT/tests/blastn_dc_latest.rs` the reports with `=0`'s at 1 and 4 threads, windows 40, 24, 12 and 4, a
  masked subject and `-ungapped`, and on the database edge1 at 1, 2 and 4 threads, gapped and `-ungapped`: unmasked
  (every subject on the maps) and with `-db_soft_mask 11` (every subject on the chains, `back=5`).
  `LOSAT/tests/blastn_db_soft_order.rs` holds NCBI's rows of searches whose ranges step back, and of one whose masks
  are in order (nested, touching and overlapping), which stays on the maps.
  Evidence (2026-11-24, line FD, workstation node 1, 16 cores, memory bound to the node; dev 3d8c77b16, its merge
  880e5e2ea and the merge with `=0` in one run, rotated, medians; reports identical in every arm): dc-megablast of
  31,168 D. melanogaster cDNAs against 3 Mb of its genome (`-subject`, outfmt 6) at one thread 10.779 s against 12.736
  s (x0.846, cycles x0.844), at 16 threads 1.098 s against 1.197 s (x0.917), at 8 threads 1.883 s against 2.064 s
  (x0.912); 5,000 of the cDNAs at 16 threads 0.230 s against 0.247 s (x0.931); MG1655 against AP027131 x0.981 at one
  thread and x1.000 at 16. VmHWM sampled every 2 ms over 8 rounds: +0.47 % (121,082 against 120,514 KiB) at 16 threads,
  +0.17 % at 8, -0.28 % for the 5,000 cDNAs, -0.02 % for MG1655 at 16; max RSS at one thread +0.47 %. `=0` took x0.986 to
  x0.997 of dev's time (its chains fold is dev's code: the same instructions). The first form of the map lost most of
  this to blocked store-to-load forwards of the stash's 16-byte result returned through memory (`ld_blocks.store_forward`
  211 M against 20 M at one thread); `find_stash` now returns the stash's index.
- `LOSAT_X_DCQSAHEAD=1` (BLASTN `-task dc-megablast` and megablast given template options, where `LOSAT_X_DCSEEDLEAN`
  builds a table laid out as CSR (`LOSAT_X_DCCSR`) on a pool of two threads or more; in the strict set from the pull
  request that added it, 2026-11-23: `LOSAT_X_DCQSAHEAD=0` turns it off) brings in the line of `qs` that each entry
  of the build's place pass will be written to before the pass writes it (`blastn/x_dc_csr.rs`, argument in its
  header). The place pass reads `offsets[cell]`, decrements it and writes the word's query offset to `qs` there; `qs`
  has one element per word (tens of MiB for a large query set), and the pass brought in the `offsets` element of the
  entry 16 places ahead but not the `qs` line. Now the owner (`x_disc_lookup_par::csr_on_pool_steps`) also reads the
  `offsets` element of the entry 8 places ahead and brings in the `qs` line it points to. The entries are placed in
  the same order at the same places; the value read ahead only chooses which line is brought in (x86_64
  and aarch64, `utils/x_hint.rs`; elsewhere nothing is brought in). Its sides are DCSEEDLEAN's pooled build's: the serial build (one
  thread) and `csr_on_pool` (`LOSAT_X_DCSEEDLEAN=0`) place as before. `[TIMING] disc_lookup_csr: ... qs_ahead=`
  counts the builds that took it. The unit tests `csr_on_a_pool_lists_the_chains` (2, 3 and 5 threads, chunks of 1 to
  524,288 positions) and `csr_on_a_pool_at_every_short_length` (0 to 40 words, one letter repeated or random) build
  each table both ways and compare every cell's run with its chain, the presence vector, the counters and the longest
  chain, and `LOSAT/tests/blastn_dc_qs_ahead.rs` compares the reports with `=0`'s at 1 and 4 threads.
  Evidence: ws node 1 (16 cores of one node, memory bound to it), dev d44f18cfa, this change and its `=0` in the
  same run, alternating, medians: `-task dc-megablast` dmel cDNA 31,168 x dmel 3 Mb `-subject` x0.985 at 16 threads (8 rounds,
  cycles x0.973), x0.964 at 8 (5, cycles x0.955), x0.970 at 4 (3), x0.999 at 1 (the serial build, unchanged); 5,000 cDNAs x0.996
  at 16; MG1655 x AP027131 x0.994 at 16 (cycles x0.870), x1.003 at 1 (unchanged path, same instruction count); `=0` within
  0.6 % of dev; reports identical in every arm; max RSS (VmHWM sampled every 2 ms, 8 rounds) -0.26 % to +0.03 % of dev.
- `LOSAT_X_DCSEEDLEAN=1` (BLASTN `-task dc-megablast`, and megablast given template options, at two threads or more;
  in the strict set from the pull request that added it, 2026-10-28: `LOSAT_X_DCSEEDLEAN=0` turns it off) changes
  three LOSAT-only parts of dc-megablast's seed stage; each gives the same table, seeds and hits in the same order:
  - the CSR of a one-template table built on a pool (`LOSAT_X_DCCSR` above; `x_disc_lookup_par::csr_on_pool_steps`):
    two sets of the owners' buckets, chunk k's in set k % 2. Step k of each pass (count, then place) reads chunk k into
    its set with the lean reader (`Fill::read`'s word loop with the template a const parameter, so a word's index is
    computed without the dispatch per word of `compute_discontiguous_index`, and a range read through one slice), then
    does the owner's work on chunk k - 1 from the other set; one spin barrier ends the step. `csr_on_pool` waits twice
    per chunk (after the reading and after the owners' work), so each chunk costs the slowest reading plus the slowest
    owner's work; a step costs the slowest thread's reading and owner's work together (about as many barriers per pass:
    chunks of half the size, one barrier each). Chunks are 2^18 positions (`STEP_POSITIONS`, half of
    `CHUNK_POSITIONS`, so the two sets keep room for about as many entries as one set did); the place pass prefetches the
    `offsets` element of the entry 16 ahead, as the count pass does. A cell gets its words in the same order (chunks
    in order, readers' spans in stream order, a bucket in reading order), so the counts, sums and runs are
    `csr_on_pool`'s.
  - the partitioned stage of `LOSAT_X_PAIRPARDISC` (`LOSAT_X_PAIRPARFOLD`) in `LOSAT_X_PAIRPARHOME`'s home loop: a
    strip's scan pushes each seed into its partition's list (`x_pair_seed_part::PartSink`; the partition of the seed's
    diagonal bucket from a table of the 512 buckets made at the stage's start), numbered in scan order, instead of into
    one list that a stable counting sort then cuts by partition (two more passes over the strip's seeds and a copy of
    each 16-byte seed and its 4-byte position). A partition gets the same seeds in the same order with the same
    positions, so its folds and the merge's key order are the same.
  - the folds of that stage (home loop or not) do not record the buckets their inserts change (`insert_t` without
    `TRACK`), and the merge writes back every bucket of each partition: a bucket no fold changed has the stage's chain,
    cells below the stage's occupancy, so writing it back changes nothing. That is one copy of the table's cells per
    stage, where `rebuild` copies the table into each partition at the stage's start; the stages of dc-megablast begin
    with a nearly empty table (at most 256 cells in the 27 stages of the 31,168 cDNAs below).
  The scan into lists and the untracked folds are dc-megablast's only: the partitioned stages of `-task blastn` and
  `blastn-short` (`LOSAT_X_PAIRPAR`, `LOSAT_X_PAIRPARNA`) keep the cut and the tracked folds. `x_reach!` at each pool
  build and each partitioned stage, always the switch's side while it is on. Tests: `csr_on_a_pool_lists_the_chains`
  (`csr_on_pool` and `csr_on_pool_steps` on pools of 2, 3 and 5 threads, chunks of 1, 97, 5,000 and `CHUNK_POSITIONS`
  positions, against the chains of the serial loop), `seed_stage_part_equals_the_reference_fold` (the stage with and
  without the lists and untracked folds, in every pairing with the home loop for each level setting, one scratch
  passing its strip buffers from one form to the other, against the reference fold's hits and table cell for cell),
  the dc-megablast stage test of `x_pair_seed_disc.rs` (both forms in both `LOSAT_X_FOLDLEAN` instances against the
  reference fold) and `LOSAT/tests/blastn_dc_seed_lean.rs` (the reports at 2 and 4 threads, and at 4 with
  `LOSAT_X_PAIRPARHOME=0`, against `=0` at 2 and 4: Sakai against MG1655, a CSR table built on the pool, and 9,800
  letters of LC738874 against LC738868, a table of chains; with the sides of `LOSAT_X_REACH`, of `LOSAT_X_DCCSR`,
  `LOSAT_X_DISCLUTPAR` and `LOSAT_X_PAIRPARFOLD` too).
  Probe (v4-A15 s15-s18, 2026-10-26/28, exp/a15-csrpool; workstation 2x Xeon Gold 6338, node 1 booked through its FIFO,
  16 / 8 physical cores with the siblings idle, `numactl --membind 1`, the arms in rotated order, 16 rounds at 16
  threads; dc-megablast of 31,168 D. melanogaster cDNAs against 3 Mb of chromosome 2L, `-subject`, every output NCBI's
  5c357f81): dev's form 1.441 s, 147.07 G instructions, 58.39 G cycles, max RSS 237 MiB; the lean reader, the scan into
  lists and the untracked folds x0.957 (cycles x0.946, 133.04 G instructions, 221 MiB); with the steps as well (this
  switch) x0.951 (median x0.952, no round slower, cycles x0.939, 137.12 G instructions, 220 MiB), at 8 threads x0.946.
  Of the parts (s16, the same window): the untracked folds -2.7 G instructions and -0.5 G cycles; the scan into lists
  -4 G instructions and -15 MiB (the strip buffers' copies) but about the same cycles (its stores go to buffers other
  cores read in their folds); the steps against the lean reader alone -0.45 G cycles of the build (the waits of two
  barriers per chunk, each waiting for the slowest thread, not the overlap of reading and owner's work: s15's form
  taking one entry after each word read gained no more). Chunks of 2^19 positions took 55.42 against 54.75 G cycles
  (screening on node 0). One thread takes none of these paths (no pool, no partitioned stage): 117.68 G instructions as
  dev's.
  Pull request A/B (v4-A15 s19, 2026-10-28; 7466dbc1b against dev 1ad262297, a byte copy of dev's binary (A/A) and the
  pull request's binary with `=0`; node 1 as above at 16 threads unless noted, every arm's outputs the same, NCBI's
  5c357f81 for the 31,168 cDNAs; median of the per-round ratios, pull request / dev [dev's copy / dev]): dc-megablast
  of the 31,168 cDNAs x0.951 (24 rounds, none slower; 1.418 -> 1.348 s, CPU x0.947, max RSS 235 -> 220 MiB) [0.997], at
  8 threads x0.944 (12 rounds, none slower; 2.518 -> 2.377 s, 212 -> 200 MiB) [0.998], against the 3 Mb as `-db` x0.953
  (12, none slower; 129 -> 120 MiB) [1.000]; of 1,775 cDNAs x0.951 (40, none slower; 98 -> 93 MiB) [1.000]. The small
  stages, inside the A/A spread: 236 cDNAs (two stages, 1.37 M seeds, 53 hits; 45 ms) 0.997 [1.001] and 7 cDNAs (no
  hit) 0.995 [0.992]; with `LOSAT_TIMING` (node 0, 8 runs per arm) the merge of the 236 cDNAs takes under 1 ms with and
  without the switch, and the folds 0.033-0.040 s against 0.040-0.043 s. Other tasks (the switch off their paths):
  megablast of the 1,775 / 31,168 cDNAs 0.998 / 0.973 [0.999 / 0.968], the 31,168 with `LOSAT_X_QBATCHPAR=0` 1.006
  [0.986]; blastn of the 1,775 / 5,000 cDNAs 1.001 / 0.999 [0.996 / 1.002], the 31,168 with `LOSAT_X_QBATCHPAR=0` 1.005
  [1.008]; blastn-short of the 236 cDNAs 1.001 [0.997]; max RSS of these within the A/A spread. `=0` against dev:
  0.993-1.005 in every case. One thread (node 0, `perf stat`, outputs the same): instructions of dev, the switch and
  `=0` within 0.01 % (31,168 cDNAs 117.750 / 117.751 / 117.749 G; 1,775 cDNAs dc-megablast, megablast and blastn too).
- `LOSAT_X_BNSEEDLISTS=1` (BLASTN `-task blastn`, `megablast` and `blastn-short`: the partitioned stages of
  `LOSAT_X_PAIRPAR` and `LOSAT_X_PAIRPARNA` with `LOSAT_X_PAIRPARFOLD`, two threads or more, one subject, a
  query block above 8,000 letters; in the strict set from the pull request that added it, 2026-10-28:
  `LOSAT_X_BNSEEDLISTS=0` turns it off) gives those stages the form `LOSAT_X_DCSEEDLEAN` gives dc-megablast's
  (`x_pair_seed_part::seed_stage_part_lists`); each partition gets the same seeds in the same order, so the hits and
  the table are the same:
  - in the home loop (`LOSAT_X_PAIRPARHOME`) a strip's scan pushes each seed into its partition's list (`PartSink`)
    instead of into one list that a stable counting sort then cuts by partition (`produce`: a count pass, the
    partition of each seed's bucket, and a copy of each 16-byte seed and its 4-byte position);
  - the folds (`fold_t`, `fold_na_t` without `TRACK`) do not record the buckets their inserts change, and the merge
    writes back every bucket of each partition (an unchanged one as it was).
  The scans (`scan_strip`, `scan_strip_csr`, `scan_strip_na`) take the receiver as a type parameter (`SeedOut`), so
  the lists are one more instance of each; the stages without partitions and one thread are unchanged. `x_reach!` at
  each partitioned stage, always the switch's side while it is on. Tests: `seed_stage_on_strips_equals_one_scan` of
  `x_pair_seed.rs` (the partitioned stage in both forms on 1 to 8 threads and 2 to 16 partitions, on tables with and
  without level bounds, two chunks in a row on one scratch, against the serial fold) and of `x_pair_seed_na.rs` (word
  sizes 6, 7 and 8, both forms on 2 to 6 threads), and `LOSAT/tests/blastn_bn_seed_lists.rs` (blastn and megablast of
  LC738874 against LC738868 and blastn-short of 700 24-mers of LC738868: the reports at 2 and 4 threads and at 4 with
  `LOSAT_X_PAIRPARHOME=0` against `=0` at 2 and 4, with the sides of `LOSAT_X_REACH`, `LOSAT_X_PAIRPARFOLD` and the
  stage's switch).
  Probe (v4-A15 s20, 2026-10-28, exp/a15-bnlists; workstation as above, 16 threads unless noted, against the 3 Mb of
  chromosome 2L): the cut took 7-8 % of the cycles of blastn-short of 236 D. melanogaster cDNAs (three stages, 313 M
  seeds) and about 2 % of blastn of 31,168 and 5,000 cDNAs (216 M and 35 M seeds; `perf record`, node 0). Time A/B on
  node 1 (dev's form, a byte copy of its binary, this form; every output the same; median of the per-round ratios
  [A/A]): blastn-short x0.972 (16 rounds, none slower; max RSS 408 -> 385 MiB) [1.002], at 8 threads x0.960 [1.000];
  blastn of the 31,168 cDNAs x0.988 [0.999], against the 3 Mb as `-db` x0.991 [1.001] (104 -> 95 MiB), with
  `LOSAT_X_QBATCHPAR=0` x0.993 [0.996] (101 -> 93 MiB); of 5,000 cDNAs x0.988 [1.002]; of 1,775 x0.998 [0.999].
  Pull request A/B (v4-A15 s21, node 1: dev 2087618e6, a byte copy of its binary, d6e69cd1f, and d6e69cd1f with `=0`;
  every output the same; median [95 %], rounds slower, [A/A]): blastn-short of the 236 cDNAs x0.969 [0.966-0.974]
  0/16 [0.997] (2.359 -> 2.285 s, max RSS 416 -> 386 MiB), at 8 threads x0.961 0/8 [1.000] (383 -> 373 MiB); blastn
  of the 31,168 cDNAs x0.986 1/16 [0.999] (392 -> 383 MiB), as `-db` x0.996 [1.002] (103 -> 94 MiB), with
  `LOSAT_X_QBATCHPAR=0` x1.003 8 rounds [1.005] and x0.998 16 rounds [1.000] (102 -> 92-96 MiB); of 5,000 x0.996
  [1.001]; of 1,775 x0.994 [0.998]; megablast of 1,775 x0.994 40 rounds [0.989], of the 31,168 x0.999 [0.985];
  dc-megablast of the 31,168 (not reached) x0.997 [0.999]. Max RSS rises in no case. `=0` against dev 0.996-1.005.
  The one case it does not help: megablast of the 31,168 cDNAs with `LOSAT_X_QBATCHPAR=0` at 16 threads, x1.020 in 12
  rounds and x1.012 [0.998-1.024] in 40 (25 slower; A/A 0.999; CPU x1.013 in both), at 8 threads x1.004 [0.980-1.021]
  (A/A 0.992). Its partitioned stages are small: 25 stages, 131 k seeds, 15 seeds a strip, so about one per partition,
  which the lists put in 16 vectors per strip where the cut wrote one; `[TIMING]` fold and merge the same,
  instructions +0.1-0.2 % at 16 threads and +0.02 % at 8, page faults the same (both arms 70-150 k, run to run), sys
  time +0.03-0.05 s (node 0, `perf stat`). One thread (node 0, `perf stat`, outputs the same): instructions of dev,
  the switch and `=0` within 0.01 % (blastn-short of the 236 cDNAs 260.834 / 260.821 / 260.821 G; 1,775 cDNAs
  blastn, megablast and dc-megablast too).
- `LOSAT_X_SEEDPIECE=1` (BLASTN `-task dc-megablast`, `blastn`, `megablast` and `blastn-short`: the partitioned stages
  of `LOSAT_X_DCSEEDLEAN` and `LOSAT_X_BNSEEDLISTS` with `LOSAT_X_PAIRPARHOME`, two threads or more, one subject at
  a time, masked or not, a query block above 8,000 letters; memory; in the strict set from the pull request that added it,
  2026-11-12: `LOSAT_X_SEEDPIECE=0` turns it off; a number from 2 to 131,072 sets the seeds of a piece, any other
  value or none the built-in 16,384) holds a strip's seeds in pieces of a fixed size instead of in one list per
  partition and strip (`x_pair_seed_piece.rs`, exactness argument in its module comment). NCBI scans into an offset
  array of 4,096 + `longest_chain` pairs, stops when it is full and extends those pairs before the scan goes on
  (`blast_nascan.c` `MB_ACCESS_HITS`, `na_ungapped.c` `BlastNaWordFinder`); the strips stage did not stop, and a
  strip's lists waited until every partition had folded them, each keeping the largest capacity any strip had needed
  (on dc-megablast's 5 Mb chunks at 16 threads about 80 MiB, nearly all capacity left by main-diagonal runs). Now:
  - the scan kernels' callbacks return whether the scan goes on (the reference callers always `true`); a strip's scan
    (`scan_strip_from`, `scan_strip_disc_from`, `scan_strip_na_from` with `PIECE`) compares each word's run with the
    piece's room and stops at the first pair it has no room for, inside a run or a chain as well (`Cut`), returning
    the word's offset and where in the word it stopped (`Resume`: the pairs of a CSR cell's or the direct table's run
    it read, or the element of the first or second template's chain); the words still in the CSR's prefetch ring are
    dropped, and the next piece scans again from that word, going on in its run or chain from there
    (`for_each_hit_from`, `for_each_hit2_from`), so no pair is read twice; a run the piece has room for goes through
    the strips' own loop (`Cut::fit`), only one that may not fit through the loop that tests the room before each pair
    (`Cut::run_cold`), so that the loads of the inputs `seed_of_pair` reads stay out of the loop as in the strips' scan
    (a closure called from both loops stayed a call per pair, and a room test before each pair kept those loads in
    the loop: about 30 and 17 instructions more per seed, dc-megablast of 31,168 cDNAs x 3 Mb at 4 threads, `perf`);
    for dc-megablast this is the scan with `LOSAT_X_DCEMITHOIST=0`: the block scan (`x_dc_emit.rs` `block`) reads none
    of those inputs for a pair and tests the room before each one;
  - a piece is an arena of 16,384 / 64 + P blocks of 64 seeds with their positions (20 bytes each; P partitions,
    rounded up to a multiple of 4), each partition's seeds a chain of blocks in scan order: its first block (block p),
    then runs of 4 blocks (a page of seeds) taken in order from the front of the arena, and once those are given out
    single free blocks of other partitions' runs; so a piece touches the pages of its seeds from the front, a slot
    keeps those of its largest piece, and a partition's seeds after its first block lie in pages of seeds of its own,
    which the hardware prefetches of the fold do not leave (equal lanes, one per partition, touched a page of every
    lane a partition had a seed in, whatever its seeds: megablast Sakai x MG1655 `-db` at 16 threads, peak 1.3 MiB
    over the strips'); the arenas are a pool of 3 T + 2 (T threads), the last two
    for the strip the slowest partition is in alone, and a piece takes the slot of a piece every partition has folded
    before a slot no piece has used (as the strips take a new buffer only when none can be given back). The pool's
    seeds and positions are two buffers kept in the subject scratch, each slot a region of them, each allocated once
    with a capacity above glibc's ceiling of the mmap threshold (`x_mapped::x_unthresholded_capacity`) and not
    initialized: glibc maps them, their free leaves the threshold as it is, and only the pages of the blocks pieces
    wrote are resident (an arena allocated by itself, 266-328 KiB, was mapped and its free raised the threshold to its
    size, so that later blocks of up to that size came from the heap's arenas and stayed resident: blastn of the
    cDNAs x 3 Mb at 16 threads, peak 1.13-1.15 of the strips'; the regions of the seeds begin on a page). So the stage
    holds at most (3 T + 2) x (16,384 + 64 P) x 20 bytes whatever the subject, the query or the density of the seeds:
    17 MB at 16 threads, 79 MB at 64;
  - the folds read a piece's slot and arena without a lock: the producer writes the piece's slot in a ring (the strips
    within reach of the slowest partition x the pool's slots) before the strip's count, and the arena is written only
    by the participant that took the slot and read once the piece is counted, until every partition has folded it (a
    lock of the strip's list of slots and of the slot, taken by every partition for every piece, wrote lines the
    others read: blastn-short of 30,000 short queries x 3 Mb at 16 threads, the participants' loads served from another
    core's cache x4 those of the strips stage);
  - a participant makes a strip's pieces one after another while the pool has a slot a piece gave back for the next
    one, and parks the rest of the strip when it has none (any participant goes on with it), so no helper waits
    holding a strip half-scanned, the stage's arenas grow only at a turn's first piece, and a thread leaves a strip's
    scan for its folds only when the pool has no slot for the strip's next piece (one piece per turn cut
    blastn-short's strips into 2.3 turns on average and its folds took +1.2 % cycles at the same instructions, their
    loads missing L1 evenly more); a partition folds the pieces of a strip in order, then the next strip, and
    the positions count on across a strip's pieces, so the keys, the hits' order and the appended cells' numbers are
    those of the strips.
  `x_reach!` at each such stage, always the switch's side while it is on. Tests: the part tests of
  `x_pair_seed_part.rs` (`seed_stage_part_equals_the_reference_fold` in pieces of 1, a few and hundreds to thousands
  of seeds on 1 to 8 threads and 2 to 17 partitions; the nested parallel call of #218, the stalled stage and the
  panicking participant in pieces), `seed_stage_on_strips_equals_one_scan` of `x_pair_seed.rs` and
  `x_pair_seed_na.rs` and `disc_two_hit_stage_on_strips_equals_one_scan` (the real kernels in pieces of 1 seed, a few
  and hundreds), and `LOSAT/tests/blastn_seed_piece.rs` (dc-megablast, blastn, megablast and blastn-short: the
  default at 2 and 4 threads and pieces of 3 to 97 seeds at 2 and 3 threads against `=0`, with the sides of
  `LOSAT_X_REACH`).
  Evidence (line EB s20, 590657d1 against dev 159c675a, 16 threads, 8 rounds, same output): peak memory blastn-short of
  30,000 short queries x 3 Mb 0.59 (182 -> 107 MiB), dc-megablast Sakai x EDL933 0.86, dc-megablast and blastn of 31,168
  cDNAs x 3 Mb 0.88 / 0.96 (`-subject`) and 0.94 / 0.97 (`-db`), megablast within the null arm's range; run time within the
  null arm's range except blastn-short +0.9-1.1 % (its folds' loads miss L1 evenly more: a fold unit per piece, 2.3 per
  strip) and blastn cDNA x 3 Mb at 4 threads +0.5 % (the store mapped again in every query batch: +27 % page faults).
- `LOSAT_X_BNCSR=1` (BLASTN `-task blastn` and every task with word size 9, 10 or 11 that builds the contiguous
  two-stage table of `build_mb_lookup`, `-subject` and `-db`, any thread count, speed; in the strict set from the pull
  request that added it, 2026-10-25 (perf/bn-csr, evidence at the end of this entry): on unless it is `0`) lays out the
  chains of that table as CSR, as `LOSAT_X_DCCSR` does for a discontiguous table (`blastn/x_bn_csr.rs`, argument in
  its header; since #2294 its scans also take each word's run from the head element their ring hands over, the
  form of BNRANKONCE, which merged into it): `offsets[cell] .. offsets[cell + 1]` of `qs` holds the cell's 1-based query offsets in the chain's
  order, newest first for the megablast-type table (word size 11's) and in reading order for the table that stands
  for NCBI's small table (`ascending_cells`, its count kept two elements later so that the place pass moves each
  cell's cursor up from the run's start), built from the fill's own words by a count pass, a running sum (which also
  makes the fill's presence vector and longest-chain counters) and a place pass, instead of NCBI's `hashtable` /
  `next_pos`, which are then not allocated (`qs` has one element per word where `next_pos` had one per query
  position). Only tables of `lut_word_length` 8 to 11 without database word counts and without `BLEMIR_DEBUG` whose
  word loop reads at least a quarter as many positions as the table has cells get it: with NCBI's choice of table, a
  query batch of 1,048,576 positions or more (about 524 kb, both strands) at word size 11, 262,144 at 10, 65,536
  (and 16,384 for the reading-order table of 4^8 cells) at 9; word sizes 12 and above build 4^11-cell tables only
  below that size and keep their chains, and so do megablast's 4^12-cell tables below `LOSAT_X_MBCSR`'s rule. Such a table
  builds its `offsets` in the batch loop's kept table (`LOSAT_X_MBLUTKEEP`) and gives it back when the batch drops it.
  With a search pool of two threads or more (where PAIRPAR's fill would run) the table is built on the pool
  (`x_mb_lookup_once::csr`): the readers of `LOSAT_X_MBLUTONCE` put each chunk's words into the owners' sub-ranges of
  its arena, once to count and once to place (so the build holds one chunk's words, the fill's arena, not the whole
  query's), each thread owns a contiguous run of cell blocks, and the whole build is one `rayon::broadcast` whose
  threads pass a spin barrier between the reading and the owners' work of each chunk. The scans read a word's run
  instead of walking its chain: the strip scan of PAIRPAR (`scan_strip_csr`) and the reference scan of a
  two-stage table (`two_stage_scan.rs` `scan_two_stage_lookup`) put the words with hits (after the presence test) through the FIFO of `LOSAT_X_DCCSR`; the
  words, pairs and their order are the chain walk's. `for_each_hit`, `count_hits` and the masked-word test of
  `s_TypeOfWord` (`contains_hit`) read the run where the table has no chains. The `[TIMING] x_mb_lookup_build`
  interval includes the CSR builds (in `loop` or `pool_fill`), and `[TIMING] x_bn_csr: builds= parallel= words=`
  counts them. The unit tests compare every cell's run with the loop's chain, in both orders and for `lut_word_length`
  8 to 11, the presence vector, the counters and the longest chain, a pool build in both orders (chunks of 1, 97
  and 5,000 positions and the default size, 2 to 40 threads) with the serial one, and a table above the rule built by
  `build_two_stage_lookup` with its chains; `LOSAT/tests/blastn_bn_csr.rs` compares whole reports of the default with
  `=0`. Evidence (workstation, 2026-10-25, tree c14f064f on dev 105e4a60, medians of per-round ratios to `=0`, every
  output equal and AB's equal to NCBI's): 16 threads on node 1, 31,168 dmel cDNAs × dmel 3 Mb `-task blastn`
  `-subject` ×0.854 (0/10 rounds slower, CPU ×0.844), 5,000 cDNAs ×0.877 (CPU ×0.845), 1,775 cDNAs ×0.966 (3/30),
  at `-word_size 9` ×0.768 and 10 ×0.921, the 31,168 against a `-db` ×0.958 and with `LOSAT_X_QBATCHPAR=0` ×0.952,
  megablast (no CSR) ×0.979 (7/16, noise); one thread on one node 0 core (perf stat, user cycles) ×0.80 to ×0.88 at
  1.005 to 1.03 times the instructions; max RSS (time %M with a 2 ms sampler, three runs per arm) not above `=0`'s
  except the 1,775 cDNAs' 82 → 85 MiB (dev 84): 31,168 cDNAs 721 → 712, word size 9 329 → 322 MiB.
- `LOSAT_X_BNCSRPACK=1` (BLASTN, the CSR tables of `LOSAT_X_BNCSR` whose runs list their words newest first: every
  such table but the reading-order one of 4^8 cells, `-subject` and `-db`, any thread count, memory; in the strict set
  from the pull request that added it, 2026-10-29 (perf/bn-csr-pack2, evidence at the end of this entry): on unless it
  is `0`) packs the head of the table (`blastn/x_bn_csr.rs`, `x_pack_on`; `x_dc_csr::Csr::x_bits`): two words per 64
  cells (the cells' presence bits, then the number of non-empty cells before them) and one `offsets` element per
  non-empty cell and one more, indexed by that rank, instead of one element per cell. A table of 4^11 cells has
  4,194,305 offsets (16 MiB) per build, of which a query batch of about 1 Mb of `-task blastn` fills 1.2-1.6 M; the
  packed head is 1 MiB of bits and ranks and 4.6-6.1 MiB of offsets. A packed table has no size rule: every
  newest-first table of `lut_word_length` 8 to 11 is laid out as CSR and packed, also below `LOSAT_X_BNCSR`'s rule
  (the first and last query batch of a run, a run of one small batch, megablast's tables of 4^11 cells or fewer).
  Below the rule those batches built chains on the batch loop's kept table (`LOSAT_X_MBLUTKEEP`), whose pages past the
  start a packed head writes were then first mapped by the chains' zeroing at the end of the run (16 threads, 5,000
  cDNAs: max RSS 2 MiB above dev at the run's last 1-3 % while the live data was 12 MiB below it, read with the mmap
  threshold pinned in a diagnostic run, s27 w21). The table's form is chosen once per table (`Csr::x_packed`):
  `Csr::run` and `Ring` are the code of a head of one element per cell, used by every discontiguous table and by a
  contiguous one with the switch off, and the contiguous scans (`scan_strip_csr`, generic over
  `x_dc_csr::XHead`, the reference scan's `x_scan_csr!` in `scan_two_stage_lookup`, a macro expanded once per
  head form, and that scan's `x_scan_tiled` for a packed head, `LOSAT_X_BNSCANTILE`) compile each form's scan on its
  own (the
  dc-megablast and `=0` scans have dev's instructions). The packed ring (`XRingPacked`) drops a word of an empty cell
  (its run is empty, so the emit would read nothing) and prefetches the rank's two offsets; the one-word answers of
  the lookup (`for_each_hit`, `count_hits`, `contains_hit`) read either form (`Csr::x_run_any`). The build counts each
  word into one byte per cell (`x_count8`: up to 255, the words past 255 of a cell in a map of the thread that owns
  the cell; 4 MiB for 4^11 cells), takes each block's presence bits from its 64 bytes (`x_presence8`, eight bytes at a
  time without a branch), writes the blocks' ranks and the counts by rank (`x_rank_counts8`), then the sum pass
  (`x_sum_packed`: the running sums of the non-empty cells, and the presence vector and helper counters that
  `sum_cells` gives over the same cells) and the place pass by rank. The bytes are the first `cells` bytes of the run
  list's capacity (`qs`, which has room for every position the word loop reads and for the bytes), zeroed by the
  cells' owners; the place pass writes the run list only after the last count is read, so the build allocates nothing
  more and frees nothing in the middle of a batch. The serial build (`x_serial_packed`) and the pool build
  (`x_mb_lookup_once::csr_on_pool`: each owner counts, marks and ranks its blocks, one barrier to publish its number
  of non-empty cells and one after the ranks) read the words twice, as the build of one offset per cell. With
  `LOSAT_X_MBLUTKEEP` the kept table serves as the packed offsets (with nothing kept, the build gets room for
  `cells + 2` elements that nothing has written, which a later chains build of the loop takes), and the keep's zeroing
  writes every cell of a chains build, also those no packed build wrote (`Keep::take`; its entry). The runs, their
  order, the presence vector and the counters are those of the unpacked head, so every value read from the table is the
  same. Not packed:
  the reading-order table (4^8, `ascending_cells`; it keeps the size rule), the discontiguous tables of
  `LOSAT_X_DCCSR` and megablast's 4^12-cell chains (below `LOSAT_X_MBCSR`'s rule). The CI fixtures do not reach the reading-order table (it needs
  `-word_size 9` with a query batch of 16,384-21,000 positions), so its reach row is a gap. The tests of the chains'
  fill (`LOSAT/tests/blastn_mb_fill.rs`, `blastn_mb_lookup_once.rs`, `blastn_mb_lut_keep.rs`) run `-task blastn` with
  the switch off, which keeps the small tables' chains. Tests:
  `x_dc_csr::tests::{a_packed_head_gives_the_same_runs_and_the_ring_skips_empty_cells,
  byte_counts_give_the_presence_ranks_and_exact_counts}`, `x_bn_csr::tests::the_packed_head_lists_the_chains_too`
  (packed and unpacked against the loop's chains, presence vector, counters and longest chain, `lut_word_length` 8-11,
  with cells of 255, 256 and 1,200 words), `x_mb_lookup_once::tests::csr_on_a_pool_is_the_serial_build` (the pool
  build in chunks of 1 to 2^19 positions on 2 to 40 threads against the serial one, with those cells in half the
  rounds) and `LOSAT/tests/blastn_bn_csr.rs` (the whole search with `LOSAT_X_BNCSRPACK=0`: the same reports, and both
  reach sides: word size 11 packed, word size 9 the reading-order table). Evidence (workstation 2x Xeon Gold 6338,
  2026-10-29, perf/bn-csr-pack2 bebbad34 on dev ee39301d: three arms in one window, dev, the branch and the branch
  with `=0`, order rotated per round, medians of per-round differences and ratios, one output per cell; D.
  melanogaster cDNAs (AB 31,168, C5 5,000, C4 4,000, Q300 / Q500 the first 107 / 180 of them, one query batch below
  `LOSAT_X_BNCSR`'s rule) against the first 3 Mb of chromosome 2L, DB the same 5,000 cDNAs against those 3 Mb as
  `-db`, MB megablast of the 31,168; node 1 through its FIFO, `numactl --membind 1`, peak RssAnon and VmHWM sampled
  every 2 ms): 16 threads (8 rounds; C5, DB, Q300, Q500 10), peak RssAnon dev -> branch in MiB with the median of
  per-round differences and the rounds above dev, then wall: AB 100.5 -> 89.8 (-10.7, 0/8) x0.991, AB at 8 threads
  69.6 -> 55.7 (-13.1, 0/8) x0.990, at 32 125.6 -> 116.6 (-9.0, 0/8) x0.993, C5 84.6 -> 72.7 (-11.7, 0/10) x0.985, at
  8 60.2 -> 48.4 (-11.9, 0/8) x0.987, at 32 97.1 -> 86.0 (-10.6, 0/8) x0.997, C4 80.8 -> 71.7 (-8.3, 0/8) x0.978, DB
  82.0 -> 73.4 (-9.0, 1/10) x0.983, Q300 32.8 -> 17.9 (-14.9, 0/10) x0.955, Q500 37.6 -> 21.8 (-15.8, 0/10) x0.977, MB
  169.5 -> 167.6 (-1.0, 4/8) x0.983; `=0` against dev -3.7 to +2.9 MiB and x0.997-1.023; control dc-megablast (AD, the
  31,168 cDNAs) -4.6 MiB, x0.994, instructions x1.0001. One thread (node 0 CPU 22, sibling idle, same three arms, 8
  rounds, perf stat): AB 57.7 -> 47.0 MiB (-10.7, 0/8) x0.993, C5 53.5 -> 40.8 (-12.7, 0/8) x0.990, Q500 30.5 -> 17.0
  (-13.4, 0/8) x0.900; MB 132.4 in every arm (the branch 4 KiB above dev: its peak is in a batch of 4^12-cell chains,
  which the switch does not change) x0.999; AD instructions x1.0000 of dev (`=0` x1.0000), wall x0.993. Earlier forms:
  three readings of the words (a presence pass first): the same RssAnon, wall x0.973-1.006 but cycles x1.010-1.020 at
  16 / 32 threads (`[TIMING] x_mb_lookup_build` 2.755 -> 3.539 s at AB n16, the scan 8.711 -> 8.469 s), hence the byte
  counts; the byte counts in a vector of their own, freed after each build: cycles x0.977-0.987, but TLB shootdowns 6
  k -> 121 k at AB n16 and DB n16 x1.021 in wall (each trim interrupted every thread), hence the bytes in the run
  list's capacity; without the keep's change, ~3,000 flushes per run (49 k shootdown interrupts at 16 threads) from
  the chains build that followed packed builds; one `Csr::run` / `Ring` for both forms (a test of the form per word
  and per call): dc-megablast x1.009 of dev at one thread with the switch on or off, hence a scan per form; the size
  rule kept for packed heads: c516 / db16 max RSS +2.4 / +1.9 MiB over dev (7/10 rounds), hence no rule.
- `LOSAT_X_PAIRPARDISC=1` (in the strict set since 2026-10-17 (perf/perfmb-default-bundle, evidence at the end of this entry): on unless it is `0`; it does not depend on PAIRPAR) blastn `-task dc-megablast`, one query-subject pair
  on a pool of 2+ threads (or on one thread, a subject or chunk task of the pool included: `LOSAT_X_BNDCONE`): the two-hit seed stage of a subject chunk with a discontiguous megablast
  table (one or two templates) and the diagonal hash (query block over 8000 letters, `scan_range`
  0, a subject masked or not, which the thread searches by itself or, since #2552 on one thread, as a task, no debug or trace). The pool threads scan strips of the subject
  (the words, and both templates' chains, in NCBI's order; `LOSAT_X_DCEMITHOIST`), and the owner thread folds the pairs in scan order through a copy of the two-hit
  diagonal-hash code (window test, `s_TypeOfWord`, ungapped extension, every insert;
  `blastn/blast_engine/x_pair_seed_disc.rs`). The helpers scan at most two strips per thread
  ahead of the owner and reuse the owner's consumed buffers. The owner's fold is the slower side
  for dc-megablast (most pairs reach the diagonal hash), so the stage stops gaining at about 4
  threads. Anything else (contiguous tables, which PAIRPAR takes in one-hit mode) runs
  the original code. With `LOSAT_TIMING` a
  `[TIMING] x_pairpardisc_seed` line gives the strips, seeds and the owner's fold, scan and wait
  time. Test: `LOSAT/tests/blastn_pairpar_disc.rs`.
  Default ON since 2026-10-17 (perf/perfmb-default-bundle; workstation (2x Xeon Gold 6338, 16 physical cores of one
  node with their siblings idle, alternating rounds, every output the expected one; perf-mb
  `logs/defaultset_ws_report.md` unless named); a reduction is 1 - with / without the switch, the other switches of
  the candidate set on): dc-megablast of 1,775 / 3,492 / 31,168 D. melanogaster cDNAs against 3 Mb of chromosome 2L
  (`-subject`) at 16 threads -73.8 / -71.0 / -62.3 % wall, at 4 threads -62.4 / -61.6 %; megablast and blastn: it
  does not act. Max RSS +10-72 MiB, below NCBI `-db` in every cell (494 vs 700 MiB at 16 threads on the 31,168
  cDNAs). Its helpers only yield on wasm32 (`std::thread::sleep` panics under the browser's WASI shim).
- `LOSAT_X_PAIRPARDISCARR=1` (in the strict set since 2026-10-20 (perf/dc-seed-batch, evidence at the end of this
  entry): on unless it is `0`; it does not depend on `LOSAT_X_PAIRPARDISC`)
  blastn `-task dc-megablast`, one query-subject pair on a pool of 2+ threads (or on one thread, a subject or chunk task of the pool included: `LOSAT_X_BNDCONE`):
  the two-hit seed stage of a subject chunk whose query block has NCBI's diagonal array instead of the hash (`kQueryLenForHashTable`: at most 8000
  letters with both strands, so a query of at most about 4000 bases; `LOSAT_X_PAIRPARDISC` takes the hash only).
  Same scope otherwise (`scan_range` 0, a subject masked or not, which the thread searches by itself or as a task on one thread, no debug or trace). The pool threads scan
  the strips of `LOSAT_X_PAIRPARDISC` (same kernel, same strips), and the owner thread folds the pairs in scan
  order through a statement-for-statement copy of the two-hit diagonal-array branch of `extend_offset_pairs`
  (`s_BlastnDiagTableExtendInitialHit`: the diagonal masked by `diag_mask`, `last_hit` and `flag` in
  `hit_level_array`, the hit length as a byte in `hit_len_array`; `fold_two_hit_array` in
  `blastn/blast_engine/x_pair_seed_disc.rs`). The array of such a block has at most 8192 + window diagonals, and
  its chunks carry few pairs (31,168 cDNAs against 3 Mb: 10 chunks, 42,107 seeds in all, against 188.7 M in the
  27 hash chunks); the stage replaces the one-thread scan of the whole subject, which NCBI's `CBatchSizeMixer`
  brings once per small batch (a batch of one short cDNA after a large batch).
  Anything else runs the original code. With `LOSAT_TIMING` a `[TIMING] x_pairpardiscarr_seed` line
  gives the chunks, strips, seeds and the owner's fold, scan and wait time. Test:
  `LOSAT/tests/blastn_pairpar_disc_arr.rs`.
  Default ON since 2026-10-20 (perf/dc-seed-batch; workstation (2x Xeon Gold 6338, node 1 booked through its FIFO,
  8 / 16 / 32 physical cores with the siblings idle, `numactl --membind 1`, rotated rounds, every output the
  expected one; v4-D `results/v4d10_probe1`); a ratio is the median of the per-round with / without, 65a2283b
  against origin/dev 7e73ec9c, both built on that machine): dc-megablast of 31,168 D. melanogaster cDNAs against
  3 Mb of chromosome 2L (`-subject`) in the batch loop (`LOSAT_X_QBATCHPAR=0`) x0.950 / 0.918 / 0.900 at 8 / 16 / 32
  threads (its 10 array chunks took 0.024 s each on one thread; `[TIMING] scan_lookup` summed over the batches
  1.57 -> 1.35 s at 16 threads), by default (QBATCHPAR slots, removed on 2026-10-28) x0.974 / 0.996 / 1.006; 1,775 cDNAs (the batch loop
  by default) x0.919 / 0.879 at 8 / 16 threads, x0.996 at one thread (8 rounds; the stage needed a pool then: see
  `LOSAT_X_BNDCONE`); 31,168
  cDNAs at one thread x1.004 (2 rounds); megablast and blastn of 31,168 cDNAs at 16 threads x0.991 / 0.999 (it
  does not act there). Max RSS unchanged in every cell.
- `LOSAT_X_PAIRPARNA=1` (in the strict set since 2026-10-20 (perf/bn-short-strip, evidence at the end of this entry): on
  unless it is `0`; it does not depend on PAIRPAR) blastn with a lookup
  table that is not two-stage (the lookup width is the word size: `-task blastn-short`'s word 7, and word sizes 4 to 8
  when the table has enough entries), one subject of up to 5 Mb (a longer one is searched in chunks in parallel already)
  and a query block on a pool of 2+ threads: the one-hit seed stage of the chunk with the diagonal hash (query block over 8000
  letters, both strands counted, so about 4000 query letters; `window_size` and `scan_range` 0, unmasked subject, no
  debug or trace). The pool threads scan strips (512 x max(threads, 4) of them, at least 512 subject offsets each: 512
  offsets on 3 Mb from 12 threads on) with the scan kernel of the reference
  (`scan_na_lookup` in `blastn/blast_engine/na_scan.rs`, which `run.rs` calls after
  `if two_stage_lookup_ref.is_none()`), each lookup hit becoming a seed, and the
  pairs are folded in scan order through a copy of the reference's one-hit diagonal-hash code
  (`last_hit` test, `s_TypeOfWord`, the ungapped extension on the context's query slice, the cutoff, every insert;
  `blastn/blast_engine/x_pair_seed_na.rs`); with `LOSAT_X_PAIRPARFOLD` (default) the fold is split by diagonal-hash
  bucket over the threads, without it the owner folds. Every lookup hit is a seed here (about 100 per subject offset for
  30,000 24-mers against 3 Mb), so the helpers scan at most two strips per thread ahead of the slowest fold. Anything
  else (the diagonal array of a query block up to 8000 letters, such as a few primers; one thread; several subjects or
  subject chunks searched in parallel) runs the original code. Before it, blastn-short against one subject ran on one core at any thread count. With `LOSAT_TIMING` a
  `[TIMING] x_pairparna_seed` line gives the strips, seeds and the fold, scan and wait time. Tests:
  `LOSAT/tests/blastn_pairpar_na.rs`, `x_pair_seed_na.rs` `seed_stage_on_strips_equals_one_scan`.
  Default ON since 2026-10-20 (perf/bn-short-strip; workstation (2x Xeon Gold 6338, node 1 booked through its FIFO,
  16 physical cores with the siblings idle, `numactl --membind 1`, rotated rounds, every output the same bytes in every
  arm; v4-B `results/b13ab`); a ratio is the median of the per-round with / without, a718932f (the switch opt-in, same
  code paths) built on that machine): blastn-short of 30,000 24-mers (taken at even steps from the subject) against
  3 Mb of D. melanogaster chromosome 2L (`-subject`, `-evalue 0.001`, outfmt 6) x0.510 / 0.284 / 0.189 / 0.094 at 2 /
  4 / 8 / 16 threads (30.3 -> 2.97 s at 16 threads, where NCBI 2.17.0 `-db` takes 29.4-29.8 s on one core), x1.001 at
  one thread (the stage needs a pool); 30,000 queries of 18-30 nt x0.110 at 16 threads (34.3 -> 3.78 s); outfmt 0
  x0.140 at 16 threads. Max RSS 191-197 -> 238 / 270 / 275 / 304-311 MiB at 2 / 4 / 8 / 16 threads (the seeds of the
  strips in flight and one table per partition), below NCBI's 392 / 414 MiB at 1 / 16 threads. `-task blastn` (the
  megablast table, where the switch does not act) at 2 threads: same instructions (7.50 / 7.51 G) and cycles. At 8 and
  16 threads the threads spend 1.2-1.8x the user time of the serial scan, mostly waiting for the slowest partition
  (cycles up at equal instructions, sys 2-5 s).
- `LOSAT_X_TBXQFRAMES=1` (TBLASTX, speed; in the strict set since 2026-10-18, on by default, in the pull
  request that added it; evidence at the end of this entry) the SEG of a query batch's frames is made on the search
  pool, one task per frame, instead of one frame after the other before the lookup table is built
  (`tblastx/x_query_frames.rs`, called from `search_query_batch` for every query batch, `-subject` and `-db`). NCBI
  filters the contexts of a batch one after the other (`blast_filter.c:1280-1290`); each task reads and writes only
  its own frame (letters, intervals, unmasked copy) and only reads the `SegMasker`, and SEG's two caches (the memo
  of SEG's entropy and the histogram memo of the fast SEG path) are `thread_local!` tables of a pure function of
  the window's letter counts, so every frame gets the serial loop's intervals. It acts only with a pool of two or
  more threads and two or more frames in the batch; with one thread, a build without the `parallel` feature,
  WebAssembly without `wasm-threads`, the switch off, or `-seg no`, the serial loop runs. The translation of the
  frames stays serial (at most a few ms per batch). BLASTX needs no such switch: its query SEG already runs on the
  pool (at 2+ threads). Tests: the unit tests of `x_query_frames.rs` (pool == serial at 1, 2,
  3 and 7 threads for three SEG parameter sets, with batches of one query and none; a probe called once per frame
  shows that the frames are masked by at least two workers of a 3-thread pool, and by none with the switch off or
  one thread) and `LOSAT/tests/tblastx_query_frames.rs` (off / default equal at 1
  and 4 threads, with several query batches, other SEG parameters and `-seg no`; the reach rows show the pool
  path at 4 threads and not at 1). On by default since 2026-10-18
  (perf/tbx-query-seg-par), on this evidence: the shadow over the TBLASTX fixtures at 2 and 4 threads
  (`check_losat.py`, `ci_fast_regressions.py --programs tblastx --all-cases`) compared 2,910 frames (58,542 intervals) in 242 batches of 200 runs,
  all identical, and every report equals the one without the switch; i9 (8 alternating off/on pairs after a
  warm-up, load 5-9, `LOSAT_TIMING`, every report its frozen sha256), 8 threads, medians: AP027131 x AP027133 (code
  4) SEG 0.223 -> 0.044 s, outside the search 0.381 -> 0.200 s, wall 1.864 -> 1.722 s (on/off 0.92); MelaMJNV x
  PemoMJNVA 0.048 -> 0.009 s, 0.247 -> 0.210 s (0.86); AvCLPV x PsCLPV 0.122 -> 0.024 s, 1.130 -> 1.028 s (0.91);
  NZ_CP006932 against itself 0.208 -> 0.042 s, 4.28 -> 4.22 s (0.96); the first 3 kb of MelaMJNV x PemoMJNVA 0.012
  -> 0.011 s; at one thread both arms run the serial loop (SEG equal; wall ratios 0.96-1.03 within the spread of
  the P and E cores). Max RSS at 8 threads within 2 MiB (AP027131 x AP027133 134-137 MiB, MelaMJNV x PemoMJNVA
  46-48 MiB, 3 pairs).
- `LOSAT_X_QPREPPAR=1` (BLASTN, all tasks; in the strict set since 2026-10-17 (perf/perfmb-default-bundle, evidence at the end of this entry): on unless it is `0`) the BLASTNA encoding of a query batch and the ungapped Karlin blocks of its contexts are made on the search pool
  instead of one query / context after the other (`blastn/blast_engine/x_query_prep_par.rs`, called from
  `search_query_batch`, so for every query batch; `-db` searches too).
  NCBI encodes the queries of a batch into one buffer and computes each context's block in turn
  (`blast_setup_cxx.cpp:500-603`, `blast_stat.c:2754-2784`); both run before the lookup table is built, with no other
  thread working (about 0.03 s per 5 Mb batch; 5 % of a batch at 4 threads, 11-14 % at 8-16). With the switch on and a
  `SearchPool` of two or more threads current, both are ordered parallel maps run with `SearchPool::install`, so on the
  pool of the search that calls them (the whole search pool), never on rayon's global pool. Encoding: the buffer is cut with `split_at_mut` into the span of each
  query (first context start to last context end; the spans must be in query order and disjoint, else the serial function
  runs) and each query writes its own span with the two calls of the serial function, plus context then minus context.
  Blocks: `par_iter().map().collect()` over the contexts (rayon splits them into ranges; the blocks are per context, the
  jobs are not). Exact because the encoding of a query is a function of its letters, its two context offsets and the block
  length (constant tables, and the reverse-complement table, a `OnceLock` that every caller fills with the same 256
  bytes), and the block of a context is a function of its score profile (`compute_karlin_params_ungapped`), which its letter
  counts, the reward and the penalty give. Each thread keeps the blocks of the last 32 profiles it computed, by the profile's
  bits (`blastn/query_karlin.rs`, with or without this switch: 31,168 cDNAs have 62,336 contexts and at most 20 profiles), so a
  kept block is the one that the context alone gives. There is no counter or random generator, results are collected in
  order, and no floating-point operation changes order (the sums are inside one context). It acts only with a pool of two or more threads and two or more queries (encoding) or contexts (blocks);
  with one thread, a build without the `parallel` feature, WebAssembly without `wasm-threads`, or
  the switch off, today's serial code runs. With `LOSAT_X_STATS` (any switch state) `main` prints
  `[X_STATS] QPREPPAR encode_s=<s> karlin_s=<s> fallbacks=<n>`, the summed wall times of the two steps over every batch and the
  fallbacks (counted when the switch is on: batches of two or more queries on a pool whose spans were not in query order
  and disjoint, which the serial function encoded; always 0 in the layout of `search_query_batch`).
  Since 2026-11-01 (line SF S3, family bn-query-read) the switch also makes the DUST masks of the batch on the pool
  (formerly `LOSAT_X_QDUSTPAR`, in the strict set from 2026-10-17, same rule: a pool of two or more threads and two or
  more queries; `blastn/x_query_dust_par.rs`, called from `coordination.rs` `apply_dust_masking`, so by `query_masks`
  for every batch and by `chunk_query_masks` for the parts of a split query; the per-query map is
  `par_iter().map().collect()` in query order with `SearchPool::install`, exact because a mask is a function of the
  query's letters and the three DUST parameters only; `-dust no` has no map at all). With `LOSAT_TIMING` `main` prints
  `[TIMING] query_dust: <s>s` and with `LOSAT_X_STATS` `[X_STATS] QDUSTPAR dust_s=<s> pool=<n>`, the summed wall times of
  the DUST calls and how many of them made their masks on the pool, only when at least one batch was masked. The numbers that justified the parallel masks (QDUSTPAR alone, 16
  threads, workstation): the DUST step of 1,775 cDNAs 0.211 -> 0.019 s, wall 2.19 -> 2.01 s (x0.92); blastn of them
  0.211 -> 0.022 s, x0.91; outputs identical.
  Measured on the workstation (2x Xeon Gold 6338, powersave, node 1 CPUs 32-47 with the siblings idle, `numactl
  --membind`; `-outfmt 6`, subject 3 Mb of D. melanogaster 2L; both arms run the same binary with `LOSAT_X_PAIRPARDISC`,
  `LOSAT_X_QBATCHPAR` (removed on 2026-10-28), `LOSAT_X_DIAGLV`, `LOSAT_X_PAIRPARFOLD`, `LOSAT_X_QDUSTPAR` and `LOSAT_X_DISCLUTPAR`, the off arm
  carries an unread `XOSAT_X_QPREPPAR=1` of the switch's length; alternating pairs, the order rotated per round, a
  discarded warm-up run before each pair; at most 1 other CPU busy at start and end of every run), dc-megablast, medians,
  on/off wall (per-round ratio median, range): (a) 1,775 cDNAs (5.0 Mb) 4 threads 0.653 -> 0.629 s (0.966, 3 rounds), 16
  threads 0.498 -> 0.475 (0.941, 4 rounds); (b) 3,492 cDNAs 4 threads 1.243 -> 1.208 (0.963), 16 threads 0.643 -> 0.596
  (0.922); Ad 31,168 cDNAs (37 batches) 4 threads 10.24 -> 9.73 (0.949), 16 threads 3.43 -> 3.34 (0.974). The two steps
  (`encode_s` + `karlin_s`, one stats run per arm): (a) 16 threads 0.034 -> 0.008 s, (b) 0.100 -> 0.020, Ad 0.55 -> 0.17
  (n16) and 0.53 -> 0.155 (n4). Cycles:u within 4 % (the cycles move with the GHz, 1.9-3.1); max RSS 99 / 99, 103 / 104, 109 /
  111, 194 / 195, 238 / 236, 507 / 510 MiB (off / on, in the order above). Every output equals the sha256 of the
  run without the switch. Tests: the unit tests of `x_query_prep_par.rs` (pool == serial at 1, 2, 3 and 7 threads on random
  queries with N, IUPAC letters, lower case, empty queries, batches of none / one / two, in the production layout of
  `search_query_batch` (which never takes the fallback; also with bytes 0..=255 on pools of 2, 3, 5 and 16 threads), in
  compact layouts with touching spans or sentinel gaps, and in layouts the parallel path refuses (the fallback); blocks bit
  for bit; a probe called once per item shows that both steps run on at least two workers of a 3-thread pool, and on none
  with the switch off, one thread or one item; a caller that is not a pool worker still runs on the given pool (fails
  without `SearchPool::install`); a pool other than the search's and nested calls) and
  `LOSAT/tests/blastn_query_prep_par.rs` (off / on equal at 1 and 4 threads for the four tasks, `-dust no`, other
  scores, `-lcase_masking`, split query chunks, the `[X_STATS]` line).
  Default ON since 2026-10-17 (perf/perfmb-default-bundle; workstation, perf-mb `logs/qpreppar_report.md`,
  alternating rounds): dc-megablast of 1,775 cDNAs against 3 Mb x0.966 / x0.941 at 4 / 16 threads, of 3,492 x0.963 /
  x0.922, of 31,168 x0.949 / x0.974; max RSS within 3 MiB.
- `LOSAT_X_QGROUPPAR=1` (in the strict set since 2026-10-19 (perf/bn-query-groups, evidence at the end of this entry): on unless it is `0`)
  BLASTN, every task, two or more threads, a subject that its owner searches while the pool has nothing else (one
  subject, or several one at a time under `LOSAT_X_BNFEWSUBJ`; every other subject: `LOSAT_X_BNQGANY` below): the
  preliminary gapped loop of a subject chunk and the traceback of the subject run per query on the search pool instead
  of on the thread
  that owns the subject over all queries in one order (`blastn/blast_engine/x_qgroup_par.rs`, dispatched in
  `prelim_hsp_list::gapped_hsp_list` for the preliminary loop and in `traceback_list::traceback_subject_hits` for the traceback). NCBI runs both loops of a subject on one thread with one interval tree
  (`blast_gapalign.c:3850,3917-3922`, `blast_traceback.c:375,404-405`); with one subject (`-subject` with one record,
  the loop's batches of a query file) the look-ahead helpers only computed alignments ahead of that loop, and the two
  loops with the purges and sorts around them were 57 % of a blastn batch's wall at 16 threads (5,000 and 31,168 cDNAs
  against 3 Mb of 2L; v4-D session 8 probe, `results/s8_probe_i9/REPORT.md`). Form: the chunk's ungapped hits are split
  by query in the order the seed stage saved them (a counting sort), each query task sorts its hits with the batch's
  comparator (stable), runs the same loop body (the loop is `prelim_hsp_list::gapped_score_list`, called once on the owner with
  the look-ahead helpers or once per query without them) and purges its list; the purged lists are concatenated in query
  order and sorted by score as before (rayon's stable `par_sort_by` on the search pool for a subject its owner searches
  alone; serially on the owner for the stages of `LOSAT_X_BNQGANY`, which share the pool). The kept HSPs of the traceback
  are the queries' hit lists one after another, so each query's slice runs the traceback loop (`trace_hsp_list`, no
  helpers and no speculative batches in a task), the passes up to the second purge (`traceback_post_purge`) and the score sort,
  final tree and e-values (`traceback_final_list`); the final lists go to the hit lists query by query
  (`SubjectHits::ByQuery`).
  The queries are handed out from an atomic counter, the query with the most HSPs first (ungapped hits per query before
  the preliminary loop, kept HSPs per query before the traceback), each thread with its own tree and alignment
  scratch, made when it takes its first query. The owner takes queries too, and once none is left it blocks until the
  other threads' queries have run: it runs no other job of the pool meanwhile (`x_qgroup_par::run`,
  `xitems::x_each_state`).
  Why exact: the tree answers per context, the purges sort by context first and compare within a context (both the
  preliminary purge and the traceback's two: kept HSPs, then trimmed ones in reverse removal order,
  per context the same in both forms), the re-evaluation and identity test read one HSP and its context's cutoff and
  statistics, the sorts are stable and the serial purges' outputs are ordered by context first, so the concatenation
  in query order of the preliminary lists is the serial purge's output, the stable score sort gives the serial
  `chunk_prelim_hits` element for element, and each query's final list is the serial one: the merge of a subject's
  chunks and `-subject_besthit` see the
  same lists. The owner loop stays (counted as `owner=`) where a stage has fewer than two queries with HSPs or one
  query holds more than a quarter of its HSPs and the loop can have look-ahead helpers (a long genome query: E. coli
  genomes against LC738868; a traceback always counts as such, a preliminary loop when it is its owner's serial call
  over 32 hits or more; with `LOSAT_X_BNQGANY=0` the quarter alone decides), on one
  thread, on the
  diagnostic paths (`-verbose`, `LOSAT_DEBUG_BLASTN`, `BLEMIR_DEBUG`, `BLEMIR_DEBUG_WINDOW`, `LOSAT_DEBUG_COORDS`, the
  blastn trace), which print in the loop's order, and, with `LOSAT_X_BNQGANY=0`, for chunks searched in parallel
  (subjects above 5 Mb; their traceback still runs per query) and with several subjects (the pool searches subjects).
  In that loop the owner does not run other jobs of the pool either, at every setting of both switches: it blocks for
  the slots of a traceback's speculative batch (`traceback_hsp::speculative_batch`) and, at the end of the loop of
  either stage, for the look-ahead helpers (`xahead::with_blocking_helpers`), each of which makes its scratch when it
  joins and drops it when it leaves.
  With the switch on,
  the look-ahead and the speculative traceback (also for megablast) act only where the owner loop stays (in a
  preliminary stage of `LOSAT_X_BNQGANY` also until its cut). The chunk's ungapped hits are grouped by query in place
  (counting-sort destinations, 4
  bytes per hit, applied by swaps), so the stage holds no second copy. The stages' bookkeeping follows the subject's
  HSPs, not the batch's queries (`x_qgroup_par::Census`): the counts, the plan, the slices, the results and their
  concatenation cover only the queries with HSPs (counted in a scratch per thread of 4 bytes per query of the batch,
  zeroed through the queries it touched; the traceback reads the runs of its list, which is in query order), and each
  task's interval tree keeps the batch tree's grid once the task's HSPs need that many cells (64 per HSP; from 1,024
  HSPs on, whatever the ranges), else a grid of at most 64 cells per HSP (`interval_tree::x_group_grid_cells`; the
  grid's size changes no answer). Before 2026-12-25 (branch `perf/paud-d1b-qvola2`) each subject with HSPs paid time and memory in
  proportion to the batch's queries (vectors over all of them, and a grid over the batch's range per job), which a
  `-db` search of many short queries under `LOSAT_X_BNQGANY` paid for nearly every subject. In the per-query form
  the `[TIMING]` steps inside
  the stages (`traceback_alignment`, the purge passes, `reevaluate_ambiguities`, the final tree) are sums over the
  threads, while `gapped_extend` and `traceback_prune` stay the stages' wall times; with `LOSAT_X_BNQGANY`, inside
  subjects searched in parallel (and a long subject's chunk tasks) these two are sums over the threads too, since each
  call adds its own wall time while other subjects' stages run. The one-thread path's instructions
  did not change (workstation, 1,775 cDNAs: blastn +0.003 %, megablast +0.001 %, dc-megablast -0.4 %).
  `LOSAT_X_STATS`: `[X_STATS] QGROUPPAR prelim= prelim_queries= traceback= traceback_queries= owner= uncut= cut=
  cut_queries= posts= helper_items=` when a stage was counted: the stages that ran per query (from their first HSP, or
  after a cut) and their query tasks, `owner=` the times the rule kept the owner loop, and the last five the
  preliminary stages of `LOSAT_X_BNQGANY` (its entry); with
  `LOSAT_WASI_THREADS_DEBUG=1`, `[losat-thread-stage] program=blastn
  stage=prelim_queries|traceback_queries`. Tests: the
  unit tests of `x_qgroup_par.rs` (the rule and the plan's order, the in-place grouping, slices, `run` serially and on a
  4-thread pool, the pooled stable sort on ties) and `LOSAT/tests/blastn_qgroup_par.rs`
  (off / default equal at 1 and 4 threads for the four tasks, masking and other scores, split query
  chunks, the owner rule and the counters); `the_census_gives_the_dense_forms_groups_results_and_order` and
  `interval_tree_tests::a_group_tasks_grid_is_the_batch_trees_once_its_hits_need_it`. Evidence (workstation ws, node 1, CPUs
  32-39 / 32-47 / 32-63 for 8 / 16 / 32 threads, governor powersave, THP madvise; dev 0797cc40 and this branch in one
  window, arms rotated per round, the run's CPUs warmed 3 s before every run; every report one sha per case, equal to
  NCBI's; v4-D `results/d10d_w1_summary.md`): in the batch loop (`LOSAT_X_QBATCHPAR=0`) blastn of 5,000 D. melanogaster
  cDNAs (15.4 MB) against 3 Mb of chromosome 2L took x0.79 / x0.62 / x0.51 of the loop's time at 8 / 16 / 32 threads
  (2.59 -> 2.06, 2.19 -> 1.35, 2.14 -> 1.09 s) and of 31,168 cDNAs (96 MB) x0.81 / x0.61 / x0.50 (14.92 -> 12.04, 12.60
  -> 7.70, 12.64 -> 6.32 s), with max RSS no higher (108-156 against 111-167 MiB) and fewer cycles (31,168 cDNAs at 16
  threads 234 against 344 Gcycles:u); megablast of 31,168 cDNAs and of three E. coli genomes against LC738868 and
  dc-megablast of 31,168 cDNAs x0.98-1.00 (their batches are bound by the lookup and the seed stage). By default
  (`LOSAT_X_QBATCHPAR`'s slots, removed on 2026-10-28, the stages per query only inside slots of two or more threads) the 15 cells took
  x0.95-1.03 of dev's time (medians of 4-8 rounds) at the same max RSS (G2's slots hold about 250 or 320 MiB from run to
  run in both arms), and 1,775 cDNAs (5.4 MB, a file the loop searches by default) x0.80 / x0.65 at 8 / 16 threads with
  blastn (0.93 -> 0.74, 0.80 -> 0.51 s), x1.00 with megablast, x0.97-0.99 with dc-megablast. With this switch the loop
  was still slower than the default slots of that date at 16-32 threads (31,168 cDNAs, blastn 7.70 against 5.89 s at 16 threads,
  megablast 1.23 against 0.96 s), at 121-250 instead of 287-1,484 MiB.
- `LOSAT_X_BNQGANY=1` (BLASTN, every task, 2+ threads, `-db`, `-subject` with several records and subjects above 5 Mb;
  speed; in the strict set from the pull request that added it (perf/paud-d1b-bnqgany, #2078, evidence at the end of
  this entry): on unless it is `0`)
  extends `LOSAT_X_QGROUPPAR`'s per-query gapped stages to every subject: also to the subjects that the pool searches
  in parallel (`use_parallel`: a `-db` search, `-subject` with several records) and to the chunk tasks of a subject
  above 5 Mb (`reuse_prelim_hits` false). Their traceback runs per query from its first HSP. Their preliminary gapped
  stage asks for a thread of the pool that has nothing to do, first while it numbers its hits, before it sorts them
  (`x_ask::idle_meanwhile`): when one came by then, the hits are grouped by query and the stage runs per query from its
  first hit. Otherwise it is the owner loop over the whole sorted list until a thread comes; the hits left then
  run per query (`prelim_hsp_list::cut_rest`), each query's tree filled first with the HSPs the loop has kept for it,
  or, where `LOSAT_X_QGROUPPAR`'s rule keeps the owner loop, in that loop to its end. The loop asks before each hit
  (`blastn/blast_engine/x_ask.rs`; not when the list holds one query's hits, or fewer than four queries' where the
  loop has look-ahead helpers, since the rule of a quarter would keep the loop): with look-ahead helpers, whether a
  helper has claimed an index; without, and before the sort of every stage that asks, whether another thread has taken
  the empty job that the owner posts to the pool, at most one every 1 ms per thread (a stage that ends sooner may not be cut; no result depends on it) and none
  while one waits (rayon's idle workers, the `-db` stream's waiters
  and a thread that waits in a join take it). The threads that then take queries are of the same kind. A `-db`
  search's traceback
  (`database::traceback_listed`) runs them inside its parallel iterator over the listed sequences, in listed order.
  Why exact: each stage's proof is `LOSAT_X_QGROUPPAR`'s, per chunk and per subject, and does not depend on the thread
  that runs it. The hit at which the loop is cut depends on timing and no result does: the HSPs kept for a query
  before the cut are all that its tree holds in the owner loop, in the same order, so each hit left meets the same
  answer, and the purge that follows sorts stably by context first. No deadlock: the owner of a per-query stage, a
  speculative batch or a loop's look-ahead blocks only for items that other threads have taken; those make no
  pool call and wait for nothing, except the look-ahead helpers (`utils/xahead.rs`), which end with their owner's
  loop, and that loop never waits on the pool. The switch acts only within
  `LOSAT_X_QGROUPPAR`'s gate (2+ threads, a search pool, not the diagnostic paths: the batch's `x_qgroup_batch`): with
  `LOSAT_X_BNQGANY=0` or `LOSAT_X_QGROUPPAR=0` the subjects searched in parallel and the chunk tasks keep the owner
  loop to its end (with `LOSAT_X_BNQGANY=0` a subject above 5 Mb searched alone still runs its traceback per query).
  Two things do not follow the switch: each thread in `x_qgroup_par::run` makes its state (tree, alignment scratch)
  when it takes its first query, and the waits of `x_qgroup_par::run` in both stages, of the speculative batch and of
  both loops' look-ahead helpers run no other job of the pool, so with `=0` too a worker traces one listed sequence of
  a `-db` search at a time. For a subject its owner searches alone the switch only narrows the rule of a quarter (above,
  `LOSAT_X_QGROUPPAR`); with `=0` the quarter alone decides. `LOSAT_X_REACH`: the new side where a batch searches
  subjects in parallel within the
  gate (`subject_env`) or a chunk task's gapped stage may ask (`prelim_subject::chunk_hsp_list`; also when no
  thread was idle), the ref side where a batch within
  the gate searches one subject at a time. `LOSAT_X_STATS`: its tracebacks count in `QGROUPPAR`'s `traceback=`; of its
  preliminary stages, `uncut=` those that ran to their end on the owner (lists of too few queries to ask included), `cut=` those cut,
  in the loop or before the first hit, whose rest ran per query (also in `prelim=`), `cut_queries=` their tasks (also
  in `prelim_queries=`), `helper_items=` the tasks that another thread than the owner ran after a cut in the loop, and `posts=` the jobs posted; a cut whose rest
  kept the owner loop counts in `owner=` only, and a stage kept in that loop although a thread came before its first
  hit in `owner=` and `uncut=`. Except `traceback=`, these depend on timing. `LOSAT_TIMING`: inside
  subjects searched in parallel `gapped_extend` and `traceback_prune` are sums over the threads
  (each call adds its own wall time), as noted under `LOSAT_X_QGROUPPAR`. Tests:
  `x_qgroup_par_tests.rs` (lazy states, nested runs, no hang inside the `-db` stream and the look-ahead helpers),
  `database_tests.rs` (per-query jobs inside the parallel traceback against the serial loop with at most one scratch
  per thread, the first error in listed order), `prelim_hsp_list_tests.rs` (a loop cut at every hit against the owner
  loop, the rule of a quarter at 31 and 32 hits), `x_ask_tests.rs`, `LOSAT/tests/blastn_qgroup_par.rs` and `LOSAT/tests/blastn_db_stream.rs` (the
  default, `=0` and `LOSAT_X_QGROUPPAR=0` equal to one thread at 2, 4 and 16 threads, with the reach and the counters).
  Evidence for the form that added the switch, which ran every preliminary stage per query from its first hit
  (workstation ws, node 1, 16 physical cores on a timed booking, 2026-12-22; dev 5ef9078c45 against the
  branch's ce9cafdf9e, m3.py, three rounds with the arm order rotated, wall and max RSS medians; every output equal per
  case and equal to NCBI's): SISTR's megablast (SIS_full: its whole cgMLST query set against its 80-subject database) at
  16 threads 2.915 -> 2.518 s (-13.6 %), max RSS 172.2 -> 166.1 MiB (-3.5 %), at 4 threads 3.730 -> 3.481 s (-6.7 %); a
  pyani-style genome pair (PYA_14100v2696) at 16 threads 10.810 -> 9.320 s (-13.8 %), 68.9 -> 74.8 MiB (+8.6 %);
  KAP_n_exact_w7 at 16 threads 53.87 -> 53.47 s (-0.7 %), 58.3 -> 43.8 MiB (-24.9 %); ABR_vfdb (many small subjects)
  at 16 threads unchanged (9 more rounds: 0.225 s in both arms, 38.1 / 37.3 MiB, rounds 37.0-44.3 / 36.2-44.3 MiB).
  One thread is unchanged (SIS_full 6.604 -> 6.579 s, 122.3 MiB in both): QGROUPPAR's gate keeps `num_threads > 1`,
  since one thread without it (measured 2026-12-14 on node 1, dev 0037756958 against the probe c58be7c1ec on
  `origin/wip/paud-d1b-m0`) gained at most 1.3 % of the time (PYA_14100v2696) and rose more in max RSS on every row
  (+0.8 to +8 %). Until 2026-12-26 the switch also traced a `-db` search's listed sequences most kept HSPs first (the
  figures above include it). Without that order (ws, 16 threads and SIS_full also at 4, dev 0589cb9b55 against the
  same commit without it, 3 to 5 rounds) the wall stayed within the null arm's spread on these rows, and dc-megablast
  of 2,000 mouse cDNAs against the human genome (`-max_target_seqs 5`) took 32.61 -> 32.37 s and 3,012 -> 2,758 MiB
  max RSS (-8.4 %): the order had the heaviest sequences, each decoded whole when its ranges met a fence, traced at
  the same time. `LOSAT_X_BNQGANY=0` took 32.46 s and 2,337 MiB there: the per-query stages of that form cost that
  search 421 MiB and saved it no time.
  Evidence for the form that asks for an idle thread (#2510; ws, node 1, 16 physical cores on a timed booking,
  2026-12-29; dev 2b66b62f07 against 4079bb033c, rounds with the arm order rotated, medians of wall and max RSS, the
  same output in every arm): rmblastn of 8,000 queries against 50,000 sequences 4.771 -> 3.400 s and 34.8 -> 32.1 MiB
  at 8 threads, 2.539 -> 1.868 s and 46.6 -> 39.2 MiB at 16 (`=0`: 3.363 and 1.858 s); megablast of 1e6 reads against
  16S 292.6 -> 259.2 MiB with the wall unchanged; SIS_full at 4 and 16 threads and PYA_14100v2696 at 16 within the
  spread of two copies of dev, where `=0` takes 11 %, 27 % and 16 % more time.
- `LOSAT_X_DIAGLV=1` (in the strict set since 2026-10-17 (perf/perfmb-default-bundle, evidence at the end of this entry): on unless it is `0`)
  blastn, every task, `-subject` and `-db`, with the diagonal hash (query block over 8000 letters): the
  table keeps per bucket an upper bound of the levels of its cells (the largest level an insert wrote since
  the table was made or cleared; 512 values), and a seed's retrieve of its own diagonal returns "no cell"
  without walking the bucket's chain when that bound lies below the seed's level bound: `s_off_pos + 1`
  and, with two hits, at most `s_end_pos - window_size` = `s_off_pos + word_length - window_size` (19 to
  24 below `s_off_pos` for dc-megablast's window 40 and templates 21 to 16), a constant per chunk added
  to `s_off_pos`. A cell below it makes the decisions of no cell (the `last_hit` test; the two-hit window
  test), which are the only readers of the retrieve; the insert still walks the chain itself, and the next
  seed reads only the table, so the bound needs no term for the insert, and the hit list and the table
  are the reference's (`blastn/blast_engine/x_diag_lv.rs`, exactness argument in its header). It acts in
  the two reference scans (`extend_offset_pairs` for the two-stage tables, and `scan_na_lookup` for the
  other tables, which blastn-short's word 7 reaches; not with debug, trace or window diagnostics, which
  print the values read) and in the strips folds of PAIRPAR and `LOSAT_X_PAIRPARDISC`; the off-diagonal
  retrieves (`scan_range`) stay walks. It has no rule of its own: the diagonal array (a query block of 8000
  letters or fewer) is NCBI's other structure, so it is not recorded (`LOSAT_X_REACH`; class `always` since
  #2294). With LOSAT_X_STATS a run prints at exit `[X_STATS] DIAGLV hash_chunks=<n> bounds_chunks=<n>`: the
  chunks whose reference fold read the diagonal hash and those of them whose table kept the bounds (none with `=0` or
  with the diagnostics above); `LOSAT/tests/blastn_diag_lv.rs` reads it. With the switch off the table has no bounds, an insert tests the
  length of an empty vector, and the retrieves walk as before (callgrind, release: +0.005 to +0.10 %
  instructions against the base).
  The unit tests of `x_diag_lv.rs` check the bound invariant (`the_bounds_hold_under_inserts_advances_and_clears`:
  every cell of a bucket lies at or below the bucket's bound) and its sufficiency
  (`retrieve_below_makes_the_decisions_of_retrieve`, `the_bound_is_tight_at_every_reachable_setting`: the cell the
  retrieve's walk returns gives the seed's decisions, the `last_hit` test and with two hits the window test, of no
  cell, where the walk is skipped); the tests of the strips folds compare the bounds of the two tables with the
  reference fold's (the one-hit strips fold had `LOSAT_X_PAIRPARSHADOW` until PAIRPAR graduated on 2026-10-22).
  Measured on the workstation (alternating pairs, node 1 CPUs 32-47, `LOSAT_X_PAIRPARDISC=1` in the dc-megablast
  runs; 1,775 or 3,492 D. melanogaster cDNAs against 3 Mb of chromosome 2L): dc-megablast one batch 2.237 ->
  1.806 s at 1 thread (0.808, 4 pairs) and 2.089 -> 1.304 s at 16 (0.624, 4 pairs), two batches 4.442 -> 2.663
  s at 16 (0.600, 2 pairs); blastn with the first query set 4.123 -> 4.136 s at 1 thread (1.003, 4 pairs;
  instructions +0.1 %: it walks about two cells per seed, so the skips save about what the bound per seed and
  its upkeep per insert cost) and 0.997 at 16 (2 pairs); peak memory unchanged. The shadow skipped 70 % of the
  retrieves on the dc-megablast inputs (62 % with the prototype's bound, which also had the insert's stale
  limit) and 69 % on blastn.
  Tests: the unit tests of `x_diag_lv.rs`, the strips tests of `x_pair_seed.rs` and `x_pair_seed_disc.rs`
  (with the bounds at 1, 2, 3 and 7 threads), and `LOSAT/tests/blastn_diag_lv.rs`.
  Default ON since 2026-10-17 (perf/perfmb-default-bundle; workstation (2x Xeon Gold 6338, 16 physical cores of one
  node with their siblings idle, alternating rounds, every output the expected one; perf-mb
  `logs/defaultset_ws_report.md` unless named); a reduction is 1 - with / without the switch, the other switches of
  the candidate set on): at 16 threads dc-megablast of 1,775 / 3,492 / 31,168 cDNAs against 3 Mb -8.6 / -8.1 / -12.0
  % wall, of 3,492 at 8 threads -26.5 %; plain blastn -2.0 % (its PR: x0.997 at 16 threads, x1.003 at one); max RSS
  unchanged.
- `LOSAT_X_DIAGLV2=1` (in the strict set since 2026-10-22 (perf/dc-fold-lean, evidence at the end of this entry): on unless it is `0`)
  blastn with a two-hit diagonal hash (window above 0: dc-megablast), `-subject` and `-db`, with `LOSAT_X_DIAGLV`
  on: the table also keeps per bucket the latest insert's `(diag, level, hit_len, hit_saved)` and `other`, an upper
  bound of the levels of the bucket's other cells (every insert raises `other` to the previous latest level, then
  becomes the latest). A retrieve that `LOSAT_X_DIAGLV`'s bound does not skip is answered without the walk when
  `other` lies below the seed's bound: the latest insert's values for its diagonal (the latest insert's cell is the
  first cell of its diagonal in the chain: an insert stops at the first cell of its diagonal or the first stale
  cell and writes there, or appends at the head, and no insert of the bucket came after it), no cell for any other
  diagonal (any cell it would find lies below the bound and makes the decisions of no cell, `LOSAT_X_DIAGLV`'s
  argument). The insert is unchanged apart from the memo, so the table and the hit list are the reference's
  (`blastn/blast_engine/x_diag_lv.rs`, (iv) to (vi) in its header). The table clear, `copy_hash`, the stage copy
  and the merge of `LOSAT_X_PAIRPARFOLD` keep the memo with the chains. Only the strips fold of `LOSAT_X_PAIRPARDISC`
  keeps and reads it, from stage to stage: a stage makes it again from `LOSAT_X_DIAGLV`'s bounds at its start only where
  the reference fold took a chunk with the table since (`x_lv2_begin`, `x_lv2_reset`: no latest insert, `other` the
  bucket's bound, which answers no cell exactly where the bound skips), so the reference fold
  (`extend_offset_pairs`: one thread without `LOSAT_X_BNDCONE`, the subject and chunk tasks of a pool included; until #2552 every worker with many subjects) runs the code before the switch
  (`DiagHashTable::insert_of`, `retrieve_below::<false>`) and may change the table between stages. (Keeping the memo
  in the reference fold made 100 16S queries against a 16S database at 16 threads x1.008 slower, where the walks it
  saves are one cell long.) One-hit tables (megablast, blastn, blastn-short) keep no memo, and the one-hit strips folds
  (PAIRPAR, `LOSAT_X_PAIRPARNA`) take the same memo-free calls. The dc strips stage runs an instance per state
  of the table's memo (`MEMO`, with `LOSAT_X_FOLDLEAN`'s `LEAN`: see there); with the switch off (or `LOSAT_X_DIAGLV`
  off) it is the instance without the memo.
  Tests: the unit tests of `x_diag_lv.rs` (`the_memo_makes_the_decisions_of_retrieve`: the bucket's walk
  finds the latest insert's values in the first cell of its diagonal and every other cell at or below
  `other`, and every answer makes the decisions of the walk), the dc strips stage test of `x_pair_seed_disc.rs` (the memo
  on 1 to 8 threads and 2 to 16 partitions), the partition tests of `x_pair_seed_part.rs`,
  `LOSAT/tests/blastn_diag_lv.rs` (`the_memo_and_the_lean_folds_give_the_same_report`: dc-megablast at 1 and 4
  threads with each switch, the memo answering; megablast keeps no memo).
  Evidence (ws, node 1 timed, dev f664ceee against perf/dc-fold-lean 33397e4a, medians of the per-pair ratios,
  pairs in rotated order, every output dev's; v4-A15 ab9 and the many-pair runs fin6; both switches on unless
  named): 31,168 dmel cDNAs
  against 3 Mb of dmel genome with `-subject`, 16 threads 1.842 -> 1.611 s (x0.872, 8 of 8 pairs; cycles:u 69.35
  -> 59.37 G, instructions 167.81 -> 150.18 G), 8 threads 3.083 -> 2.660 s (x0.862), 1 thread x0.998 (then the
  reference fold, no memo; since `LOSAT_X_BNDCONE` one thread runs the strips stage too, and since #2552 so do
  subject and chunk tasks: see there); the same queries against that genome as `-db`, 16 threads 2.065 -> 1.786 s (x0.864);
  1,775 cDNAs x0.890 (16 threads, 60 pairs) and x0.997 (1 thread); 236 cDNAs (a small table: the memo answers 7 %
  of the retrieves) x0.995 / x0.985 / x0.981 / x1.001 at 16 / 8 / 4 / 1 threads (300 / 150 / 80 / 60 pairs); 100
  16S queries against a 16S `-db` (every worker in the reference fold) x0.996 with dev's instructions; megablast
  and blastn (no memo) with dev's instructions: the 31,168 cDNAs with blastn at 16 threads x1.002 [0.999-1.004]
  (16 pairs, CPU time x0.999), megablast at 1 thread x0.998, 100 16S queries with megablast at 16 threads x0.999.
  Both switches off: x0.991 (31,168 cDNAs, 16 threads, instructions x0.9996) and x0.990 (236 cDNAs, 16 threads).
  Each switch alone (ab6, 85bf2fd2 against dev 249c7454, 31,168 cDNAs at 16 threads): this switch x0.927,
  `LOSAT_X_FOLDLEAN` x0.957. Before the partition states had their own lines, 236 cDNAs at 16 threads were x1.014
  (both off x1.025: the same instructions, memory-ordering machine clears x1.37). Memory (RssAnon at the peak, the
  same runs): `-subject` at 16 threads 417,916 -> 415,444 kB (`MALLOC_ARENA_MAX=1`: 382,040 -> 374,184 kB);
  `-db` at 16 threads with `MALLOC_ARENA_MAX=1` 118,408 -> 118,688 kB, within the runs' spread (with the default
  arenas it takes two values, by where the arenas lie).
- `LOSAT_X_FOLDLEAN=1` (in the strict set since 2026-10-22 (perf/dc-fold-lean, evidence at the end of this entry): on unless it is `0`)
  blastn dc-megablast, the strips folds of `LOSAT_X_PAIRPARDISC` (`fold_two_hit`, diagonal hash) and
  `LOSAT_X_PAIRPARDISCARR` (`fold_two_hit_array`, diagonal array): the stage runs one instance per state of the
  switch (`LEAN`) and of the table's memo (`MEMO`, `LOSAT_X_DIAGLV2`), `seed_stage_of::<LEAN, MEMO>` /
  `seed_stage_array_of::<LEAN>`, so with the switch off on a table without the memo it is the code before the two
  switches (the same instructions apart from the layout: the field offsets of the table, which gained the memo, and
  the partition states' indexing). The `LEAN`
  instance takes `s_TypeOfWord`'s early return
  itself (na_ungapped.c:531 `if (word_length == lut_word_length) return 1;`, always so for a discontiguous word: no call, no
  arguments, the offsets unchanged and nothing extended) and inlines the diagonal-hash insert
  (`DiagHashTable::insert_inl`: the statements of `insert_plain`, or of `insert_memo` with the memo). Same statements in the same order. The reference
  fold (`extend_offset_pairs`) is not changed (one-thread searches, and since #2552 subject and chunk tasks,
  reach the strips folds with `LOSAT_X_BNDCONE`).
  Tests: the dc strips stage tests of `x_pair_seed_disc.rs` (both instances on a table with bounds and memo),
  `LOSAT/tests/blastn_diag_lv.rs` (`the_memo_and_the_lean_folds_give_the_same_report`).
  Evidence: with `LOSAT_X_DIAGLV2`'s (above); this switch alone (ab6) x0.957 on 31,168 cDNAs at 16 threads
  (instructions 166.53 -> 152.44 G) and x0.983 on 236 cDNAs at 8 threads.
- `LOSAT_X_PAIRPARFOLD=1` (in the strict set since 2026-10-17 (perf/perfmb-default-bundle, evidence at the end of this entry): on unless it is `0`) blastn, where the strips paths of PAIRPAR (one-hit fold: megablast, blastn) and
  `LOSAT_X_PAIRPARDISC` (two-hit fold: dc-megablast) run, on a pool of 2+ threads: the diagonal-hash fold
  of the chunk is split by bucket (`bucket % P`, one partition per thread) over the owner and `threads - 1`
  jobs of an `in_place_scope` (`blastn/blast_engine/x_pair_seed_part.rs`). A chunk's scan is cut into 64 x
  max(threads, 4) strips (the one-hit fold since perf/bn-few-subj, before 8 x max(threads, 4): with a long chunk
  those strips of seeds held a quarter of its seeds; see `LOSAT_X_BNFEWSUBJ`). Each participant scans the
  next strip when it lies within `2 x threads` strips of the slowest partition, cuts its seeds by
  partition (a stable counting sort) and folds partition p of the next strip of any partition it can
  lock (each partition's state on cache lines of its own, 128-byte aligned: the participants poll every
  partition's lock while one of them folds into it, perf/dc-fold-lean; the same in the one-hit and NA strips stages), into p's own table, with the folds of the
  strips paths (`fold`, `fold_two_hit`, a const
  parameter and a sink of (strip, position) keys for every pushed hit and every insert that appends a
  cell). The merge puts the hits in key order and gives every appended cell the number `occ0 + rank` of
  its key (links and heads mapped; the capacity of the reference's doublings; the bounds of
  `LOSAT_X_DIAGLV` per bucket), and writes the changed buckets into the chunk's table. Exact because a
  seed's fold reads and writes only its own diagonal's bucket chain (retrieve, the `last_hit` and window
  tests, insert), `s_TypeOfWord` and the ungapped extension read only inputs, and with `scan_range == 0`
  there is no off-diagonal read; the argument is written out in the module's header. Every stage copies
  the chunk's table into every partition table; only their allocations stay in the subject scratch (until
  the query batch ends). A helper job returns at once on a participant's thread; a helper on any other
  thread leaves once the stage has stalled (no strip scanned, no partition folded) for 10 ms. Only that
  exit ends the wait of a helper that a thread runs while it waits inside a piece of a participant's
  nested parallel call that it stole (the pattern of #218). A stage also stalls for 10 ms when the OS
  deschedules the owner on a loaded machine or when one long fold unit holds back the window of strips;
  the idle helpers then leave for good and the stage ends on fewer threads (the same output, more time;
  `helpers_left=` counts them). No `thread::sleep` on wasm32. With LOSAT_TIMING the partitions'
  ungapped-extension times are added to the shared counters once per stage; with the switch the
  `[TIMING] x_pairpar_seed` / `x_pairpardisc_seed` lines end with `partitions= merges= merge=
  helpers_left=` (without it they are as before), their `fold=` is the CPU time summed over the
  participants (not wall time), and `[TIMING] scan_lookup` takes off only the owner's extension time, so
  it stays a figure of the owner's wall time. The one-hit
  fold's own shadow (`LOSAT_X_PAIRPARSHADOW`) went with PAIRPAR's graduation on 2026-10-22: the `=0` runs
  of `LOSAT/tests/blastn_pairpar_fold.rs` compare the reports, and the `[TIMING] x_pairpardisc_seed` fields
  (`merges=` equal to `chunks=`, `partitions=` the thread count) show that every chunk folded in partitions.
  RSS grows with the thread count: every partition table is a full copy of the chunk's table (P =
  threads, at most 512; about P x the table's capacity x 20 bytes), and up to `2 x threads` strips of
  seeds are in flight. On the inputs below the tables are small (thousands of cells per chunk), so the
  growth stayed below the spread of single runs, and max RSS with the switch did not rise from 16 to 64
  threads (one run each on the workstation's node 1, 64 threads on 60 CPUs): dc-megablast one batch 104 /
  98 / 96 MiB at 16 / 32 / 64 threads (off 93 / 90 / 89), two batches 119 / 121 / 111 (off 108 / 99 / 99),
  blastn 127 / 127 / 120 (off 142 / 158 / 133). With LOSAT_TIMING at 16 threads no helper left a stage
  of these inputs (`helpers_left=0`).
  Measured on the workstation (alternating pairs, node 0 CPUs 16-31, `LOSAT_X_PAIRPARDISC=1` and
  `LOSAT_X_DIAGLV=1` in every run, off runs with an unread placebo; 1,775 or 3,492 D. melanogaster cDNAs
  against 3 Mb of chromosome 2L): dc-megablast one batch 1.374 -> 0.797 s at 16 threads (0.580, 8 pairs,
  rounds 0.567-0.616), 0.687 at 8 (2 pairs), 0.835 at 4 (6 pairs); two batches 2.649 -> 1.527 s at 16
  (0.577, 4 pairs), with `LOSAT_X_QBATCHPAR=1` (slots, removed on 2026-10-28) 1.620 -> 0.959 s; blastn with the first query set 2.832 ->
  1.435 s at 16 (0.507, 4 pairs). Instructions +12 % (dc-megablast) and +4 % (blastn): the keys, the
  counting sort, the merge and the spinning of idle participants. Max RSS dc-megablast 90-92 -> 104-108 MiB
  (one batch) and 105-107 -> 119-123 MiB (two batches; the partition tables and up to `2 x threads`
  strips of seeds), blastn 137-151 -> 121-129 MiB. Against the prototype (`LOSAT_X_DCFOLDPART`,
  tmp/dcfold-instr d537d145) in the same windows: dc-megablast 0.99-1.01 of its time, blastn 1.14-1.29 (two
  windows, 4 rounds; instructions +0.8 %). Those numbers are of a build that still kept the partition tables
  from one stage to the next (no stage on the command line used them); the build that copies the table at
  every stage, against it with the switch on at 16 threads (4 alternating pairs each, node 1 CPUs 32-47, one
  speed level): dc-megablast one batch 0.720 -> 0.720 s (1.001), two batches 1.373 -> 1.370 s (0.997),
  blastn 1.357 -> 1.373 s (1.011, rounds 0.966-1.022; instructions equal), max RSS 3-6 MiB less for
  dc-megablast.
  Tests: the unit tests of `x_pair_seed_part.rs` (random op streams at 2, 3, 7 and 16 partitions on 1..8
  threads with and without bounds, growth past 256 cells, a stage after an offset move, the clear, a
  reference chunk in between, in every other case with the owner sleeping in its folds until a helper
  has folded so that helpers fold on any machine; a table changed between two stages; a nested parallel
  call in every participant; a panicking participant), the strips tests of `x_pair_seed.rs` and
  `x_pair_seed_disc.rs` (partitioned, two chunks in a row), and `LOSAT/tests/blastn_pairpar_fold.rs` (also
  the field names of the `[TIMING]` lines with and without the switch).
  Default ON since 2026-10-17 (perf/perfmb-default-bundle; workstation (2x Xeon Gold 6338, 16 physical cores of one
  node with their siblings idle, alternating rounds, every output the expected one; perf-mb
  `logs/defaultset_ws_report.md` unless named); a reduction is 1 - with / without the switch, the other switches of
  the candidate set on): dc-megablast of 1,775 / 3,492 cDNAs against 3 Mb at 16 threads -49.4 / -42.0 % wall, at 4
  threads -17.9 / -13.7 %; plain blastn of 1,775 cDNAs -11.6 % at 16 threads (its PR: x0.507 of the owner's fold). At
  4 and 8 threads plain blastn reads -1.0 % and -9.0 % (rounds at a matched clock -1.0 / +6.9 %), inside the spread
  of the same rounds (dc-megablast-only switches, which cannot act there, read -1.0..+7.1 %). Max RSS +7..+48 MiB in
  those rounds: dc-megablast of 31,168 cDNAs +39 MiB and plain blastn of 1,775 cDNAs +48 MiB at 16 threads (the latter
  beside the earlier budget's `LOSAT_X_QBATCHPAR` slots (removed on 2026-10-28), which the budget rule then kept off for that file), below
  NCBI `-db` in every cell (494 vs 700 MiB; plain blastn 122 vs 136 MiB under the budget rule).
- `LOSAT_X_PAIRPARHOME=1` (in the strict set since 2026-10-24 (perf/dc-fold-sync, evidence at the end of this entry): on
  unless it is `0`) blastn, in the partitioned stages of `LOSAT_X_PAIRPARFOLD`
  (above; the strips paths of PAIRPAR, `LOSAT_X_PAIRPARDISC` and `LOSAT_X_PAIRPARNA` with the diagonal hash): how the
  participants share the folds (`seed_stage_home` in `blastn/blast_engine/x_pair_seed_part.rs`). Partition p is the
  home of participant `p % threads`, which folds p's strips as they become ready, every ready strip from p's next one
  on in one lock (a run), and scans a strip within the window between runs. Another participant folds p only
  (`Run`): while p has no participant at home in the stage (its helper job has not started, returned at once on a
  participant's thread, or left a stalled stage), until that participant comes; one strip when p is the slowest
  partition and the participant has nothing else to do (the window is closed); and every ready strip when the
  participant has nothing else to do once every strip is handed out. Without the switch any participant folds the
  next strip of any partition it can lock (`try_lock` on every partition in every turn), one strip per lock: a stage
  of PAIRPAR or PAIRPARDISC has 64 x threads strips and so 64 x threads^2 fold units (65,536 at 32 threads; PAIRPARNA
  512 x max(threads, 4) strips), the partitions move from core to core unit by unit, and every unit takes the strip
  slot's lock and a shared pointer and adds to a per-strip and a stage-wide shared count. With the switch a strip's
  buffer goes back once the slowest partition has passed it (no per-strip count; the participant that sees the
  slowest partition move gives the passed strips back under the spare list's lock, and an idle participant only
  reads), the strips are read under a read lock, the helpers' stall test sums the cursor and the partitions' next
  strips (no stage-wide count), and the partitions' next strips and states lie on cache lines of their own. Each
  partition keeps its strips' order and one folder at a time (its lock), so the output is the same (the module
  comment's argument holds as it stands; only who folds which run changes); the owner alone can still scan every
  strip and fold every partition. With LOSAT_TIMING the `[TIMING] x_pairpar_seed` /
  `x_pairpardisc_seed` / `x_pairparna_seed` lines end with `runs= away= units=` (the runs folded, the strips of
  partitions folded away from home, and the stages' fold units, strips x partitions). Tests: the unit tests of
  `x_pair_seed_part.rs` run both ways (random op streams in alternating stages, with the strip buffers held within
  the window; the nested parallel call; the panicking participant; the table changed between stages; a stage that
  stalls past `HELPER_STALL`, so that the helpers leave), `home_partitions_are_folded_away_from_home` (a participant
  with slow scans, and more participants than the pool has threads), and `LOSAT/tests/blastn_pairpar_fold.rs` (the
  reports at 2, 4 and 8 threads also with `LOSAT_X_PAIRPARHOME=0`, and the field names of the `[TIMING]` lines with
  and without it).
  Default ON since 2026-10-24 (perf/dc-fold-sync; workstation (2x Xeon Gold 6338, node 1 booked through its FIFO,
  8 / 16 / 32 physical cores with the siblings idle, `numactl --membind 1`, rotated rounds, every output the
  expected one; v4-D `results/v4d11_w2`); a ratio is the median of the per-round with / without, 9381cc0a against
  origin/dev 7a2d300e, both built on that machine): dc-megablast of 31,168 D. melanogaster cDNAs against 3 Mb of
  chromosome 2L (`-subject`) in the batch loop (`LOSAT_X_QBATCHPAR=0`) x0.950 / 0.900 / 0.831 at 8 / 16 / 32 threads
  (4 / 6 / 6 rounds; cycles x0.950 / 0.878 / 0.740, instructions x0.97-0.98; the folds' CPU time summed over the
  participants 8.36 -> 6.73 s at 16 threads and 11.40 -> 8.27 s at 32, where 60,352 runs folded the 1,769,472 fold
  units of the 27 stages and 16,127 partition strips were folded away from home), by default (QBATCHPAR slots, removed on 2026-10-28)
  x0.958 / 0.963 / 0.975; 1,775 cDNAs (the batch loop by default) x0.950 / 0.953 / 0.891 at 8 / 16 / 32 threads; blastn
  of the 31,168 cDNAs at 16 threads in the batch loop x0.946, megablast x0.999 (rounds 0.977-1.009), megablast of E.
  coli genome pieces against LC738868 x1.023 (0.987-1.047; 0.22 s runs whose 7 stages carry no seeds and take 1 ms
  each with or without the switch; cycles x0.994). The first build of the switch (c7a29e25, every run of a
  non-home partition unbounded, window v4d11-w1) read the same in the same window (9381cc0a / c7a29e25 x0.994-1.001
  in the batch loop). Max RSS unchanged in every cell.
- `LOSAT_X_PAIRPARMERGE=1` (in the strict set since 2026-10-25 (perf/pairpar-merge, evidence at the end of this entry):
  on unless it is `0`) blastn, at the end of the partitioned stages of `LOSAT_X_PAIRPARFOLD` (above; the strips paths of
  PAIRPAR, `LOSAT_X_PAIRPARDISC` and `LOSAT_X_PAIRPARNA` with the diagonal hash): how `merge`
  (`blastn/blast_engine/x_pair_seed_part.rs`) puts the stage's hits in the order of their keys. Without the switch the
  owner sorts the (key, partition, index) of every hit of the stage on its thread while the other participants wait
  (`sort_unstable`; the AB input below: 76,600 hits per stage, 91 stages, 0.30-0.40 s of a 4.7-9.8 s run at 8-32
  threads, the only serial part of the stage, which otherwise scales in cycles). With the switch (`hits_by_strips`), every
  stage is ordered strip by strip: a partition's keys ascend (it folds the strips in order and a strip's seeds of the partition in their scan order, the
  counting sort of the strip being stable; one hit per seed at most) and a key is (strip, position in the strip's scan
  order), so the hits of strip i are one run per partition after those of the strips before i; each strip's runs are
  gathered and its few hits sorted (`hits_of_strips`). The strips are cut into `MERGE_RANGES_PER_THREAD` (2) ranges per
  thread of the pool, which the pool orders side by side (`rayon::scope`); a range starts each partition's cursor at its
  first key of the range (binary search) and writes its hits into its own slice of the list's spare capacity, after the
  hits of the ranges before it. A stage of one strip, or off a pool, is ordered on the owner's thread, the strips in turn
  (`hits_by_strips_here`). The order is the sort's (keys are unique), so the hits, and everything made from them, are the
  same. Until 2026-10-27 (perf/pairpar-merge-one-form) a stage of fewer than 4,096 hits kept the sort, a bound set above
  an estimated crossover and never measured; it is gone because no measured stage has 2,048 to 6,080 hits, so any bound
  there splits the stages the same way and the measured inputs give it no value (per-stage counts at the end of this
  entry), and the pool's form costs the small stages tens of microseconds each (`x_reach!` per
  stage, always the switch's side while it is on). Tests: `hits_by_strips_is_the_sort_of_merge` (random stages
  of 1 to 9 partitions and 1 to 300 strips, strips without hits, an empty partition, hits already in the list; pools of
  2, 3 and 8 threads, 1 to 4 x strips ranges, and the owner's thread with its `runs` left from the stage before) and `LOSAT/tests/blastn_pairpar_merge.rs` (the reports at 2 and 4 threads, and at 4 with
  `LOSAT_X_PAIRPARHOME=0`, against `=0`, the
  one-hit fold of `-task blastn` with 17,506 hits in its stage and with 412, the Na fold of `-task blastn-short`, the
  two-hit fold of `-task dc-megablast`, with the sides of `LOSAT_X_REACH`).
  Default ON since 2026-10-25 (perf/pairpar-merge; workstation (2x Xeon Gold 6338, node 1 booked through its FIFO, 8 /
  16 / 32 physical cores with the siblings idle, `numactl --membind 1`, the many-pair driver with the arm order rotated,
  every output the expected one: the 31,168-cDNA blastn NCBI's daa7e0ac, the dc-megablast NCBI's 5c357f81); a ratio is
  the median of the per-round with / `=0` of the same binary, 1d2884b1 against origin/dev e41ccb34, v4-A15
  `results/s12/ms1`): blastn of 31,168 D. melanogaster cDNAs against 3 Mb of chromosome 2L in the batch loop
  (`LOSAT_X_QBATCHPAR=0`) x0.960 / 0.949 / 0.947 at 8 / 16 / 32 threads (5 / 8 / 8 rounds, none slower; at 32 threads
  rounds 2-6 of every arm ran with 1.6 times the CPU time, a disturbance outside the run, and rounds 0, 1 and 7 read
  x0.941-0.948), against a `-db` of the chromosome x0.953 / 0.958 at 16 / 32 threads, with eight QBATCHPAR slots
  (`LOSAT_X_QBATCHPARSLOTS=8`; removed on 2026-10-28) x0.988 / 0.981, 1,775 cDNAs (the batch loop by default) x0.940 at 16 threads (20 rounds).
  Within noise where no stage reaches the bound or none is partitioned (16 threads): the 31,168 cDNAs by default
  (one-thread QBATCHPAR slots, removed on 2026-10-28) x1.003, 5,000 cDNAs x1.000, dc-megablast of the 31,168 cDNAs x0.999, of 1,775 x0.999,
  of 236 x1.001 (100 rounds), megablast x1.004 and in the batch loop x0.985, blastn-short of 236 cDNAs x0.996. CPU time
  x0.985-1.009, max RSS unchanged (`ru_maxrss`, every cell within 1 % or the arena spread of the arms). One thread (one
  node 0 core, `perf stat`, the 1,775 cDNAs with blastn and dc-megablast): instructions within 0.0001 % of `=0` and of
  dev, cycles x0.999 / x0.995 (no stage is partitioned at one thread).
  Probe (v4-A15 s12, workstation 2x Xeon Gold 6338, node 1 booked through its FIFO, 8 / 16 / 24 / 32 physical cores with
  the siblings idle, `numactl --membind 1`, dev f24d161f, every output NCBI's): blastn of 31,168 D. melanogaster cDNAs
  against 3 Mb of chromosome 2L in the batch loop (`LOSAT_X_QBATCHPAR=0`) 9.84 / 6.03 / 5.09 / 4.70 s at 8 / 16 / 24 / 32
  threads, the seed stage 4.50 / 2.47 / 1.92 / 1.68 s of it, of which the merge 0.40 / 0.36 / 0.29 / 0.30 s (its hit
  sort 0.354 of 0.360 s at 8 threads; the appended cells 1,300 per stage); the stage's other time scales with the
  threads in cycles (cycles:u of the run 201 -> 218 G from 8 to 32 threads; its CPU time grows with the clock, 3.06 ->
  2.40 GHz). The switch's form as a probe (`A15_P3=2`, exp/a15-seedscale 09aa43f4) in the same window, 6 rounds against
  the probe without it: x0.944 / 0.948 at 16 / 32 threads in the batch loop (x0.942 at 8), `-db` x0.956 / 0.955, eight
  QBATCHPAR slots (`LOSAT_X_QBATCHPARSLOTS=8`; removed on 2026-10-28) x0.991 / 0.985.
  One form without the bound (v4-A15 s17, 2026-10-27, perf/pairpar-merge-one-form): per-stage hit counts (a probe on
  origin/dev e15cc65e, exp/a15-mergeform 234ef1fd, `LOSAT_TIMING` per stage; workstation node 0, 16 CPUs shared with
  other jobs, so its times are indicative; 21 inputs at 16 and 4 threads, five forms each, every output the same across
  the forms, v4-A15 `results/s17/s17count_c1`). blastn of the 31,168 cDNAs (batch loop, slots, eight slots, `-db`): 91
  stages, 86 of 65,536-131,071 hits, 3 of 32,768-65,535, one of 6,081 and the last one of 358; of 5,000 cDNAs: 14 of
  65,536 or more, one of 22,883, the last of 358; of 1,775 cDNAs: 5 of 65,536 or more and the last of 358 (word size 9: 5
  of 65,536 or more); blastn-short of 236 cDNAs: 8,896, 97,259 and 509,202. dc-megablast of the 31,168 cDNAs
  (`-subject` and `-db`): 27 stages, none above 2,047; of 1,775 / 236 / 7 cDNAs: 0 and 1,086 / 0 and 53 / 0. megablast
  of the 31,168 cDNAs (both loops): 25 stages, none above 511; of 1,775: 0 and 198. No stage had 2,048 to 6,080 hits.
  Ordering time at 16 threads, the pool's strip order against the sort: 185 / 481 ms (31,168 cDNAs, slots), 62 / 315
  (batch loop), 42 / 74 (5,000), 4.5 / 44.5 (blastn-short); the same strip order on the owner's thread alone took 0.7-0.8
  of the sort, so the large stages need the pool. On the small stages the pool's start (`MERGE_RANGES_PER_THREAD` jobs
  per thread) cost 0.03-0.1 ms per stage more than the sort (dc-megablast of the 31,168 cDNAs 1.7 / 0.8 ms over its 27
  stages, `-db` 2.4 / 0.8, megablast in the batch loop 1.6 / 0.5 over 25), at most 0.1 % of the run, and about 5 us per
  stage at 4 threads, the same as the sort: the crossover moves with the threads and the pool's state, so a bound on the
  hit count alone has no measured value. Speed (workstation node 1 booked through its FIFO, 16 physical cores with the
  siblings idle, `numactl --membind 1`, the many-pair driver with the arm order rotated; arms origin/dev e15cc65e, a
  byte copy of it (A/A), b6b3a2d5 and b6b3a2d5 with `=0`; every output the same across the arms, dc-megablast of the
  31,168 cDNAs NCBI's 5c357f81, blastn in the batch loop NCBI's daa7e0ac; v4-A15 `results/s17/many_s17ab1`): the
  median of the per-round b6b3a2d5 / dev (A/A copy / dev) at 16 threads: dc-megablast of 236 cDNAs 1.011 (1.012, 60
  rounds), of 7 cDNAs 1.011 (0.986, 60; spread +-4 %), of 1,775 1.005 (1.001, 40), of the 31,168 1.001 (1.003, 16) and at
  8 threads 0.996 (0.997, 8), against the `-db` 1.003 (1.001, 12); megablast of 1,775 cDNAs 1.002 (1.003, 60), of the
  31,168 1.021 (1.003, 16; spread +-6 %), in the batch loop 0.998 (0.994, 16); blastn of 1,775 cDNAs 0.996 (1.001, 24),
  of 5,000 1.005 (1.004, 12), of the 31,168 in the batch loop 0.996 (0.998, 8); blastn-short of 236 cDNAs 1.003 (1.001,
  12): every case within the A/A spread. b6b3a2d5 / its `=0`: blastn of 1,775 cDNAs x0.943, of the 31,168 in the batch
  loop x0.947, of 5,000 1.002, blastn-short 0.995; the inputs with small stages only 0.976-1.035, inside their spread.
  CPU time x0.997-1.006, max RSS within 2 % (`ru_maxrss`).
- `LOSAT_X_QBATCHPAR` (BLASTN query-batch slots; REMOVED on 2026-10-28 with `LOSAT_X_QBATCHPARMEM`, `LOSAT_X_QBATCHPARSLOTS`,
  `LOSAT_X_QBATCHPARMISS`, `LOSAT_X_DCTWOSLOTS`, `LOSAT_X_BNEIGHTSLOTS`, `LOSAT_X_BNQSLOTS` and the `[X_STATS] QBATCHPAR` line;
  Owner decision: at 16 threads the slots' max RSS rise exceeded their time saving, 31,168 cDNAs x 3 Mb: blastn 107 -> 400 MiB for
  6.0 -> 4.6 s, dc-megablast 136 -> 238 MiB for 3.2 -> 1.8 s). A run ignores these variables. Every query batch is searched by
  the batch loop of `run_in_pool` on the whole search pool, as with `LOSAT_X_QBATCHPAR=0` before; outputs do not change. The
  design and the evidence are in the git history (the entries of the slot switches as of commit 70fbab3af).
- `LOSAT_X_RPTSTREAM=1` (BLASTN, all tasks, `-subject` and `-db`, memory and speed; in the strict set since 2026-10-17 (perf/perfmb-default-bundle, evidence at the end of this entry): on unless it is `0`) the batch loop of `run_in_pool` writes the
  reports of each query batch right after it has taken the batch (in batch order), finished its lists
  (`-db`) and given its gie to the mixer, and drops its final hit lists; after the loop it writes the
  epilogs (NCBI prints each batch's result sets in its batch loop and `PrintEpilog` after it,
  blastn_app.cpp:277-318). Without the switch the loop keeps the final lists of every batch and writes all
  reports once after the loop (`blastn/blast_engine/x_rpt_stream.rs`, exactness argument in its header).
  The same report code runs per batch (`write_reports`, with the batch's queries, lists numbered from 0, its
  per-query values and its part of the `-query_loc` placements); what is not per query is the outfmt 0
  prolog (before the search, as before), the outfmt 0 epilog (fixed inputs) and outfmt 7's last line, which
  counts the queries of every batch (NCBI's `m_QueriesFormatted`; `write_output_blastn_hitlists_to_writer`
  takes the count). NCBI's errors of a later batch (reader errors, an `eEOF` batch, a batch of queries
  without letters, `after_batch_reports`, a header file that cannot be read) come after the reports of
  the batches before in both paths. LOSAT's own refusals of a reported subject come before every report
  without the switch and, since 2026-11-03 (NCMEM1, drop-in DECISIONS 44), after the reports and query
  warnings of the batches before with it, with the same text and exit status: nothing is read before the
  search for them (until then one pass over a `-db`'s sequences, `x_streaming_refusal`, kept the reports
  after the loop where one could come, and cost 0.63 s for the 225,777 sequences of mlst's database); as
  NCBI reads them, a batch's report call (or its traceback, or its prefetch) checks the sequences it
  reports before it writes a byte: a definition line that does not read as the reports read it, holds a
  byte outside ' ' ..= '~' or gives no tabular id, a parsed Seq-id header that the reports refuse or two
  sequences that outfmt 0 would join, ambiguity data that the traceback cannot decode, a taxid or a lookup
  of the taxonomy database that the prefetch refuses, what a custom tabular report reads (the taxonomy
  fields, the names, `sall*`), a subject set's tabular id and with `-parse_deflines` its parsed ids
  (without `sall*` refused while the rows are made, after the rows of the queries before in both paths:
  the same bytes). Where several sequences are refused, the one named is the refused batch's first, not
  the search's. An error of NCBI's of the taxonomy database or of reading the database that a later
  batch's prefetch or report meets likewise comes after the reports of the batches before, as NCBI's
  loop writes them (without the switch after none). Any other input that LOSAT does not refuse gives the
  same bytes either way; outfmt 17 writes its document only at the end, so a refused run writes none in
  both. ABI v1 callers, which are streamed, get the reports of the batches before a refusal, then the
  error. With two or more batches a subject set's tabular ids (where LOSAT refuses none)
  and `-lcase_masking` masks are made once; with one batch (the first batch takes every query record) nothing is checked or made
  ahead. Otherwise the reports stay after the loop, and `off=` names why: `outputs` (hit records, a format
  observer, a file sink, or two or more formats, which the library API allows on one stream and the batch
  writes would interleave: the Web adapter; the command line and ABI v1 are streamed), `debug` (`-verbose`,
  `BLEMIR_DEBUG`, `LOSAT_DEBUG_BLASTN`, `LOSAT_DEBUG_COORDS[_START]`, the blastn trace,
  `LOSAT_WASI_THREADS_DEBUG`: `run.rs` `x_debug_output`);
  the reasons `xml` (outfmt 5, 15 and 16, until 2026-11-27: since line RG series D, remaining-gaps DECISIONS
  D-SO-2, BLAST XML and the XML2 and JSON documents of outfmt 5 and 13 to 16 are written batch by batch as NCBI's
  formatter writes them, the header or start with the first report, the end and the 13/14 master file in the
  epilog, the document's state of 13 to 16 handed from call to call (`Xml2Carry`); their refusals of a title NCBI
  crashes on come after the output of the batches before (OWNER_DECISIONS 44 + D-SO-2, Owner-delegated; the form of Q-X2c), and the refusal of the
  held report of a `-subject` XML2 or JSON search comes from the call that writes it, the next batch's or the
  epilog's, or not at all where an error of NCBI's stops the run first), `subject_ids`, `titles`, `joined`, `large_parsed`, `ambiguity`, `taxonomy`, `search_space`,
  `chunk_size` (a negative `CHUNK_SIZE`, whose refusals come after the reports of the batches before
  in both paths since line RG item X-short-bat-2), `scoring` and `ungapped_cutoff` (no Karlin-Altschul
  values, matrix-only scoring with the greedy extension, and `-ungapped` or matrix-only scoring with a
  query of 2^30 letters or more, whose refusals come after the reports of the batches before in both
  paths since line RG series D's follow-up of D1c-1c-b PR 2b) are gone. The tabular reports with a field list or a delimiter and outfmt 10 and 20 are
  streamed too (since 2026-11-03, NCMEM1; before, `off=custom_tabular`). Outfmt 20's line of the field names
  comes before the search with outfmt 0's prolog, flushed (`write_pairwise_prologs`,
  `report::tabular::write_field_names`; since line RG F1c-2 fix 3, before which it came with the first batch's report). With `LOSAT_TIMING` the `[TIMING]` blocks are printed
  when the loop takes a batch, as before, so with the switch a block comes after the query warnings of the
  batches before it (the same lines in another order). Memory: a batch's lists, flags, masks, blocks,
  search spaces and its queries' warnings are dropped after its write; kept for the whole search, as without
  the switch, are one (empty) warnings slot per query and with `-db` the stored title of every distinct
  sequence that a batch reported (`DatabaseTitles`: at most the database's sequences and at most the queries
  times the hit list size). With
  `LOSAT_X_STATS` and the switch, `[X_STATS] RPTSTREAM batches= queries= off= one_batch= check_s=`
  (`batches` written by the loop, `off` why the switch did not act or `none`, `one_batch` 1 where nothing was
  checked, `check_s` the seconds of the checks).
  Measured on the workstation (2x Xeon Gold 6338, powersave, node 1 CPUs 32-47 with the siblings idle,
  `numactl --membind`; `-outfmt 6 -out FILE`; both arms with `LOSAT_X_PAIRPARDISC`, `QBATCHPAR` (removed on 2026-10-28),
  `DIAGLV`, `PAIRPARFOLD`, `QDUSTPAR` and `DISCLUTPAR`, one binary, the arms alternating with the order
  rotated per round and a warm-up run before each 16-thread cell; every output has its expected sha256),
  on/off as the median of the per-round ratios. D. melanogaster cDNAs against 3 Mb of chromosome 2L with
  `-subject`: 31,168 cDNAs with blastn (91 batches, 1,020,023 rows): 1 thread 71.3 -> 71.7 s (1.006, one
  run each), max RSS 502 -> 157 MiB (NCBI BLAST+ 2.17.0 `-db` 126 MiB, in another window); 4 threads 20.54
  -> 20.00 s (0.974, 2 rounds), 638 -> 295 MiB; 16 threads 7.37 -> 6.13 s (0.831, 3 rounds: the serial write
  of all reports after the loop now runs while the slots (removed on 2026-10-28) search), 1,076 -> 775 MiB. The same queries with
  dc-megablast (37 batches), 16 threads: 3.48 -> 3.47 s (0.992), 503 -> 489 MiB; 1,775 cDNAs with blastn (6
  batches), 16 threads: 0.568 -> 0.543 s (0.963), 329 / 330 MiB; with dc-megablast (3 batches), 16
  threads: 0.392 -> 0.406 s (1.033, 3 rounds) and in 8 more rounds of another window (1.8 GHz) 0.534 / 0.534
  s (0.998, 0.958..1.096), 103-104 MiB either way. What is left of the 1-thread memory is mostly the query
  file (about 94 MiB of records, held for the whole run). Shrinking a batch's lists to their length (the
  prototype `LOSAT_X_HELDSHRINK` of `tmp/split3`) adds nothing with the switch on: 157.8 / 157.5 MiB at 1
  thread, 777.6 / 782.3 MiB at 16 threads (medians of 3, spread 767-793). With `-db` (megablast; the slots
  (removed on 2026-10-28) did not run there, so the writes stayed serial): 100 16S rRNAs against all 16S (28,036 sequences,
  `BATCH_SIZE=15000`, 10 batches, 50,762 rows): the checks took 0.021-0.022 s at 16 threads (0.3 % of the
  6.4 s search) and 0.048 s at 1 thread (0.07 % of 65.7 s); wall 6.37 -> 6.46 s (1.013, 1.005..1.022, 3
  rounds), 65.6 -> 65.7 s at 1 thread; max RSS 178 -> 168 and 53 -> 33 MiB. 5,000 D. melanogaster cDNAs
  against the human cDNAs (465,769 sequences, 1.28 Gb, the largest nucleotide database on the workstation; 6
  batches, 2,201 rows), 16 threads: the checks 0.106-0.121 s (0.8 % of the 13.9 s search), wall 13.83 ->
  13.91 s (1.007, 0.990..1.031), max RSS 179 -> 173 MiB. Tests: the unit tests of `x_rpt_stream.rs` (a
  batch's part of the query input, every `off=` reason of `check` and the one-batch
  case), `LOSAT/tests/blastn_report_stream.rs` (off / on equal in exit
  status, report or `-out` file, and standard error, with `BATCH_SIZE` 4,000: the three tasks x outfmt 0,
  6, 7 x 1 and 4 threads; `-out` files;
  `-query_loc`, `-subject_loc -lcase_masking` with lower case subject runs, `-max_target_seqs -max_hsps
  -subject_besthit`; a reader error and a batch of queries without letters after earlier batches; `-db`,
  intact and with a refused title or a raised ambiguity count of a sequence that only the last batches hit,
  and a subject set with a refused id that only they hit (the refusal after the rows of the batches before,
  which begin the rows of the same search not refused; the off bytes for queries that do not reach it);
  parsed Seq-id databases refused in the first or the third batch; custom tabular reports; and the
  `scoring` and `debug` cases, and a negative `CHUNK_SIZE`, which streams) and `LOSAT/tests/blastn_report_stream_api.rs` (`run_local` with hit
  records and an observer, one and three formats: the formats, hits and observer ranges of one batch).
  Default ON since 2026-10-17 (perf/perfmb-default-bundle; workstation, perf-mb `logs/rptstream_report.md`,
  alternating rounds): blastn of 31,168 cDNAs against 3 Mb max RSS 502 -> 157 MiB at one thread (x1.006 wall), 638 ->
  295 MiB at 4 (x0.974), 1,076 -> 775 MiB at 16 (x0.831); dc-megablast of them x0.992 at 16 threads, blastn of 1,775
  cDNAs x0.963; dc-megablast of 1,775 at 16 threads x1.033 in three rounds and x0.998 in eight rounds of a second
  window (runs under 0.6 s).
- `LOSAT_X_QSTREAM=1` (BLASTN, all tasks, `-subject` and `-db`, memory; in the strict set since 2026-10-18
  (perf/bn-memory-rules, with a rule; evidence at the end of this entry, "Default ON"): on unless it is `0`;
  it acts only with `LOSAT_X_RPTSTREAM`, and not where its rule says `off=`)
  reads the query file twice instead of holding all its records for the whole search. Where the
  records were read until now (after `Query is Empty!`, before the search's checks and the outfmt 0
  prolog), a first reading with the same reader, by the loop of `read_queries`, keeps only each
  record's length and how the reading ended (its error and warnings): the batch planner and size
  mixer, `LOSAT_X_RPTSTREAM`'s checks and `-query_loc`'s query
  input (placements, skipped records, searched lengths, made from the lengths as `cut_queries`
  makes them) read only these, so every refusal, warning and error that comes before the first
  output comes from the same values at the same place. Then a second handle on the same open file
  (`try_clone`, at the position the first reading started from) reads the records forward as the
  batch loop takes its batches, as NCBI reads its query batches one at a time
  (blastn_app.cpp:277-279, blast_input.cpp:134-171). A batch's records are dropped after its reports
  (`LOSAT_X_RPTSTREAM`). Exactness (`blastn/blast_engine/x_query_stream.rs` header): the reader is a
  function of the bytes and its configuration; the second reading starts at the same byte with the
  same calls per record (`End()`, then `GetNextSequence`), so it reads the same records with the
  same local ids, titles, letters (lower case too) and warnings, and never reaches the error or
  `eEOF` that ended the first; each record's length is checked against the first reading's (a record
  whose length changed, a file that ends early or a reader error ends the search with LOSAT's error,
  and every later reading of the search returns it; a change that keeps every record's length is
  read as the new content, as NCBI, reading per batch, would read it); the batches are cut
  from the same lengths by the same code. Off (`off=`; the records are read before the search, as
  without the switch): `reports` (`LOSAT_X_RPTSTREAM` off: the reports after the loop read every
  record), `standard_input` (`-query -`), `not_a_file` (a named pipe, a device such as
  `/dev/stdin`: `metadata().is_file()`), `io` (no position or second handle, e.g. `try_clone` on
  WASI), and the rule (`x_query_stream::Rule::off`):
  `batch` (a file shorter than twice the largest query batch: `BATCH_SIZE`, or the `CBatchSizeMixer` maximum,
  999,000 letters for blastn and 4,999,000 for megablast and dc-megablast; the file's bytes against the batch's
  letters; until 2026-11-03 the rule also kept the switch off for `-task megablast`, `off=megablast`);
  `run_local` (the Web adapter, ABI v1) gets its
  records from its caller. Where
  `LOSAT_X_RPTSTREAM` is on but keeps the reports after the loop for a search (its `off=` reasons),
  the records of every batch are kept for them (the memory of the records read before the search).
  Since 2026-11-01 (line SF S3, family bn-query-read) the first reading is read in parts wherever the switch acts on a
  file of 4 MiB or more after the reader's start (`LOSAT_X_QSCANPARMIN`, tuning, sets the minimum), at two threads or
  more on a `unix` build with the `parallel` feature (formerly a switch of its own, `LOSAT_X_QSCANPAR`, in the strict
  set from 2026-10-26, `blastn/blast_engine/x_query_scan_par.rs`). The
  bytes from the reader's start to the end of the file are cut at targets at most 256 KiB apart (at least four parts per
  thread); a part runs from the first record start at or after its target (a `>` that begins a line, not followed by
  `?`) to the next part's, and a new reader with the same configuration reads it with the loop of `scan` on the calling
  thread and scoped helpers (the search pool does not exist yet; the parts read at offsets, `read_at`, so the search's
  reader stays where it was). A line that starts with `>` and not `>?` always starts a record, so the parts' lengths
  are the first reading's. The first reading falls back to one thread, which finds the error with its messages, on a
  `\r` or a `>?` anywhere in the file, a record start not within 256 KiB after a target, a byte of a part not read, a
  part whose reading ends otherwise than at the end of its bytes (an `eEOF`, a reader error or LOSAT's rejection of a
  Seq-id line), and for the BLAST archive,
  other targets than `unix` (WebAssembly, Windows), one thread and a file below the minimum. The minimum stays
  (2026-11-01): forced below it (`LOSAT_X_QSCANPARMIN=0`), blastn of 2.1 and 4.0 MB at two threads on the
  workstation's node 1 (an idle socket, cores warmed) ran 0.07-0.32 s longer in 11 of 32 runs, against 1 of 32 with
  the one-thread reading (medians x0.999-1.056), while at 16 threads the parts read x0.969-0.998, and on a loaded node
  0 the two-thread runs had the same user cycles and 0.04 % more user instructions in every arm; the cause is not
  known. Earlier evidence of the parts
  against one thread (workstation node 1, 16 threads, outputs identical and NCBI's): the first reading of 31,168 cDNAs
  (96 MB) 0.123 -> 0.009 s on the local i9, dc-megablast of them x0.932 wall at 16 threads (20 of 20 rounds) and x0.964
  at 8, blastn x0.972 (`-subject`) and x0.983 (`-db`), a file below 4 MiB within noise, max RSS unchanged. In the stats
  line below `scan_par=1` says that the parts' lengths were taken, `scan_par=0` the one-thread reading.
  Since 2026-11-03 (NCMEM2) the second reading reads the same parts again where the first did, when the batch loop
  needs their records: the parts up to the one that holds the batch's last record, each by a new reader on the
  search's threads (`x_query_scan_par::read_again`, `x_query_stream::State::read_parts`) that starts with the line
  number and local-ID counter the one reader has at the part's first byte (`FastaInputSource::x_from_reader_at`), so
  the records, their local ids and the line numbers of their messages are the one reader's; with a pool at least one
  part per thread is read (the size mixer's first batches are smaller than a part), and the records after the batch
  wait for the next batches. The switch also does not act (`off=reports`) where `LOSAT_X_RPTSTREAM` keeps the reports
  after the loop for a reason the search shows before the reading (several formats or a file sink, verbose or debug
  output: `x_rpt_stream::refused_before_reading`; BLAST XML until 2026-11-27): every record would be kept
  for those reports, so reading twice would only cost time. A file changed between the readings so that a part no longer starts
  at a record start, ends elsewhere or has other lines is LOSAT's error at the batch that needs the part's first
  record. Without it the second reading ran on the loop's thread between the batches while the search's threads
  waited, which kept `-task megablast` out of the switch (megablast at 16 threads on the workstation, the reason
  removed: x1.10-1.15 of the time in 7 of 9 cases, NCMEM2 p1); the megablast reason went with it.
  Since 2026-11-29 (line RG series D, item xml-stream), wherever `x_query_scan_par` does not read the file in
  parts (one thread, a file of fewer than `LOSAT_X_QSCANPARMIN` bytes, a target without unix and the `parallel`
  feature, a file with a `\r` or a `>?`, or a reader error), the switch reads each batch's records with the reader
  `search_cli` made of the file when the loop takes the batch (`x_query_stream.rs` `Mode::Live`): the file is read
  once, not first in full for its lengths and then again batch by batch (`scan_s=0.0000 scan_par=0`).
  With `LOSAT_X_STATS` and the switch, `[X_STATS] QSTREAM records= read= batches=
  kept= scan_s= scan_par= read_s= peak_window= off=` (kept: the searched records kept for a writer after their batch, 0 where
  `LOSAT_X_RPTSTREAM` writes each batch's reports; scan_s / read_s: the first
  and the second reading; peak_window: the most records read ahead of the loop at once). Measured on
  the workstation (2x Xeon Gold 6338, powersave, node 1, 16 cores with the siblings idle,
  `numactl --membind`; D. melanogaster cDNAs against 3 Mb of chromosome 2L with `-subject`,
  `-outfmt 6 -out FILE`; every arm with `LOSAT_X_PAIRPARDISC`, `QBATCHPAR` (removed on 2026-10-28), `DIAGLV`, `PAIRPARFOLD`,
  `QDUSTPAR`, `DISCLUTPAR` and `RPTSTREAM`, on vs off in the same window, one binary, the arms
  alternating with the order rotated per round and a warm-up before each 16-thread cell; every
  output has its expected sha256; on/off = median of the per-round ratios; window 4 of
  `perf-mb-20261014/logs/qstream_report.md`). Where it wins, max RSS: 31,168 cDNAs (96 MB) with
  blastn, 1 thread 158 -> 62 MiB (0.39; NCBI BLAST+ 2.17.0 `-db` 126 MiB in another window), 4
  threads 289 -> 209 (0.72), 16 threads 837 -> 755 (0.91); the same with dc-megablast, 1 thread 180
  -> 90 (0.50; NCBI 150), 16 threads 488 -> 413 (0.85); 13,193 cDNAs (40 MB), 1 thread 99 -> 61
  (0.61); wall on these 0.991-1.025 (one round each at 1 thread: 1.011, 1.025 and 1.014, and
  0.979 and 1.004 for the 96 MB file at 1 thread in another window; 0.991 at 4 threads, 2 rounds) and
  0.996-0.998 (16 threads, 3 rounds). Where it loses: at 16 threads on query files of 5-40 MB the slots (removed on 2026-10-28) read most of the file
  ahead anyway (`peak_window` 71-93 % of the records), so max RSS stays within -1.5..+0.4 %, and the
  first reading's extra parse comes before the search: 1,775 cDNAs (5.4 MB) 0.554 -> 0.565 s (1.018,
  8 rounds; 1.021 in another window; the same code without the switch's effect 1.001 / 0.995),
  5,000 cDNAs (15 MB) 1.026 and 40 MB 1.035 (noisy, flagged runs), 3,492 cDNAs (11 MB) 1.007. No
  rule found then that separates the two (8 threads and files of 40-96 MB were not measured), so the
  switch stayed opt-in (Owner's default-ON rule of 2026-10-17 with its correction of 23:0x).
  Default ON since 2026-10-18 (perf/bn-memory-rules), with the rule above; workstation, 16 physical cores of one
  node with their siblings idle, the dev default of 18b2d038 (and the candidate), a warm-up and 3-8 rounds per cell
  with the arms rotated, max RSS of both arms in the same window, cycles:u by `perf stat` (equal between the arms);
  switch / without, wall per round, and max RSS difference; v4-D `results/d10_w1_summary.md`, `d10_w2_summary.md`,
  `d10_w4_summary.md`, `d10_w5_summary.md`. Off by the rule: megablast, where the serial first reading (`scan_s`
  0.117 s for 96 MB) is several % of a fast search: 31,168 cDNAs 1.052 at 4 threads (-89.8 MiB) and 1.037 at 16
  (-116.6), 1,775 cDNAs 1.039 at 8 and 1.063 at 16 (0 / +0.9 MiB); its max RSS stays below NCBI's without the switch
  (31,168 cDNAs at 4 threads 241 MiB, NCBI 358.5); blastn at 16 threads where the slots (removed on 2026-10-28) read most of the file: 40 MB
  1.012 (-12.0 MiB), 15 MB 1.014 (-1.6). Acting: blastn of 31,168 cDNAs at 16 threads 0.998 (-77.1 MiB), 40 MB at 8
  threads 0.994 (-21.4) and at one thread 1.025 (3 rounds; -37.2), 15 MB at 4 threads 1.008 (-10.9), 1,775 cDNAs
  (5.4 MB) at 16, 4 and 1 threads 1.006, 1.000-1.006 and 1.013 (-4.7, -3.3..-3.5, -5.6); dc-megablast of 31,168 cDNAs
  at 16 threads 1.002 (-65.0). With the rule (a6258e6c; `d10_w5_summary.md`, node 1): dc-megablast of 1,775 cDNAs
  (5.4 MB, three batches of at most 5 Mb) at 16 threads says `off=batch` (the candidate without the batch part had
  acted there at 1.020 of the time for -1.8 MiB, `d10_w5o_summary.md`), megablast `off=megablast`; acting, blastn of
  1,775 cDNAs at 16 threads 1.012 (-6.4 MiB) and dc-megablast of 31,168 cDNAs 1.010 (-68.3), where the same window's
  placebo pair (the switch not acting in both arms) read 1.015; one thread on the 96 MB file, max RSS blastn 61.7 MiB
  (80.0 s) and dc-megablast 88.3 MiB (30.9 s), below NCBI BLAST+ 2.17.0 `-db` (126 / 150 MiB; 158 / 180 without the
  switch). Tests: the unit tests of `x_query_stream.rs` (the first reading equals
  `read_queries` on 40 seeded texts with LF / CR LF / mixed line ends, lines longer than the line
  reader's window, 1.1 MiB records, digits, comments and an error at the end; the second reading
  equals the first in batches of every size, with and without
  `-query_loc`; the query input from the lengths equals `cut_queries`'s; a file
  changed between the readings; `done` releases the loop's batch; the inputs that are read once) and
  `LOSAT/tests/blastn_query_stream.rs`
  (off / on equal in exit status, report or `-out` file and standard error, `BATCH_SIZE`
  4,000: the three tasks x outfmt 0, 6, 7 x 1 and 4 threads x `LOSAT_X_RPTSTREAM` off and on;
  `-out`; `-query_loc`, `-subject_loc
  -lcase_masking`, `-max_target_seqs -max_hsps -subject_besthit`; a reader error late in the file
  and in the first record, a batch of queries without letters, a batch of skipped records, LOSAT's
  refusals; standard input and `/dev/stdin`; `-db`; the switch off unless set; `kept=0` with
  `LOSAT_X_RPTSTREAM` acting).
- TBNPAR (graduated 2026-10-22; no variable, no `LOSAT_X_TBNPARSHADOW`; always on) tblastn:
  preliminary stage per (frame, chunk) and redo per match in parallel, one pool for the search. The
  unit-wise stage is the only preliminary stage of a search (at one thread, without a pool, it
  runs the units in order); the unit tests that check the stage against NCBI traces run this unit
  path through a `#[cfg(test)]` probe (`preliminary_hsps_traced`). The query batches go to `x_search_batches` at any thread count (since
  `TBNSSIDE` graduated); the one-batch-at-a-time loop searches a batch that `x_search_batches`
  did not take (a database whose sequences could not be read).
- TBNBATCH (graduated 2026-10-22; no variable; conditional: its rule stays) tblastn query batches
  searched side by side, appended in input order, with two or more threads, four or more query
  batches and at least one batch per thread (and the rule of `TBNBATCHRULE`). The batches share
  the kept subject translations (`TBNKEEPFEW` keeps them for such a search).
- TBNOIDCHUNK (in the strict set from 2026-10-13, graduated 2026-10-22; no variable; conditional:
  2+ threads and several subjects) tblastn: the subjects are cut into chunks and each chunk is
  one task that the pool gives to whichever thread is free (originally one entry into the search
  pool took four chunks per thread instead of one subject per thread; `TBNOIDNEXT` now hands
  the chunks out without entries);
  inside it the subjects of the chunk are a parallel range, so a thread that finds no chunk left
  takes part of one still being searched. A chunk is cut as NCBI's database reader cuts
  them for its search threads (`seqdbimpl.cpp:684-708` `x_FillSeqBuffer`, `seqdbatlas.hpp:496-501`
  `GetSliceSize`): consecutive subjects while their bases stay within
  `min(2^30, F) / (4 * threads) + 1`, at least one subject. NCBI's F is the largest file of the
  database; for `-subject` LOSAT takes ceil(bases of all subjects / 4), the size of the `.nsq`
  that `makeblastdb` writes for the same subjects (LOSAT's tblastn has no `-db` yet). So a subject
  longer than that is a chunk of its own and the subjects around it go to the other threads.
  Until 2026-10-14 a chunk was a hundredth of the subjects (NCBI's one-thread iterator,
  `blast_engine.c:1409`); on the fly genome (1,870 records, the seven chromosome arms first) that
  put the arms in one chunk on one thread (20 zebrafish proteins at 8 threads: 23.96 s against
  6.10 s without the switch). The subjects are searched by the same call and their lists reach
  the collector in subject order, so only the scheduling changes. It was off unless set (to any
  value) until it joined the set. Without it 28,036 subjects at 8 threads are 3,505 entries, each
  shorter than the wake-up of the workers; with it 13 (a hundredth of the subjects per chunk),
  17 (chunks bounded by residues, one per thread: about 217 subjects of 317 kb at most each) or 5
  (four such chunks per thread). An entry of one chunk per thread, the first form of the residue
  rule, lasted as long as its slowest chunk with nothing left for a thread that finished early:
  on the workstation (NUMA node 1) the zebrafish genome took 102.6 s at 8 threads against 77.8 s
  with the hundredth, and the transcriptomes and 16S 5-22 % longer, with the same CPU time. Timed with
  chunks of a hundredth on those subjects (16S rRNA genes, 40.6 Mb together) at 8 threads with other work on the
  machine: one query batch of 55 proteins 1.43-1.64 s without it and 0.76-0.85 s with it (NCBI
  BLAST+ 2.17.0 `-db` 0.68-0.78 s), one protein 0.87-1.11 s and 0.22-0.27 s; the same output and
  the same peak memory. With the chunks bounded by residues, four rounds on a loaded machine (load
  4-25; the first form, one chunk per thread): medians 1.35 s (55 proteins) and 0.61 s (one
  protein) against 1.25 s and 0.60 s with the hundredth and 2.81 s and 1.50 s without the switch;
  on the fly genome 7.0 s against 26.2 s with the hundredth and 6.8 s without the switch (NCBI
  `-db` 6.6-7.4 s; on the workstation 16.4 s against 62.1 s, NCBI 16.1 s). Nothing changes at one thread, nor where the batches are searched
  side by side (each batch on one thread). With `LOSAT_WASI_THREADS_DEBUG=1` the
  `[losat-thread-activity]` line of the subject stage ends with `pool_entries=1` (the search is
  one entry since `TBNOIDNEXT`); `LOSAT/tests/tblastn_oid_chunk.rs` reads it.
- TBNOIDNEXT (in the strict set from 2026-10-15, graduated 2026-10-22; no variable; conditional:
  2+ threads and several subjects) tblastn: no wait between entries. The threads of the pool
  take the next chunk when they are free, as NCBI's search threads ask the database for the next
  chunk (`seqdbimpl.cpp:333-344`), instead of waiting at the end of each entry for its last chunk.
  The thread that owns the search takes the lists back chunk by chunk in OID order and enters them
  into the collector as before, and searches a chunk itself while the next one in order is not
  finished (`tblastn/x_oid_flow.rs`). At most `4 * threads` chunks are taken or finished beyond the
  oldest one not taken back; a thread waits before a new chunk when that window is full, so the
  memory of the waiting lists stays bounded. The chunks and the search of each subject are those of
  `TBNOIDCHUNK`, so the report is the same. The entries of chunks that `=0` gave (an entry of four
  chunks per thread, or of one subject per thread) are gone. With
  `LOSAT_WASI_THREADS_DEBUG=1` the search is one entry (`pool_entries=1`) and the line adds
  `flow_chunks=` and `flow_peak_waiting=` (the most finished chunks that waited at once);
  `LOSAT/tests/tblastn_oid_chunk.rs` reads them.
- TBNOIDUNITS (in the strict set from 2026-10-15, graduated 2026-10-22; no variable; conditional:
  2+ threads and several subjects, a subject beyond a chunk's budget) tblastn: a subject longer
  than a chunk's budget (a chunk of its own, such as a chromosome) runs its (frame, chunk) units on
  the pool, as the single subject of a search does, instead of one after another on
  the thread that took it. Threads that have no chunk to search (at the end of an entry, or when no
  chunk is left) take its units; its merge in NCBI order, linking, E-values and reaping run on its
  thread after its last unit, so the report is the same. NCBI's thread searches a subject whole, so
  at 16 and 32 threads the longest chromosome bounds both programs; this goes beyond NCBI. Other
  subjects keep their units on their thread. The threads of the flow start
  together (each waits until all have entered the flow) so that a thread waiting for a unit can only
  take units, never a loop of the flow. With `LOSAT_WASI_THREADS_DEBUG=1` each
  subject whose units ran on the pool prints a `prelim_units` stage line with
  `parallel_selected=true`; `LOSAT/tests/tblastn_oid_chunk.rs` counts them.
- `LOSAT_X_TBXNEXT=1` (TBLASTX, speed; in the strict set since 2026-10-17, on by default; native builds, and the
  threaded Wasm module (`wasm-threads`, LOSAT Web) since 2026-10-20; class always since #2430, not recorded by
  `LOSAT_X_REACH`: one thread, one subject and a build without threads run the same loop with one worker, the
  calling thread, so `=0` changes only two or more threads with more than one subject) each thread of the pool takes the next subject from one
  counter when it is free (`tblastx/x_subject_next.rs`, one broadcast job per thread), with one worker
  state per thread made when it takes its first subject. Without it the loop gives rayon the subject indices
  as one indexed range (`for_each_init`), which rayon cuts into pieces before the search, so the long
  subjects a genome lists first (the chromosome arms) fall into one piece and one thread searches them in
  order. `process_subject` is unchanged and `report::final_hit_order` orders the HSP lists by query and
  subject index, so the reports are the same. It needs the windowed frames (TBXFRAMES, always on since 2026-10-26): without them it held the frames of
  several long subjects at once (3 fruit fly transcripts x the fruit fly genome database at 8 threads: 892
  MiB, NCBI 359 MiB). With both at 8 threads (node 0, CPUs 8-15, medians of 3 alternating pairs, reports
  identical): that search 11.48 -> 2.58 s (NCBI `-db` 2.73 s), max RSS 257 -> 316 MiB; with the genome FASTA
  as `-subject` 12.83 -> 3.14 s (410 MiB); 10 transcripts x the zebrafish cDNA database 8.51 -> 8.01 s.
  The threaded Wasm module (the LOSAT Web reactor under Node 26 on the i9-14900HX, both modules in one process
  alternating search by search, warm searches, every report identical): 3 query pieces of 1.5 kb against the
  Sakai and MG1655 genomes cut into 165 pieces of log-normal lengths (500 b to 600 kb) in length order (10.1
  Mb, the reference loop of each subject on one thread) at 8 threads 411 -> 160 ms (x0.391, 4/4 rounds faster)
  and at 4 threads 792 -> 327 ms (x0.569, 4/4), the CPU time divided by threads x wall 0.40-0.48 -> 1.02-1.04;
  against the 28 distinct genomes of `LOSAT/tests/fasta` in length order (25.2 Mb, the 3 E. coli first) at 4
  threads 2.41 -> 0.97 s (x0.444, 4/4); 25 genomes of 0.24-0.66 Mb x0.915 (8 threads, 4/4) and x0.960 (4
  threads, 8/8); the 28 genomes in reverse order at 4 threads x0.998 (4/8) and in length order at 8 threads,
  where PAIRPAR's units split each subject over the pool, x1.009 (3/8; 8 rounds at load 41-48, pair
  ratios 0.79-1.19).
- `LOSAT_X_TBXPREFETCH=1536` (TBLASTX, speed; a value switch, in the strict set since 2026-10-18
  from the pull request that added it, on by default; x86-64, and aarch64 since perf/spd-arm-hints) the unit scan of
  PAIRPAR (`scan_unit` in `tblastx/x_pair_par.rs`) prefetches, for each hit of a
  `scansub` batch, the diagonal cell of the hit 16 entries ahead, for the subjects where one unit's
  diagonal table (4 bytes per cell: the query group's span plus the subject chunk) has at least the
  switch's number of KiB (2 to 4,194,304; built-in 1,536; `=0` off; `=2` every table of 2 KiB or
  more). A prefetch has no architectural effect, so the cells, the hits and the reports are those
  without it (`LOSAT/tests/tblastx_prefetch.rs` compares `=2` with `=0` and the default, with and
  without the probes); the other subjects run the scan without the hint, compiled as its own
  function item, whose machine code is the one before the switch (`objdump` comparison of the
  release binary with origin/dev, function by function). The `seed` time and `seed_ns_per_hit` of
  `LOSAT_TIMING`'s `x_unit` line include the hint where it acts. Measured (plan v4 P0-6; medians of
  8 rounds alternating, one warm-up, every report identical):
  - Workstation (Xeon 6338, L2 1.25 MiB per core; 8 booked cores of one node, other sessions'
    TBLASTX A/B runs on the node's other cores): Sakai x MG1655 (12.9 MiB tables) at 8 threads
    136.11 -> 116.97 s (x0.859), at one thread 776.4 -> 650.4 s (x0.838; 3 rounds, 750-881 /
    496-660 s under that load); the first 0.6 Mb of Sakai against the first 1.0 / 2.0 / 3.2 Mb of
    MG1655 (tables 2.1 / 3.4 / 4.8 MiB) at 8 threads x0.976 / 0.975 / 0.971 (2.37 -> 2.32, 4.36 ->
    4.26, 7.20 -> 6.99 s), at one thread x1.000 / 0.958 / 0.962 (12.32, 24.83 -> 23.79, 38.71 ->
    37.24 s). With the hint on every table: NZ_CP006932 against itself (1.67 MiB) x0.978 at one
    thread and x0.998 at 8, AP027131 x AP027133 (1.65 MiB) x0.987 at one thread and x0.990 at 8,
    AvCLPV x PsCLPV (1.18 MiB) at one thread x1.007: the built-in 1,536 KiB lies between the tables
    that gained and the one that lost.
  - i9-14900HX (L2 2 MiB per P-core; WSL2, threads not pinned, rounds started below load 4): with
    the hint on every table AP027131 x AP027133 x0.970 at one thread (5.85 -> 5.67 s) and x0.983 at
    8; Sakai's first 0.6 Mb x MG1655's first 2.0 Mb at 8 threads x0.981 (2.77 -> 2.71 s); Sakai x
    MG1655 at 8 threads (4 rounds, other sessions raised the load to 3-17 during the runs) 142.0 ->
    143.2 s, within the spread of the rounds (129-200 / 137-151 s; CPU time 968 -> 921 s).
  - Linux arm64 runners (2026-12-31, one core, 5 or 6 rounds, wall against dev 0c0bd23bd4, which gave no hint there):
    AP027131 x AP027133 x0.85-0.88 on Neoverse N2 and x0.99-1.00 on V3, AP027131 (code 4) x EDL933 x0.83-0.85 and x1.00.
    32 entries ahead took x0.81-0.85 and x0.79-0.82 on N2, but x1.01-1.02 and x1.02 on V3; 64 was no faster on N2 and slower
    on V3: the distance stays 16.
  - Again after `LOSAT_X_TBXSCANBF` joined the default set (origin/dev 9e05b829 with this change,
    built-in 1,536 KiB, workstation, `=0` against the default): AP027131 x AP027133 (1.65 MiB, now
    above the built-in) x0.968 at one thread (11.30 -> 10.94 s) and x0.978 at 8; Sakai x MG1655 at 8
    threads x0.85 in the two rounds of 4 that ran without heavy load on the node (138.5 / 139.0 ->
    119.5 / 116.4 s).
- TBNSTATE (in the strict set from 2026-10-15; graduated 2026-10-22: no variable, always on, the
  fresh state per subject and the clearing per unit are gone) tblastn, the unit path: the
  scan state of a subject's (frame, chunk) units (the diagonal table of the two-hit word finder, the
  offset pairs, the initial hits, the gapped alignment memory) is kept by the thread from one
  subject to the next, as NCBI's search thread keeps its word-finder and gapped alignment structures
  for every subject of its loop (`blast_engine.c:1002-1003,1412-1413`), and each unit ends with
  NCBI's step of the diagonal offset (`Blast_ExtendWordExit`, `blast_extend.c:166-171`: the offset
  moves on by the unit's length plus the window; the table is cleared only when the offset reaches
  INT4_MAX / 4) instead of the next unit clearing the whole table. After the step every entry lies
  more than a window behind any hit of the next unit, so its first hit on a diagonal only records
  it, as on a cleared table: the same initial hits by construction. Before it each subject
  made its own state and each unit clears a table of next_pow2(query residues + window) entries of
  8 bytes (1 MB for 84,000 query residues); on the human transcriptome (465,769 subjects, 118 fly
  proteins, 8 threads) glibc's per-thread heaps were created and deleted about 250,000 times for
  these states (munmap 461,484, mmap 249,858 against 36 and 71 before #161). On the workstation (8
  threads on 8 cores of one NUMA node, other work on the machine, alternating rounds against a
  placebo variable, the same reports): that search 161.9 -> 133.2 s (CPU 1,261 -> 1,031 s, minor
  faults 3.8-22 M -> 0.87 M, munmap 415,942 -> 55), the zebrafish transcriptome 15.2 -> 12.0 s, the
  16S rRNA genes (28,036 subjects, 55 proteins) 1.18 -> 1.01 s, and at one thread 8.15 -> 6.82 s.
  The units of a long subject that run on the pool (`TBNOIDUNITS`, the single subject of a search)
  take the offset step too, on a state per task. The thread that runs the search keeps one set (the
  table and the largest offset-pair and hit buffers) until it ends or its next tblastn search takes
  it over. It acts at every thread count. Test: `tblastn/search_init.rs` (the table kept across
  units, across the clear and taken over by another query set, against a table made afresh for
  every unit).
- TBNXLATE (in the strict set from 2026-10-15; graduated 2026-10-22: no variable, no
  `LOSAT_X_TBNXLATESHADOW`, always on) tblastn: the six translated frames of a
  subject are read from tables, as NCBI makes them from the compressed subject
  (`blast_util.c:1071-1090`: one table of 64 residues per strand, `s_BlastGetTranslationTable`, and
  one table read per codon, `BLAST_TranslateCompressedSequence`). The subject's letters become
  ncbi2na in one pass; a gap or an ambiguous letter draws from the generator seeded with the
  subject's length, in subject order, as `s_Ncbi4naToNcbi2na` does
  (`blast_objmgr_tools.cpp:427-475`). The tables are filled from `GeneticCode::get`, so every
  residue is the one the letter-wise translation (`tblastx::translation::generate_frames`) gives;
  the unit tests in `x_subject_translate.rs` compare the two on every length 0-40, every genetic
  code and every IUPAC letter. The letter-wise translation of tblastn subject plans, the shadow and
  the `[X_STATS] TBNXLATE` / `[X_SHADOW] TBNXLATE` lines are gone, and so is
  `LOSAT/tests/tblastn_subject_translate.rs` (it compared the report with `=0` and the shadow).
- TBNSCANBF (graduated 2026-10-26, in the set since 2026-10-17, by the Owner's decision of that day on
  the timings below; no variable; always on) tblastn (speed; `tblastx/x_aascan_bf.rs`): the
  lookup scan of the unit path (`search_seed.rs` `x_scan_unit`) takes the subject in
  blocks of 256 words. Each word's position and table index are written to a list whose length
  advances by the word's presence-vector bit, without a branch; the hits of the listed words are
  then copied in position order. When the offset array has no room for a word's hits, the scan stops
  at that word and the next call resumes there, as NCBI's `s_BlastAaScanSubject`
  (`blast_aascan.c:75-127`) does, so every call returns NCBI's pairs and scan range (test
  `x_scan_bf_equals_ncbi_scan_on_random_subjects` against `s_blast_aa_scan_subject_one_range` on
  random subjects, with offset arrays down to the longest chain). A backbone cell's hits are copied
  as three pairs, so the offset array has three entries more. Before, `LOSAT_X_TBNSCANBF=0` scanned with the reference
  loop; that call went from `x_scan_unit` (the loop stays in `tblastx/blast_aascan.rs` for the unit tests
  and the other programs). Tblastx and blastp keep their scans, and blastx scans
  this way always (BXSCANBF, graduated 2026-10-26). With `LOSAT_X_STATS=1` a line `[X_STATS] TBNSCANBF
  units= calls=` gives the scan units of the unit path this loop scanned and their scan calls
  (`tests/tblastn_scan_bf.rs`; the `_ref` counts of NCBI's loop went with the variable). perf stat on the workstation (one thread, a
  411-residue protein x the human genome `-db`, the same output): branch misses 1.96 G -> 0.46 G,
  cycles 136.0 G -> 96.7 G, instructions 285 G -> 348 G. Timed on the workstation (perf-si-20261012
  session 20, node 0, NCBI BLAST+ 2.17.0 `-db`, LOSAT without and with the switch in turn, one hash
  per case; time with the switch / without): human genome x one protein 0.73 at one thread (45.6 ->
  33.2 s, NCBI 44.9 s) and 0.77 at 8 threads (6.79 -> 5.21 s, NCBI 7.35 s); zebrafish genome x one
  protein at one thread 0.79 (31.3 -> 24.6 s, NCBI 31.3 s). With many query proteins the bit is set
  at most words and the branch is predicted: 0.98-0.99 (fly genome x one batch at 1 / 8 threads, E.
  coli MG1655 x 16 batches at 8, 16S x one batch at 8). For tblastn's table (word size 3, 5-bit
  letters) the candidate loop got its shifts as constants: a further 0.97 of the time on the
  one-protein cases (cycles 96.9 G -> 93.4 G), the same CPU time on the many-protein ones. With
  the table's mask (`0x7FFF`) as a constant too it is a counted loop (#273: cycles -6.0 % on the
  human and zebrafish genomes x one protein), which serves the tables of 2 and 4 letters as well
  since 2027-01-02 (`x_candidates_c5`); words of one letter take the general loop (`x_candidates`). An
  AVX2 form of the loop (`vpgatherdd` of the presence words) cut instructions by a third but was 2-7
  % slower (IPC 3.6 -> 2.3) and is not used.
- `LOSAT_X_TBNFLOWHELP=1` tblastn (speed; in the strict set from the pull request that added it, 2026-10-23;
  `=0` turns it off; every wait of the subject flow of `TBNOIDNEXT` (2+ threads and several subjects; outside the
  flow no thread waits); `tblastn/x_oid_flow.rs` `wait`; class always since #2083, when the number variable
  (2 to 1,000,000 us) of the wait below became the constant `X_FLOW_HELP_WAIT`, 100 us): a thread that waits in the flow after the start runs the pool's jobs meanwhile (`rayon::yield_now`)
  instead of sleeping on the flow's condition: the thread that owns the search when the next chunk in OID order
  is not finished and every chunk it could take is taken, and a thread of the pool when the window of
  `4 * threads` chunks is full. When the pool has no pending job the thread waits for a change of the flow (a
  chunk finished or taken back, the close, a failure; a change it missed while it looked at the pool ends the wait
  at once) for at most 100 us, doubled after each such wait up to 1.6 ms until it runs a job or takes a chunk, and
  looks again (where the OS timer is coarse, as on Windows, the waits are longer). The jobs it can run are the (frame, chunk) units of the subjects being searched
  (`TBNOIDUNITS`): the threads start together, so no loop of the flow is still queued in the pool once a thread
  waits, and a unit does not wait for the flow. A unit's result goes back to its subject by unit number and the
  merge stays on the subject's thread, so the report is the same. Before, on a genome database the owner that took
  a short subject first slept while the units of a chromosome another thread searched waited in the pool.
  With `LOSAT_X_STATS=1` each search by the flow (each query batch) prints `[X_STATS] TBNFLOWHELP help=<us>
  owner_idle_ms= owner_help_ms= owner_jobs= workers_idle_ms= workers_help_ms= workers_jobs=` (the time the owner and
  the other threads waited without and with a job, `help=0` with the switch off). Measured 2026-10-23 on the
  workstation (physical cores of node 1 with their HT siblings idle, `--membind=1`, cores warmed 3 s before each
  run, pairs with the order alternated; node 0 busy, load 22-77), the pull request's binary against its base, one
  protein against a genome (`-db -evalue 1e-5 -max_target_seqs 5`), every output the same bytes across arms: the
  fly genome at 8 threads 2.44 -> 2.30 s (x0.939, 8 pairs; the base's owner slept about 2 s in 4 of 8 runs, 2.52-2.60
  s, the branch in none, 2.27-2.33 s), at 16 threads 1.38 -> 1.33 s (x0.964), at 32 threads x0.984; the human genome
  at 16 threads 2.16 -> 2.09 s (x0.963), at 32 threads x0.990; the zebrafish genome at 8 / 16 / 32 threads x0.987 /
  0.998 / 1.002 (8 pairs, `perf stat` walls); 2,500 and 5,000 16S sequences with fly 2L between them (`-subject`) at 8
  / 16 threads x1.000 / 0.989; max RSS unchanged. With `LOSAT_X_STATS=1` on the fly genome at 16 threads the owner
  waited 1.17-1.20 s with `=0` and 0.06 s with the switch, during which it ran 2-3 parts of chromosomes (0.99-1.09
  s). Where the flow does not run (one thread, one subject such as an E. coli genome) the code is not reached:
  instructions the same.
- TBNFRAMEREUSE (graduated 2026-10-27, in the set since 2026-10-22 (#340), added 2026-10-19 with `TBNKEEPFEW`; no
  variable; always on; `tblastn/x_subject_translate.rs` `x_plan_buffers`, `x_drop_buffers`) tblastn (speed): a subject plan made for one use (one the search does
  not keep) gives its buffers (the residues of its six frames and its units) when it is dropped to the next
  such plan of its thread, which writes every residue without clearing them first. A thread keeps one set, of at most
  1.5 MiB of residues (a subject of 786 kb; six frames of 256 KiB until they became one buffer, #2374) and at most
  1.5 MiB of units. The buffer of the residues grows to a power of two (at most 1.5 MiB): one that grew to the length
  of each longer plan could leave holes in the heap (peak anonymous memory of 40 proteins against 60 sequences of 480-800 kb,
  `-subject`, 4 threads, glibc 2.39: 26.7 MB, 25.4 before #2374), and one of 1.5 MiB from the start made searches of
  short subjects at 8 threads larger; the frames of a longer subject are not kept. Before, every plan allocated and
  zero-filled six new frames: with `TBNKEEPFEW` a search of many subjects makes a plan per subject
  and query batch, and the allocations and zero fills were the 0.2-0.4 % that `TBNKEEPFEW` alone
  lost at one thread and side by side. The unit test `x_buffers_of_a_dropped_plan_make_the_next_plan_for_one_use` checks that
  the next plan is made from the dropped plan's buffers and is the reference plan. The residues do not change
  (`TBNXLATESHADOW` compared the
  plans with the reference translation: 266,092 plans of 5,000 fly cDNAs and of the zebrafish
  cDNAs at 8 threads, identical). With `TBNKEEPFEW`, against the default before (both `=0`), one
  query batch (no plan kept either way) of 27 fly proteins against the zebrafish cDNAs (`-db`)
  took x0.997 of the time at 1 thread (0.993-1.008, 6 pairs) and x1.000-1.004 at 8 (0.991-1.014,
  two runs of 6 pairs); the other measured cases are in `TBNKEEPFEW`.
- `LOSAT_X_TBNSCANBYTE=1` tblastn (speed; in the strict set from the pull request that added it,
  2026-10-21; `=0` turns it off; by default the vector forms for every table where the CPU has
  them (AVX2 and POPCNT; since perf/spd-arm-scanbyte, 2026-12-31, also little-endian aarch64 with NEON, and since
  perf/spd-tbn-kwasm, 2026-12-31, WebAssembly with simd128: one code,
  `tblastx/x_scan_byte_vector.rs`, over the lane operations of `x_scan_byte_lanes.rs`), the
  plain loops for sparse tables on every other CPU (x86-64 from 2026-10-22, and until then WebAssembly from
  2026-10-22 and aarch64 from 2026-12-29); `tblastx/x_scan_byte.rs`, exactness argument in its header): for tblastn's table (word
  size 3, 5-bit letters) the lookup scan of the unit path (`x_scan_unit`) makes the table indexes of
  a block of 256 words from the letters directly (`l[s] << 10 | l[s+1] << 5 | l[s+2]`, 16 at a time
  in the vector forms, no chain from word to word as in the rolled index) and lists the candidates from a
  presence vector with one byte per index (32 KB, built once per table, for
  the tables this scan takes only). The copy then
  takes each candidate once: while three hits for every candidate left fit in the offset array (one
  test, made again only after a cell of more hits; by default the vector forms do so up to a block's first such cell,
  `LOSAT_X_COPYTWO`), a cell of up to three hits is written without a
  test (one 32-byte store with AVX2, two of 16 bytes with NEON or simd128); a cell of more hits takes NCBI's test and is copied
  from the overflow array four pairs at a time; a candidate met while the block could fill the array takes
  NCBI's test, so the scan stops at the same word and every call returns NCBI's pairs and scan range
  (test `x_scan_byte_equals_ncbi_scan_on_random_subjects` against
  `s_blast_aa_scan_subject_one_range`, both forms). The offset array has `X_SCAN_BYTE_SLACK` (20) entries more.
  `LOSAT_X_TBNSCANBYTE=2` takes plain loops of the same form on any CPU for every table (one core on
  the workstation: one protein x the human genome x0.79, the LOSAT Web serial reactor one protein x
  E. coli x0.83, but x1.01-1.06 where most words are candidates); `=3` takes them on any CPU for
  sparse tables only, those where at most three tenths of the backbone cells have hits (the default
  without the vector forms). The first k proteins of AP027131 x MG1655
  (one core, plain loops against the scan before): the LOSAT Web serial reactor x0.84-0.95 and
  x86-64 cycles x0.84-0.90 at a fill of 0.09-0.24 (k = 1-8), x1.00 and x0.95 at 0.34 (k = 16),
  x1.02-1.03 and x0.99-1.00 at 0.42-0.46. On Linux arm64 (Neoverse-N2, one core, 9 rounds, `=3`
  against the scan before, same output) one yeast protein x the fly genome `-db` took
  x0.841 of the cycles (0.649 -> 0.554 s), and 4, 16 and 64 proteins, whose tables are not sparse,
  x0.994-1.000.
  Tables of other shapes, tables that are not sparse without the vector forms and
  `LOSAT_X_TBNSCANBYTE=0` keep the scan before (`TBNSCANBF`).
  With `LOSAT_X_STATS=1` a line `[X_STATS] TBNSCANBYTE units= calls= vector= twos= steps= holds=` gives
  the units and scan calls taken this way, whether the vector forms ran (`vector=`, until 2026-12-31 `avx2=`), and the
  calls that copied in two steps (`LOSAT_X_COPYTWO`), listed by masks (`LOSAT_X_LISTSTEP`) and listed subject offsets and
  copied on held pointers (`LOSAT_X_COPYHOLD`) (`tests/tblastn_scan_byte.rs` reads it). Timed on the workstation (one booked
  core, against `TBNSCANBF`, same output): one protein x the human genome `-db` x0.754 (20.75 ->
  15.65 s; cycles x0.720), fly proteins x the fly genome `-db` x0.988-0.990, 16 batches x E. coli
  `-db` x0.993-0.995, AP027131 x MG1655 x0.978-0.980, 55 proteins x 16S x0.984. At 8 threads (8 booked cores, warmed 3 s,
  4 rounds, medians of the per-round ratios): x0.828 (3.43 -> 2.84 s), x0.981, x0.997 (x0.977-1.021),
  x0.985, x0.982 in the same order.
  The vector forms on aarch64 (2026-12-31): Linux arm64 runners, one core, wall against the tree before them (c025eab275:
  the plain loops for sparse tables), reports equal (Neoverse-N2; V3 in brackets where it ran): one yeast protein x the fly
  genome `-db` x0.81-0.82, 4 proteins x0.85, 16 proteins x0.86-0.87 (x0.82), one E. coli protein x EDL933
  x0.91-0.94. With `LOSAT_X_COPYHOLD=0` x0.82-0.83, x0.86, x0.87 (x0.83) and x0.93-0.94 in the same order.
  The vector forms on WebAssembly (2026-12-31; build 112c4f83a6, which has the block lister of `LOSAT_X_CLUTBLOCK` on
  simd128 as well, which these searches do not reach): the threaded WASI command under Node 26 with one search thread, one
  booked core of the workstation, wall against the tree before them (0cd87804a5: the plain loops for sparse tables), a
  warm-up and 5 rounds, medians of the per-round ratios, reports equal: 20 proteins x 69 Mb of the fly genome in 30
  sequences `-db` x0.857, 100 E. coli proteins x E. coli x0.874, one human protein (a sparse table) x the same fly
  sequences x0.971 and x zebrafish cDNAs x0.986. With `LOSAT_X_LISTSTEP=0` x0.857, x0.874, x0.986 and x0.997, with
  `LOSAT_X_COPYHOLD=0` x0.867, x0.880, x0.981 and x0.998 in the same order, with `=3` (the plain loops for sparse
  tables) x0.998-1.001.
  Probe: line F P3 (V2) and P3b (arm 7, `exp/f2-tbn-scan`).
- TBNHITBF (graduated 2026-10-26, in the set since the pull request that added it, 2026-10-19; no
  variable; always on) tblastn (speed) the two-hit loop of the unit path (`XTwoHit::pairs`, every offset array
  the scan fills; `tblastn/x_tbn_hitbf.rs`, exactness argument in its header) takes the two outcomes most
  hits end in, too far (`diff >= window`: `last_hit = s + diag_offset`) and overlap (`diff < wordsize`:
  nothing), without a branch: `diff = (s + diag_offset) - last_hit` (the reference's value, both
  wrapping in a release build), a candidate is `(diff - wordsize) as u32 < window - wordsize` (one unsigned
  compare), and the cell's next `last_hit` is selected (`s + diag_offset`, or the value it read). A
  flag-1 cell or a candidate stops the loop at that hit, which runs the body of `pairs` on its own, in
  order. Acts when `0 <= wordsize < window` (otherwise `pairs` runs). On the four ledger cases at one
  thread 83-87 % of the hits are too far, 12-15 % overlap, 0.5-0.7 % meet a flag-1 cell and 1.2-1.6 %
  are candidates, HsG_p1 included (v4-A10 probe 1). Measured (workstation, node 0: one physical core
  for 1 thread, 8 physical cores for 8 threads, HT siblings idle, the booked cores warmed 3 s before every
  run, arm order reversed every other round, one warm-up round + 4 rounds, medians of the per-round
  ratios against the dev binary before the switch; every report identical, max RSS equal; a gate ran on
  other node-0 cores meanwhile): AP027131 proteins x MG1655 (`-subject`) 1 thread x0.831 (5.47 -> 4.55 s)
  and 8 threads x0.852; Bac_d16 x0.832 and x0.817; FlyG_b1 x0.803 (20.93 -> 16.88 s) and x0.837; HsG_p1
  x0.890 (23.32 -> 20.74 s) and x0.909. Cycles x0.80-0.88, instructions x0.96-0.99, mispredicted branches
  x0.32-0.66. With `=0` (before it graduated) the reports were the same and the instruction counts equal
  those of the binary before the switch (x1.000), time x0.98-1.01. The 2026-10-17 conditional-move form of these tests
  (perf-si-20261012 decision 180, not kept) added 7 % instructions on HsG_p1 and removed 2.5 % of the
  mispredicted branches; this one keeps the instruction count and removes 68 % there.
- `LOSAT_X_TBNUNGAP=1` tblastn (speed; in the strict set from the pull request that added it, 2026-10-24;
  `=0` turns it off) the two-hit ungapped extension of the word finder (`XTwoHit::pairs`, every candidate of the
  unit path) takes BPUNGAP's walks (`blastp/x_ungapped_fast.rs`: one signed byte per residue pair from
  the 32 x 32 BLOSUM62 table, the bounds from the slice lengths as the reference computes them, so a chunk that
  ends inside a frame stops the walks where it stops the reference's) instead of the matrix-generic
  `extend_two_hit`; an extension with an X-drop outside 1..=127, a word longer than the table takes or a
  residue code >= 32 runs the reference (`tblastn/search_init.rs`,
  `x_tbn_ungap`). Every word finder of a matrix takes the walks: BLOSUM62 (tblastn's default) its own table,
  another `-matrix` the walks with that matrix's table (`x_ungapped_fast::matrix_table`, `two_hit_of`; since
  #823, 2026-11-05; before it another `-matrix` kept the reference). Until #2071 the switch was
  conditional, with an `x_reach!` that recorded the side each word finder took when it was made; every matrix
  of `ScoringMatrix::ALL` has a byte table (unit test `every_matrix_takes_the_byte_table_walks`; a `-matrix`
  that NCBI reads from a file is refused before the search), so the mark went and the class is `always` (line SPD-TBN,
  the fold of the conditional switches, release DECISIONS 131). Found by the gate-gap audit (2026-10-19,
  `blastx_shared.md`: tblastn had no counterpart of BPUNGAP); ungapped extension was 13 % of the cycles of a
  short `-subject` search (50 AP027133 proteins x MG1655, local perf). Measured on the workstation (node 0 CPUs
  20-23, HT siblings idle, cores warmed 3 s, one warm-up round + 3 rounds, arm order rotating, medians of the
  per-round ratios against the dev binary before the switch, a806eaa5; reports and max RSS identical; other
  lines' gates on node 0 meanwhile, load 31-54): AP027131 proteins x MG1655 (`-subject`) 1 thread cycles x0.968
  (4.56 -> 4.43 s), 4 threads x0.971; HsG_p1 (`-db`) 1 thread x0.974 (14.30 -> 13.90 s); FlyG_b1 (`-db`)
  1 thread x0.964 (17.05 -> 16.58 s), 4 threads x0.964. Instructions x0.952-0.977. With `=0`: cycles
  x0.994-0.999 and instructions x1.004-1.009 of the dev binary.
  WebAssembly (serial WASI command, one Node process per case, CPU 20, 3 rounds, against `=0`): x0.981
  (AP027131 x MG1655, 5.56 -> 5.42 s) and x0.996 (FlyG_b1, 20.46 -> 20.39 s), linear memory equal.
- `LOSAT_X_TBNREDOLPT=1` tblastn (speed; in the strict set from the pull request that added it, 2026-10-25;
  `=0` turns it off; `tblastn/stage_d_pipeline.rs` `x_redo_lpt`, `x_redo_lpt_order`): the composition-based redo
  (`-comp_based_stats 2`, the default) of a chunk of matches on the search pool runs in one `rayon::scope` of
  `min(threads, matches to redo)` tasks instead of a `par_iter` over the chunk: each task holds one of the
  per-thread redo states and takes the chunk's matches one at a time from one counter, those with the most HSPs in
  their preliminary list first (equal counts in list order), and puts each result in the match's slot; the
  results are then applied in list order as before (early termination tested again, heap insertion). The
  `par_iter` had no `with_max_len(1)`, so rayon cut each chunk (32 matches per thread) into runs of adjacent
  matches, and the list is in query order: on the human genome the 24 chromosome matches of one protein
  (30,000-95,000 HSPs each) sat in one run and one thread redid them one after another while the other
  threads waited (B11f probe, HsG_b4 at 8 threads: 618 s of the redo's 1,087 s were waits). A match's result is
  a function of its own preliminary list and a redo state carries no value from one match to the next, so the
  reports are the same (unit tests `the_redo_lpt_order_takes_the_wanted_matches_largest_first`,
  `the_redo_lpt_scope_returns_the_par_iter_results_by_index`, `a_panicking_redo_match_propagates_and_the_pool_stays_usable`;
  `tests/tblastn_redo_lpt.rs`). NCBI runs the same matches in one `omp for schedule(static)` (`blast_kappa.c`
  3448-3451), whose fixed shares have the same problem. Conditional, with the rule of `parallel_redo`
  (`stage_d_pipeline.rs`): the redo of a query batch runs on the pool when the pool has two or more threads, the
  batch has two or more matches and it is not the Smith-Waterman redo of e-value mode (`-use_sw_tback` without sum
  statistics, `MatchRedo::reads_heaps`), whose matches read the heaps and are redone in stream order on the calling
  thread at any thread count, as NCBI's `-num_threads 1` redoes them (`x_reach!` once per query batch at that
  choice). One thread (also each query batch searched side by side with others, on one thread), one match or the
  Smith-Waterman redo of e-value mode keeps the in-order loop on the calling thread, the reference side. #2083
  folded the switch's own chunk rule (two or more matches to redo in a chunk): every chunk of the redo on the pool
  takes this form, also one with no match or one match to redo (no task or one task, as the `par_iter` had). The
  one-thread form was measured and kept out: a probe that ran the chunked redo at every thread count and match
  count (exp/spd-s3-tbn-redo-probe f6f6ca2783; only the Smith-Waterman redo of e-value mode stayed in order), p4ab
  of the probe against 0097b8072b (#2083 at fix round 1), instructions of medians of 9 rounds (3 for
  `dmel_b4.faa`): x1.001563 (the `n4_sq` fixture database with its own queries, one thread), x1.000075 (543
  AP027133 proteins x AP027131 `-subject`, one thread), x1.000679 (the 543 proteins x `n4_sq`, one thread),
  x1.001009 (the same at 8 threads), x1.000026 (`dmel_b4.faa` x zebrafish cDNAs, one thread; peak RSS +3 MiB
  against a band of 2 MiB); only the 543 proteins x AP027131 at 8 threads was within the spread: a task on the
  calling thread still pays the chunk's workers, order and result vector. `tests/tblastn_redo_lpt.rs`
  checks the sides (`LOSAT_X_REACH`) at 1, 2, 4 and 17 threads. Until 2026-10-27 a pool of more than 16
  threads kept the `par_iter` too (the last part of this entry). Measured 2026-10-25 on the workstation (2x Xeon
  Gold 6338, cores warmed 3 s before each run, pairs alternating in order, `perf stat` walls; the first commit of
  the pull request that added it against its base 313fd4e7; every output of a case the same bytes in both arms),
  proteins against the human genome (`-db hsap_dna -evalue 1e-5 -max_target_seqs 5`): the 122 proteins of four
  query batches (HsG_b4) at 8 threads 1,879.9 -> 1,218.7 s (x0.648, one pair, node 0 cores 24-31 with their
  siblings idle, load 9-50, output sha 7f761059 as before); the first batch alone (35 proteins, 396 matches) at 8
  threads 586.6 -> 349.3 s (x0.630, 3 pairs, same cores), at 16 threads 397.2 -> 284.0 s (x0.715, 3 pairs, node 1).
  At 32 threads (node 1) the batch took 271.5 -> 280.2 s (x1.035; pairs x1.038, x1.035, x0.985), hence a limit of
  16 threads (`X_REDO_LPT_MAX_THREADS`): a probe of the items (one line per match) showed the chunk's time is its
  longest match's (66,169 HSPs, 97-121 s) in both arms at 16 and 32 threads; at 16 the `par_iter` gave one thread
  a run of adjacent heavy matches (redo 226 s against 112 s), at 32 its runs are short and it started the longest
  match within 1-8 s, while running the 32 heaviest matches at once raised the redo's work by 5 %. Matches with few
  HSPs (node 1, 8 pairs at 8 / 16 threads): 16 proteins x E. coli x1.007 / x1.000, fly proteins x 5,000 16S x0.998
  / x1.014, the same against 2,500 + 5,000 16S around fly chromosome arm 2L (`-subject`) x0.981 / x0.980, against
  the fly genome x0.987 / x0.994, one protein against the zebrafish genome x1.002 / x1.001. Instructions equal
  those of the base in every case and arm (x1.0000), `=0` included, and at one thread (the same path). Max RSS
  within 2 % of the base (HsG_b4 2,813 -> 2,775 MiB).
  The limit came off in a later pull request (2026-10-27, `perf/tbn-redo-lpt-all`). While the redo still ran loops
  quadratic in a match's HSPs, the heaviest matches set its time at 32 threads in either order: with
  `REDOCONTAINIDX` (the 35 proteins at 32 threads 173.6 s) the switch allowed up to 64 threads still ran x0.991
  (3 pairs). After `TBNREAPIDX` (35.8 s) the B11e probe of v4-B10 session 14 (one line per match and per
  thread, node 1, one run each) found the 32-thread tail in the `par_iter` again: its redo took 14.49 s against
  5.13 s of work per thread (299.5 thread-s idle), one thread redoing six chromosome matches of query context 0 one
  after another, while largest first took 8.05 s, the longest match (context 31 x chromosome 1, 66,169 HSPs), and
  the run 35.86 -> 29.63 s (x0.826) for 1.7 % more user time (763 -> 776 s). Measured for that pull request on the
  workstation (as above; base 3a83c151, its commit 718c2b1f; node 1 whole, 3 pairs unless said; every output of a
  case the same bytes in every arm, the 35 proteins' 52de36f0 as on dev): the 35 proteins at 24 threads (CPUs
  32-55) 53.3 -> 33.2 s (x0.622, 3/3; user 697 -> 705 s), at 32 threads 36.1 -> 29.7 s (x0.823, 3/3; user 773 ->
  780 s; `=0` 36.2 s, one run), at 16 threads 41.6 -> 41.7 s (one pair, the same path, instructions x1.0000), and
  at 64 threads (the 32 cores with their siblings) 29.1 -> 29.9 s (x1.029; pairs x1.031, x0.995, x1.029): with
  every logical CPU busy, the heaviest matches started together share cores with one another. Max RSS 2,707 ->
  3,007 MiB at 24 threads (x1.110), 3,258 -> 3,449 MiB at 32 (x1.070), the same at 16 and 64: the heaviest
  matches are in flight together. Matches with few HSPs at 32 threads (8 pairs): 16 proteins x E. coli x1.003,
  fly proteins x 5,000 16S x1.028 (no hits, 0.09 s), the same around fly 2L (`-subject`) x0.996, against the fly
  genome x0.984, one protein against the zebrafish genome x1.010; instructions x1.0000 (x0.9999). At one thread
  (node 0, one core) 16 proteins x E. coli 81.411 G and fly proteins x the fly genome 127.161 G instructions in
  both arms.
- `LOSAT_X_RPSPAIR=1` rpsblast, rpstblastn and deltablast (its CDD domain search) (speed; in the strict set from the
  pull request that added it, 2026-12-25; `=0` turns it off) the two-hit step of RPS-BLAST's word finder
  (`rps_search/wordfinder.rs` `two_hit_block`, in every finder: the bucket-sliding ring, the full table and the
  multi-pass fallback, on the rows of a whole file or of an alias length `Lc`) extends a pair of hits with
  `x_pair::extend_pair`: the word's three scores are read once, the turning point is chosen from them and the walk to
  the left takes them again instead of reading the rows a second time, then walks two letters a step; the walk to the
  right is `pssm_extend_right`, the one `pssm_extend_two_hit` calls, with NCBI's step past the rows. A pair whose 32-bit
  sums did not hold (`ungapped::Sum::held`; scores of a hand-made `.rps` file, or a raw X-drop of 2^30 or more) is
  extended again by `pssm_extend_two_hit_exact`. `=0` runs `pssm_extend_two_hit`. Class `always` (no `x_reach!`, line
  SPD-RT decision 5); with `LOSAT_X_STATS` (and the `xstats` feature) the line `[X_STATS] RPSPAIR extensions=N` at
  exit counts the extensions it ran (no line with `=0`). PSI-BLAST's and tblastn `-in_pssm`'s two-hit extensions keep
  `pssm_extend_two_hit` (the kernel is RPS-BLAST's word of three letters).
  Tests: unit `extend_pair_matches_the_general_two_hit_extension` (120,000 random draws on three row types),
  `extend_pair_keeps_the_first_strict_maximum_of_the_word`,
  `extend_pair_gives_the_hits_of_the_general_extension`; integration `LOSAT/tests/rps_pair.rs` (reports of the default
  and of `=0` equal, the counter above zero by default). Evidence (#2361; instructions against dev, release builds, one
  thread, the first 40 queries of the long inputs): rpsblast x0.936 to x0.957, rpstblastn x0.925 to x0.995, `=0`
  x1.0000 on every row.
- `LOSAT_X_RPSSEGONCE=1` rpstblastn (speed; in the strict set from the pull request that added it, 2026-12-29; `=0`
  turns it off) the composition-based redo (X-drop and `-use_sw_tback`) runs SEG once for each frame of a query, over
  all profiles and database volumes (`pssm_search/redo1/x_frame_seg.rs` `FrameSeg`, kept by the query batch), and a
  window copies only the letters the redo reads (`window_range`). `=0` runs `frame_range` for each window: a zeroed
  buffer of the length of all translated frames (six; three with `-strand plus|minus`), the whole frame's letters
  and SEG on them, as NCBI does. The near-identical test still decides whether a window is masked. Class `always`
  (no `x_reach!`); with `LOSAT_X_STATS` the line `[X_STATS] RPSSEGONCE seg_runs=N window_copies=M` at exit
  counts the frames SEG ran on and the copies made for windows (one more each time the near-identical test changes
  between a window's alignments; no line with `=0`).
  Tests: unit `a_windows_copy_is_the_frame_ranges_wherever_the_redo_reads`, `seg_finds_the_same_with_o_and_j_as_x`,
  `a_frames_intervals_are_the_union_of_segs`; `tests/rps_seg_once.rs` (default against `=0`, SEG runs of one and of
  three volumes). Evidence (#2488; wall time on CDD, default against `=0` of one release build, the same reports):
  a 1 Mb query at 16 threads 249.8 -> 88.4 s (one run each), a 300 kb query at 16 threads 42.1 -> 29.6 s (two runs
  each), a 5 kb query at one thread 3.45 -> 3.47 s (no change); peak memory 356,084 -> 338,684 KiB for the 1 Mb query,
  the same for the others.
- `LOSAT_X_REDOCONTAINIDX=1` blastp, blastx and tblastn (speed; in the strict set from the pull request that added
  it, 2026-10-25; `=0` turns it off; `core/composition_adjustment/x_align_index.rs` `x_contains`, `x_add_distinct`,
  `x_finish`, used by `redo_alignment.rs` `blast_redo_one_match_with_workspace_queries_and_matrix`): the
  composition-based redo of one match keeps, for each query, the alignments it has redone so far (NCBI's list
  `alignments[query_index]` of `Blast_RedoOneMatch`, newest first) and asks two questions of it for every HSP:
  whether the HSP is contained in an alignment that scores enough more (`s_IsContained`, `redo_alignment.c`
  965-996) and, for every new alignment, whether one with a shared end scores at least as well, else which ones it
  replaces (`s_WithDistinctEnds`, 385-450). NCBI walks the whole list each time, so a match with tens of thousands
  of HSPs costs the square of that: on the human genome the B11g probe (35 proteins of HsG_b4, 8 threads, 396
  matches, 1.35 M HSPs) counted 63 G list nodes visited, 15 ns each (966 thread-s), 99.5 % of them in the 44
  matches with lists of 10,000 or more. With the switch a query's list moves, once it holds 32 alignments
  (`X_INDEX_FROM`), into an `XAlignIndex` of its own: the alignments in slots in the order they were kept plus a
  `BTreeSet` of (frame, match start, slot), and the two questions look only at the alignments whose match start
  lies where an alignment that answers them can start (bounded by the largest and smallest `match_end -
  match_start` added so far; the frames of the same sign, or the same frame, as NCBI tests; `s_IsContained`'s
  candidates nearest start first): the probe's shadow index visited 133,594 candidates in 1.9 thread-s and agreed
  on every call and every final list. The answers do not depend on the order the alignments are met in, the
  removals are the same alignments, and at the end of the match the slots that hold an alignment are linked newest
  first, which is the order of NCBI's list (the new alignment goes to the head, the others keep their order), so
  every value and the report stay the same (unit tests `the_index_answers_as_ncbis_list` (600 random runs of 1,200
  calls on three queries against `is_contained` / `with_distinct_ends`), `coordinates_at_the_ends_of_i32_give_the_same_answers`,
  `a_list_moves_into_the_index_once_it_reaches_the_threshold`; `tests/redo_contain_idx.rs`: one input per program,
  the switch on and off at 1 and 2 threads). Shorter lists stay NCBI's lists, the original functions answer, and the
  vector of indexes is not allocated, so matches with few HSPs (most blastp and blastx matches) cost what they
  did: a first form that wrapped every query's list in a 128-byte set (built, converted and dropped per redo call)
  added 0.27 % to the instructions of blastp WSSV x PajaWSV, about 50,000 redo calls (callgrind: the redo function
  itself, `BTreeSet` drops, `memcpy`, `malloc`); the lists-plus-indexes form is within 0.02 % of the base there,
  with the switch on and off. Conditional: the new side is a match where some query's list reaches 32 alignments
  (`x_reach!`, once per match), the reference side one where none does.
  Measured 2026-10-25 on the workstation (2x Xeon Gold 6338, cores warmed 3 s before each run, pairs alternating
  in order, `perf stat` walls; base 51234c2a; every output of a case the same bytes in every arm; tblastn options
  `-evalue 1e-5 -max_target_seqs 5 -outfmt 6`). Round 1, this pull request's first form ca0688e1 (the same index;
  every query's list wrapped in a 128-byte set): the first batch of HsG_b4 (35 human proteins x `-db hsap_dna`,
  396 matches) at 8 threads 330.8 -> 204.0 s (x0.619, 3 pairs, node 0 cores 8-15 with their siblings idle, load
  9-58; user 2,358 -> 1,477 s, instructions x0.934), at 16 threads 278.4 -> 185.4 s (x0.670, 3 pairs, node 1), at
  32 threads 269.3 -> 173.6 s (x0.650, 3 pairs, node 1); with `TBNREDOLPT` allowed up to 64 threads, 32 threads
  ran x0.991 against this form (3 pairs), so its limit of 16 stayed (it came off after `TBNREAPIDX`: see
  `TBNREDOLPT`). Matches with few HSPs (node 1, 8 pairs at 8 /
  16 threads): 16 proteins x E. coli x0.991 / x1.001, fly proteins x 5,000 16S x1.008 / x1.001, the same around fly
  2L (`-subject`) x0.998 / x1.006, against the fly genome x1.007 / x1.009, one protein against the zebrafish genome
  x1.001 / x0.992, instructions x1.0000 in every case. blastx of 50 kb of fly 2L x fly proteins (`-db`) at 8
  threads x1.000 (8 pairs). Round 2, the head 87dbbb02 (node 0 cores 16-23, load 30-89 while another gate ran):
  the 35 proteins at 8 threads 359.7 -> 209.4 s (x0.587, 3 pairs); blastp WSSV x PajaWSV at 1 thread x0.997
  (8 pairs), instructions x1.0001 (`=0` x1.0000; the first form +0.27 %); the blastx case x0.990 (8 pairs),
  instructions x1.0000; at 1 thread 16 proteins x E. coli and fly proteins x fly genome 81.420 G / 127.235 G
  instructions in all three arms (base, default, `=0`). Max RSS within 3 % of the base everywhere.
- SWINC (graduated 2027-01-01; no variable, no previous path): with `-use_sw_tback`, a window of more than one HSP
  records its Smith-Waterman scans, and each scan after the first computes only the tiles that the new forbidden
  ranges can change (`core/composition_adjustment/smith_waterman.rs` `smith_waterman_score_only_recorded`,
  `ScanRecord`); a window of one HSP keeps the scan of every row. `[X_STATS] SWINC scans=N cells=C full_cells=F`
  (`LOSAT_X_STATS`, build with the `xstats` feature) counts the scans, the cells computed and those of a scan of
  every row.
- `LOSAT_X_TBNKEEPFEW=1` tblastn (memory; in the strict set from the pull request that added it,
  2026-10-19, with `TBNFRAMEREUSE` (graduated 2026-10-27); `=0` turns it off; `tblastn/search_seed.rs`
  `XSubjectSide::kept_within_threads`, `tblastn/stage_d_pipeline.rs` `x_searched_side_by_side`): a
  search of four or more query batches that searches its batches one after another
  keeps the subjects' six-frame translations (the plans) only when they hold no more than its
  threads could have in flight, the thread count times the plan of the longest subject. One genome
  or a few chromosomes are kept; many subjects are translated again for each batch and dropped
  after the subject, as NCBI does (`blast_engine.c:627-631`). A search that searches batches side
  by side (at most 24 Mb of subjects, or fewer than two subjects per thread) or on pools
  of their own (`TBNOWNPOOLS`) keeps them as before: batches searched at the same time share them,
  and the batches after the first ones read them (5,000 fly cDNAs, 7 batches at 4 threads:
  4 side by side, then 3 one after another, took 1.004 of the time without them, 8 pairs). The
  layout of the batches does not change. Measured with `TBNFRAMEREUSE` (then a switch), the default against
  `TBNKEEPFEW=0 TBNFRAMEREUSE=0` (the default before, same binary; workstation, 2026-10-20, node 1,
  physical cores, booked cores warmed 3 s, arm order reversed every round, medians of 4-8 pairs;
  the fly proteins of `dmel_b4.faa`, five batches, `-evalue 1e-5 -max_target_seqs 5`): 57,775
  zebrafish cDNAs (122 Mb, `-db`) x1.001 at 1 thread (0.986-1.034), x0.989 at 8, `-subject` x0.990
  at 8; 28,036 16S records (40.6 Mb, `-db`) x0.985 at 8; 7 batches (`dmel_b7.faa`) against 5,000
  fly cDNAs (14.3 Mb) x1.000 at 2, x0.996 at 4 (both side by side, kept) and x0.998 at 8 (one
  after another); every report the same. Peak anonymous memory (RssAnon, one run each, node 0):
  the zebrafish cDNAs `-db` 361 -> 52 MiB at 1 thread and 390 -> 83 at 8 (NCBI BLAST+ 2.17.0 16
  and 28; the rest is the stored database), `-subject` at 8 417 -> 108 MiB (NCBI `-subject` holds
  every subject, about 800), the 16S set 134 -> 19 and 152 -> 38 MiB (NCBI 9 and 11), the 5,000
  cDNAs at 8 threads 70 -> 37 MiB (NCBI 16). Before (dev 23db0a4f, `TBNSSIDE=0` (a variable that graduated 2026-10-22) against the
  default, 38 pairs): x0.980-0.994 at 4, 8 and 16 threads on the two large sets, no pair slower.
- `LOSAT_X_TBNPLANCUT` (removed by #2083: merged into `LOSAT_X_TBNLOOPFREE`, whose `=0` now also keeps the block
  past the chunk; a run ignores the variable. Before: tblastn, memory; in the strict set from the pull request that
  added it, 2026-11-01; `=0` turned it off; `common/x_db_stream.rs` `x_plan_chunk`, `XDbStream::with_block`; `tblastn/x_oid_flow.rs` `search_chunk`):
  a thread that searches a chunk of subjects of a `-db` stream lets its block of 256 KiB of the sequence file go when
  the chunk is searched. A chunk holds the file's bytes / (16 x the threads), about 40 KiB at 48 threads on a 30 MB
  sequence file, and a thread's next chunk is about a sixteenth of the file further on: past 4 MiB of file it is
  outside the block. The last block stayed in the thread's heap through the redo (48 threads: 11 MiB live at the peak;
  in the recorder the block raised the heaps' summed high water by 21 MiB). Until the stream's blocks became a grid
  shared by the threads (`x_block_grid`, 2026-11-02), each thread read its own block from the sequence it asked for,
  and this switch also cut that block at the chunk's end (the measurements below). With the grid the threads of the
  neighbouring chunks, searched at the same time, take the rest of a block from the shared table without a read, and a
  block cut at a chunk's end would be the thread's own read again, so the block is the grid's whole block.
  The sequences are the same bytes wherever the block ends, so no report changes; outside a chunk (one thread, one
  subject) nothing changes. Unit test `a_block_goes_with_the_chunk_of_its_thread`;
  `tests/tblastn_db_stream.rs` `buffers_freed_at_the_end_of_a_threads_loop_give_the_same_reports` (before #2083
  `a_block_that_goes_with_its_chunk_gives_the_same_reports`, merged into it).
  Reach before #2083: `-db` with 2+ threads and several subjects, the block reads of a chunk.
  Measured 2026-11-02 on the workstation (2x Xeon Gold 6338; base dev 71837aa5; every output of a case the same
  bytes in every arm). Peak memory (max of `/usr/bin/time` %M and a 2 ms VmHWM sample, node 0, untimed, at most 16
  CPUs for every run, medians of the pairs in rotating order, NCBI BLAST+ 2.17.0 in the same rounds): `dmel_b4.faa` x
  zebrafish cDNAs (30 MB sequence file, `-db`, `-evalue 1e-5 -max_target_seqs 5`) at 4 / 8 / 16 / 32 / 40 / 48 threads
  31 / 38 / 54 / 81 / 93 / 108 -> 30 / 37 / 51 / 75 / 84 / 96 MiB (x0.974 / x0.953 / x0.962 / x0.921 / x0.903 / x0.891,
  16 rounds, lower in 12, 15, 15, 16, 16, 16; NCBI 120 to 151); at 2 threads x1.019 (7 lower), repeated x0.984 (8 lower;
  the same binary spans 24 to 31 MiB); a 2 MB cut of those cDNAs at 16 / 48 x0.885 / x0.815 (8 rounds, 59 MiB at 48, NCBI
  109), 81 KB of `abr_genes` at 16 x0.949; no change where no block is read: AP027131 x AP027133 `-db` at 48 x0.996,
  `-subject` at 16 / 48 x0.997 / x0.995, C. elegans genome `-db` at 16 x1.000. `=0` in the same binary x0.988-1.013 of
  the base. At one thread x0.99997 of the instructions (`dmel_b4.faa`) and x1.00002 (AP027131); BLASTP x0.99998, BLASTX
  and TBLASTX x1.00000; at 81 KB, where each chunk now reads for itself, x1.00085 / x1.00134 at 8 / 32 threads.
  Time (node 1, cores warmed 3 s before each run, arms alternating in order; the PR's binary against the base, 12
  rounds; one thread on one idle core of node 0): `dmel_b4.faa` at 1 / 8 / 16 / 32 x0.9980 / x0.9979 / x0.9993 / x0.9957
  (5 of 8, 10, 8, 9 faster); the 2 MB cut at 8 / 16 / 32 x0.9913 / x0.9955 / x0.9754; `abr_genes` at 8 / 32 x0.9999 /
  x0.9941; AP027131 `-subject`, which does not run this code, at 1 / 16 / 32 x0.9994 / x1.0007 / x1.0072 (`=0` x0.9983 /
  x0.9979 / x1.0115; cycles x0.9986 / x0.9983 / x1.0004).
- `LOSAT_X_TBNLOOPFREE=1` tblastn (memory; in the strict set from the pull request that added it, 2026-11-02; `=0`
  turns it off; `tblastn/x_oid_flow.rs` `x_loop_free`, called where `XOidFlow::work` returns and after the owner's
  reduction in `stage_d_pipeline.rs`): where the subject flow runs (2+ threads and several subjects: `-db`, or
  `-subject` with several subjects), a thread whose loop over the chunks of subjects ends frees the buffers it kept from
  one subject to the next: the unit path's diagonal table, offset pairs, initial hits and gapped alignment scratch
  (`search_gapped.rs` `XUnitBuffers`), the buffers kept for the next plan (`x_subject_translate.rs`) and the letter
  buffer (`x_subject_store.rs`). The thread's block of a `-db` stream's sequence file goes with each chunk of the
  flow under this switch too (`XOidFlow::search_chunk`, `x_db_stream::x_plan_chunk`; the variable
  `LOSAT_X_TBNPLANCUT`, merged here by #2083). Kept, they stayed in the thread's heap through the
  query batch's redo (or traceback), under its blocks, until the next batch's loop made use of them again (48 threads
  on `dmel_b4.faa` x zebrafish cDNAs: 17 MiB live at the redo's peak). NCBI's search thread frees its word-finder state
  when its loop over the subjects ends and its caller the gapped alignment memory (`blast_engine.c`
  `s_BlastCoreAuxStructFree`, `BLAST_GapAlignStructFree`). A thread that searches a subject afterwards makes new ones,
  as for its first subject and as every unit on the pool does: a new diagonal table's entries all lie beyond the
  two-hit window, as a kept table's do after NCBI's offset step, so no reported value changes. The presence bytes
  (`x_scan_byte.rs`, 32 KiB a thread) stay: the chunks of a split query batch are searched in flows of their own with
  the same table, and building them again in each flow cost more than they hold (`dmel_b4.faa` x 81 KB at 32 threads:
  instructions x1.012 and 1,600 more voluntary context switches, wall about 10 ms of 90). One flow runs per query batch searched on a pool (per query chunk of a split batch), so a thread frees
  and makes its buffers once per batch. Unit tests `a_thread_frees_its_kept_frames_when_its_loop_ends`,
  `the_flow_frees_what_its_loop_kept_and_the_serial_loop_keeps_it` (whole searches: the flow's owner at two threads
  ends with no kept buffer, the serial loop at one thread keeps its buffers);
  `tests/tblastn_db_stream.rs` `buffers_freed_at_the_end_of_a_threads_loop_give_the_same_reports` (query batches
  searched one after another on one pool, side by side, and on their own pools).
  Reach: where the subject flow runs (new) or not (ref), recorded where the flow is chosen. The serial loop (one
  thread, one subject, a query batch searched beside others, builds without threads) keeps its buffers and its
  block: #2083 measured freeing there too and kept this rule. At one thread freeing there took more instructions
  than keeping (the default against `=0` of the same build, 0097b8072b, `perf stat`, medians of 6 rounds on the
  workstation): 543 AP027133 proteins (about 10 query batches) x the `n4_sq` fixture database +92k (x1.00009, spread
  0.8k) and x AP027131 `-subject` +59k (spread 36k), as the next query batch makes the buffers and reads the block
  again, while the one-thread peak memory moved within the noise (p4ab head/dev of those proteins x AP027131 and of
  dmel_b4 x zebrafish cDNAs: -1 to -2 MiB against a band of 1 to 3 MiB): no measured memory gain to pay for.
  Measured 2026-11-02 on the workstation (2x Xeon Gold 6338; base dev d955d8df; every output of a case the same bytes
  in every arm). Peak memory (max of `/usr/bin/time` %M and a 2 ms VmHWM sample, node 0, untimed, at most 16 CPUs for
  every run, medians of the pairs in rotating order, NCBI BLAST+ 2.17.0 in the same rounds): `dmel_b4.faa` x zebrafish
  cDNAs (30 MB sequence file, `-db`, `-evalue 1e-5 -max_target_seqs 5`) at 2 / 4 / 8 / 16 / 32 / 40 / 48 threads
  26.2 / 30.1 / 37.5 / 50.4 / 74.2 / 82.3 / 95.5 -> 25.0 / 27.6 / 34.5 / 46.4 / 66.0 / 71.8 / 83.7 MiB (x0.974 / x0.925 /
  x0.907 / x0.919 / x0.880 / x0.871 / x0.874, 16 rounds, lower in 12 and then 16 of 16; NCBI 126 to 162); a 2 MB cut of
  those cDNAs at 16 / 48 x0.923 / x0.953 (8 rounds), 81 KB of `abr_genes` at 16 x0.988; no flow or no peak in the redo:
  AP027131 x AP027133 `-db` at 48 x0.998, `-subject` at 16 / 48 x1.002 / x0.996 (16 rounds), 30 C. elegans proteins x
  the C. elegans genome `-db` at 16 x1.004 (16 rounds; `=0` in the same binary x1.005, so the two binaries differ, not
  the switch: x0.999 against `=0`, and x0.998 with `MALLOC_MMAP_THRESHOLD_=131072`, which reads the live data). At one
  thread x0.99998 of the instructions (`dmel_b4.faa`) and x1.00000 (AP027131); BLASTP x0.99998, BLASTX and TBLASTX
  x1.00000. Time (node 1, cores warmed 3 s before each run, arms alternating in order; the PR's binary against the
  base, 12 rounds; one thread on one idle core of node 0): `dmel_b4.faa` at 1 / 8 / 16 / 32 x1.0002 / x0.9987 / x0.9966 /
  x1.0002 (cycles x0.9992 / x0.9991 / x0.9980 / x0.9991); the 2 MB cut at 8 / 16 / 32 x0.9968 / x1.0013 / x0.9897;
  `abr_genes` at 8 / 32 x0.9811 / x0.9722 (instructions x1.00001 / x1.00042).
- TBNPAIRCAP (graduated 2027-01-01; no variable, no previous path): the offset-pair array that a tblastn unit's scan
  calls fill holds 32,768 + the longest chain of the lookup table, at most 1024 x the longest chain
  (`tblastn/search_seed.rs` `x_scan_plan`; `X_PAIR_ROOM` gives the measurements behind the size); NCBI's holds 4,096 +
  the longest chain, which the units of `LOSAT_X_TBNSCANRESUME` take. The size only decides where a scan call stops.
- TBNDIAGPACK (graduated 2027-01-01; no variable, no previous path): the diagonal table of tblastn's two-hit word finder
  holds NCBI's four-byte `DiagStruct` where the table's values fit it: every window above the word size and up to 2^28
  (`tblastn/search_init.rs` `XDiagCells`, `x_packs`); other windows, and the subjects whose units run in order on NCBI's
  own table start, keep `(last_hit, flag)` pairs.
- TBNHITSTEP (graduated 2027-01-01; no variable, no previous path): the two-hit loop of tblastn's units (TBNHITBF,
  graduated) takes each hit's too-far and overlap outcomes from one compare, two hits a step
  (`tblastn/x_tbn_hitbf.rs` `x_hits_steps`, `x_hit_step`; exactness argument in its header).
- CHAINRUN (in the set 2026-11-16 to 2027-01-02; no variable any more): the vector copy of the scan on presence bytes
  writes the first 24 pairs of an overflow chain as one run, without reading its hit count, where the overflow array holds
  24 query offsets from the chain's start (`tblastx/x_scan_byte_vector.rs` `write_chain_vector`, `X_CHAIN_RUN`).
  `LOSAT_X_COPYTWO` took its place in the default copy, which writes the chains in a step of their own and never past their
  hits; the copies of `LOSAT_X_COPYTWO=0` and `LOSAT_X_COPYHOLD=0` always write the runs.
  Measured 2026-11-16 on the workstation (2x Xeon Gold 6338, node 1, one core, `-num_threads 1`, against dev 275442da2
  built in a tree path of the same length, 4 timed rounds after a warm-up, arms alternating; every output the same bytes;
  `tool-speed-20261115/results/c1/ab_crun.tsv`): BUSCO scer x0.856 (78.63 -> 67.31 s, max RSS x0.972), BUSCO test
  x0.933, Kaptive protein exact / fragmented x0.886 / x0.890 (max RSS x0.985 / x1.015), Unicycler x0.875, 40 BUSCO
  proteins x yeast x0.859; one protein x the human genome (99.9 % of 1.23 G candidates of up to 3 hits) x0.999
  (0.993-1.020), one BUSCO protein x yeast, nf-core and Galaxy tblastn rows x1.000. None of the six BLASTX rows of the
  downstream-tool set takes the direct loop (`LOSAT_X_REACH`: no `LOSAT_X_BXSCANBYTE` side), so they are unchanged.
- `LOSAT_X_COPYHOLD=1` tblastn, tblastx, blastx (speed; in the strict set from the pull request that added it, 2026-12-25;
  `=0` turns it off; `tblastx/x_scan_byte.rs` `XOff`, `XCand`, `XScanHeldOf`, `XScanHeldRef`, `x_list_offsets`,
  `tblastx/x_scan_byte_vector.rs` `copy_block_hold`, `write_cell_hold`, `at_s`): with the vector forms of the scan on
  presence bytes (`LOSAT_X_TBNSCANBYTE`'s units, `LOSAT_X_TBXSCANBYTE`'s
  tables, BLASTX's direct loop under `LOSAT_X_BXSCANBYTE`) a block's candidate list holds the words' subject offsets
  (`u32`) instead of their positions in the block (`u16`), in both list forms (`LOSAT_X_LISTSTEP` and `=0`), and the
  copy stage holds its pointers through the whole block: the next candidate's entry and the next pair, with the end of
  the list and the end of the offset array set once. NCBI's two tests become pointer differences of the same values
  (the room for three hits per candidate left, and a cell's `numhits > array_size - totalhits`), and the total is made
  from the pair pointer only where the copy returns; a cell of up to 3 hits broadcasts its subject offset from the list
  entry and reads its index through the index array moved back by the block's first offset. Cause removed: the copy on
  counts makes the pair's address from the total and the subject offset from the block's first offset for every
  candidate, and computes the room again after each chain (a form that ran the small cells on pointers but turned them
  back into counts at each chain cost 15 instructions a chain: 40 BUSCO proteins x yeast cycles +2.8 %, probe
  a8727e2f69). The candidates, their order, the pairs and the `s_range` of every call, the word where a full offset
  array stops a call and the resumption of its block are those of `=0` (unit tests
  `x_scan_byte_equals_ncbi_scan_on_random_subjects`, `the_copy_stage_equals_ncbis_statements_at_every_exit`,
  `the_last_overflow_chain_is_copied_exactly`, `list_forms_equal_the_presence_bytes_at_every_density`, each with both
  list entries in one build; `tests/scan_byte_copy_hold.rs`: tblastn, tblastx and blastx reports of `=0` at one and two
  threads; `tests/tblastn_scan_byte.rs` `the_held_copy_changes_no_report`, and `holds=` in the `[X_STATS]
  TBNSCANBYTE` line counts the scan calls that took it). The plain loops
  keep the positions and the copy on counts. The list entry is chosen where a held block is made (once per tblastn
  unit while `LOSAT_X_TBNSCANRESUME` is on, the default; once per call of `x_scan_one_range_byte` otherwise), and
  the block is made in place as a variable of its entry's type, so no block is moved or copied. Where: the vector
  forms (platform).
  Measured 2026-12-25 on the workstation (node 1, one core, a warm-up and 5 rounds, arms rotated; line SPD-TBN probe
  `exp/spd-tbn-c2probe` 2fe72f2b18, build-time arms, against the copy on counts of the same tree; every output the same
  bytes, max RSS unchanged): one protein x the human genome (`-db`) cycles -3.85 % (wall -3.65 %, instructions
  -4.10 %), 40 BUSCO proteins x yeast -0.46 %, ViPTree's TBLASTX of 40 Autographivirales genomes (`-db`) +0.10 %,
  TBLASTX AP027131 x AP027133 (gencode 4, `-subject`) +0.14 %, BLASTX of a 50 kb genomic query x dmel proteins +0.22 %
  (the last three within the spread of a second copy of the arm before, 0.36-0.50 % a round).
- `LOSAT_X_COPYTWO=1` tblastn, tblastx, blastx (speed; in the strict set from the pull request that added it, 2027-01-02;
  `=0` turns it off; `tblastx/x_scan_byte_vector.rs` `copy_two`, `X_CHAIN_FIXED`): the vector copy of the scan on presence
  bytes, where its list holds subject offsets (`LOSAT_X_COPYHOLD`; `LOSAT_X_TBNSCANBYTE`'s units, `LOSAT_X_TBXSCANBYTE`'s
  tables, BLASTX's direct loop under `LOSAT_X_BXSCANBYTE`), copies a block's hits in two steps. Cause removed: the copy
  before branches for every candidate word on whether the cell's hits are its own entries (up to 3) or a chain of the
  overflow array, which is hard to predict for a table that has both, as the tables of a few proteins or more have, and
  again on the chain's end. Now the cells up to a block's first chain are copied as before; from there the four integers of
  every candidate's cell (its entries and its hit count) are written as four pairs and the places of the chains are listed,
  and then the listed chains are written in those places, with the cursor and the count read back from the pairs of the
  first step: 16 hits without a branch on the count (the last four of a shorter chain more than once), the rest four at a
  time. From the first chain on every candidate takes NCBI's test of the offset array's room. Nothing is written past a chain's hits. A table whose candidates are nearly all cells of up to 3 hits, one
  protein's, stays in the loop it had. The pairs and the `s_range` of every call are NCBI's (unit tests
  `the_copy_stage_equals_ncbis_statements_at_every_exit`, `x_scan_byte_equals_ncbi_scan_on_random_subjects`,
  `the_last_overflow_chain_is_copied_exactly`; `tests/scan_byte_copy_hold.rs`: tblastn, tblastx and blastx reports of `=0`
  at one and two threads; `tests/tblastn_scan_byte.rs` `the_two_step_copy_changes_no_report`, and `twos=` in the `[X_STATS]
  TBNSCANBYTE` line counts the scan calls that took it). Where: the vector forms (platform); no rule on size or threads.
  Measured 2027-01-02, one thread, GitHub's runners (arm64: Neoverse N2 and V3; x86-64: AMD EPYC 7763 and 9V74, Intel Xeon
  6973P-C, 6975P-C and 8573C; V3 for the searches of one and of 40 proteins only), paired rounds against dev edff333742,
  every output the same bytes, wall time: proteins against the fly genome, tblastn `-db`: 4 x0.96 on arm64 and x0.90 to 0.92 on x86-64, 16 x0.85 to 0.86 and x0.81 to 0.82,
  64 x0.95 and x0.94 to 0.95, one x1.00 and x0.99 to 1.00; 40 proteins against E. coli EDL933 x0.98 and x0.97 to 0.99, one
  x0.99 to 1.00 on both. blastx against a protein database: 1,500 bases x0.91 and x0.83 to 0.85; five such queries x0.98 and
  x1.00, 10,000 bases x0.99 and x1.00, 50,000 bases x0.99 and x1.00; 300 bases x1.01 on Neoverse N2 (65 ms), x0.98 on
  x86-64 with `=0` too. On N2 the searches of tblastn and blastx take 1.7 to 4.3 % more instructions, one protein's 0.1 to
  0.2 % fewer. tblastx on x86-64 (arm64 keeps NCBI's loop): AP027131 x AP027133 and 50,000 bases
  against EDL933 x0.98 to 0.99. Max RSS x0.992 to 1.013. On arm64 it is 128 KB
  higher in most tblastn and blastx searches, with `=0` too (40 proteins: 128 KB less in one run; 256 KB more in two
  others, there with 188 KB more `RssAnon`). With the switch on the rise is pages of the program and its libraries, the only
  files mapped. At the peak, on Neoverse V3, `RssAnon` is the same as dev's
  and `RssFile` 128 KB higher with one and with 40 proteins against EDL933 and 64 KB with blastx's 300 and 1,500 bases
  (GitHub run 53229009851, both values of one read of `/proc/<pid>/status`, medians of 25 rounds; max RSS moves in steps of
  128 KB there). On x86-64 tblastn's medians are 0.04 to 0.5 MB higher in 17 of 18 cases, in rounds that lie 2 MB apart in
  every arm; blastx's are not.
- `LOSAT_X_LISTSTEP=1` tblastn, tblastx, blastx (speed; in the strict set from the pull request that added it, 2026-11-23;
  `=0` turns it off; `tblastx/x_scan_byte_vector.rs` `list_mask`, `X_MASK_POS`, `opaque_entry`, `opaque_bits`,
  `X_LIST_STEP`; `x_scan_byte_lanes.rs` `put_lanes16`, `bits_set`): the vector candidate stage of the scan on presence
  bytes (`LOSAT_X_TBNSCANBYTE`'s units,
  `LOSAT_X_TBXSCANBYTE`'s tables, BLASTX's direct loop under `LOSAT_X_BXSCANBYTE`) lists a block's candidate words eight
  at a time by masks: the eight presence bytes of a step are read and summed into the step's mask (bit `j` = word `j`),
  the positions of the mask's set bits are read from a table of 256 rows (2 KiB), the step's eight entries are written
  at once at the entry pointer (subject offsets, the default: one 32-byte store with AVX2, two of 16 bytes elsewhere;
  positions, with `LOSAT_X_COPYHOLD=0`: one 16-byte store), and the pointer moves on by the mask's population count
  (POPCNT, `i32.popcnt` on wasm32; on aarch64 a load from a table of 256 bytes); the words after the last whole step one by one. The entries past a step's set bits are written too, inside the block's list, and
  are overwritten by the next steps or lie past the block's count, which bounds every read. On x86-64 the vector forms
  ask for AVX2 and POPCNT (every CPU with AVX2 has POPCNT; one without it takes the forms of a CPU without AVX2); the plain
  loops list as before (`list`), and `=0` takes `list` with the vector forms too. Cause removed: `list` writes each
  word's position at the entry pointer and moves the pointer on by the word's presence byte, so every word costs a presence load, a store and a pointer add that the next store's address
  waits for. In the mask form, per eight words the eight presence loads stay (summed into the mask by adds off the
  pointer's chain), and one table load, that store, one count and one pointer add replace eight stores and eight
  dependent pointer adds, at any density of candidates. The candidates and their order are those of `list` (unit tests
  `list_forms_equal_the_presence_bytes_at_every_density`: every density from none to every word, blocks of 1-7 words,
  tails of 1-7 words, every mask; `mask_positions_are_the_set_bits_of_every_mask`;
  `indexes_and_presence_equal_the_rolled_index_and_pv` and `x_scan_byte_equals_ncbi_scan_on_random_subjects` with both
  forms against NCBI's scan; `tests/tblastn_scan_byte.rs` `the_list_masks_change_no_report`: the report of `=0`
  at one and four threads, and `steps=` in the `[X_STATS] TBNSCANBYTE` line counts the scan calls that listed by
  masks; `tests/blastx_scan_byte.rs`: the direct loop with `=0` gives the same reports). Where: the vector candidate
  stage (platform).
  History. 2026-11-23, the first form (`list_steps`): a step's eight presence bytes read first, then each word's
  position written at the entry pointer and the pointer moved on by its byte, passed through an empty `asm!` (no
  instruction) so that every store kept the pointer alone as its address (unrolled, LLVM folds the pointer adds into
  the next stores' addresses, which the workstation's Ice Lake cores issue as two µops instead of one; one protein x
  the human genome, line FX s2: a four-word count form ran 5.75 instructions per word instead of 7 but issued 7.55 µops
  per word instead of 6.97 and took x1.075 of the stage's cycles; its stores still used the store address ports, 1.10
  against 1.08 µops per word).
  Measured 2026-11-23 on the workstation (2x Xeon Gold 6338, node 1, one core, `-num_threads 1`, against dev f06115840
  built in a tree path of the same length, a warm-up and 5 rounds, arm order rotated; every output the same bytes;
  `v4-FX/results/s2/s2h_*`): one protein x the human genome (`-db`) cycles x0.957 (37.31 -> 35.71 G, 12.13 -> 11.62 s,
  instructions x0.925, max RSS x1.000; `=0` x1.004); 40 BUSCO proteins x yeast x0.997 (wall x1.000); TBLASTX AP027131 x
  AP027133 (gencode 4) x1.000; BLASTX of 5 cDNAs and of a 50 kb genomic query x dmel proteins x1.000 and x1.004 with the
  instructions of dev (neither takes the AVX2 candidate stage; the same binary with `=0` x1.001 and x1.001, so the 0.4 %
  is the spread of the rounds, not the stage).
  2026-12-24, the mask form above replaced `list_steps` (line SPD-TBN probe 1, branch `exp/spd-tbn-probe1` a8727e2f69,
  form K): on the workstation (node 1, one core, a warm-up and 5 rounds, arms rotated, medians against a dev build;
  every output the same bytes; max RSS unchanged) one protein x the human genome (`-db`) cycles x0.967 (instructions
  x0.944), 40 BUSCO proteins x yeast x1.002 (instructions x0.997; the arm with dev's instructions x1.005, the spread of
  the code's placement), TBLASTX AP027131 x AP027133 (gencode 4, `-subject`) x0.999, ViPTree's TBLASTX of 40
  Autographivirales genomes (`-db`) about x0.995, BLASTX of a 50 kb genomic query x dmel proteins x1.003 with the
  instructions of dev (the stage not reached).
- `LOSAT_X_TBNSCANRESUME=1` tblastn (memory; in the strict set from the pull request that added it, 2026-10-29;
  `=0` turns it off; `tblastx/x_scan_byte.rs` `XScanHeldOf`, `x_scan_one_range_held`, `tblastn/search_seed.rs`
  `x_scan_unit`, `OFFSET_ARRAY_SIZE`): a unit scanned on presence bytes (`LOSAT_X_TBNSCANBYTE`) keeps the block of
  words where a scan call stops on a full offset array (the block's indexes and candidates and the candidate that did
  not fit), and the next call of the same range copies on from that candidate instead of making the block's
  candidates again; the offset array of such a unit then holds NCBI's 4,096 + the longest chain
  (`lookup_wrap.c:264-266` `GetOffsetArraySize`) instead of 32,768 + it (TBNPAIRCAP, graduated; never more than the
  plan's size): 33 KiB instead of 257 KiB per running unit for the fly proteins of `dmel_b4.faa` (longest chain 108).
  A stop then costs one call of the scan and of the two-hit loop, not a block of up to 256 words made again (which
  took 1.0041 of the instructions at this size, `X_PAIR_ROOM` in `tblastn/search_seed.rs`). The pairs and the
  `s_range` of every call are NCBI's at any size (unit tests `x_scan_byte_equals_ncbi_scan_on_random_subjects` and
  `the_last_overflow_chain_is_copied_exactly`, both with and without the kept block; the first counts that the call
  after every stop finds its block kept for it; `tests/tblastn_scan_byte.rs` `the_offset_array_size_changes_only_the_scan_calls`: the same
  report at one and four threads with the switch and `=0`). The units of the branch-free scan
  (`tblastx/x_aascan_bf.rs`: tables that are not sparse without the vector forms) keep TBNPAIRCAP's size.
  Where:
  the units that take TBNSCANBYTE's scan (platform).
  Measured 2026-10-29 on the workstation (2x Xeon Gold 6338; base dev d6208db9; every output of a case the same bytes
  in every arm). Peak memory (max of `/usr/bin/time` %M and a 2 ms VmHWM sample, node 0, untimed, at most 16 CPUs for
  every run, medians of 8 rounds in rotating order, NCBI BLAST+ 2.17.0 in the same rounds): the 595 proteins of
  AP027131 x AP027133 (`-db_gencode 4`) `-subject` at 1 / 16 / 32 / 40 / 48 threads 19 / 55 / 72 / 80 / 88 -> 18 / 53
  / 69 / 76 / 84 MiB (NCBI `-subject` runs one thread: 81), `-db` at 48 101 -> 94 (NCBI 115); `dmel_b4.faa` x
  zebrafish cDNAs (`-db`, `-evalue 1e-5 -max_target_seqs 5`) at 16 / 32 / 40 / 48 66 / 101 / 116 / 133 -> 62 / 90 /
  102 / 117 (NCBI 137 / 149 / 156 / 162); lower in 79 of the 80 pairs; `=0` in the same binary x0.990-1.008 of the
  base. The `dmel_b4.faa` case takes 3.08 M scan calls instead of 1.40 M (1.39 M units): at one thread x1.0019 of the
  instructions (about 380 per extra stop, the calls of the scan and of the two-hit loop), AP027131 `-subject` x1.0003;
  blastx (`BXSCANBYTE`, AP027131 x AP027133 proteins and 800 fly cDNAs x yeast proteins `-subject`) x1.00000. Time
  (node 1, cores warmed 3 s before each run, arms alternating in order, `perf stat`; the PR's binary against the base,
  and `=0` in the PR's binary): `dmel_b4.faa` at 1 / 8 / 16 / 32 threads x0.9962 / x0.9974 / x0.9958 / x0.9991 (7 of
  8, 11, 11 and 7 of 12 faster), `=0` x0.9919 / x0.9915 / x0.9920 / x0.9910; AP027131 `-subject` at 1 / 16 / 32
  x0.9986 / x1.0014 / x0.9985 (10, 4, 6 of 12 faster), `=0` x0.9974 / x0.9972 / x0.9999. Against `=0` in the same
  binary the switch costs x1.004-1.008 on `dmel_b4.faa` (the extra stops), which the binary's layout hides against
  the base.
- `LOSAT_X_TBNLUTLEAN=1` tblastn (memory; in the strict set from the pull request that added it, 2026-10-30;
  `=0` turns it off; `tblastx/lookup/x_lut_direct.rs` `x_build_lean`, `tblastx/lookup/backbone.rs`
  `x_lookup_table_for_profile`): a query batch's lookup table is built with the passes of the in-place builder of
  BLASTX, BLASTP and TBLASTX (`x_build_direct`: count, layout, fill, no chains) with every temporary freed by the
  build: the exact backbone as a counting sort of the query's words, the neighbour lists of its words made once into
  one vector (no memo kept by the thread), and the per-cell counts reused as the fill cursors. The table's backbone
  and overflow are mapped (on 64-bit glibc a capacity above its mmap ceiling, `utils/x_mapped.rs`
  `x_unthresholded_capacity`; only the pages written are resident; elsewhere the capacity `Vec` gives), so that a
  batch's table goes back when its search ends.
  The chain builder kept the exact and thin backbones' cells (446 KiB each), their chains' slabs (about 1.4 MiB) and
  the counts next to the new table, 3.4 MiB at once for a batch of 18,000 letters; the lean build peaks at about
  1.5 MiB. TBLASTN builds each batch's table on the thread of the batch's first subject, and a thread's glibc arena
  keeps the high water of what it allocated: with the batches searched side by side (`-subject`) the difference
  stayed in each building thread's arena under what its search allocated later. With the batches searched one after
  the other (`-db`) glibc trimmed the chain builder's large free top with the table at the batch's end; the lean
  build's smaller one is not trimmed, and a table left in the arena kept the peak 1-3 % above the chain builder's
  until the table was mapped.
  The table is the chain builder's (unit test `lean_table_equals_reference_for_thresholds_masks_matrices_and_word_lengths`:
  BLOSUM62 word lengths 2 and 3, BLOSUM45 at 2 and 3, PAM30, thresholds 0-1000, masks, the overflow array and a query
  set without words; `tests/tblastn_lut_lean.rs`: the same report as `=0` with BLOSUM62 word size 3 and BLOSUM45 word
  size 2, at one and four threads, every table lean by default and with chains with `=0`, read from
  `[X_STATS] TBNLUTLEAN lean= chain=` with `LOSAT_X_STATS`). Always: every TBLASTN lookup table outside diagnostics
  mode, whose prints read the chains. A table of 4 letters a word (`-word_size 4`: backbone indexes over 16 bits,
  which the lean build declines) is made by the joint builder of 32-bit indices of BLASTX's tables
  (`x_pair_lut_wide.rs` `x_build_full_wide`, through `backbone.rs` `x_table_without_chains`, its tasks on the pool's
  threads when it has two or more; item X2e of line RG, 2026-11-14), counted as `lean`; before, it took the chain
  builder: `-word_size 4 -threshold 1` (a 329-letter protein against 580 bases, one thread, ws, medians of 3) max RSS
  274 -> 131 MB (NCBI BLAST+ 2.17.0 244 MB), 1.85 -> 0.69 s; at four threads 274 -> 151 MB, 1.78 -> 0.42 s; unit test
  `tblastx_and_tblastn_tables_of_other_matrices_and_word_lengths_equal_the_chain_builders` (word lengths 2-4, BLOSUM62,
  BLOSUM45, PAM30, one thread and pools of 4 and 8), `tests/tblastn_lut_lean.rs` word size 4 at one and four threads.
  Measured 2026-10-30 on the workstation (2x Xeon Gold 6338; base dev a2ee6ff3; every output of a case the same
  bytes in every arm). Peak memory (max of `/usr/bin/time` %M and a 2 ms VmHWM sample, node 0, untimed, at most 16
  CPUs for every run, medians in rotating order, NCBI BLAST+ 2.17.0 in the same rounds): the 595 proteins of AP027131
  x AP027133 (`-db_gencode 4`) `-subject` at 1 / 16 / 32 / 40 / 48 threads 17 / 53 / 68 / 76 / 83 -> 17 / 45 / 60 /
  67 / 75 MiB (8 rounds, lower in every pair; NCBI `-subject` runs one thread: 81), `-db` at 48 95 -> 93 (NCBI 115);
  `dmel_b4.faa` x zebrafish cDNAs (`-db`, `-evalue 1e-5 -max_target_seqs 5`) at 16 / 32 / 40 / 48 62 / 90 / 102 / 116
  -> 61 / 90 / 101 / 116 (x0.985 / x0.994 / x0.997 / x0.994, 16 rounds, lower in 8 / 12 / 9 / 11 of the pairs; NCBI
  128 / 139 / 145 / 151); `=0` in the same binary x0.994-1.012 of the base. At one thread x0.9957 of the instructions
  (AP027131 `-subject`) and x0.9998 (`dmel_b4.faa`); BLASTX, BLASTP and TBLASTX x1.00000 (their code is the same).
  Time (node 1, cores warmed 3 s before each run, arms alternating in order; the PR's binary against the base, and
  `=0` in the PR's binary): AP027131 `-subject` at 1 / 16 / 32 threads x0.9949 / x0.9986 / x0.9840 (11, 7, 10 of 12
  faster), against `=0` x0.9937 / x0.9957 / x0.9844; `dmel_b4.faa` at 1 / 8 / 16 / 32 x0.9986 / x0.9963 / x0.9965 /
  x0.9946 (6 of 8, 11, 9, 11 of 12 faster), against `=0` x0.9989 / x0.9987 / x0.9984 / x0.9919.
- NEWTONBATCH, NEWTONDROP (graduated 2027-01-01; no variables, no previous path): the results of a prefetch of the
  Newton lanes (NEWTONLANES) stay in the boxes they were solved in, one batch a thread, and the next prefetch drops
  those not taken (`core/composition_adjustment/x_newton_lanes.rs` `prefetch`, `take`). With
  `LOSAT_X_STATS=1` the `[X_STATS] NEWTONDROP dropped=` line counts them.
- TBNLINKWIN (graduated 2026-10-26, in the set since 2026-10-17, by the Owner's rule of that day that a
  speed-up lands on by default, on the timings below; no variable; always on) tblastn (speed;
  `tblastn/stage_d_linking/x_link_window.rs`): the uneven-gap linking of a subject's HSP list
  (`stage_d_linking.rs` `link_preliminary_hsps`, NCBI's `s_BlastUnevenGapLinkHSPs`) tests only the
  candidates of a head set that can be admissible. NCBI tests every HSP in the head's query-offset
  window; with a short query that is nearly the whole list (a 411-residue protein x the human
  genome: 85,908 HSPs, 159 million admissibility tests, 13 links). An admissible merged set has
  increasing subject starts, each at most `longest_intron` after the end before it, so a set whose
  subject range lies more than `longest_intron` from the head set's cannot be admissible. The HSPs
  alone in their set are looked up by context, frame sign and subject start, the HSPs of a linked
  set are kept when the lookup meets one of them (TBNLINKSETS, graduated; at the timings below every
  linked set was kept), and the candidates are tested in NCBI's order with NCBI's tests; a window with
  no more HSPs than the subject starts looked up is tested whole, as NCBI does, so every link, number
  and E-value is NCBI's (unit test `x_chosen_candidates_give_the_links_of_the_whole_window` against the whole
  window on random lists; the whole-window loop stays in `link_preliminary_hsps` for that test only).
  With `LOSAT_X_STATS=1` a line `[X_STATS] TBNLINKWIN heads= window= chosen= sets=` gives the heads, the
  candidates of their windows, the candidates tested and the sets the lookup brought in. blastx
  keeps its own linking.
  Timed on the workstation (perf-si-20261012 session 21, node 1, NCBI BLAST+ 2.17.0 `-db` and LOSAT
  with TBNSCANBF (then a switch) without and with the switch in turn, three rounds, one hash per case;
  time with the switch / without): zebrafish genome x one protein 0.60 at one thread (24.8 -> 14.8
  s, NCBI 31.3 s); human genome x one protein 0.87 at one thread (32.3 -> 28.0 s, NCBI 44.9 s) and
  at 8 threads (5.10 -> 4.46 s); fly genome x one batch at 8 threads 0.76 (4.04 -> 3.06 s); E. coli
  MG1655 x 16 batches at 8 threads 0.95. Again in session 22 (node 0, the default with all three
  tblastn switches of 2026-10-17 against `=0` in rotating rounds, 3-8 rounds, one hash per case):
  zebrafish 0.58 (23.2 -> 13.5 s), human 0.82 at one thread and 0.84 at 8 threads, fly 0.81, MG1655
  0.98.
- `LOSAT_X_TBNLINKCTX=1` tblastn (speed; in the strict set from the pull request that added it, 2026-10-27;
  `=0` turns it off; `tblastn/stage_d_linking/x_link_ctx.rs` `x_link_by_context`): a subject's HSPs are linked one
  query context at a time, and a subject whose units ran on the pool (the single subject of a search, or one longer
  than a chunk's budget) links its contexts there side by side, those with the most HSPs first. Before, the whole list was linked in one pass on the
  thread that merged the subject's units: with many queries the long subjects ended in a serial link while the
  other threads waited (the B11e / B10-E probes, 35 human proteins x the human genome `-db`: chr1 936 k HSPs over
  35 contexts, link 1.38-1.47 s, of it 1.03 s the head loop, 0.23 s sorts; the six longest chromosomes ended the
  preliminary stage in links of 0.8-1.5 s with 2-6 threads busy, at 16 and at 32 threads). The chains of NCBI's
  pass never leave a context (a head's candidates are HSPs of its context, `link_hsps.c` 1048-1060 and 1407-1491),
  so each context's HSPs linked alone, in the sum-score order restricted to the context, give the same chains,
  numbers and e-values; the values go back to the list's order before the final stable sort by score (unit test
  `contexts_linked_apart_give_the_list_of_one_pass`: random lists of 1 to 3,000 HSPs over 1 to 35 contexts, on one
  thread and on a pool of 4, against the one pass, every field and the e-value bits). A list of one context is one
  call as before (single-query searches and the post-redo linking of one match do not change). Always: every
  linked list of two or more contexts takes this path. Measured 2026-10-27 on the workstation (2x Xeon Gold 6338,
  node 1 whole, cores warmed 3 s before each run, pairs alternating in order, `perf stat` walls; the first commit of
  the pull request that added it, 1a4ef2a6, against its base c780af86; every output of a case the same bytes in
  every arm; ratio = median of the per-pair ratios; `-evalue 1e-5 -max_target_seqs 5`): 35 human proteins x the
  human genome (`-db hsap_dna`) at 32 threads 29.78 -> 28.49 s (x0.963, 3 of 3 pairs; `=0` 29.86 s), at 16 threads
  41.35 -> 40.20 s (x0.972, 2 of 2; the probe model put -1.17 s and -1.15 s, the runs -1.29 s and -1.15 s); 794
  proteins x E. coli MG1655 at 32 threads x0.989 (8 of 8), 27 fly proteins x the fly genome x0.974 (6 of 8). The same
  where a list has one context or the subjects are short: one human protein x the human genome at 16 threads x0.998
  (5 of 8 faster), one zebrafish protein x the zebrafish genome at 32 threads x1.009 (2 of 8; per pair 0.98-1.08,
  instructions x1.0001), the 35 proteins x human cDNA (`-db hsap_cdna`, short subjects, each linked on its own
  thread) at 16 threads x1.001 (instructions x1.0019, the grouping by context). One thread (node 0, one core):
  794 x MG1655 9.58 -> 9.53 s, 27 fly proteins x the fly genome 15.46 -> 15.34 s, instructions x0.9994 and x0.9996.
  Max RSS (`time` %M): 35 x human genome x0.994 at 32 threads and x0.991 at 16, x human cDNA 143 -> 121 MiB (x0.85,
  3 of 3), other cases x0.98-1.01 at 32 threads; at one thread the fly case reads 49.0 or 54.6 MiB in either arm
  (the A/B's pair 49.0 -> 54.6 MiB, a later run of 3 pairs on the same core 54.6 -> 49.0 MiB in each pair).
- TBNLINKSETS (graduated 2027-01-01; no variable, no previous path): a linked set of two or more is a linking candidate
  of a head only when the head's subject lookup (TBNLINKWIN, graduated) meets one of the set's HSPs, and then every HSP
  of it in the head's window is (`tblastn/stage_d_linking/x_link_window.rs` `XLinkWindow::candidates`; why no link is
  lost: the header of that file). Before, every head tested every set in its window again: 35 human proteins x the human
  genome took x0.24-0.43 of the time at 8 to 32 threads (2026-10-26).
- `LOSAT_X_TBNREAPIDX=1` tblastn (speed; in the strict set from the pull request that added it, 2026-10-26;
  `=0` turns it off; `tblastn/kappa/x_reap_index.rs` `x_reap_keep`, used by `kappa.rs`
  `reap_contained_postredo_hsps`): after the composition-based redo of a match, NCBI removes every HSP whose two end
  points lie inside an earlier HSP still kept, of the same context and frame, that scores at least as much
  (`s_HitlistReapContained`, `blast_kappa.c` 224-273; `CONTAINED_IN_HSP`, `blast_hits_priv.h` 65-70), testing each
  HSP against every earlier one, so a match with tens of thousands of HSPs costs the square of that: the B11h probe
  (35 human proteins x the human genome `-db` at 8 threads, session 10 of v4-B10) counted 21.11 G iterations, 3.48 ns
  each (73.6 thread-s, about 10 % of the user time once `TBNLINKSETS` had cut the linking). With the switch a list of
  32 HSPs or more (`X_REAP_INDEX_FROM`) keeps the HSPs it has kept so far in a `BTreeSet` of (context, frame, subject
  start, position), and each HSP tests only those whose subject start lies in [max(start, end) - dmax, min(start,
  end)] (dmax: the largest `s_end - s_start` kept so far), with NCBI's whole test, the score included: an HSP that
  contains both end points starts at or before both and ends at or after both, so it lies in that range. The answer
  is whether some such HSP exists, which does not depend on the order they are met in, so every kept HSP, the
  survivors' order and the report stay the same (unit tests `x_reap_keep_keeps_what_ncbi_keeps` (1,152 random lists
  of 2 to 800 HSPs: dense and sparse coordinates, score order and none, tied scores, nested HSPs, ends one past the
  edges, other frames and contexts, ends before starts, against NCBI's loop `reap_keep`), `x_reap_keep_edges`,
  `the_reap_is_the_same_with_and_without_the_index`, which also counts the reaps that took the index: a list of 32
  or 200 HSPs once with the switch on, a list of 2 or 31 HSPs never, nor any list with `=0`; six broken variants of
  the index fail them: dmax never grown,
  the range one short at either end, the score not compared, frames of one sign sharing an index, the range start
  wrapped instead of clamped at the ends of `i32`; a seventh, which also indexes the HSPs already reaped, gives the
  same answers: an HSP inside a reaped one is inside the HSP that reaped it; `tests/tblastn_reap_idx.rs`: four
  AP027131 proteins with long redo lists and one with a short list against the AP027133 genome, the switch on and
  off at 1 and 2 threads, both sides reached). The probe's shadow of this index (the same range and order, lowest
  start first) visited 6,326 candidates in 0.30 thread-s with no answer differing. Shorter lists keep NCBI's loop.
  Conditional: the new side is a match whose redo gives 32 HSPs or more (`x_reach!`, once per match), the reference
  side one with 2 to 31. #2083 measured one form for every list and kept this rule: at one thread the index on
  every list of two HSPs or more took about x1.000073 of the instructions on the `n4_sq` fixture database with its
  own queries and about x1.00005 on 543 AP027133 proteins x `n4_sq` (p4ab head/dev of #2083 at 96b2e5197e, 9-round
  medians, less the share of `TBNLOOPFREE` from the `perf stat` runs), and NCBI's loop on every list (`=0` against
  the default of the same build, 0097b8072b, `perf stat`, medians of 6 rounds on the workstation) x0.999992 on those
  proteins x AP027131 `-subject` but x1.00009 and x1.000008 on the first two: on short lists the loop costs less than building a `BTreeSet`, on long ones it is
  quadratic, so neither form wins on both. Cost and floor: the reap was 73.6 thread-s (the probe) of the 706-730 s of user time of the
  35 proteins at 8 threads after `TBNLINKSETS` (here user 730 -> 662 s); the floor is the index, about 0.3 thread-s.
  Measured 2026-10-26 on the workstation (2x Xeon Gold 6338, cores warmed 3 s
  before each run, pairs alternating in order, `perf stat` walls; base f5326a59; every output of a case the same
  bytes in every arm; options `-evalue 1e-5 -max_target_seqs 5 -outfmt 6`): the first batch of HsG_b4 (35 human
  proteins x `-db hsap_dna`) at 8 threads 93.7 -> 85.3 s (x0.904, 3 pairs, node 0 cores 24-31 with their siblings
  idle, load 57-87; user 730 -> 662 s, instructions x0.955, max RSS x0.999; `=0` one run 105.5 s at the same cycles
  as the base (x1.004) and instructions x1.0000, a lower clock under load), at 16 threads 47.2 -> 41.5 s (x0.877)
  and at 32 threads 41.7 -> 36.1 s (x0.865; 3 pairs each, node 1; max RSS x0.95-0.99); at 1 thread 16 proteins x
  E. coli and fly proteins x the fly genome 81.455 / 81.455 / 81.456 G and 127.219 G instructions in all three arms
  (base, default, `=0`). Light cases (node 1, 8 pairs at 8 / 16 threads, instructions x1.0000, max RSS within 3 %):
  16 proteins x E. coli x1.001 / x1.002, fly proteins x 5,000 16S x0.995 / x1.019 (no hits, 0.10-0.15 s runs;
  per-round ratios 0.97-1.08), the same around fly 2L (`-subject`) x0.995 / x1.003, against the fly genome x1.001 /
  x0.980, one protein against the zebrafish genome x1.001 / x0.999.
- `LOSAT_X_TBNXLATESIMD=1` tblastn (speed; in the strict set since 2026-10-17, by the Owner's rule
  of that day that a speed-up lands on by default, on the timings below: on by default, `=0` turns
  it off; `tblastx/x_packed_translate.rs`, since 2026-12-30 also for TBLASTX's subjects of 2-bit bases,
  `LOSAT_X_TBXPACKXLATE`): a packed subject's six frames (`TBNSTORE`, every `-db`
  sequence) are read 32 codons of a phase at a time with AVX2: the 24
  bytes after bit 2 x phase (two loads one byte apart), every three bytes split into four six-bit
  codons (a byte shuffle and two multiplications, as base64 encoders split bytes), each 64-residue
  codon table of the table translation (`TBNXLATE`) read as four `vpshufb` tables chosen by bits 4 and 5 of the codon, and
  the minus residues stored in reverse order. Without a vector loop (`TBNXLATE128` where AVX2 is
  not there), and with `=0`, the codons come eight at a time from one big-endian word of eight packed bytes (`x_phase_words`; NCBI's
  `BLAST_TranslateCompressedSequence` reads three bytes per four codons, `blast_util.c:584-596`);
  that loop replaced, with no switch, the unpacking of the codes into a buffer and the codon indices
  made from it in a second pass. Both give the frames of `x_generate_frames` on the store's codes
  (unit test `x_packed_frames_read_from_the_bytes_are_the_frames_of_the_codes`, every length from 0
  to 400 bases and five long ones, three genetic codes); `LOSAT_X_TBNXLATESHADOW=1` (gone) compared 6.2 G
  residues of the human genome with the reference translation, none different. With
  `LOSAT_X_STATS=1` a line `[X_STATS] TBNXLATESIMD codons_vector= codons_scalar=` counts the codons
  of each loop, in tblastn and tblastx (`tests/tblastn_xlate_simd.rs`, `tests/tblastx_pack_xlate.rs`). perf stat on the workstation (one thread, a
  411-residue protein x the human genome `-db`, `TBNSCANBF` and `TBNLINKWIN` on, the same output):
  cycles 75.6 G before -> 72.0 G with the word loop -> 66.0 G with the vector loop (instructions 271
  -> 245 -> 219 G); zebrafish genome x one protein 41.8 -> 39.9 -> 37.4 G. Timed in session 22
  (node 0, the default against `=0` in rotating rounds, 3-8 rounds, one hash per case; time on /
  off): human genome x one protein 0.88 at one thread (27.9 -> 24.5 s; NCBI BLAST+ 2.17.0 `-db` 47.1
  s) and 0.94 at 8 threads; zebrafish genome x one protein 0.99; fly genome x one batch and MG1655 x
  16 batches at 8 threads 0.99-1.00.
- `LOSAT_X_TBNXLATE128=1` tblastn (speed; in the strict set since 2026-11-16, class platform, on by
  default; `=0` turns it off, `=2` runs it on any x86-64 CPU with SSSE3 and SSE4.1, AVX2 or not, as
  a diagnostic; `tblastx/x_packed_translate.rs`, since 2026-12-30 also for TBLASTX's subjects of 2-bit
  bases, `LOSAT_X_TBXPACKXLATE`): the vector loop of `TBNXLATESIMD` in 128 bits,
  16 codons of a phase a step, for the CPUs without AVX2: the WebAssembly build (simd128) and
  x86-64 with SSSE3 and SSE4.1 but no AVX2. It is the AVX2 loop's form in halves: the 12 bytes
  after bit 2 x phase, every three bytes split into four six-bit codons (`i8x16.swizzle` / `pshufb`
  with indexes masked to 0..15, and 32-bit shifts in place of the multiplications that wasm32 does
  not have), the codon table read as four 16-byte tables chosen by bits 4 and 5, the minus residues
  stored in reverse order. Its operations come from the 128-bit layer of the X-drop kernel
  (`utils/xdrop_simd.rs` `arch`, one source for x86-64 SSE and wasm32 simd128). The AVX2 loop is
  unchanged: in the native build the machine code of `x_phase_residues_avx2`, `x_phase_one_avx2`
  and the X-drop kernels is the same as before the switch (60 functions); only the two callers that
  choose the loop (`x_bytes_plan`, `x_unit_residues`) grew by 62 and 130 bytes. It gives the
  residues of the word loop (unit test
  `x_w128_loops_write_the_residues_of_the_word_loop`, every length from 0 to 400 bases and long ones,
  three genetic codes) and the same report end to end (`tests/tblastn_xlate_simd.rs`
  `the_128_bit_loop_gives_the_same_report`, `=2` against `=0` with `[X_STATS] TBNXLATESIMD`
  counting its codons). Timed on the workstation (node 0, Node 26.8.2, the serial WebAssembly
  command, dev against the switch in rotating rounds, the same output): a 411-residue human protein
  x the human genome `-db` at one thread 25.05 -> 21.98 s (0.88, 5 of 5 rounds faster); a bacterial
  proteome x its genome with `-subject` (no packed store, so no change) 7.65 -> 7.69 s (1.00).
  Native x86-64 with AVX2: instructions x1.00000, cycles 1.01 [0.99-1.01] (noise).
  aarch64 (since perf/spd-arm-xlate, 2026-12-30) has its own form of the two loops, 64 codons a step
  (`tblastx/x_packed_translate_neon.rs`): `ld3` puts the first, second and third bytes of 16 groups of four
  codons in three registers, shifts make the four codon indexes, `tbl` over four registers reads the table of
  64 residues with one instruction, and `st4` writes the four codons of each group side by side. Before, the word
  loop ran there. Linux arm64 runners, one core, against dev, reports equal, `=0` x0.99-1.01 (Neoverse-N2; V3
  in brackets): one protein x the fly genome x0.83 (x0.85), 4 proteins x0.94 (x0.96), 16 proteins x0.97 (x0.98), one
  E. coli protein x EDL933 x0.93 (x0.93), the same with Sakai as `-subject` x0.94-0.95 (x0.94); tblastx of 1.5 kb x the fly
  genome x0.97-0.98, x EDL933 x0.97-0.99.
- `LOSAT_X_TBXSCANBF=1` TBLASTX (speed; in the strict set since 2026-10-17, on by default; `=0` turns
  it off; `tblastx/x_scan_bf.rs`): the lookup scans of the unit path
  (`x_pair_par.rs`) and of the reference frame loop (`blast_engine/word_finder.rs`) walk the subject
  ranges as NCBI's `s_BlastAaScanSubject` (`blast_aascan.c:48-131`) does and scan each range with
  the branch-free loop of tblastn (TBNSCANBF, graduated; `tblastx/x_aascan_bf.rs` `x_scan_one_range_bf`), passing
  on the room the earlier ranges of the call left, so every call returns NCBI's pairs and scan range
  (test `x_scan_subject_bf_and_compact_equal_ncbi_scan_on_random_subjects` against `s_blast_aa_scan_subject`:
  TBLASTX tables, subjects of one or many ranges, offset arrays down to the longest chain). The
  offset arrays get three entries more while the switch is on. Only a table whose presence bits
  are set in fewer than half of its backbone cells is scanned this way (`x_scan_bf_for`, decided once
  per unit group and once per reference batch): the table of a translated query of more than about
  60 kb holds every word of the 25 common letters, its bit is set at nearly every subject word, the
  branch is predicted, and the list only adds work (0.4-0.8 % slower on those tables). Timed on the
  workstation (perf-si-20261012 session SCANBF-1, node 1, one binary, without and with the variable
  in turn, one output hash per case; time with / without): the first L kb of MelaMJNV against
  PemoMJNVA at one thread 0.72-0.73 at 2 and 5 kb (presence density 0.16-0.29), 0.81 at 10 kb
  (0.37), 0.91 at 20 kb (0.44), 0.98 at 40 kb (0.49); from 80 kb (0.51; MelaMJNV x PemoMJNVA,
  AP027131 x AP027133) NCBI's loop runs in both and the time is the same (0.999-1.004; before the
  density rule 1.004-1.007); 3 fruit fly transcripts (2.0 kb) against the fruit fly genome database
  0.84 at one thread (9.74 -> 8.22 s, NCBI BLAST+ 2.17.0 `-db` 9.56 s; branch misses 531 M -> 361 M,
  cycles 30.3 G -> 25.6 G) and 0.87 at 8 (2.29 -> 2.00 s, NCBI 2.48 s); 10 fruit fly transcripts
  (18.8 kb) against the zebrafish cDNA database 0.85 at one thread (59.95 -> 50.81 s) and at 8
  (7.83 -> 6.68 s, NCBI 5.88 s). When these 10 transcripts ran in the
  reference frame loop (the cost rule, removed with #2451; they now take the unit path), which scans each
  subject frame once with the batch's table: 0.99 (47.33 ->
  46.91 s). Joined the strict set on these timings (no case slower; Owner decision of 2026-10-17 that
  the branch-free scans of blastp / blastx / tblastx join the set once each shows no loss).
- `LOSAT_X_TBXCELLCOPY=1` TBLASTX (speed; in the strict set from the pull request that added it, 2027-01-01, on by
  default; `=0` turns it off; `tblastx/x_scan_bf.rs` `x_copy_block`): wherever a compacted group table of the unit
  path is scanned (the tables of short queries; the reference frame loop's keep the full backbone and the copy of
  `x_scan_one_range_bf`), at every word size and on every target. The scan branched, for every candidate word, on
  whether the cell's hits are its own entries or a run of the overflow array, a branch that is hard to predict. Now
  the hits of a block of 256 words are copied in two steps: the four integers of every candidate's cell (its entries
  and its count) are written as four pairs, and the place of the pairs of a cell of more than three hits is listed;
  then the runs of the listed cells are written in those places, four pairs at a time, with the cursor and the count
  read back from the pairs of the first step. The candidates and the rank that finds a word's cell are as before, no
  table is added, and nothing is written past the three entries the offset arrays have after their end. Every call
  returns NCBI's pairs and scan range (tests `x_scan_compact_equals_ncbi_scan_on_made_tables`, words of 1 to 4
  letters, and `x_scan_subject_bf_and_compact_equal_ncbi_scan_on_random_subjects`, against `s_blast_aa_scan_subject`;
  `tests/tblastx_cell_copy.rs` for whole searches). `LOSAT_X_STATS` prints `[X_STATS] TBXCELLCOPY calls=`. The same
  pull request made the counted word loop of 3 letters that lists the candidates (`x_aascan_bf.rs` `x_candidates_c5`,
  shifts and mask as constants) serve words of 2 and 4 letters too; `=0` has it, and so have blastp (`blastp-short` by
  default), blastx and tblastn at those word sizes: one protein against the fly genome, tblastn `-word_size 4`, takes
  ×0.96 to 0.97 of dev's time on Neoverse N2, ×0.98 on AMD EPYC 9V74 and Intel Xeon 8370C, ×1.00 on EPYC 9V45 and
  ×1.01 on EPYC 7763 and Xeon 6975P-C; the blastp and blastx searches timed take ×0.97 to 1.01. One thread, GitHub's
  runners, paired rounds against dev 870de3861f, reports equal (arm64: Neoverse N2; x86-64: AMD and Intel;
  2027-01-02), against E. coli EDL933 and the fly genome: wall time with a query of 1,500 bases ×0.78 to 0.82 on arm64
  and ×0.73 to 0.78 on x86-64, with five such queries ×0.81 to 0.84 and ×0.75 to 0.85, with 300 bases ×0.98 and ×0.94
  to 0.97; at `-word_size 4` with 1,500 bases ×0.79 to 0.83 and ×0.72 to 0.79, with five ×0.82 to 0.83 and ×0.90 to
  0.91, with 300 bases ×0.98 to 1.00 and ×0.91 to 0.98; at `-word_size 2` with 300 bases ×0.85 to 0.86 and ×0.86. Max
  RSS ×0.998 to 1.008.
- `LOSAT_X_TBXSCANBYTE=1` TBLASTX (speed; in the strict set from the pull request that added it,
  2026-11-16, on by default; `=0` turns it off; `tblastx/x_scan_bf.rs` `x_scan_subject_byte`): the
  unit path's group tables of the full backbone, those `LOSAT_X_TBXSCANBF` leaves to NCBI's loop
  (presence bits in half or more of the backbone cells, `x_scan_bf_for`), are scanned with tblastn's
  scan on presence bytes (`LOSAT_X_TBNSCANBYTE`, `tblastx/x_scan_byte.rs` `x_scan_one_range_byte`,
  exactness argument in its header): the table indexes of a block of 256 words made 16 at a time from
  the letters, candidates listed from a presence vector of one byte per index (32 KB per group table,
  made once the query batch's tables are built and freed with the table), and each candidate copied
  once, NCBI's room test kept where the block could fill the offset array and from a block's first overflow chain on
  (`LOSAT_X_COPYTWO`). NCBI's range walk (`s_BlastAaScanSubject`, `blast_aascan.c:48-131`) is kept around
  it, so every call returns NCBI's pairs and scan range (test
  `x_scan_subject_bf_and_compact_equal_ncbi_scan_on_random_subjects`, byte arm, against
  `s_blast_aa_scan_subject`). The offset arrays get `X_SCAN_BYTE_SLACK` (20) entries more while the
  switch is on. CPUs with AVX2 and POPCNT, and wasm32 since perf/spd-tbn-kwasm, 2026-12-31 (`x_scan_bf::x_tbx_scan_byte`):
  elsewhere, and for the tables the branch-free scan takes, the scan before. aarch64 has the vector forms but keeps NCBI's loop here: on Linux
  arm64 runners (Neoverse-N2, one core, 2026-12-31, same output) searches with the vector forms took x1.02-1.03 of the
  time with it on AP027131 x AP027133, x1.02 with gencode 4 and x1.01-1.02 on AP027131 x EDL933. On WebAssembly
  (2026-12-31 and 2027-01-01; the build and the way of `LOSAT_X_TBNSCANBYTE`'s entry, `-evalue 1e-5`, same output) wall
  x0.917 with a 20-kb query x MG1655, x0.959 with a 100-kb query x AP027133 and x0.987 and x0.985 on AP027131 x MG1655;
  with the same table and the subject whose words have about twice as many hits, AP027131 x AP027133, x1.007 (5 rounds)
  and x1.003 (28 rounds on two cores, 95 % interval of the median 1.000-1.005, middle half of the rounds 0.999-1.007),
  with gencode 4 x1.001 and x1.005 (5 and 8 rounds, 0.956-1.010). The rise is inside the spread of the rounds and the
  other searches take less, so the vector forms stay there. With `LOSAT_X_COPYHOLD=0`, `LOSAT_X_LISTSTEP=0` or
  without the chain runs (`CHAINRUN`) AP027131 x AP027133 takes x1.004, x1.006 and x1.007 (the same 28 rounds). Timed on the
  workstation (ad-DT-5, line DT;
  one booked core of node 0, same output in every run): ViPTreeGen's `-num_threads 1` searches, wall
  time against dev 817cb3049 (warm-up and 5 rounds, arms alternating): Autographivirales.40 x0.970
  (48.95 s), Begomovirus.40 x0.964 (0.55 s); user-space cycles (perf stat, 3 rounds alternating, two
  runs, against dev ec6bd8123): x0.958-0.967, x0.965-0.967, ssDNA.prok.8 x0.966-0.972, Easyfig's
  tblastx example x0.984-0.986, Galaxy's small tblastx test x0.999-1.010 (its tables are sparse; the
  same instructions). Branch misses x0.88-0.95. Heap peak (massif) the same within 10 bytes: the
  presence bytes live with their group table, not at the peak. Until fix/tbx-presence-scratch
  (2026-11-19) the bytes were made where each table was built; on Sakai x MG1655 `-subject` at 16
  threads (84 slice tables) they sat between the tables in the building thread's heap, and glibc
  kept the 560 MiB of freed tables there after the seed release: max RssAnon 2,225 MiB against 1,984
  MiB with `=0` (line MEM, v4-MEM REPORT §28). Made in `XPairPar::prepare` once every table of the
  batch is built (`x_pair_par.rs` `XGroup::x_make_presence`; a lazy cell read in the scan changed
  the units' scan loop, +1.6 % instructions on ViPTreeGen's Begomovirus.40 at one thread), they
  leave the build's allocations as with `=0`: 1,983 MiB (median of 6 runs, 1,975-1,995; `=0` 1,986).
  Probe: line DT (tool-speed-20261115, DECISIONS 8); prefetching the candidates' cells or chain
  heads before the copy gave nothing more (x0.991-1.023).
- `LOSAT_X_TBXCTXTABLE=1` TBLASTX (speed; in the strict set from the pull request that added it, 2026-11-17, on by
  default; `=0` turns it off; `tblastx/x_pair_par.rs` `x_ctx_table`, `x_context_of`): the units' two-hit test finds the
  context of a hit that passes it (NCBI's `BSearchContextInfo`, `blast_query_info.c:219-243`) in the
  `XContextTable` (`common/x_context_table.rs`, the table blastp's and blastx's fused loops take), made once per query batch from the
  frame bases in `XPairPar::prepare`: a coarse table of at most 16,384 entries gives the context at the start of the
  offset's block, and a walk over the frame bases moves on to the last context that starts at or before the offset.
  Cause removed: the binary search over every context of the batch (`BlastAaLookupTable::get_context_idx`; NCBI's
  narrowing by the shortest and longest context is not ported) compared the hit's query offset with a frame base at
  each step, a branch the data decides: on ViPTreeGen's 40 Autographivirales genomes all against all (six contexts a
  batch) it was mispredicted about once per search, 27 % of the unit scan's mispredictions (precise
  `br_misp_retired.all_branches`) and about 11 % of its cycles. The table gives the binary search's index for every
  offset (no rule; an offset outside the table takes the binary search, and with `=0` the table
  covers no offset, so every hit takes it: the path before). It acts where the unit path runs
  (`LOSAT_X_PAIRPAR`'s batches), in every unit-path batch (class `always` with #2451, not recorded
  by `LOSAT_X_REACH`; `LOSAT_X_STATS=1` counts the batches that took the table as `ctx_tables=` on
  the `[X_STATS] PAIRPAR` line); the reference frame loop keeps the binary search. Memory: one table
  per batch, a coarse table of at most 64 KiB (42 KiB for a 42 kb query) and a copy of the frame
  bases (4 bytes a context). Tests:
  the lib test `the_context_table_gives_the_binary_search_index` (`x_pair_par.rs`; 240 random layouts of 0 to 300
  contexts with empty contexts, a first frame base above 0 and batches over 16,384 letters, every offset from below
  the first base to past the end, against `get_context_idx`, and `=0`'s table) and `LOSAT/tests/tblastx_ctx_table.rs`
  (one and three MelaMJNV pieces against PemoMJNVA at 1 and 2 threads: the default's report equals `=0`'s and the
  `ctx_tables` counter shows the table's path ran). Evidence (ws, line DT, ad-DT-9; one booked core of node 0, `-num_threads 1`, the same output in every run, against
  dev 5436a3abb): wall time (warm-up + 5 rounds alternating, medians) ViPTreeGen's Autographivirales.40 47.15 ->
  45.74 s x0.970 (every round of this form under dev's fastest), Begomovirus.40 x0.981, ssDNA.prok.8, Easyfig's
  tblastx example and Galaxy's tblastx test x1.000 (at the clock's 10 ms); user-space cycles (perf stat, 3 rounds
  alternating, medians) x0.967 (branch misses x0.760, instructions x0.984), x0.971, x0.986, x0.986, x0.996; Galaxy's
  tblastn and blastx tests the same instructions. Memory (max RSS, 10 rounds alternating, medians): Autographivirales.40
  24,948 -> 24,836 KiB, Begomovirus.40 16,262 -> 16,318 KiB (+56 KiB, the batch's coarse table); the heap peak
  (valgrind massif) ssDNA.prok.8 170,225,864 B in both, Begomovirus.40 170,443,912 -> 170,444,232 B. A branch-free
  binary search (`core::hint::select_unpredictable` in `get_context_idx`) gave cycles x0.971 / x0.980 / x0.987 /
  x0.988 / x0.999 against dev eba441b86 on the same cases, where this form gave x0.964 / x0.968 / x0.985 / x0.983 /
  x0.998, and was not taken.
- `LOSAT_X_TBNUNITXLATE=1` tblastn (speed and memory; in the strict set from the pull request that added it,
  2026-10-23; `=0` turns it off; `tblastn/x_subject_translate.rs` `x_packed_lean_plan`, `x_unit_residues`,
  `tblastn/search_gapped.rs` `XUnitResiduesPool`): the plan of a packed subject (every `-db` sequence, `-subject`
  with `TBNSTORE`) of 786,429 bases or more (its residues do not fit the 1.5 MiB buffer a thread keeps,
  `X_JOINED_BYTES`; before 2026-12-30 3,145,722 bases, a first frame of 1 MiB) which is made for its use alone
  (a search that keeps no plan of it: fewer than 4 query batches, or, since 2026-10-28, a plan that the 256 MiB
  of kept plans of `TBNSSIDE` refuses and every batch makes per use; `XSubjectSide::keeps`) has no residues: its
  frames have their lengths and its units
  their chunks, and each (frame, chunk) unit translates the residues it reads, from the chunk's first to 4,096
  past its last (or the frame's end sentinel), into a buffer the threads share, from the packed bytes of its
  phase and strand with the tables and loops of `TBNXLATESIMD` (its vector loop, else eight from one word).
  Before, the thread that took a chromosome translated its six frames (up to 83 MB each on the human genome)
  before the chromosome's units started, glibc mapped them fresh and unmapped them after the subject
  (`x_frame_capacity`), and the frames of the chromosomes searched at the same time made the peak memory. A unit
  reads its chunk and nothing else and its residues are the frame's bytes, so the reports are the same (unit
  tests `every_loop_gives_the_residues_of_the_codons_from_any_byte`, `x_frame_residues_of_a_range_are_the_frames`,
  `x_lean_plans_are_the_plans_without_residues`, `x_units_of_a_frame_of_three_chunks_read_the_frames_residues`;
  `long_packed_subject_chunk_wordfinder_hsps_match_ncbi`, NCBI's initial HSPs of a subject of two chunks per
  frame; `tests/tblastn_unit_xlate.rs`). The unit takes an idle buffer of its query batch's pool
  (`search_gapped.rs` `XUnitResiduesPool`, part of the batch's query-side state with its lookup table), or a new
  one, and gives it back after it, so a unit the thread runs while it waits (`TBNFLOWHELP`) takes another; a
  buffer only grows (up to a chunk and the margin, about 5 MB; from 1 MiB on with a capacity glibc maps,
  `x_reserve_mapped`), and the batch's buffers are freed at the end of its preliminary stage. Before 2026-10-28
  (B11m) each thread kept its buffer until it ended, so the buffers of every thread that had run such a unit
  were still there at the peak, which comes after the units. Measured 2026-10-29 on the workstation (node 1,
  `--membind=1`, the pull request's binary against dev ddb8c7ad in the same run, 8 rounds with the order rotated, VmHWM
  sampled every 2 ms; every output of a case the same bytes across arms): the fly genome with `dmel_b4.faa` (4
  batches) at 16 threads max RSS 454 -> 381 MiB (-66 MiB per round, 8 of 8 lower; dev against itself -4), one batch
  of 35 human proteins against the human genome at 16 threads 2,494 -> 2,441 MiB (-53, 7 of 8; dev against itself
  -21), the zebrafish genome with `drer_b4.faa` (4 batches) at 32 threads 1,359 -> 1,319 MiB (-45, 8 of 8), the human
  genome with `hsap_b4.faa` (4 batches) at 32 threads 4,743 -> 4,751 MiB (-40 per round, 5 of 8: no change beyond the
  rounds' spread of -227 to +227); time x0.991 / 0.999 / 0.999 / 0.998 (dev against itself x0.995 / 1.001), minor
  faults +5 % on the 4-batch human search (its buffers made once per batch). The units' codons count in
  `[X_STATS] TBNXLATESIMD`. Shorter subjects, and those read by their ranges (masks) or
  letters (for example lower case with `-lcase_masking`, or `-subject` with `-outfmt 11`), have plans with residues (up to 1.5 MiB reused by `TBNFRAMEREUSE`). With `LOSAT_X_STATS=1` `[X_STATS] TBNUNITXLATE plans= units= residues= buffers= freed=`
  counts the plans without residues, the units' residues, and the buffers made and freed (every buffer made is
  freed at the end of its batch's preliminary stage). Measured 2026-10-23/24 on the workstation (physical cores
  of node 1 with their HT siblings idle, `--membind=1`, cores warmed 3 s before each run, pairs with the order
  alternated, `perf stat` walls; node 0 busy, load 13-54), the pull request's binary against its base, one protein
  against a genome (`-db -evalue 1e-5 -max_target_seqs 5`), every output of a case the same bytes across arms (the
  human genome's equal to NCBI BLAST+ 2.17.0 `-db -num_threads 1`): the human genome at 1 / 8 / 16 / 32 threads
  15.71 -> 13.33 s (x0.848), 2.82 -> 2.41 (x0.854), 2.10 -> 1.64 (x0.783), 2.06 -> 1.36 (x0.663), max RSS 1,264 /
  3,725 / 5,349 / 6,685 -> 849 / 916 / 985 / 1,094 MiB (NCBI 1,089 / 3,657 / 5,529 MiB at 1 / 8 / 16), page faults
  1.71 M -> 0.20-0.27 M, instructions +2.3 %, cycles -2.6 %; the zebrafish genome x0.881 / 0.865 / 0.798 / 0.663, max
  RSS 517 / 1,295 / 1,919 / 2,942 -> 427 / 494 / 562 / 679 MiB; the fly genome (one batch of proteins) x0.992 at one
  thread, x0.994 at 8, x0.976-1.001 at 16 (three runs), max RSS 324 / 352 / 398 -> 155 / 227 / 356 MiB at 8 / 16 / 32, and at 32
  threads x1.011 (median of 28 pairs over five runs whose medians were x0.983-1.020; 11 of 28 faster; the same
  cycles and user time, the flow's tail: 21-22 of 32 CPUs busy in both). E. coli x 16 protein batches (the plans of
  `TBNSSIDE`) and fly proteins against 5,000 16S sequences (frames below 1 MiB) take the frames as before
  (x1.000-1.006, the same instructions). With `=0` the binary ran as its base (the human genome at one thread
  x1.002, the same instructions). Widened 2026-10-28 to the plans a search of 4+ batches does not keep: whether
  a subject's plan is kept is decided from its length before the plan is made (`XSubjectSide::keeps`, the
  same bytes and limit as before, `plan_bytes_of`), and a plan the limit refuses, which every batch made per
  use with its six frames (a human chromosome of 128 Mb or more never fits; a search of 4 batches at 16 or 32
  threads keeps its side, `TBNKEEPFEW`), is made as a plan without a side is: without residues when its
  first frame has 1 MiB or more (the bound of that time). Same reports; no new rule (`=0` makes every plan with its frames, as before
  the widening for such a search). Measured 2026-10-28 on the workstation (node 1, physical cores with their HT
  siblings idle, `--membind=1`, cores warmed 3 s, pairs with the order alternated, walls by the driver's monotonic
  clock, peak anonymous memory sampled every 50 ms from the process; load 22-138 from node 0), the pull request's
  binary (82db3a82) against its base (dev 2087618e), `-db -evalue 1e-5 -max_target_seqs 5`, every report the same
  bytes in every arm: 122 human proteins (4 batches) against the human genome at 16 threads 137.2 -> 135.7 s
  (x0.990, 2 of 2 pairs faster), peak RssAnon 7,267 -> 3,477 MiB (-3,791 MiB; -3,856 and -3,725 per pair), page
  faults 8.30 M -> 2.65 M; at 32 threads 96.8 -> 95.3 s (x0.984, 2 of 2), 9,483 -> 4,700 MiB (-4,783), faults
  8.73 M -> 3.00 M, where the same binary with `=0` ran as the base (x1.000, -140 MiB); 4 batches of zebrafish
  proteins against the zebrafish genome at 32 threads (23 of 25 chromosomes refused) 26.7 -> 25.8 s (x0.965, 2 of
  2), 3,318 -> 1,327 MiB (-1,991); one batch (35 human proteins, no side) x1.001 and -64 MiB (the unchanged path).
  **Where it does not hold:** 4 batches of fly proteins against the fly genome at 16 threads (one refused
  chromosome of about 32 Mb whose six frames were not at the peak) x0.996 but peak RssAnon 384 -> 425 MiB (+39;
  +39, +16 and +49 per pair): the per-thread unit buffers of its lean plan (a chunk of its frame, about 3.6 MB per
  thread that ran one of its units) stay for the search where the refused frames were freed after the subject.
  NCBI BLAST+ 2.17.0 on the first batch alone (35 proteins) at 16 threads holds 6,240 MiB of anonymous memory
  (capped at 900 s, unfinished; node 0), above the 4-batch search with the change (3,477) and the base's one batch
  (2,474).
  Widened 2026-12-30 from 3,145,722 to 786,429 bases, the plans that do not fit the buffer a thread keeps. Timed on
  the workstation (node 1, a lease of 16 physical cores, 15 to 120 rounds with the order alternated, dev d3c241317b
  against f16bdf0d70; every report the same bytes): 30 sequences of 1.5 to 3.1 Mb with one protein, `-db`, at 1 / 4 /
  16 threads wall -16 / -17 / -16 %, max RSS -18 / -49 / -67 % (18 / 31 / 84 MiB before); the same as `-subject` wall
  -0.2 / -0.7 / -3.8 %, max RSS -3 / -32 / -56 %; 12 E. coli sequences of 0.8 to 3.1 Mb `-db` wall -13 / -11 / -9 %,
  max RSS -11 / -42 / -47 %; with 20 proteins wall -0.5 to -2.1 % on both sets. At one
  thread with 20 proteins `/usr/bin/time` gave 0.5 MiB more max RSS on 60 sequences of 480 to 800 kb and 0.6 MiB more on 16 long
  sequences followed by 57,775 cDNAs, but that kernel counts in steps of about 1 MiB: the exact peaks (page tables read at every
  system call, 12 and 9 rounds) were +0.02 MiB (standard error 0.06) of 18.3 and -0.58 (0.07) of 20.8. **Where it does not hold:** one sequence of 1.0 or 1.6 Mb took
  0.2 to 0.3 % more instructions and 1 to 4 % less time. A lower bound was measured and not taken: from 393, 196, 98 or
  49 kb on, sequences of 60 to 460 kb took 1 to 4 % more time at one thread, since each strand reads the packed
  bytes again, and with no bound the 57,775 cDNAs took 4.2 times the time at 16 threads.
- `LOSAT_X_TBNSTORE=1` tblastn `-subject`: each subject record's letters are packed as soon as the
  reader has read it (`sequence/packed_subject.rs`, the shape of a BLAST database volume: ncbi2na 4
  bases per byte with the remainder count in the last byte, the runs of letters other than `ACGT`
  as ncbi4na codes, the lower-case intervals), so the letters of the whole set are never held.
  With `-subject_loc` a record is first cut in place to its interval, into the record
  `seq_range::cut_subjects` makes, whose length seeds the resolution of ambiguous bases as NCBI's
  subject set-up does; the records keep their deflines. With two or more threads a second
  thread packs the records while the reader reads the next ones (`x_packed_while_read`, since
  2026-10-25 in `blastinput/x_packed_subjects.rs`, shared with `LOSAT_X_TBXSTORE`: batches of
  up to 1,024 records or 4 MiB of letters, handed over one at a time), so the packing does not add
  to the read; the records and their stores are those of the one-thread read, in the same order.
  A WebAssembly build packs on the reader at every thread count (since 2026-10-18): there the
  second thread was one host worker more than `-num_threads` asked for (`check_wasm_threading.py`
  saw two `spawn_attempt` lines at `-num_threads 2`). The unit path of the preliminary
  stage translates a subject's six frames straight from its packed bases
  (`x_packed_plan` in `tblastn/x_subject_translate.rs`: the codon tables of `TBNXLATE`, graduated, the codons
  read from the packed bytes, each phase filling one plus frame forward and one minus frame
  backward; see `TBNXLATESIMD`), as NCBI's
  `BLAST_GetAllTranslations` translates the compressed subject, so a thread holds the frames of
  the subject in hand and no letters, resolved bases or reverse complement; the letter-wise
  reference translation went with `TBNXLATE` (2026-10-22), and the serial preliminary stage that
  read the packed bases as letters is a `#[cfg(test)]` harness since `TBNPAR` (2026-10-22); with
  `-lcase_masking` the stage reads the letters. The redo (composition mode 2), its translations,
  the traceback of composition mode 0 (also every BLOSUM45 run) and the pairwise rows (outfmt 0)
  read windows of the subject (`SubjectNt` in `packed_subject.rs`: the HSP's codons, or the window
  around an HSP that NCBI translates), made in upper case from the store when read, exactly as the
  reader gave them but for the case (every reader ignores the case; the comparison tests in
  `packed_subject.rs`), so no stage after the preliminary one makes a subject's whole letters again
  but the traceback of a list retried after a fence, whose frames NCBI translates whole (one window
  of the whole subject for all of them). Every `-db` sequence is held packed too, with no switch.
  The packed bases are those NCBI's subject set-up makes
  (`encode_subject_ncbi2na_packed`, `s_Ncbi4naToNcbi2na` in `blast_objmgr_tools.cpp:427-475`; one
  pass over the letters). Memory: about a quarter of a byte per base held instead of one; per
  thread the frames of the subject in hand (two bytes per base) instead of four bytes per base
  (letters or resolved bases, reverse complement, frames). A set with a byte that has no ncbi4na
  code (only an API caller can make one) keeps the letters; the library entry `run_local` reads the
  caller's records. The plans of letters are made from them packed (below).
  With `-outfmt 11` the reading takes the `=0` side (the records keep their letters, one byte per
  base, and with `-subject_loc` the whole subjects), because every archive repeats the whole
  subjects; the plans still pack per plan (+1 byte per subject base: 33 against 19 MiB on 20,000
  subjects, 18.8 Mb; NCBI 282 MiB).
  In the set since 2026-10-16 (on unless `0`). With
  `LOSAT_X_STATS=1` a `[X_STATS] TBNSTORE
  subjects= stored_bytes= letters_made= packed_plans=` line gives the subjects held
  packed, the bytes of their stores, the times their whole letters (outside the windows above)
  were made, and the plans translated from the packed bases; `LOSAT/tests/tblastn_subject_store.rs`
  reads it. The records `run_local` (LOSAT Web) is given keep their letters; since 2026-10-23 the
  worker that makes a subject's plan packs its letters (`x_plan_store` in
  `tblastn/x_subject_store.rs`) and makes the plan from the packed bases, a quarter of a byte per
  base in place of the plan's ncbi2na copy of one byte per base, while the plan is made (LOSAT
  Web, one protein against the fly genome: the run x0.85-0.89 at 1, 4 and 8 threads, linear
  memory at 8 threads 510 -> 452 MiB); a subject with lower-case letters searched with
  `-lcase_masking` keeps its letters. `packed_plans` counts these plans too.
- `LOSAT_X_BPGAP=1` blastp preliminary stage: the restricted gapped alignment (NCBI
  `s_RestrictedGappedAlign`, `blast_gapalign.c:991-1300`, which `s_BlastProtGappedAlignment` runs
  for a query whose best ungapped score is below 0.68 of the cutoff) keeps the two score rows and
  the column gaps of the columns that are multiples of 10 in separate arrays, and on x86_64 with
  AVX2 computes eight cells of a row at a time (`blastp/x_restricted_gap.rs`, exactness argument in
  its header): in the rows where no gap opens in A the cells depend on each other only through the
  X-drop test, whose `best_score` is a prefix maximum; in the other rows the row gap is a decayed
  prefix maximum. 32-bit values as in the reference, the matrix rows read from 16-bit tables built
  from the reference's score function. Without AVX2 the reference function runs (the scalar loops
  on the same arrays were slower than it), except where `LOSAT_X_BPGAP128` runs the sixteen-bit
  rows in 128 bits (Wasm simd128, aarch64, x86-64 with SSSE3 and SSE4.1). A letter
  code of 28 or more, a negative gap cost, a gap cost above 65,536 or an X-drop above 2^28 leaves
  the call to the reference function. In the strict set since 2026-10-14 (`=0` turns it off). With
  `LOSAT_X_STATS=1` a `[X_STATS] BPGAP fast= not_taken=` line on stderr at the end.
- `LOSAT_X_BPGAP16=1` (BLASTP, speed; in the strict set from the pull request that added it,
  2026-10-23; `=0` turns it off; acts only where `LOSAT_X_BPGAP` runs its vector alignment) the
  restricted gapped alignment's rows in 16-bit lanes, sixteen cells per step instead of eight
  (`restricted_rows16_avx2` in `blastp/x_restricted_gap.rs`, exactness argument in its header,
  "Sixteen-bit rows"): cells, column gaps and the row gap in 16 bits with saturating sums,
  `i16::MIN` where the 32-bit rows hold `MININT`. Taken where the X-drop and `gap_open + gap_extend`
  are at most 4,096, `gap_extend` at most 256 and the largest matrix entry at most 4,096 (every
  matrix and gap cost pair blastp supports); a row starts in 16 bits only while the best score is at
  most 32,767 - largest entry - 16 x `gap_extend` - 1 (32,739 for BLOSUM62 with 11/1), and past that
  the 32-bit rows compute the alignment again from row 0. x86_64 with AVX2, BMI1 and LZCNT; since
  `LOSAT_X_BPGAP128` also WebAssembly simd128, aarch64 and x86-64 without AVX2 (eight cells per
  step, see its entry); no AVX-512 on the default path.
  Measured 2026-10-23 on the workstation (node 1, CPU 40 for one thread and CPUs 40-47 for eight,
  their HT siblings idle, warmed 3 s before every run, arm order reversed every other round, medians
  of the per-round ratios against dev 7cfec941, the binary before the switch; every report identical
  between the arms and equal to NCBI BLAST+ 2.17.0's). OrthoFinder jobs of 7 species at one thread
  (`-subject`, `-evalue 0.001`, 4 rounds): Blast0_6 x0.959 (54.56 -> 52.35 s, 4 of 4 rounds below 1;
  cycles x0.959, instructions x0.974), Blast6_6 x0.957 (18.32 -> 17.55 s). With the prototype of the
  same rows (8 rounds at one thread, 2 at eight): Blast0_6 x0.957, Blast6_6 x0.956, 5,000 x 5,000
  UniRef50 proteins (`-db`, `-evalue 0.001`, 8 threads) x0.962, a 42-letter UniRef50 query against
  the first UniRef50 volume (`-evalue 1e-5`, one thread, few restricted alignments) x1.001. In
  Blast0_6 the restricted rows went from 20.1 to 13.3 G cycles (11.6 % of dev's cycles in `perf
  record`). With `=0` the instruction counts equal dev's (x1.00006) at x1.002-1.003 of its time. Max
  RSS within the spread of repeated runs of one binary.
- `LOSAT_X_BPGAP128=1` (BLASTP, speed; in the strict set from the pull request that added it,
  2026-11-17, class platform, on by default; `=0` turns it off, `=2` runs it on any x86-64 CPU with
  SSSE3 and SSE4.1, AVX2 or not, as a diagnostic; acts only where `LOSAT_X_BPGAP` and
  `LOSAT_X_BPGAP16` are on; `restricted_rows16_w128` and `x_w128_16` in
  `blastp/x_restricted_gap.rs`; one driver, `restricted_rows16`, runs both kernels of the
  sixteen-bit rows) the sixteen-bit rows of the restricted gapped alignment
  (`LOSAT_X_BPGAP16`) in 128 bits, eight cells per step, for the targets without the AVX2 rows: the
  WebAssembly build (simd128), aarch64 (since perf/spd-arm-bpgap128, 2026-12-30) and x86-64 with
  SSSE3 and SSE4.1 but not AVX2, BMI1 and LZCNT, which ran the reference function before. A step
  does for its eight cells what a block of the AVX2 rows does for sixteen, with the same lane operations and saturation; the exactness argument of
  the module comment ("Sixteen-bit rows") does not depend on the cells per step, and the row gap's
  lanes add at most 8 x `gap_extend`. Written differently, with the same values: the letters are
  looked up sixteen at a time for two steps; the steps whose lanes are all cells take no lane mask
  and only the first step of a row clears lane 0's diagonal (const parameters, so no test of them
  runs per step); the lanes moved up across the vector take the lanes moved in from a second
  vector (`palignr`; on wasm32 a window of two vectors, one `palignr` in V8); the row gap carried
  between steps stays a vector; a step that raises the best score takes `b_offset` from the last
  lane above the best before it (the first lane holding the step's maximum); the vector constants
  are made once per alignment from values the compiler cannot see (`black_box`), since a wasm
  engine builds a constant again at each use in a loop. The operations come from the 128-bit layer
  of the X-drop kernel (`utils/xdrop_simd.rs` `arch`, one source for x86-64 SSE, wasm32 simd128
  and aarch64 NEON, which gained `subs16`, `up16_1`, `up16_2`, `up16_4` and `lut32k`; the
  aarch64 layer also `blend8`). They are the only rows of that build: where they do not take an alignment
  (costs past `fits16`, which no matrix and gap cost pair blastp supports is, or a best score past
  `limit16`, about 32,700) the reference function runs, as before the switch, and so it does with
  `LOSAT_X_BPGAP16=0`. The rows return why they stopped (`XStop`): only where they reached the
  letters `col` holds (BPGAPBAND, below) do the arrays double and the rows run again; a best
  score past `limit16` or a letter code of 28 or more ends the try at once (before, it doubled the
  arrays up to `full` and ran the rows again each time). The AVX2 rows compute as before: the
  choice (`x_rows`, `restricted_fast`) and the stop reason are new, and `fill_col` has one
  instance per row kernel (the AVX2 and the scalar 32-bit rows too:
  with one shared instance fat LTO kept it out of line once `restricted_fast` took the 128-bit
  rows, which changed `restricted_rows_avx2`). Tests: lib tests
  `x_bpgap128_rows_match_the_reference_and_the_avx2_rows` (rows of 1 to 40 cells, every column
  phase, X-drop 0 to 4,096, gap costs from 0, ties, long related pairs; the result of the
  reference and of the AVX2 sixteen-bit rows), `x_bpgap128_layer_operations_match_their_definitions`,
  `x_bpgap16_*` with both sixteen-bit rows, and every restricted-alignment test of `check()` with the
  128-bit rows (on x86-64 their SSSE3 / SSE4.1 build); `tests/blastp_restricted_gapped.rs` compares
  NCBI BLAST+ 2.17.0's rows with `=0` and `=2` and counts the 128-bit rows' alignments with `=2`
  (`[X_STATS] BPGAP fast=`); web.yml runs the lib tests of `x_restricted_gap` on wasm32-wasip1,
  platform-checks.yml all of these on arm64.
  Measured (ws node 0, one core, 5 rounds; dev b59c21dc4 against 9be1d1d0e, the branch with that
  dev merged; serial WASI command in one Node 26.8.2 process; blastp of the first 1,000 human
  proteins against the 6,600 yeast proteins as `-subject`, `-evalue 0.001`, the same output): Wasm
  18.024 -> 15.176 s (x0.844 [0.836-0.847], 5 of 5 rounds below 1); native cycles x1.0021
  [0.9961-1.0076], instructions x1.00023. The AVX2 functions differ from dev's only in their stop
  paths (`restricted_rows_avx2` +21 bytes, `restricted_rows16_avx2` +18); the build before the stop
  reason, whose AVX2 functions were dev's machine code, measured native cycles x1.0023 in the same
  setting.
- BPGAPBAND (graduated 2027-01-01; no variable, no previous path): the arrays of BLASTP's restricted gapped alignment
  (`XRestrictedScratch` in `blastp/x_restricted_gap.rs`) hold the cells the band reaches, as NCBI's `dp_mem`, not the
  subject's letters; where the rows reach the last letter held, the arrays double and the rows run again.
- PAIRPAR, TBLASTX half (graduated 2026-10-22; no variable, no `LOSAT_X_PAIRPARSHADOW`; class
  conditional, the name stays in `GRADUATED` for the reach table; it was in the strict set; the
  blastn half is above) TBLASTX seed stage (scan, two-hit test, ungapped extension) of each subject
  as units of (subject frame, chunk, query context), 36 per one-query pair, on the search pool (in
  order on the calling thread with one thread); each unit scans with a lookup table holding only its
  context's chains (order kept) on a fresh unmasked diagonal table, and the unit lists go through the
  reference's sort and merge in the reference order (`tblastx/x_pair_par.rs`, exactness argument in
  its header). The rule stays, per batch, in this order (`decide`): the reference frame loop runs
  ("fallback: gate") with the trace, debug, diagnostics and chunk switches
  (`LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS`, `LOSAT_TBLASTX_PARALLEL_CHUNKS` at 2+ threads, threaded Wasm
  with a subject of more than one chunk), for `-window_size 0`, for a lower-case subject under
  `-lcase_masking` and for a masked `-db` (`-db_soft_mask`, `-db_hard_mask`); then ("fallback:
  guard") when `slack` (diagonal table size minus query length) plus twice the longest subject chunk
  reaches 2^29 (only with `-window_size` near 2^29). Otherwise the units run, at every thread
  count and query length (until #2451 a cost rule, with the switches of PAIRPARGATE and PAIRPARN1,
  also sent short batches to the reference loop; both are removed). Until #2696 `LOSAT_X_TBXBAND=0`
  also sent the band batches there, those whose longest query context and longest subject chunk are both
  longer than `slack` (one query of N bases, N in (3/7 2^k, 2^(k-1)] for the table of 2^k cells, one range
  at every doubling: ..., 0.88-1.0 kb, 1.76-2.0 kb, 3.5-4.1 kb, ..., 0.90-1.05 Mb, 1.8-2.1 Mb, ...;
  multi-query batches whose letters lie just below a power of two), as the unit path did before
  2026-10-19; the switch is removed, and the default, the units for these batches too, is as it was.
  Measured then, units against the frame loop: Sakai 1 Mb x MG1655 1 Mb x0.682 at 1 thread and x0.098 at
  16, Sakai 1-3.9 Mb x MG1655 x0.49 and x0.084.
  `LOSAT_X_STATS=1` counts `fallback_guard` / `fallback_gate` and `units` in
  `[X_STATS] PAIRPAR`, which is how the tests tell the frame loop from the units; `LOSAT_TIMING`
  prints one `x_pairpar` line. The shadow (`LOSAT_X_PAIRPARSHADOW=1`: the unit path and the reference
  loop for every subject, the subject's combined HSP list compared field by field, one `[X_SHADOW]
  PAIRPAR` summary line) went with the variable; the unit tests of `x_pair_par.rs` still compare the
  per-unit hits with `masked_reference`, and unit path against frame loop is checked by
  `tests/tblastx_unit_gate.rs` and through the frozen NCBI bytes of the fast fixtures. The tests that
  need the frame loop reach it with `LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS=1` (a gate at every thread
  count) and assert `units=0`.
- `LOSAT_X_TBXUNITMASK=256` (TBLASTX, speed and memory; a value switch, in the strict set from the
  pull request that added it, 2026-10-21; `=0` turns it off, `1` or unset is the built-in 256, `=N`
  N KiB; acts where the unit path runs) a unit of the unit path takes a diagonal table of P
  cells, P the smallest power of two of at least its query group's extent plus the window, and finds
  a hit's cell as (q - s - lo) & (P - 1), instead of a table with a cell for every raw diagonal of its
  group and subject chunk: where the unmasked one has at least four times P cells and P is at most
  the switch's KiB at eight threads or more, at most 8,192 cells below (until #2451 4,096 at two to
  seven), and, in a band batch (`band=` in the `[X_STATS] PAIRPAR` line; the entry of the unit path
  above), wherever the subject chunk is longer than the reference table has cells (`x_band_fits`, a memory rule: with
  unmasked tables 3 fruit fly transcripts against the fruit fly genome database took 600-873 MiB, the reference
  frame loop 318). `LOSAT_X_TBXQSLICE` cuts no such batch. With `=0` every unit takes an unmasked table (until
  #2696 such batches then went to the reference frame loop). Exact by item 3's masked-aliasing argument applied to the group (`tblastx/x_pair_par.rs`
  module doc): two raw diagonals that share a masked cell lie at least P minus the group's extent,
  at least the window, apart along the subject, so the first hit of the later one leaves the cell as
  it leaves a fresh cell. A batch whose groups `LOSAT_X_TBXQSLICE`'s rule cuts keeps unmasked tables
  (the scan in slices brings a cell's diagonals out of subject order). A masked table costs one
  instruction per hit and is smaller (fewer cache lines, less memory per thread), hence the size
  rule; its limits were measured while every unit cleared its table (since #2451 the default clears
  it only at the limit of its offset). `LOSAT_X_STATS=1` prints `[X_STATS] TBXUNITMASK kib= units_masked=` (only after a TBLASTX batch; the
  `[X_SHADOW] TBXUNITMASK` line that `LOSAT_X_PAIRPARSHADOW=1` printed went with that variable).
  `tests/tblastx_band.rs` runs a band batch against a genome through the binary. Measured
  (workstation node 1, 16, 8, 4 or 2 booked cores or one, each run after a 3 s warm-up of its cores,
  order rotated, medians of 8 runs, every report equal across arms and to NCBI BLAST+ 2.17.0 where
  it ran; with the size rule of that time, at most 4,096 cells at two to seven threads), against
  `=0`: band batches against longer subjects, which ran the reference frame loop:
  Sakai 1-500,000 x MG1655 at 16 threads 57.27 -> 5.34 s (x0.093; max RSS 217 -> 226 MiB, NCBI 315 MiB
  in 3,433 s), 3 fruit fly transcripts (2,005 bases) against the fruit fly genome database x0.351
  at 16 threads and x0.549 at 8 (311 MiB, NCBI 360), Sakai 100,001-101,900 x MG1655 x0.273 / x0.297 /
  x0.531 at 16 / 8 / 2 (21 -> 24 MiB, NCBI 91); small groups against long subjects, which took
  unmasked tables: Sakai 100,001-101,500 against the fruit fly genome database x0.853 / x0.865 at 16
  / 8 threads with max RSS 784 / 570 -> 309 MiB (NCBI 356 MiB: above NCBI before), against MG1655
  x0.800 (110 -> 24 MiB), Sakai 1-100,000 x MG1655 x0.987 at 16 threads (143 -> 61 MiB, NCBI 130),
  x1.000 at 8, Sakai 1-50,000 x MG1655 x1.000 (125 -> 40 MiB); at four and two threads Sakai
  100,001-103,000 and 1-10,000 x MG1655 (tables of 2 and 4 Ki cells) x0.941 / x0.923 and x0.971 /
  x0.957, Sakai 100,001-101,500 x0.964 / x0.895 (50 / 41 -> 24-25 MiB), while 1-50,000 and 1-100,000
  (32 and 64 Ki cells, left unmasked there) lose 0.2-0.9 % masked; Sakai 1-30,000 x MG1655, a band
  batch, x0.256 / x0.447. The groups the rule
  leaves unmasked (Sakai 1-300,000 and 1 Mb x MG1655) ran as before (x1.000-1.001; against the binary
  before the switch x0.992-1.004, instructions +0.06-0.25 %). With `=512` the groups of 100,000
  letters (Sakai 1-300,000 x MG1655) ran x1.008-1.012 (165 -> 143 MiB; NCBI 224); at one thread
  masking only adds the instruction (x1.006 on Sakai 1-100,000). Five to seven threads were not
  measured. Prefetching the masked tables (`LOSAT_X_TBXPREFETCH=2`) was slower (x1.008-1.028).
- `LOSAT_X_TBXLUT=1` (TBLASTX, memory; in the strict set since 2026-10-18, on by default;
  added off unless set in #262) the full lookup table of a query batch, the table of the
  reference frame loop (the batches the unit path's gates, among them
  `LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS`, or its guard send back), filled in place from per-cell counts by the builder of BXLUT /
  BPLUT (`x_tbx_build_ncbi_lookup` in `tblastx/lookup/backbone.rs`, `x_build_direct` in
  `x_lut_direct.rs`; same appends in the same order, so the same table field by field) instead of
  being copied out of one chain per cell. The chain builder holds every chain, and
  the arena blocks the chains left when they doubled (LUTARENA), until the table is complete (NCBI
  frees each chain as it copies it); with `-threshold +inf` (NCBI's INT_MIN: every word) all chains
  grow in step and the dead blocks are never reused. Diagnostics mode keeps the chain builder; every other full
  table is built in place (class always since #2430, not recorded by `LOSAT_X_REACH`).
  `LOSAT/tests/tblastx_ref_lut.rs` compares reports with and without the switch; a unit test of `x_lut_direct.rs`
  compares the table with the chain builder's field by field and checks that the
  direct builder declines none of three matrices at word sizes 2 to 4.
  Another matrix than BLOSUM62 or another word size than 3 (item X2e of line RG, 2026-11-14; before, those tables
  always took the chain builder): TBLASTN's builders without chains (`backbone.rs` `x_table_without_chains`: the lean
  build, no neighbour memo kept after it, and for `-word_size 4` the joint builder of 32-bit indices, one task).
  `-window_size 0 -word_size 4 -threshold 1` on the arch pair (one thread, ws, medians of 3): max RSS 483 -> 210 MB
  (NCBI BLAST+ 2.17.0 368 MB), 3.95 -> 0.62 s; `-threshold 2` 341 -> 159 MB (NCBI 281); `-word_size 2` and BLOSUM45
  at `-threshold 1` no more memory and less time (0.26 -> 0.17 s, 0.24 -> 0.20 s). The default paths' instructions
  x0.99999-x1.00002 of dev (five programs, five runs each). `tests/tblastx_ref_lut.rs`
  `the_one_hit_loop_reports_the_same_at_other_word_sizes_and_matrices` (word sizes 4 and 2, BLOSUM45, one and four
  threads) and the unit test `tblastx_and_tblastn_tables_of_other_matrices_and_word_lengths_equal_the_chain_builders`.
  Measured: 3 kb of the option-sweep query against the sweep subjects at `-threshold +inf` with the
  reference loop (then run with `LOSAT_X_PAIRPAR=0`, a variable that no longer exists), one thread: max RSS 1,069 -> 475 MB, 8.20 -> 7.00 s (NCBI
  589 MB, 9.19 s); the whole sweep input 14.2 -> 3.31 GB (NCBI 5.86 GB). On the batches the cost rule of the
  unit path sent back (measured before #2451 removed that rule) it took x0.95-1.00 of the chain
  builder's time; max RSS 23 -> 19 MiB on 40 kb x 3,000 cDNAs, 15 -> 17 MiB on 5 kb x 3,000 cDNAs
  at 8 threads (the default before both: 21 and 19 MiB).
- TBXUNGAP (graduated 2026-10-26, in the set since 2026-10-18; no variable; always on, every target, the
  wasm32 builds (LOSAT Web) since 2026-10-19; the reference walks stay as the fallback below) the
  two-hit ungapped extension (`extend_hit_two_hit_with`, NCBI `s_BlastAaExtendTwoHit`: the word loop and the
  `s_BlastAaExtendLeft` / `s_BlastAaExtendRight` walks) reads its scores from one 256 x 256 byte table
  (`q << 8 | s`, the scores of `get_score` for every two bytes, `BLAST_SCORE_MIN` stored as -128) and runs
  each walk in a function of its own (`tblastx/extension/x_two_hit_fast.rs`, exactness argument in its
  header): 18 instructions a step on the left and 19 on the right, against 22 and about 30 (the reference
  calls `get_score`, which tests both codes and multiplies for the row, and its right walk reloads its
  bounds from the stack). Same counts, positions, statements and exit tests; an X-drop outside 1..=127 or a
  word that does not fit runs the reference, and so does the debug output. All callers (the unit path and
  the reference frame loops) go through it. Measured against the dev binary before it (workstation, node 1
  without other timed runs, 8 alternating rounds, medians of the per-round ratios, reports and max RSS
  identical): MelaMJNV x PemoMJNVA 1 thread x0.978, AP027131 x AP027133 (code 4) 1 thread x0.971 and 8
  threads x0.984, Sakai x MG1655[0:1 Mb] (code 11) 8 threads x0.988. perf stat at 1 thread: AP027131 x
  AP027133 instructions 72.2 -> 69.0 G, cycles 34.9 -> 34.1 G (about 100 instructions and 25 cycles fewer
  per extension). What is left of an extension is the latency of its first query loads and the
  mispredicted exits of the walks (`LOSAT_X_TBXEXTBATCH` takes the first).
  wasm32 (plan v4 line W, item W7): until 2026-10-19 the wasm32 builds kept the 16-residue v128 walks of
  `two_hit.rs`, which take each lane out of the vector and call `get_score` for it, so every step was the
  reference's scalar step. With the table, Node 26 (V8 TurboFan), warm searches of the LOSAT Web threaded
  and serial reactors, all arms in one process alternating search by search (6 rounds), CPU time per stage
  from `perf` (cpu-clock) in each search's window, divided by the stages the change does not touch
  (linking, SEG, reports, statistics, sorting) because this machine's CPU time moves by up to 2x with core
  placement. Against dev fd75dd9f (medians of 6 rounds, rounds faster in brackets): AP027131 x AP027133 (code 4)
  8 threads extension x0.772 (5/6), whole search x0.916 (5/6); serial reactor x0.807 (5/6), x0.913 (5/6);
  MelaMJNV x PemoMJNVA 8 threads x0.889 (6/6), x0.977 (4/6); serial reactor x0.846 (6/6), x0.957 (6/6);
  every report identical. (The method's noise: the same unchanged code read x0.92-1.02.)
- `LOSAT_X_TBXFEWGROUPS=1` (TBLASTX, speed and memory; in the strict set from the pull request that added it,
  2026-10-31; `=0` turns it off) the unit path takes as few context groups as the pool can use: each group
  scans every subject frame and has its own tables, and the groups serve only parallelism. A batch wants enough
  groups for two units per thread on the longest subject's share of the bases (`x_groups_wanted`: one at up
  to 3 threads, three at 8 threads on one subject, one with subjects enough), and takes them where it extends over at most
  2^17 letters (`X_FEW_GROUPS_LETTERS`); a longer batch keeps its six groups (its diagonal tables would outgrow the
  cache: 100-300 kb queries x1.03-1.05 in one or three groups). A group boundary only decides where the concatenated query is cut, so reports do
  not change. A group build's blocks of 64 KiB or more took the capacity glibc maps (`x_group_capacity`, until pull
  request #2039; since then a batch's group tables are carved from its regions, `utils/x_regions.rs`): batches are
  built on the pool's threads, and those blocks held the arenas' high water.
  Measured 2026-10-31 on the workstation against dev 305acb26 (a node 0 core with its HT sibling idle at 1 thread,
  node 1 CPUs 32-39 at 8, warmed 3 s before every run, arm order rotated, one warm-up round + 8 rounds, medians of the
  per-round ratios, time / max RSS; every report identical between the arms; with this switch come the unit path for
  other matrices and their sentinel walks). 40 x 40 phage genomes of 43 kb (`Autographivirales.40`, BLOSUM45,
  ViPTreeGen's options): 1 thread x0.581 / x0.746 (80.2 -> 46.7 s, NCBI 81.4 s), 8 threads x0.505 / x0.819 (13.4 -> 6.8 s,
  NCBI 18.0 s). The same with BLOSUM62: x0.802 / x0.970, x0.566 / x0.673. `Begomovirus.40`: x0.648 / x0.906, x0.721 / x1.201.
  MelaMJNV x 2 viruses: x0.525 / x0.581, x0.213 / x0.527. Sakai 50 kb x MG1655: x0.855 / x0.925, x0.998 / x0.898.
  10 fly transcripts x zebrafish cDNA database: x0.738 / x0.957, x0.681 / x0.957. 3 fly transcripts x fly genome database:
  x0.984 / x1.000, x0.894 / x0.989. 50 cDNAs x 1 Mb: BLOSUM62 x0.804 / x0.814, x0.966 / x0.626; the 8 other matrices x0.576-0.824
  / x0.751-1.228, x0.145-0.325 / x0.732-1.527. AP027131 x AP027133 (code 4) keeps six groups: BLOSUM62 x1.008 / x0.987,
  x1.012 / x1.005 with x0.9991 of the instructions and x1.006 of the cycles, the same with `=0` (code layout); other matrices
  x0.510-0.849 / x0.421-0.749, x0.092-0.518 / x0.445-1.008.
- `LOSAT_X_TBXUNGAPSENT=1` (TBLASTX, speed; in the strict set from the pull request that added it,
  2026-10-25; `=0` turns it off) the two-hit ungapped extension (TBXUNGAP's table walks, above) with
  walks that the sentinels stop instead of a bound (`two_hit_sent_walks` in
  `tblastx/extension/x_two_hit_fast.rs`, exactness argument in its header): a query context's buffer
  and a subject frame's are `[0, residues.., 0]` (NCBI's NULLB at each end, blast_util.c:438-453), and
  the table scores code 0 against anything as -128, so a step on a sentinel stops either walk where the
  reference's bound stops it (the step does not raise the best and makes `best - score >= 128 >
  x_drop`), with the same best, length and stop position. The word loop and the walks (two steps a
  loop) are inlined into the callers' extension code (the unit path's `x_hit`, the batched `resolve`,
  the reference frame loops). Acts in native builds where the batch's query contexts carry both
  sentinels (checked once per batch) and the unit's subject chunk is its whole frame (frames of at
  most 5,000,000 residues, `MAX_DBSEQ_LEN`, so subjects up to 15 Mb; a longer frame is searched in
  chunks whose ends are residues) of at most `i32::MAX / 64` bytes (no score wraps at +63, the largest
  score of a table). A matrix other than BLOSUM62 takes the same walks on its byte table
  (`TbxScore::sent_two_hit`, `sent_two_hit_of`, read at `q << 5 | s`; since DI-16, 2026-10-31) where code 0
  scores -128 against every letter in it (`MatrixWalkTable::x_sentinels_stop`). An X-drop
  outside 1..=127 runs the reference, and so does the debug output (and, in the reference frame
  loops, a word that does not fit; the unit path's words are the scan's hits, which fit). In
  the unit path the switch acts on the units of the branch-free hit loops (`LOSAT_X_TBXHITBF`): each
  unit takes one of two instances of the loop's function (`scan_unit_bf`, `scan_unit_batched_bf`,
  `scan_unit_sliced_bf`, `const SENT`, chosen once per unit), and the instances without the walks
  are dev's machine code (normalized `objdump`: `scan_unit_bf`, the masked unit scans, `flush`,
  `resolve_early`; the instances with batched extensions store one field more per unit). The units
  of the other hit loop (`LOSAT_X_TBXHITBF=0`, the probes of `LOSAT_TIMING` and `LOSAT_X_STATS`) run
  without it, so timings taken with those variables do not include it; the reference frame loops test
  at every call. wasm32 (LOSAT Web) keeps TBXUNGAP's walks (plan v4 line W).
  Measured 2026-10-25 on the workstation against dev f24d161f, the binary before the switch (node 1
  without other timed runs, CPU 40 at 1 thread and CPUs 40-47 at 8, their HT siblings idle, warmed
  3 s before every run, arm order reversed every other round, one warm-up round + 8 rounds, medians
  of the per-round ratios; every report identical between the arms): AP027131 x AP027133 (code 4)
  1 thread x0.950 (7.56 -> 7.19 s, 8 of 8 rounds below 1; cycles x0.950, instructions x0.924) and
  8 threads x0.968 (1.524 -> 1.474 s, 8 of 8; cycles x0.957); MelaMJNV x PemoMJNVA 1 thread x0.963
  (1.030 -> 0.992 s, 8 of 8; instructions x0.936); Sakai x MG1655[0:1 Mb] (code 11, the batched
  scan in slices) 8 threads x0.979 (11.96 -> 11.71 s, 8 of 8; cycles x0.967, instructions x0.919).
  With `=0` the instructions equal dev's (x1.0000 in all four) and so does the time (x0.997-1.002).
  Max RSS equal but for Sakai at 8 threads, 743 MiB with the switch against 884 MiB for dev and
  `=0` in every round (the switch allocates nothing). On AP027131 x AP027133 at 1 thread the
  extension (31.9 million calls) took 235 cycles a call in dev (`walk_left`, `two_hit` and
  `walk_right`, 30.6 % of the cycles in `perf record`) and 38 fewer with the switch (from the cycle
  totals), about 197; what is left is the latency of the first query loads and the mispredicted
  exits of the walks (as in TBXUNGAP).
  From DT1-10 (2026-11-21) the walks are the key walks of BLASTP and BLASTX (item SC2e, #940), shared in
  `algorithm/common/x_key_walk.rs`: the score and the step are one `i64` (`score << 32 - (i + 1)`
  after step `i`), so one comparison keeps the best and its length, and the word loop adds the same
  keys (`KeyTable`, `(t << 32) - 1` at `q << 5 | s`, beside BLOSUM62's table and each
  `MatrixWalkTable`). The keys hold the scores of the bytes below 32, so a batch or a frame takes the
  path only if every byte of its buffers is below 32 (`letters` in `sent_contexts` and
  `sent_frame`); a frame's letters (NCBISTDAA 0..=27) and the sentinel always are. The frame's
  check reads the whole buffer, so it runs once for each chunk where the units are listed
  (`XUnit::sent_frame`), not in every unit: run in each unit's `x_unit_sent` (twice, the dispatch
  and its assertion), it cost ViPTreeGen's Autographivirales.40 the gain (cycles x1.003 of dev
  against x0.97 without it).
  On dev 92e2a3044 (one booked core of workstation node 1, `-num_threads 1`, outputs identical):
  ViPTreeGen's Autographivirales.40 (`-matrix BLOSUM45`) 45.01 -> 43.72 s wall (x0.971; cycles x0.971,
  instructions x0.911), max RSS the same (25,976 -> 25,968 KiB); the other TBLASTX cases x0.990 to
  x1.002 in cycles; blastp and BLASTX, which run the moved walks, the same instructions (cycles
  x0.983 to x1.005). Numbers: `tool-speed-20261115/results/dt19/ab4`.
  Since BP-C10T (2026-12-29) the left walk is taken up one letter before the word with the word loop's
  sums, as in `LOSAT_X_BPUNGAPSENT` (one function, `x_key_walk::word_and_left_walk`):
  only a word whose scores fall by the X-drop is read again.
- `LOSAT_X_TBXHITBF=1` (TBLASTX, speed; in the strict set from the pull request that added it,
  2026-10-19; `=0` turns it off) the hit loop of the unit scan of the unit path (`scan_unit`, the
  batched scan of `LOSAT_X_TBXEXTBATCH`, and, from the next pull request (2026-10-19), the scan in slices
  of `LOSAT_X_TBXQSLICE`, `scan_unit_sliced`; `tblastx/x_tbx_hitbf.rs`, exactness argument in its header) takes
  the two outcomes most hits end in, too far (`diff >= window`: `last_hit = s + window`) and overlap
  (`diff < wordsize`: nothing), from one subtraction, `d = s - last_hit` (too far: `d >= 0`; a
  candidate: `d + window - wordsize` in `[0, window - wordsize)`, one unsigned compare), and writes the
  cell's next value chosen without a branch (`s + window`, or the value it read);
  a flag-1 cell or a hit past both tests goes to the per-hit body as before (one branch, rarely taken).
  The loop walks the batch by pointer and the prefetch of `LOSAT_X_TBXPREFETCH` reads its entry ahead
  without a bound test. Acts on a unit when `1 <= wordsize < window` and its subject chunk + window is
  below 2^29 (the batch guard `last_hit_fits` already keeps the unit path inside it); a unit outside runs
  the loop before the switch. With `LOSAT_TIMING` or `LOSAT_X_STATS` (their probes count every outcome)
  the units run the loop before the switch, so timings taken with those variables do not include it.
  On AP027131 x AP027133 at one thread 80 % of the hits are too far and 16 % overlap, and the too-far
  test was mispredicted 0.14 times per hit (v4-R6 REPORT). Measured (workstation, node 0, the booked
  cores warmed 3 s before every run, arm order reversed every other round, 6 rounds, medians of the
  per-round ratios against the dev binary before the switch, every report identical, max RSS equal):
  AP027131 x AP027133 (code 4) 1 thread x0.792 (10.59 -> 8.39 s; cycles x0.792, instructions x0.867,
  mispredicted branches x0.537) and 8 threads x0.851; AvCLPV x PsCLPV 1 thread x0.873 and 8 threads
  x0.937; MelaMJNV x PemoMJNVA 1 thread x0.786 and 8 threads x0.874; Sakai x MG1655[0:1 Mb] (code 11,
  the batched scan) 8 threads x0.857 (22.15 -> 19.14 s), measured before `LOSAT_X_TBXQSLICE`, which now
  cuts that query's groups at 8 threads. With the loop in the scan in slices too (workstation node 1, 8
  booked cores warmed 3 s before every run, arm order reversed every other round, 6 rounds, medians of
  the per-round ratios, every report identical, max RSS equal), against dev with the loop in the two
  other scans only: Sakai x MG1655[0:1 Mb] 8 threads x0.784 (15.76 -> 12.34 s; cycles x0.742,
  instructions x0.890, mispredicted branches x0.412); AP027131 x AP027133 8 threads (not cut) x1.001;
  `=0` on Sakai x0.994 (instructions x1.000). With `=0` the reports are the same and the
  loop before the switch runs, but its build differs in inlining from the binary before the switch:
  instructions x1.000 / x0.989 / x0.982 on the three pairs above at one thread, time x0.98-0.99.
  A first form of the test from the v4-R6 probe (`2s - 2 last_hit` against two constants) kept both
  constants on the stack and was 3-4 % slower at one thread.
  On wasm32 (LOSAT Web; the switch acts there too) the loop runs, from 2026-10-20, as
  `x_hits_bf_split`: a function of its own, `x_hits_bf_run`, takes the too-far and overlap hits up
  to the first hit for the per-hit body, which its caller then runs: the same cell reads and writes
  and calls of the per-hit body, in the same order. In the one loop V8's optimized code (TurboFan)
  kept the table, the bounds and the loop pointer in stack slots (the inlined per-hit body needs
  every register): 28 instructions per too-far or overlap hit, 6 of them stack reads and writes;
  split, V8 inlines `x_hits_bf_run` into its caller and unrolls its loop 4 times, 18 instructions
  per hit without stack slots (no value of that loop lives across a call). Native builds keep the
  one loop (same machine code). Measured on Wasm (Node 26, the threaded and serial reactors, every
  arm in one process, warm searches alternating, the `perf` CPU of a stage divided by that of the
  stages no arm changes (linking, SEG, report, statistics, sort) in the same search, per-round
  ratios, every report identical; v4-W DECISIONS 33 and 36): the switch against `=0` on dev
  7e73ec9c, scan stage x0.62-0.75 and whole search x0.77-0.91 (AP027131 x AP027133, MelaMJNV x
  PemoMJNVA, AvCLPV x PsCLPV at 1 and 8 threads, NZ_CP006932 against itself at 8 threads); the split
  loop against the one loop, the loop's function x0.87-0.93 (AP027131 x AP027133 at 1 and 8 threads,
  MelaMJNV x PemoMJNVA at 8 threads) and whole searches x0.97-0.99.
- `LOSAT_X_TBXHITSTEP=1` (TBLASTX, speed; in the strict set from the pull request that added it,
  2026-11-24; `=0` turns it off; `tblastx/x_tbx_hitbf.rs` `x_hits_steps`, `x_hits_run`, `x_hit_step`,
  `x_entry`, `steps_on`, the `STEP` instances of `scan_unit_bf` and the batched and sliced scans;
  `tblastx/x_pair_par.rs` `XCells::lowest_diagonal`): the branch-free hit loop of
  `LOSAT_X_TBXHITBF` writes a flag-0 cell's next value before the candidate test (`s >= raw` unsigned is
  `d >= 0` with both below 2^29; a candidate has `d < 0`, so its cell gets back the word it held before
  the per-hit body runs as before), finds an unmasked cell from 64-bit offsets (the table's address
  minus the unit's lowest diagonal `lo = q_min - (s_len - 1)`, an exact integer in (-2^29, 2^31), plus
  `q - s`), and takes two hits a step, the per-hit body called from one place after the run of hits it
  stopped (the form of the Web's `x_hits_bf_split`). Cause removed: the loop is issue-bound on the
  workstation's Ice Lake cores, 20 issue slots per hit before; the 32-bit cell address (two more
  instructions for the hit and the prefetched one), the candidate compare that LLVM repeated after the
  branch to keep the select, and the loop's count and branch once per hit were about 4 of them
  (issued µops of the hit loop counted per instruction with PEBS on AP027131 x AP027133, code 4:
  4.3 fewer per hit).
  The cells' reads and writes and the per-hit body's calls are those of the loop before, in the same
  order (unit test `x_hits_bf_takes_the_reference_outcomes`: every form against the reference's
  statements on random tables, masked and unmasked, with negative and large `lo`;
  `tests/tblastx_hitbf.rs` `the_hit_steps_change_no_report`: the report of `=0` at one and two threads,
  in `scan_unit` and the batched scan, with and without the prefetch). Always: wherever
  `LOSAT_X_TBXHITBF`'s loop runs (`fits`), on every target (on wasm32 `x_hits_run` is a function of its
  own, as `x_hits_bf_run`). The switch is read once per unit by the unit path's dispatches and chooses
  between instances of the scans (`const STEP`), each with one loop: `=0` runs dev's machine code. A
  first form that read it once per batch and held both loops in each scan was slower than dev
  (AP027131 x AP027133 x1.022, its `=0` x1.034). Measured (workstation, 2x Xeon Gold 6338, node 1, one
  core, `-num_threads 1`, a warm-up and 5 rounds (VPT_auto 3), arm order rotated, medians of the
  per-round ratios against dev 2cd5a1906 built in a tree path of the same length, every output the same
  across arms): tblastx 40 Autographivirales genomes against their database (ViPTree's command,
  BLOSUM45) x0.910 (43.72 -> 39.74 s; instructions x0.910), 40 Begomovirus genomes x0.972, AP027131 x
  AP027133 (code 4) x0.993 (instructions x0.899: there the loop waits more than it issues on an idle
  core); `=0` x0.997 / x0.997 / x0.998 (instructions x1.000). tblastn and blastx (one protein x the
  human genome, 40 BUSCO proteins x yeast, 5 cDNAs and a 50 kb genome x dmel proteins), which do not
  run this loop: x0.996-x1.006. Max RSS: AP027131 x AP027133 82,272 KiB in every arm; Autographivirales
  within its run-to-run spread (dev 25.7-26.1 MB, `=0` 26.1-26.8 MB, new 26.1-27.1 MB; the loop
  allocates nothing). Wasm (the serial WASI command, one Node process, arms `=1`, `=0` and `=1` again, a
  warm-up and 6 rounds): AP027131 x AP027133 x0.974 (9.18 against 9.43 s; the second `=1` arm x0.975).
- `LOSAT_X_TBXEXTBATCH=256` (TBLASTX, speed; a value switch, in the strict set from the pull request
  that added it, 2026-10-18; x86-64, and aarch64 since perf/spd-arm-hints; `=0` turns it off) the unit scan of the unit path
  (`tblastx/x_tbx_extbatch.rs`, exactness argument in its header) holds back the two-hit extensions of
  the subjects where one unit's query-group span (the letters of the query frames the unit's hits fall
  in) has at least the switch's number of Ki letters (2 to 4,194,304; built-in 256; `=2` every unit of
  2 Ki letters or more):
  a hit that passes the two-hit test records its extension in a batch of 16, prefetches the query and
  subject lines the extension reads first and marks its cell (flag 1, the slot in `last_hit`); the
  batch is resolved by `extend_hit_two_hit_with` when it is full and at the end of the unit, its init HSPs
  saved in slot order, and a later hit on a marked cell resolves that one extension first. Each cell
  goes through the states of `scan_unit` in its order and the unit's list is the same element for
  element. The extension of a hit starts at a random position of the query group, so on a large query
  its first loads wait on memory; the batch lets them arrive while the scan goes on. Acts where the
  window leaves room for the marks (`window >= wordsize + 16`, the default 40). With `LOSAT_TIMING` or
  `LOSAT_X_STATS` (their probes) the units run `scan_unit`, so timings taken with those variables do
  not include the switch; the other subjects run `scan_unit`, whose machine code is the one before the
  switch (`=0` and the binary before it run the same instruction counts). For one query the rule holds
  from about 0.8 Mb; a batch of more than 6 contexts merges contexts into a group (`X_MAX_GROUPS`), so
  smaller queries can reach it there (not measured).
  Measured (workstation, 8 booked cores of a node without other timed runs, alternating rounds after a
  warm-up, medians of the per-round ratios, every report identical, max RSS equal), against the binary
  before the switch: Sakai x MG1655 (code 11, frames of 1.83 M letters) 8 threads x0.940 (112.9 ->
  105.9 s, 4 rounds), Sakai x MG1655[0:1 Mb] x0.926 (21.48 -> 19.89 s; x0.935 against `=0`), Sakai's
  first 0.8 Mb against it (frames of 267 k letters) x0.987; below the rule AP027131 x AP027133 and
  MelaMJNV x PemoMJNVA run the same instructions as before (76.99 G and 9.906 G at one thread). How
  the built-in was chosen (the path on every unit against `=0`, 8 threads): Sakai's first 0.4 / 0.8 /
  1.6 / 3.2 Mb and all of it against MG1655[0:1 Mb] (frames of 133 k / 267 k / 533 k / 1.07 M / 1.83 M
  letters) x1.005 / 0.985 / 0.977 / 0.956 / 0.918; MelaMJNV x PemoMJNVA (96 k letters) 1 thread
  x1.015, AP027131 x AP027133 (67 k, code 4) 1 thread x1.004 and 8 threads x0.999: 256 Ki lies between
  the span that lost and the first that gained. An 8 x i32 AVX2 lane kernel for the batch (the
  walks of 8 extensions side by side) was built and measured, and lost to this scalar resolution on
  every case (branch `exp/a5-lanes-kernel`; v4-A DESIGN_A5 §4.2).
  Linux arm64 runners (2026-12-31, one core, wall against dev 0c0bd23bd4, with the hint of `LOSAT_X_TBXPREFETCH`; in
  brackets the same with this switch at `0`): 0.9 Mb of Sakai x AP027133 x0.74-0.76 (x0.81-0.82) on Neoverse N2 and
  x0.93-0.94 (x0.98) on V3; 3.6 Mb of Sakai x 40 kb of AP027133 x0.83-0.85 (x0.89-0.93) on N2, measured before
  `LOSAT_X_TBXQSLICE` cut that query's groups on aarch64.
- `LOSAT_X_TBXQSLICE=1` (TBLASTX, speed; a value switch, in the strict set from the pull request that
  added it, 2026-10-19; x86-64, and aarch64 with a bound of its own; `=0` turns it off) the unit scan of the unit path
  (`tblastx/x_tbx_qslice.rs`, rule and exactness argument in its header) cuts a long query group into
  slices of consecutive query offsets, each with its own lookup table (the group's chains filtered to
  the slice), and scans the unit's subject chunk once per slice, in slice order, on the unit's one
  diagonal table, which is not cleared between slices. At one subject position a slice's hits touch
  cells in a window of the slice's width, which moves one cell per position: with slices of 128 Ki
  letters it is 512 KiB and stays in the core's L2, where the whole group's table (4 bytes a cell: the
  group's span plus the chunk; 7 MB for one frame of Sakai) is read from the L3 or, with 8 or 16
  threads, from memory. Each diagonal sees its hits in the same order, the table ends the same cell
  for cell and the unit's records are the same after the chunk's stable sort, so the reports are
  those without it. Unset (or `=1`), on x86-64, a group is cut into slices of at most 131,072 letters where its
  span is longer and its span times the search's threads reaches 6 Mi letters (24 MiB of tables at
  once; for one query, a frame of 1.5 Mi letters at 4 threads, 768 Ki at 8, 384 Ki at 16); below that
  the whole group's scan (with `LOSAT_X_TBXPREFETCH` where the table is large) is as fast or faster.
  On aarch64 (2026-12-31) a group is cut into the same slices where its span reaches 640 Ki letters (one query of about
  2 Mb), whatever the threads; on other targets never. On both, since 2026-12-31, a batch whose units need masked
  tables (`LOSAT_X_TBXUNITMASK`: band batches with a subject chunk longer than the reference table, such as
  a 2 Mb query against one sequence of more than 12.6 Mb) is not cut: the slices cannot use such tables, and a cut
  batch went to the reference frame loop, one thread a subject.
  `=N` (2 to 2^30) cuts every group of more than N letters into slices of at most N, whatever the
  threads (tuning and tests); at most 64 slices a group. A batch with no cut group runs `scan_unit`,
  whose machine code is the one before the switch (the binary before it, the default and `=0` run the
  same instruction counts: AP027131 x AP027133 76.99 G, MelaMJNV x PemoMJNVA 9.906 G, AvCLPV x
  PsCLPV 43.61 G at one thread); in a batch with a cut group every unit takes the sliced scan (a
  group that is not cut is one slice). In the slices `LOSAT_X_TBXPREFETCH` and `LOSAT_X_TBXEXTBATCH`
  apply their rules to the widest slice instead of the group: with 128 Ki slices neither acts
  (forced on, they lost 1.4-1.8 % at 8 threads). Each slice table has its own backbone (about 460 KB).
  With `LOSAT_TIMING` or `LOSAT_X_STATS` (their probes) nothing is cut.
  Measured (workstation, Xeon 6338, L2 1.25 MiB per core, L3 48 MiB per node; booked cores of a node
  without other timed runs, one warm-up round, then rounds alternating the order, medians; every
  report identical): Sakai x MG1655 (code 11) at 8 threads 106.1 -> 85.6 s against the binary before
  (x0.807; x0.818 against `=0`), at 16 threads 86.5 -> 62.8 s (x0.730), cycles 2.0 -> 1.5 T at 8;
  Sakai x MG1655[0:1 Mb] at 16 threads x0.690, at 8 x0.801; Sakai's first 3.2 Mb (frames of 1.07 M
  letters) at 8 threads x0.961; at one thread, below the rule, the same code. How the rule was chosen
  (slices on every group against `=0`): 64 / 128 / 256 / 512 Ki letters on Sakai x MG1655[0:1 Mb] at
  16 threads x0.696 / 0.690 / 0.716 / 0.693 (max RSS +149 / +26 / +8 / +1 MB), at 8 x0.797 / 0.801 /
  0.836 / 0.797; with 128 Ki, Sakai's first 1.6 Mb at 8 threads (4.3 M letters x threads) x1.005, its
  first 0.8 Mb x0.997, Sakai x MG1655[0:1 Mb] at one thread x1.015 (2 threads x1.006; 4 threads x0.724,
  a node with other runs). Max RSS of Sakai x MG1655 at 8 threads: +51 MB on one node, +262 MB on the
  other (2.0 -> 2.26 GB), equal with `MALLOC_ARENA_MAX=1` (1956 vs 1948 MB): glibc's per-thread arenas
  keep what the units free, and the peak lies in the stage after the scan.
  On Linux arm64 runners (2026-12-31, wall against dev 658aeb42f8, one and four threads, every report identical): Sakai
  x 300 kb of EDL933 x0.80-0.86 and x0.73-0.81 on Neoverse N2, x0.78 and x0.80 on V3; 2.1 Mb of it x0.87-0.91 on N2
  and x0.92-0.94 on V3; max RSS +4-5 %. Below the bound the slices are not worth it: 0.9 Mb x0.92-0.99 on N2 but
  x1.02-1.04 on V3. Slices of 64 Ki letters are faster on N2 (Sakai x0.67-0.79), but on V3 they lose 3-12 % at 0.7 and
  0.9 Mb, with max RSS +7-13 %; slices of 32 Ki are slower on V3 than those of 128 Ki throughout.
- PAIRLUT (graduated 2026-10-22; no variable, no `LOSAT_X_PAIRLUTSHADOW`; class conditional, the name
  stays in `GRADUATED` for the reach table; it was in the strict set) TBLASTX: the lookup tables of
  the unit path, one per context group, built directly from the query instead of being filtered out
  of the batch's full table, which is then not built: for each group the exact-match index of the
  group's lookup locations, then the count, layout and fill passes of BXLUT's builder
  (`tblastx/lookup/x_pair_lut.rs`, exactness argument in its header), the groups in order on the
  calling thread (tuning only: `LOSAT_X_PAIRLUT_POOL=1` builds them on the search pool, a few ms
  faster per batch and more memory). The reference code holds a stub (the full table's header fields
  and `longest_chain`, no entry). The rule stays: it acts for a batch that PAIRPAR's `decide` sends to
  the units, decided before the lookup build by the function `prepare` decides with; the run stops if
  `prepare` disagrees or if the reference frame loop would scan the stub. The fallback stays: the
  reference builder and `build_groups` run when the unit path does not run (gate, guard),
  in diagnostics mode, and when a lookup location does not lie inside one group (`prepare` then builds
  the groups from the full table; no input is known to reach that case, so the branch is kept as the
  fallback). `LOSAT_X_STATS=1` prints `[X_STATS] PAIRLUT batches_direct= groups= fallback=`;
  `LOSAT_TIMING` prints one `x_pairlut` line (the direct build; it is part of `build_lookup`, and
  `sublookup` of the `x_pairpar` line is 0). The shadow (`LOSAT_X_PAIRLUTSHADOW=1`: the full table and
  `build_groups` as well, every group table, `q_min` / `q_max`, the stub's header and the contexts
  compared, the first difference stopping the run) went with the variable; the unit tests of
  `x_pair_par.rs` (`direct_groups_equal_build_groups_*`) still compare the direct groups with
  `build_groups`.
- BXPAR, BXPOOL, BXBATCH, BXCHUNK (graduated 2026-10-22; no variables; class conditional, the names stay in
  `GRADUATED` for the reach table; they were in the strict set) BLASTX scheduling. Their rules stay:
  - BXPAR: query-chunk, redo and per-context SEG parallelism on the search pool of 2+ threads (each stage with its
    own condition: several chunks, several matches, for SEG a batch searched with the pool inside); 1 thread runs
    the serial reference stages. The contexts' SEG, the contexts' statistical blocks of a batch searched whole and
    the chunks' setup of a split query are item sets (`utils/xitems.rs` `x_map`, shared with the TBLASTX work
    board): the batch's thread takes the items in order, the pool's idle threads the next ones, and the batch's
    thread runs no other job of the pool while it waits for them, so these steps never wait for another batch's
    search (since 2026-11-27, line M4b item 5; SEG ran in
    parallel only from 60,000 letters, as a `par_iter` whose waiting thread ran other batches' searches and
    redo helpers: 19.6-52.8 s of SEG for 5 batches of q200k `-use_sw_tback` at `BATCH_SIZE` 40000, 16 threads);
  - BXPOOL: one pool for all query batches of the run at 2+ threads (1 thread: the per-batch path);
  - BXBATCH: with that pool, several small query batches searched together, output in input order (2+ threads and
    several query batches);
  - BXCHUNK: 64 subjects per worker in a wave of the pool (`search::X_BX_CHUNK`; 1 thread: one subject at a time).
  `LOSAT_X_BXWAVE` (tuning of the waves without BXCHUNK) went with them: nothing reached it.
- `LOSAT_X_BXFLOW=1` (BLASTX, speed; in the strict set since 2026-10-17, by the Owner's rule of that
  day that a speed-up lands on by default (DEFAULT_ON_POLICY_20261017 D4): on by default, `=0` turns it
  off; acts with several query batches at two or
  more threads, natively; the Web reactors keep the waves): the queued query batches are searched as a flow
  instead of waves of `threads x 4` (`blastx/native.rs` `x_flow`). Each batch becomes a rayon task once
  `threads` batches follow it; the last `threads` batches of the input are searched with the pool
  inside, side by side (the waves search their tail one batch after another). The reading thread
  writes warnings and reports in the reader's order as the results arrive, keeps at most
  `threads x 4` batches read and unwritten, and runs pending tasks itself while it waits. Reports,
  warnings, their interleaving and the stop at a failing batch do not change
  (`tests/blastx_flow.rs`). With `LOSAT_TIMING=1`: `[TIMING] blastx_flow: batches= alone= main_jobs=
  main_job_time .. blocked ..`. Measured against the yeast proteome (`-db`, `-evalue 1e-5`, ws node 1,
  three rounds): 800 fly 2L cDNAs at 16 threads 0.71-0.84 of the waves' time (and 0.87-0.95 of NCBI
  BLAST+ 2.17.0 `-db`), at 8 threads 0.84-0.87; 50 cDNAs (9 batches) at 16 threads 0.56-0.58, at 8
  threads 0.76; 5 cDNAs (one batch) 1.00. Timed again for the default set (2026-10-17; dev 7a5a7f87 with
  `BXSCANBF` and `BXDIAG` on, the build before the short-subject fix; node 1 CPUs 56-63, 8 threads, one arm at a
  time, the order rotated, 3 rounds; every output the bytes of NCBI BLAST+ 2.17.0 `-db`): 800 cDNAs 7.93-8.18 s
  against 9.59-9.75 s with `LOSAT_X_BXFLOW=0` (0.82-0.84; NCBI 13.09-14.24 s), 50 cDNAs 0.430-0.435 s against
  0.586-0.592 s (0.73-0.74; NCBI 1.09-1.10 s), 5 cDNAs (one batch) 0.086-0.089 s against 0.088-0.092 s (1.00); max
  RSS 69.6-71.8 MB against 66.9-67.2 MB on 800 cDNAs (NCBI 124-128 MB), 43-44 MB against 42-43 MB on 50.
- `LOSAT_X_BXSUBJFLOW=1` or `=k` (BLASTX, speed; in the strict set since 2026-10-17, in the pull request that added
  it: on unless `=0`; `k` from 2 to 65,536 subjects per task, otherwise 64; acts on the subject
  loop of a query batch searched as one chunk, `-db` and `-subject` alike, at two or more threads when there are more
  than `k` subjects, no diagnostic stage traces the subjects and `-window_size` plus twice the longest subject is at
  most 2^28; the chunks of a longer query are searched side by side on the pool, one chunk per thread
  (BXPAR's rule), unless `LOSAT_X_BXCHUNKFLOW` below keeps them in order, each with the flow): the subjects
  are searched as a flow of tasks of `k` consecutive subjects instead of waves of `threads x 64`
  (`blastx/x_subject_flow.rs`, exactness argument in its header). The other threads of the pool search tasks up to `4 x threads` ahead (`utils::xahead`, each helper
  on its own diagonal table) and the loop's thread takes the tasks in order, or searches one itself when no helper has
  started it, and hands the subjects to the sink in subject order with the waves' calls; a wave waits for its slowest
  worker and then for the hand-over on one thread. Above the 2^28 bound (a diagonal table of 1 GiB or more) the waves
  run: there an offset could pass 2^30, where the bit-field wrap of the entries makes a table's history matter.
  Shadow: `LOSAT_X_BXSUBJFLOWSHADOW=1` searches every task again on the loop's own table and stops at a difference
  of the subject results or of the first refused subject; at exit `[X_SHADOW] BXSUBJFLOW tasks_compared=N (subject
  results identical)` (`tests/blastx_subject_flow.rs`). Measured 2026-10-17 on the workstation (16 / 8 physical cores
  of one node with their HT siblings idle; DB-6's BX-t10: the first 10 zebrafish transcripts of the DB-5 q100 set,
  10.9 kb, against Swiss-Prot `-db`, one query batch; a warm-up then 3 rounds, the order reversed in round 2; every
  output the same bytes as NCBI BLAST+ 2.17.0 `-db -num_threads 1`): at 16 threads 5.23-5.30 s with `=0` (the waves),
  2.30-2.33 s with `k = 64` (2.36-2.45 s with 16, 2.44-2.51 s with 4), NCBI `-db` 2.53-2.63 s; at 8 threads
  7.09-7.14 s, 3.887-3.896 s and 4.116-4.122 s; max RSS unchanged (226 MB, NCBI 289-297 MB). The waves' own lines
  (`LOSAT_TIMING`) at 16 threads: 563 waves, 4.27 s, of which the waves' longest tasks 4.00 s against a mean of
  2.02 s (with 1,024 subjects per task still 3.34 against 2.03 s: the work clusters in oid ranges).
- `LOSAT_X_BXCHUNKFLOW=1` (BLASTX, speed and memory; in the strict set since 2026-10-23, in the pull request that
  added it: on unless `=0`; acts on a query batch split into chunks (one query of at least
  19,410 letters, `blastx/split.rs`), `-db` and `-subject` alike, where `LOSAT_X_BXSUBJFLOW` would run (above) and
  there are at least 256 subjects per thread and 2,048 subjects in all): the chunks are searched one after another
  with the subject flow on the whole pool, as one flow of tasks across the chunks (`x_subject_flow::run_chunks`;
  since #2077, when `LOSAT_X_BXCHUNKCROSS` was folded in, the only form of the in-order case; entry below),
  instead of side by side, one chunk per thread (BXPAR's rule; `=0`). A query of five chunks used five threads of
  sixteen. Exactness: the switch only chooses between two schedules of the same chunk loop; the chunk waves hand
  the sink every chunk, subject and chunk end in the order of the serial loop, and the flow is checked by
  `LOSAT_X_BXSUBJFLOWSHADOW` (which now also compares every task of every chunk of a split query;
  `tests/blastx_subject_flow.rs`). Memory: one chunk's lookup table and the pool's diagonal tables at a time,
  instead of one of each per chunk of a wave. The rule (`x_subject_flow::chunks_in_order`, in subjects so that
  `LOSAT_X_BXSUBJFLOW=k` does not move it): with fewer subjects per thread the flow leaves threads idle in each
  chunk, and with fewer subjects in all each chunk's setup on the loop's thread (its lookup table, about 5 ms,
  and the helpers' start) outweighs it at two to four threads. Measured 2026-10-23 on the workstation (16 / 8 /
  4 / 2 / 1 physical cores of node 1 with their HT siblings idle, `--membind=1`, cores warmed 3 s before each
  run, 3 pairs with the order alternated; every output the same bytes across arms, and for bx50k the same bytes
  as NCBI BLAST+ 2.17.0 `-db -num_threads 1`; a probe binary that chose the schedule by a variable): bx50k
  (fly 2L 800,001-850,000, five chunks, against the 30,802 fly proteins `-db -evalue 1e-5`) at 16 threads
  2.44 s with the chunk waves, 0.95 s in order (NCBI `-db` 1.63 s), at 8 threads 2.45 and 1.63 s (NCBI
  2.76 s), max RSS 71 and 34 MiB (NCBI 91-96 MiB); 1 thread unchanged (11.28 / 11.31 s); instructions the same
  (93.0 G); 2L slices of 20-300 kb (2-30 chunks) x0.18-0.91 at 8 and 16 threads, max RSS 31-43 MiB against
  45-182 MiB. With few subjects the waves win and the rule keeps them: stride subsets of the fly proteins with
  512 / 1,024 / 2,048 subjects in order lost up to x1.80 at 16 threads (30 chunks x 512), x1.18 at 8 (512), and
  x1.04 / x1.01 at 2 threads (30 chunks x 512 / 1,024); `AP027131.fasta` against the 543 proteins of
  `AP027133.faa` (`-subject`, 68 chunks) x1.20 at 8, x1.49 at 16 threads. Under the rule no measured case is
  slower; the subsets with 2,048 subjects at 2-8 threads x0.68-0.99, with 4,096 at 16 threads x0.51-0.97.
  This pull request's binary against its base, 3 pairs on the same cores (whole node 1 for 32 threads): bx50k at 32 /
  16 / 8 threads 2.45 -> 0.76 / 0.95 / 1.62 s (x0.310 / x0.388 / x0.656), max RSS 71 -> 34-36 MiB, at one thread
  x1.004 with the same instructions; with one chunk per batch (the 10 transcripts of BX-t10 against Swiss-Prot at 8
  and 16 threads, 1,000 short reads against Swiss-Prot at 16) x0.996-1.000; the `-subject` case above x0.988-1.002
  (kept on the waves).
- `LOSAT_X_BXCHUNKCROSS` (BLASTX, speed at 2+ threads; in the strict set from the pull request that added it,
  2026-10-27) was folded into `LOSAT_X_BXCHUNKFLOW` with #2077 (Owner 2026-12-09, Q-S3=A: the conditional speed
  switches folded into one form; `docs/decisions/SWITCH_APPROVALS.md`). A run ignores the variable. The chunks
  `LOSAT_X_BXCHUNKFLOW` keeps in order run as one flow of tasks across the chunks (`x_subject_flow::run_chunks`);
  the in-order loop with one subject flow per chunk, which it replaced, was beaten or tied at every thread count
  measured (below), and is gone. The flow across chunks: task `c x tasks + t` is task `t` (64 subjects) of chunk `c`;
  the helpers search up to 16 tasks per thread ahead of the loop's thread within its chunk (the loop it replaced: one
  `utils::xahead` loop per chunk with 4 tasks per thread ahead, then the next chunk's Karlin blocks and lookup table
  on that thread alone). A chunk's setup (the loop's statements before its subject loop: `score_block`, the lookup
  table, the check of its diagonal tables' length, `subject_parameters`; a function of the chunk alone; each thread
  makes its diagonal table when it first searches a task of a chunk of another length) is made by the loop's thread
  when it reaches the chunk, once it has ended the chunk before, so one chunk's setup is alive at a time. The
  tasks offered are those of the loop thread's chunk only, offered once its setup is being made: the helpers stop at
  each chunk's end while the loop's thread hands the chunk's last tasks to the sink, and those that take the next
  chunk's first tasks wait for its setup. Every chunk's contexts' Karlin blocks (one item per context) and its lookup
  table, built in one part per thread (at most 8; the partitioned build of `LOSAT_X_BXBUILDPAR`), are passes posted on
  a build board (`x_clut_par.rs` `XBuildBoard`), whose items the loop's thread and the helpers waiting for the setup
  take, in place of tasks of the pool, so no helper loop not yet started runs inside the build and waits there for the
  setup it is building; a helper that finds no item spins a little, then sleeps on the board until a pass is posted or
  the setup is made. The `board=N` field of the flow's `LOSAT_TIMING` line counts the passes posted, one Karlin pass
  and the build's passes per chunk (item M8-FIX-DPPX7 of line RG-X, pull
  request #2229; before it a chunk's setup was made by the first thread that needed it or ahead by a helper within
  2 x threads tasks of the end of the loop thread's chunk, at most two setups alive at a time, and only the first
  chunk's table was built in parts, so a split query's later tables were built on one thread; the measurements below
  are of that form, whose helpers searched across a chunk's end). Exactness: a task's value depends
  on its chunk and subjects alone (the module comment's argument for the diagonal tables holds
  across chunks), the loop's thread makes the sink calls in the
  serial loop's order (per chunk `chunk_start`, its subjects, `chunk_end`; a chunk without a valid context gets
  `chunk_start` only), and a setup that fails returns its error after that chunk's `chunk_start`, where the loop met
  it. `LOSAT_X_BXSUBJFLOWSHADOW` compares every task of every chunk (`tests/blastx_subject_flow.rs`: 30,000 letters
  x 3,422 subjects at 2 / 3 / 8 threads, with `LOSAT_X_BXBUILDPAR=0` and with `LOSAT_X_BXCHUNKFLOW=0`, all equal
  to one thread). Why 16 tasks per thread: in the ordered flow a task much slower than the others (a subject with many
  hits) holds the loop's thread at its place while the helpers search the rest of the window; with 4 per thread
  they ran out of tasks and spun in `sched_yield` (fly 2L 50 kb at 16 threads: 1.6 s of system time in a 0.69 s
  run); with 16 they seldom do (0.08 s), and the tasks held at once stay few (only subjects with hits are kept).
  The one-chunk subject flow (`x_subject_flow::run`) keeps 4 per thread. Measured 2026-10-27, when the switch was
  added, on the workstation
  (node 1, the first n physical cores with their HT siblings idle, `--membind=1`, cores warmed 3 s per case,
  rounds in rotated arm order, medians of the per-round ratios; every output the same bytes as dev's and, for the
  50 kb slice, as the progress board's d26), dev dfe8a461 against this change (d7eb5b30, the gate's binary): fly
  2L 800,001-850,000 (five chunks) x the 30,802 fly proteins `-db -evalue 1e-5` at 16 threads 0.684 -> 0.570 s
  (x0.833, 8 of 8 rounds), system time 1.58 -> 0.08 s, max RSS 16 -> 25 MiB (NCBI `-db` 91-96 MiB); 32 threads
  0.555 -> 0.401 s (x0.723); 8 threads x0.882; 4 / 2 / 1 threads x0.947 / x1.003 (rounds 0.997-1.010) / x1.000;
  S(16) (one thread / 16 threads) 11.43 -> 13.71. 2L slices of 20 kb (two chunks) and 150 kb (15 chunks) at 16
  threads x0.894 and x0.799 (system time of the 150 kb slice 4.93 -> 0.13 s). The cross-chunk flow with 4 tasks
  per thread ahead (a prototype) gave only x0.973 at 16 threads (system time 1.59 s); 32 or 64 per thread gave the
  same times as 16. 800 cDNAs x the yeast proteins at 16 threads `-subject` x1.000 (0.999-1.001), `-db` x1.000
  (1.000-1.003), `-db` at 32 threads x0.997 (0.995-1.006); max RSS at 16 threads +7 MiB (70 -> 79, 65 -> 72), at
  32 threads 90 -> 91 (NCBI 143-154 MiB; the v4-MF floor of the 800-cDNA `-db` row at 16 threads is about 85).
- `LOSAT_X_BXTASKRES=1` (BLASTX, speed at 2+ threads; in the strict set from the pull request that added it: on
  unless `=0`; no condition of its own: it acts on every subject flow, `x_subject_flow::run` and `run_chunks`, i.e.
  where `LOSAT_X_BXSUBJFLOW` runs): a flow's task ends after `k` subjects (as before) or before the subject that would
  take the task's residues past `k` times the mean subject length (`XTasks::Cut`), so a run of long subjects stored
  next to each other is spread over several tasks. The bounds come from the subjects' lengths (the records, the
  stored sequences, or with `-db` read in blocks the index, 16,384 lengths per read); with `-db` read in blocks they
  are made once per run for each `k` and shared (`XStreamDb::x_task_starts`). Where the lengths cannot be read (an
  index read error) the grid of `k` subjects is kept, so the reader's error comes where it did before: an error path,
  not a second form (class always since #2077; `LOSAT_X_REACH` records nothing for it). Exactness:
  only which thread computes which subjects changes; a task's value depends on its chunk and subjects alone and the
  loop's thread makes the sink calls in subject order (`x_subject_flow.rs` header); `LOSAT_X_BXSUBJFLOWSHADOW`
  compares every task (`tests/blastx_subject_flow.rs`: task counts of the cut and, with `=0`, of the grid; a unit
  test of the bounds). Why: the ordered flow ends when its last task ends. Fly 2L 50 kb x the 30,802 fly proteins:
  task 400 of each chunk (subjects 25,600-25,663, the isoforms of dumpy, about 20-23 kaa each) holds 248,369
  residues against a median task of 38,410 and took 42-60 ms against a median of 4 ms (local probe), and in the last
  chunk it ran alone for the last 21 ms of a 0.58 s run at 16 threads (about 2 of 16 CPUs busy). Cut by residues the
  largest task holds 42,344 residues (547 tasks per chunk instead of 482) and the tail is gone. Measured 2026-10-28
  on the workstation (node 1, the first n physical cores with their HT siblings idle, `--membind=1`, cores warmed
  3 s per case, rounds in rotated arm order, medians of the per-round ratios; every output the same bytes as dev's,
  the 50 kb slice also as the progress board's d26), dev 4403cc12 against this change: 50 kb slice x the fly
  proteins `-db` at 16 threads 0.580 -> 0.562 s (x0.965, 0.928-0.983, 8 of 8 rounds), 32 threads x0.910, 8
  threads x0.997, one thread x1.000 (S(16) in the same run 13.51 -> 13.95); 20 kb and 150 kb slices at 16
  threads x0.910 and x0.976; 800 cDNAs x the yeast proteins at 16 threads `-subject` x0.995, `-db` x0.998, `-db` at
  32 threads x0.991; with the switch off the same binary gives dev's times (x0.987-1.003). Max RSS at 16 / 32
  threads of the 50 kb slice 26 -> 20 / 28 -> 19 MiB. A second run with the gated binary (12 rounds): 16 threads
  0.571 -> 0.549 s (x0.962, 0.959-0.968, 12 of 12), S(16) 13.70 -> 14.29; the capped few-subject rows (800 cDNAs x
  2 / 8 / 50 yeast proteins, AP027131 x 10 / 50 proteins, 16 and 32 threads) x0.986-1.031, each within its
  per-round spread (`k` is 1 on the 2 and 8 protein rows, so the cut changes no task there).
- `LOSAT_X_BXKAPPAFIT=1` (BLASTX, memory at many threads; in the strict set from the pull request that added it: on
  unless `=0`; acts on every batch end at 2+ threads that redoes composition, one formula with no cut-off, class
  always since #2077; with as many matches as threads or more it gives one worker per thread, as `=0`): the
  batch end makes `min(threads, matches)` composition-redo workers (`runtime.rs`, `x_kappa_workers`)
  instead of one per pool thread; with fewer matches than threads one speculative batch holds every match and each
  match takes the worker of its position (with as many matches or more, the thread's own, as before). Why: each
  worker is a full redo state (`KappaState::x_for_thread`: the redo parameters, a gapped-alignment scratch and a
  composition workspace), made per batch end; a `-subject` search of 800 fly cDNAs against a few yeast proteins at
  32-64 threads made 32-64 of them at every batch end for a handful of matches, from several batch ends at a time
  (the capped batch flow), and the threads' arenas kept that memory. Exactness: a worker's state does not change a
  match's result (`x_speculate_match` redoes in stream order a result that read a predecessor's matrix); with fewer
  matches than threads `x_batch` (32 per worker, at least 64) holds every match, so positions name distinct workers;
  `tests/blastx_unit_cap.rs` compares reports with the switch on and off at 2, 4 and 8 threads for 3, 10 and 40
  subjects and the batch flow, and reads the workers from `LOSAT_TIMING` (`pool_ends`, `workers` of
  `blastx_batch_end_*`): one query of 9,000 letters against 3 proteins, one batch end with 3 matches, has 3 workers
  at 4 and 8 threads (4 and 8 with `=0`) and 2 at 2 threads (as `=0`). Measured 2026-10-29 on the workstation, dev
  ec91ea18 against this change, max RSS as the peak `VmHWM` sampled every 2 ms (`ru_maxrss` at 24-64 threads reads
  9-31 MiB below it); every output the same bytes in every arm. Against NCBI BLAST+ 2.17.0 (node 0, 3 rounds, NCBI
  `-subject` at one thread in the same window, the same bytes as NCBI's): 800 fly cDNAs x 8 / 50 / 200 yeast proteins
  `-subject` at 32 threads 82.2 / 87.2 / 97.9 -> 79.5 / 81.6 / 83.3 MiB (NCBI 81.3 / 82.0 / 83.7), at 64 threads 112.6
  / 131.5 / 161.4 -> 106.8 / 113.4 / 116.5, still above NCBI at 48 and 64 threads (the rest is per-thread live memory:
  kept diagonal tables, scratch, 48-64 arenas). Time and max RSS in the same runs (node 1, the first n physical cores
  with their HT siblings idle except at 64 threads, `--membind=1`, cores warmed 3 s per case, arms dev / new / `=0`
  rotated per round, medians of per-round ratios; run 3 12 rounds on 26 cases, run 4 16 rounds with an exact end time
  on 10): where the switch acts, max RSS 800 cDNAs x 200 proteins at 64 / 32 / 16 threads x0.716 / x0.855 / x0.968, x
  50 proteins x0.865 / x0.930 / x0.981, x 8 proteins at 64 / 32 threads x0.954 / x0.972 (lower in 12 of 12 and 14-16
  of 16 rounds), the proteome `-db` at 64 threads x0.933, AP027131 x 10 proteins at 16 threads x0.989; AP027131 x 50
  proteins at 64 threads and the proteome `-subject` at 16 threads x1.002 / x1.007 (new / `=0` x1.001 / x1.010: batch
  ends that are not the peak). Time x0.962-1.002 on every case (800 cDNAs x 2 / 8 / 50 / 200 proteins, AP027131 x 10 /
  50, the proteome `-subject` / `-db`, AP027131 x AP027133, fly 2L 50 / 150 kb `-db`; 1-64 threads), each within its
  per-round spread; the three run-3 readings above x1.01 (x 2 proteins at 16 threads x1.014, AP027131 x AP027133 at 32
  x1.017, x 8 proteins at 64 x1.011) were run 3's clock, which moved in 2.35 ms steps, and read x0.990-0.997 in run 4.
  The switch is not reached on 800 cDNAs x 2 proteins (no batch end with two matches) and takes the reference side on
  AP027131 x AP027133 and the fly rows.
- `LOSAT_X_BXREDOFLOW=1` (BLASTX, speed of the composition redo; in the strict set from the pull request that
  added it: on unless `=0`; acts wherever the redo's matches are redone ahead on the pool, `LOSAT_X_BXPAR`'s rule: a
  batch end in a pool of 2+ threads with 2 or more matches, not `-use_sw_tback` in e-value
  mode): the matches ahead are redone as a flow (`utils::xahead`, `runtime/kappa_batch.rs`) instead of in fork-join
  batches of 32 matches per worker. The loop's thread offers the next 32 x workers matches as it walks the stream
  (those the early-termination test will let through even after each match already offered whose best E-value is at
  or below its heap's cutoff has filled that heap; at a match that only those offered matches would end early the
  offers stop until the loop has passed them, and the `=0` batches end there: `XPending`), each worker (one per
  thread of the pool, as for the batches, at most one per match: the loop's thread keeps one) takes the next match
  offered, and the loop takes a match's result when it reaches it, redoing other offered matches while one is still
  being redone; the helpers leave once every match is taken, and a thread with nothing to redo spins, yields, then sleeps
  50 us at a time (`Ahead::x_new_napping`; a wasm thread keeps yielding). Why: each batch waited at its join for its longest redo; with
  one batch end live the threads stood idle there (BLASTX `-use_sw_tback`, 200 queries of q200k against the 40
  proteins of `ov_atha` at BATCH_SIZE 40000 and 4 threads: 2,103 matches in about 20 batches, 662 s of user time in
  222 s of wall time, 74 % of the threads). Exactness: a match's result does not depend on the worker or the time it
  is redone (`x_speculate_match`: a result that read its predecessor's matrix is dropped and the match is redone in
  stream order, as with the batches); the loop tests and inserts in stream order as before.
  `tests/blastx_unit_cap.rs` compares the reports with the switch on and off at 2, 4 and 8 threads with one thread's,
  including two short hit lists where early termination skips most matches while the flow's ring wraps, and
  `LOSAT_TIMING`'s `ahead=` counts the matches the flow redid ahead; `runtime/kappa_batch_tests.rs` runs both forms in
  one process and compares every field of the hit lists and the loop's early-termination decisions.
  Measured 2026-11-24 on the workstation, dev 9be4c0c5f against this change (f86e3e90e) and the same binary with `=0`
  (node 1, n threads on n physical cores, 3 rounds in rotated order, medians of per-round ratios; every output the same
  bytes in every arm and the same as NCBI BLAST+ 2.17.0's). Wall time, this change / dev: one 9,000-letter piece of
  AP027131 against 595 proteins, `-use_sw_tback -max_target_seqs 3`, at 2 / 4 / 16 threads x0.704 / x0.656 / x0.998;
  200 queries against the 40 proteins of `ov_atha`, `-use_sw_tback`, BATCH_SIZE 40000, at 4 / 8 / 16 / 32 threads x0.974
  / x0.959 / x0.986 / x0.854, at the default batch size and 8 threads x1.007; 6 pieces of 60 kb of AP027131 against the
  595 proteins, `-max_target_seqs 5`, at 4 / 8 / 16 threads x0.885 / x1.037 / x1.000 (runs of 0.2-0.5 s; `=0` read the
  same x1.037 at 8); 16 and 32 pieces of 100 kb at 16 and 32 threads x0.918 / x0.948; AP027131 against 543 proteins at
  2 / 8 threads x0.939 / x0.983; 800 fly cDNAs against 6,600 yeast proteins at 32 threads, `-subject` / `-db`, x0.971 /
  x0.975; EDL933 against AMRProt (ABRicate's call) at 8 / 32 threads x1.000 / x0.998; 100 kb of AP027131 against
  Swiss-Prot at 32 threads x1.003. A second run (7 rounds, 8 cores): the BATCH_SIZE 40000 row with 16 threads on 8 cores
  x0.962 (6 of 7 rounds), at 8 threads x0.963 (7 of 7). Max RSS: the fly rows x0.699 / x0.722, the 100 kb pieces x0.832 /
  x0.925, the BATCH_SIZE 40000 row at 32 threads x1.057 and the 9,000-letter row at 2 threads x1.123 (each below its time
  gain), the others x0.95-x1.01. CPU time (user + system) x0.97-x1.01, except the 9,000-letter row at 2 threads (x1.083:
  the second thread now redoes matches). A thread that waits sleeps after spinning and yielding, which keeps the
  system time at 0.3-2.0 s a run where waits that only yield took 6-13 s (BATCH_SIZE 40000, 32 threads); with 16 threads
  on 8 cores the yielding form was 2 % faster (6 of 7 rounds) for 2-6 s more system time a run.
  The guess counts the matches offered ahead since 2026-11-25 (branch `feature/np-bxredo-fill`, no switch: it changes
  which matches are offered, not a result). Before, a short hit list let the whole window be offered while the heaps
  were empty: 1 x 9,000 x 595 `-use_sw_tback -max_target_seqs 3` on 4 CPUs of the workstation (release f6efadb67, 2
  runs) redid 119-131 matches ahead at 4 threads and 204 at 8 for the 32 the loop redoes, in 0.77-5.16 s of wall time
  against 0.79 s at one thread (`=0` 4.4-5.8 s), and under `-C instrument-coverage` the test took hours (nightly
  coverage cancelled at 240 min). With it every match redone ahead in the two short-hit-list rows of
  `tests/blastx_unit_cap.rs` was one the loop took (12 runs at 2, 4 and 8 threads), that row took 0.48-0.53 s
  (`=0` 0.52-0.60 s) and 8 x 4,000 x 595 `-max_target_seqs 1` the same 0.06-0.09 s, with the same bytes.
  Since 2026-11-29 (no new switch; scheduling only), active flows register on a run-scoped board
  (`runtime/x_redo_board.rs`, `XRedoBoard`): each helper job keeps claiming open matches while
  `starting_batches == 0` (re-picking the open batch with the most remaining unclaimed matches and
  re-checking `starting_batches` before every match, waking up to `min(open, threads - 1)` helpers in
  parallel only when `x_announce_while` opened work, and returning to Rayon when nothing is open or a
  newly spawned batch is waiting to start via `XStartingBatch`), a waiting owner in `Ahead::take_or`
  helps another active batch instead of idling, and per-thread `KappaState` scratch workers live in
  cache-line-padded per-thread slots (`thread_workers`, `seed_thread_worker`, `take_worker`,
  `OwnerKappa`) pinned by `rayon::current_thread_index()` and rebound across batches (`XKappaTemplate`,
  `KappaState::x_rebind` with `Arc::ptr_eq` fast path) so concurrent batches share at most `threads`
  grown `GapAlignScratch` / `SwMatchScratch` instances without migrating allocations across threads or
  glibc arenas. Before, `threads - 1` monolithic `xahead::work` helper tasks per batch held pool
  threads inside the first batch until it drained, starving newly spawned batches, idling while its
  ring filled or a helper finished one long match, and growing per-batch scratch buffers. Measured
  2026-11-29 on the workstation (node 1, CPUs 32-47, 3-arm interleaved `d`=`ebb0ea465f` / byte-copy
  null `e` / `f`=`d140525e6e`; paired per-round medians, null arm not used as tolerance; every output
  byte identical across all 324 runs and matching NCBI BLAST+ 2.17.0): 200 queries of q200k against
  40 proteins of `ov_atha`, `-use_sw_tback`, `LOSAT_BLASTX_BATCH_SIZE=40000` (6 rounds) at 4 / 8 / 16
  threads wall x0.981 / x0.959 / x0.960 (6/6, 6/6, 5/6 rounds faster; VmHWM x0.969 / x0.950 / x0.944,
  -1.22 / -2.75 / -3.34 MiB), default batch size at 16 threads (16 rounds) wall x0.991 (11/16 faster;
  VmHWM x0.919, -6.93 MiB); 1 x 9,000 x 595 `-use_sw_tback -max_target_seqs 3` at 4 threads (36 rounds;
  bimodal in all arms, fast <12.6 s / slow >=12.6 s: `d` 12/24 at 12.125 / 13.465 s, CPU 28.01 s; null
  `e` 8/28 at 11.890 / 13.550 s, CPU 29.18 s; `f` 8/28 at 12.140 / 13.515 s, CPU 27.80 s) wall paired
  x1.006 inside bimodal null x1.019 (`f/e` x0.994), VmHWM x0.998 (-0.08 MiB; `max(maxrss, VmHWM)`
  x1.000; live heap peak 9.49 MiB < `d` 9.55-9.57 MiB with 4 total `KappaState`s vs `d`'s 5); 6 pieces
  of 60 kb against 595 proteins (`-max_target_seqs 5`) at 16 threads (6 rounds) wall 0.14 s matching
  null (paired x1.038 = null x1.038 at 10 ms resolution, CPU geomean x1.000), VmHWM x0.914 (-3.85 MiB);
  800 fly cDNAs against 6,600 yeast proteins at 16 threads (16 rounds) wall x1.003 (+10 ms, null
  x1.000, CPU geomean x1.003; `blastx_batch_end_alone` in-order loop wall including waits 5.005 ->
  3.881 s, `main_jobs` 503 vs `d` 399, `instructions:u` +0.046%), VmHWM x0.894 (-6.63 MiB); EDL933
  against AMRProt at 16 threads (16 rounds) wall x1.003 (+30 ms, null x1.002, CPU geomean x1.004;
  `instructions:u` -0.029%), VmHWM x1.002 (null x1.003). In a follow-up 2x2 `.text` placement split
  on node 1 after merging `origin/dev` `8353b8d5b2` (head `e52a6c6b10`; 5 arms `d`/`e`/`dP`/`f`/`fP`,
  16 rounds interleaved each on `flys 16t` and `edl 16t`, all 160 runs byte-identical to NCBI 2.17.0,
  where the four hot scan symbols `x_word_finder_fused_sent`, `x_cross_drain_w128`,
  `x_scan_cells_avx2_cross`, and `x_cross_flush_cold` shifted by `+0x4000` instead of R3b's `+0x3f80`,
  `dP` linked `d` at `f`'s exact scan addresses `.text=0x484f80`, and `fP` linked `f` at `d`'s
  `mod 0x10000` alignment `.text=0x48d900`): `edl 16t` flipped to `f/d` paired x0.9977 (med x1.0000,
  geo x0.9997, `f < d` 11/16, null `e/d` x0.9989, CPU geo x0.9998, VmHWM x0.9988) and `fP/d` paired
  x1.0000 (geo x0.9998), while `dP/d` reproduced wall geo x1.0034 / CPU geo x1.0034 (`dP < d` 3/16,
  `perf stat cycles:u` x1.0046 at `instructions:u` x1.0000); `flys 16t` dropped to `f/d` paired x1.0016
  (med x1.0017, geo x1.0012 < null `e/d` geo x1.0018, CPU geo x1.0016 < null x1.0018, `f < d` 5/16 =
  null 5/16, VmHWM x0.8959 / -6.53 MiB, `perf stat cycles:u` x1.0023 at `instructions:u` x1.0009;
  `LOSAT_TIMING` `blastx_batch_alone` `sum` 24.01 -> 23.87 s with `batch_end` 3.30 -> 2.74 s and
  `scan_par` 20.33 -> 20.76 s), `fP/d` lost the remaining wall/cycle delta completely (paired x1.0000,
  med x1.0000, geo x0.9996, CPU geo x0.9994, `fP < d` 6/16, VmHWM x0.8943 / -6.67 MiB, `cycles:u`
  x1.0002 at `instructions:u` x1.0008, `batch_alone sum` 23.81 s), and `dP/d` stayed x1.0000 paired
  (geo x0.9986, CPU geo x0.9993, `cycles:u` x1.0008).
- `LOSAT_X_BXDIAGKEEP=1` (BLASTX, memory; in the strict set from the pull request that added it, 2026-10-24: on
  unless `=0`; acts wherever `LOSAT_X_BXSUBJFLOW` searches a chunk's subjects, and on the
  chunk subject tasks of `LOSAT_X_BXUNITCAP` below; no rule of its own, class always since #2077: both places
  already require `-window_size` plus twice the longest subject at most 2^28):
  each helper of the subject flow runs on the diagonal table its thread keeps (one of the chunk's length and window,
  else a new one, `search/x_bx_mem.rs` `XDiagSlot`) and gives it back when it ends, instead of one table per pool
  thread made by the searching thread for each chunk. A batch searched with the pool inside (the batch flow's last
  batches, a batch with a long query) made `threads` tables of next_pow2(letters + window) x 4 bytes on one thread,
  128 KiB each for a batch of 10,002 bases: 4 MiB per batch at 32 threads, kept in that thread's glibc arena.
  Exactness: a subject's computation depends on the subject and the chunk alone, not on the table's history, while
  no diagonal offset passes 2^30 (`x_subject_flow.rs` module comment, the bound the flow already requires).
- `LOSAT_X_BXGAPKEEP=1` (BLASTX, speed and allocations; in the strict set from the pull request that added it,
  2026-12-29: on unless `=0`; class always, no rule of its own): each worker keeps the interval tree and the DP
  memory of the gapped stage (`blastx/preliminary.rs` `XGapped`, in the worker's diagonal table) from one subject
  to the next instead of making and dropping both for every (query chunk, subject) pair with an initial HSP (NCBI
  keeps the DP memory per thread, `BlastGapAlignStruct`, and makes the tree for each subject); the chunk tasks of
  `LOSAT_X_BXUNITCAP` hand theirs from task to task through one list for the split query, and the ordinary
  traceback (`-comp_based_stats 0`) keeps one for a query batch. So a search makes at most one per thread for a query
  batch that is not split, for each chunk of a split query, and in the capped waves for all chunks of the split query.
  On threaded Wasm, whose allocator has one lock, these two objects took 58-60 % of the lock's waits
  at 8 and 16 threads (100 genes x Swiss-Prot). The scratch is dropped when the search of the query batch or chunk
  ends, so it is not held through the redo and the traceback. It saves little where a query batch meets few subjects
  with an initial HSP.
  Exactness: the tree is emptied and takes the next subject's bounds and grid cells before each use
  (`reset_with_bounds_cells`, the values a new one got), and each extension starts by clearing what the last one
  wrote in the DP memory (the vector kernels, `XdropScratch::reset`) or writes each cell before it reads it (the
  scalar port), as it must between two HSPs of one subject; the unit test
  `a_kept_scratch_gives_what_a_new_one_gives` compares both, HSP by HSP, on subjects of mixed lengths, and
  `tests/blastx_gap_keep.rs` the reports with the frozen NCBI ones, with it and with `=0`; the counts below are
  checked for the subject flow and for a split query's capped tasks (`tests/blastx_subject_flow.rs`,
  `tests/blastx_unit_cap.rs`). With `LOSAT_X_STATS=1` the line `[X_STATS] BXGAPKEEP started= made=`
  counts the gapped stages and ordinary tracebacks started and the scratches made for them (as many with `=0`).
  Evidence (ws, node 1, timed lease, 2026-12-29, dev 9edf132533, medians of 3 rounds, the same reports; `=0` within
  7 % of dev). Wasm in Node: 100 genes x Swiss-Prot 16.02 -> 14.36 s at 8 threads, 16.45 -> 7.66 at 16, 20.34 -> 7.55
  at 32; 400 genes (one run) 45.62 -> 26.70 s at 16 and 65.53 -> 26.03 at 32 (NCBI 42.28 and 27.41); a 650 kb genome
  x 1,711 proteins 1.94 -> 1.14 s at 16; 400 genes x 2 proteins and one thread within 3 %; max RSS -2.5 to +1.6 %.
  Native: 100 genes x Swiss-Prot x0.98 at 1 to 32 threads (20 genes at one).
- BXLUTPOOL (graduated 2026-10-27, in the set from the pull request that added it, 2026-10-24; no variable; always
  on; every word-size-3 table built in place, outside diagnostics mode; since `LOSAT_X_BXPOOLN1`, 2026-10-26, only in
  searches of two threads or more; the unpooled build of a one-thread search, `x_build_direct`, stays) (BLASTX,
  memory): the lookup tables
  are built with one set of neighbour lists shared by all threads (filled on first use as each thread's memo was,
  `tblastx/lookup/x_lut_direct.rs` `XSharedMemo`), and on vectors kept between builds: a table's backbone, overflow
  and pv vectors when the table is dropped (`blastx::seed::Lookup`'s drop), and the build's counts, layout and fill
  vectors and its exact backbone (chains and slabs) after the build, each cleared and zero-filled to the new table's
  sizes as calloc gives them, grown to n + n/4 where short. Each thread kept its own neighbour memo (about 1.1 MiB)
  and every thread that built a table kept a table's worth (3-6 MiB) in its arena after the table was freed. The
  pool holds as many sets as tables and builds were alive at once. The table equals `x_build_direct`'s (unit test
  `pooled_tables_equal_the_reference_on_kept_vectors`: smaller and larger tables in turn, two alive at once, a
  change of matrix).
- `LOSAT_X_BXUNITCAP=1` or `=K` (BLASTX, memory; in the strict set from the pull request that added it, 2026-10-24:
  on unless `=0`; a value switch, K from 2 to 4,096, otherwise 8; acts with more than K threads, `LOSAT_X_BXDIAGKEEP`
  on, and K units with tasks for every thread): at most K query batches are searched
  at a time by the batch flow (`LOSAT_X_BXFLOW`), each with the pool inside (its subjects as the subject flow),
  instead of one batch per thread. The flow counts the batches being searched, not the batches not yet written:
  it reads up to 4K batches ahead of the writing (`x_bx_mem::flow_bound`), so a slow batch at the head of the
  output does not stop the others; a search that ends spawns the next batch itself instead of waiting for the
  writing thread; and the subject flow's helpers inside a capped batch leave once every task of the chunk is
  claimed (`xahead::Ahead::x_new_leaving`) instead of waiting, spinning and yielding, for the batch's thread. The
  chunks of a split query (`LOSAT_X_BXPAR`) are searched in waves of K, each chunk's subjects as tasks of 16 on the
  pool, instead of waves of one chunk per thread. The lookup tables alive at once are then at most K (and K more for
  a split query inside a batch of the flow), whatever the number of threads. Exactness: schedule only; the batch
  flow writes every batch where the waves wrote it and searches a capped batch with the function it uses for the
  batches it searches with the pool inside; a chunk's subject tasks keep the subjects with something for the sink
  in subject order and the replay gives the sink the calls of the serial chunk loop (`tests/blastx_unit_cap.rs`:
  reports equal to all of them `=0` with K = 2 and 3 at 4 threads, each part off, 16 batches with K = 2, a split
  query, `-db`). With `LOSAT_X_BXCAPFILL` (below) the capped units' subject tasks are smaller with few subjects
  (at most 64 in the batch flow, 16 in the chunk waves, as here) and the cap needs no task for every thread. Measured
  2026-10-24 on the workstation (node 1, CPUs 32..32+n-1 with their siblings and the rest of the node idle,
  `--membind=1`, 5 rounds after a warm-up in rotated order, medians; max RSS = max(`%M`, sampled VmHWM); every
  report the same bytes across arms; the pull request's first commit against dev 7164b5f7): bx_800 (the 800 fly
  2L cDNAs against the 6,600 yeast proteins, `-subject -evalue 1e-5`) at 1 / 8 / 16 / 32 threads x0.994 / 0.967 /
  0.976 / 0.953, max RSS 29 / 79 / 132 / 272 -> 29 / 71 / 83 / 108 MiB (NCBI 2.17.0 `-subject` 154 MiB); the same
  with `-db` at 32 threads x0.960, 265 -> 108 MiB; bx_ap (`AP027131.fasta` against the 543 proteins of
  `AP027133.faa`, `-query_gencode 4`: one query of 68 chunks) x1.000 / 0.973 / 0.944 / 0.964, 32 / 68 / 102 / 164
  -> 35 / 65 / 71 / 85 MiB (NCBI 95 MiB; at one thread the pool keeps a table and a build set that glibc unmapped
  before). The parts (prototypes, against all three `=0`): BXDIAGKEEP and BXLUTPOOL alone x0.974-0.994 with bx_800
  at 32 threads 274 -> 210 MiB (one table per thread still alive at once); BXUNITCAP with K + 1 unwritten batches,
  helpers waiting for the batch's thread and only the writing thread spawning batches cost bx_800 x1.07-1.14 at
  16-32 threads, which the three parts of the capped flow above remove.
- `LOSAT_X_BXCLUTCAP` (BLASTX `-task blastx-fast` and `-word_size` 5 to 7, memory: `LOSAT_X_BXUNITCAP`'s K at most 3,
  or ceil(threads / subjects) where that is more, with the compressed lookup table; in the strict set from 2026-10-31)
  was folded into `LOSAT_X_BXW4CAP` on 2026-11-30 (Owner, `docs/decisions/OWNER_DECISIONS.md`): the compressed table
  keeps to that switch's K = 1 as the 4-letter table does (its entry below). A run ignores the variable. The entry
  and its evidence (the choice of K = 3 on Trinity x Swiss-Prot and four other cases, 2026-10-31) are in the history
  of this file (dev 163c55221).
- `LOSAT_X_BXW4CAP=1` or `=K` (BLASTX `-word_size` 4 to 7 and `-task blastx-fast`, memory; in the strict set from the
  pull request that added it, 2026-11-12: on unless `=0`; a value switch, K from 1 to 4,096, otherwise 1; acts where the
  4-letter lookup table of `-word_size 4` or, since 2026-11-30, the compressed lookup table of `-word_size` 5 to 7 is
  used and `LOSAT_X_BXUNITCAP` is on): `LOSAT_X_BXUNITCAP`'s K is at most this K, whatever the threads and the subjects
  (the 4-letter table had at first the clause ceil(threads / subjects) where that is more, removed on 2026-11-14), and a
  capped unit of such a table is left ceil(threads / K) threads, also where its subjects are one task (no
  `ONE_TASK_SHARE` bound), on which its table is built in parts (`LOSAT_X_BXBUILDPAR`; `blastx/x_bx_mem.rs`). With
  K = 1 one query unit is searched at a time with all the threads, as NCBI searches one query chunk at a time; the
  batch flow keeps K units live under this rule as under `LOSAT_X_BXUNITCAP` alone. A form of #1893 (2026-12-04)
  kept 2K live at K = 1, so that the next unit built its table and scanned beside the batch end of the one before
  (its redo and traceback, which hold its matches): `-word_size 4` then took 1.02 to 1.27 times the maximum RSS
  (1.10 or more in 13 of 15 cases) in 0.96 to 1.02 of the time (ws node 1, 5 rounds, 15 cases of 50 to 800 cDNAs x
  scer_pep, the yeast proteins or Swiss-Prot at 4 to 32 threads; reports equal to NCBI's in every arm), so the pull request keeps K live. The
  order of the report is the writing order of the units and of the subjects' tasks, as for `LOSAT_X_BXUNITCAP`, so
  reports do not change (`tests/blastx_unit_cap.rs`: 4 threads with the switch on, `=0` and every BLASTX memory switch
  off, several batches, one subject task per batch, a split query, any number of subjects; `tests/blastx_fast_flat.rs`:
  the compressed table at 3, 4 and 8 threads with the switch on, `=0` and `=3`, many subjects and one). A 10,002-base batch's 4-letter table and its search hold about 90 MB (K = 8
  less K = 1 over 7 units at 8 and 16 threads; NCBI builds one table per query chunk). With the table built by stripe
  of cells (line NP, SC9b-3; release build, ws node 1, 32 cores, 2 rounds, reports equal in every arm and to NCBI's),
  at 8 / 16 / 32 threads: 50 cDNAs x scer_pep K = 1 0.77 / 0.47 / 0.36 s and 148 / 154 / 174 MB, K = 8 (`=0`) 0.79 /
  0.41 / 0.27 s and 764 / 803 / 730 MB, NCBI 7.73 / 7.21 / 7.05 s and 237 / 234 / 230 MB; 800 cDNAs K = 1 16.5 / 9.9 /
  7.0 s and 325 / 421 / 495 MB, K = 8 15.4 / 7.9 / 4.9 s and 1,088 / 1,207 / 1,232 MB, NCBI 48.2 / 27.8 / 33.8 s and
  1,563 / 2,338 / 4,404 MB; 800 cDNAs x `-subject` 50 yeast proteins K = 1 6.8 / 4.9 / 3.9 s and 301 / 329 / 338 MB,
  K = 8 5.0 / 2.8 / 2.2 s and 706 / 893 / 1,236 MB (NCBI, one thread with `-subject`, 143 s and 386 MB). A rule the
  Owner approved as a deadline fallback (2026-11-12, `docs/decisions/SWITCH_APPROVALS.md`) and kept at K = 1 (Owner,
  2026-11-13), until the table's memory is reduced in shape (line NP, SC9b).
  The compressed table (2026-11-30): it had a K of its own, `LOSAT_X_BXCLUTCAP` (3, or ceil(threads / subjects) where
  that is more, and a batch of one subject task left 2 threads), under which the tables of large query batches were
  alive side by side: 1.7 to 3.8 times NCBI's maximum RSS (two batches of two 8,714-base queries, `-word_size 5
  -threshold 5`, 8 threads: 6,410 MiB, NCBI 3,252 MiB). The Owner chose K = 1 for it (2026-11-30, `docs/decisions/OWNER_DECISIONS.md`), from
  the numbers of ws node 1 (8 threads, 5 rounds, reports equal in every arm): that run 3.21 s and 3,249 MiB instead of
  9.68 s and 6,410 MiB; the same queries at `-threshold 11` x scer_pep 1.00 s and 472 MiB instead of 0.97 s and 919
  MiB (NCBI 529 MiB); `-task blastx-fast` runs of many small batches under a second 1.23 to 1.33 times the time
  (+0.08 s) with half the memory (cDNAs x scer_pep 0.48 s and 31 MiB instead of 0.39 s and 59 MiB, NCBI 94 MiB at one
  thread). With the small-batch stalls removed in the same change (ws A/B of 2026-12-05, 0d2d2defde against
  7602de283d, ws node 1, 32 cores, 5 rounds, reports equal in every arm and to NCBI's), those runs take 0.50 to 1.11 times the
  time before it: cDNAs x scer_pep 0.35 s and 34 MiB at 8 threads instead of 0.35 s and 59 MiB (NCBI 97 MiB), cDNAs
  x 8 yeast proteins (`-subject`) 0.11 s instead of 0.22 s at 32 threads, 800 cDNAs x the same proteins 0.91 s
  instead of 1.01 s at 8 threads.
- `LOSAT_X_WIDEPOOL=1` (BLASTX, BLASTP, TBLASTN and TBLASTX `-word_size 4`, memory; in the strict set from the
  pull request that added it, 2026-12-06: on unless `=0`; its pools keep buffers on 64-bit Linux with glibc only):
  the joint builder of 4-letter lookup tables (`tblastx/lookup/x_pair_lut_wide.rs`) takes a range's lists as made
  (`targets`) from a pool shared by all threads (`X_WIDE_LISTS`; idle bound `LOSAT_X_POOLIDLE`, built-in 64 MiB),
  gives each back at its range's end for the next range of the build's step 2 (4 ranges a thread), and frees the
  pool's idle buffers when step 2 is done, so that none stays resident through the build's steps 3 and 4 or
  between builds. Every free of the build, those and the cells' and counts' below, runs on the threads that run the build (no thread of its own).
  A new `targets` buffer has a room above glibc's largest mmap threshold (`x_unthresholded_capacity`, 32 MiB),
  since a range does not know the length of its lists before it makes them.
  The lists' cells by stripe and the counts of step 3 are the build's own, at their own size (as with `=0`), and
  freed as soon as they are used, before the tables are finished. A lent `targets` buffer that may grow past its
  room is first forgotten by its pool (`XPool::x_disown`) and then grows as a `Vec` does. With the switch, the full table of
  BLASTX, BLASTP, TBLASTN and TBLASTX's reference frame loop has its backbone (14 MiB) and overflow (from 1 MiB) as
  vectors (heap `XStore`s, `utils/x_regions.rs`) at the capacity glibc maps (`x_mapped_capacity`, 32 MiB or more; an
  overflow under 1 MiB its own size, as without the switch), so that their free leaves glibc's mmap threshold as it
  is (TBLASTX's group tables carve theirs from their batch's regions, `XRegions`, with the switch or without it):
  mapped at its own size, the first backbone's free raised the threshold to 14 MiB, the later ones came from the
  arenas of the threads that built them, and with the lists, cells and counts no longer freed there, glibc did not
  trim the arenas and the freed backbones stayed resident (BLASTX `-word_size 4`, a MAKER H. sapiens contig x TE
  proteins at 16 threads, +75 MB; ws node 0, 2026-12-06). A dropped BLASTX or BLASTP full table gives that backbone
  and overflow to the next build (`X_WIDE_BLOCKS`: one backbone and up to 128 MiB of overflows idle, counted by
  their touched pages, only once a build of the process has asked for them), which takes them instead of mapping and
  faulting new ones and grows or shrinks the overflow in place: mapped anew, they cost 3,568 faults a build and a
  `munmap` at each drop. Against dev (ws node 1, 15 rounds, arm order rotated, medians of the per-round ratios,
  reports equal; 2026-12-23): BLASTX `-word_size 4`, 800 cDNAs x the yeast proteins, 64 builds, wall 0.906 of dev's
  at 16 threads and 0.986 at 64, faults 0.33 and 0.36, max RSS 0.83 and 0.71; BLASTP `-word_size 4`, 300 yeast
  proteins at 8 threads, wall 0.985, max RSS 0.91; TBLASTX `-word_size 4`, 50 cDNAs, wall 1.001 at 8 threads and
  1.0005 at one (the middle half of the rounds of two equal binaries spans -0.7 to +0.7 % at 8 threads), max RSS
  0.90 and 0.94; max RSS at or below dev's on ten of the eleven rows, and 64 KiB above it (26.1 MiB, inside the
  rounds' spread) on a BLASTX search of one cDNA. Address space: a build on T threads holds at most T `targets`
  buffers at a time, about T x 32 MiB (~0.5 GiB at 16 threads, ~4 GiB at 128), its 4T ranges' cells and
  one buffer of counts (each at its own size) and the full table's backbone and overflow (32 MiB or more each, the
  overflow from 1 MiB), all but the table freed by the build's end; only the touched pages are resident.
  glibc's arenas, which `=0` uses, reserve 64 MiB of address space each, up to 8 per core. Under a limit on address
  space (`ulimit -v`, a grid engine's `h_vmem`, strict overcommit) that this reservation passes, run with
  `LOSAT_X_WIDEPOOL=0`: the builds then take `Vec`s of their own and the full table its own size, as before the
  switch.
  The ranges and the stripes run on whichever threads of the pool claim them, and the next build's on others; with
  `=0` each range's buffers are `Vec`s of their own, freed into the glibc arena of the thread that made them, where
  they stayed resident for that thread only: BLASTX `-word_size 4`, the MAKER example's dpp contig x its TE
  proteins, 267 MiB at 16 threads against 132 at one (n = 2), 196 at 16 with `MALLOC_MMAP_THRESHOLD_=131072` and
  205 with `MALLOC_ARENA_MAX=1` (dev c98eaa8789, ws node 0, n = 3 except where said, reports equal; NCBI 231 MiB).
  With the switch the same search takes 196 MiB at 16 threads against dev's 269 and NCBI's 231, and the MAKER
  example's H. sapiens contig 242 MiB against 295 and 282 (ws node 1, n = 5, 2026-12-23).
  Other allocators and wasm keep no idle buffer and get `Vec`'s capacity. `LOSAT_X_STATS=1` prints
  `[X_STATS] WIDEPOOL pooled= own= lent= kept= reused=` at exit: the joint builds that took the pool's buffers, those
  that made their own (`=0`), the lists' buffers the pool lent, the backbones and overflows of dropped tables kept for
  the next build, and those a build took. The tables equal those of `=0` in every field (unit tests
  `pooled_buffers_give_the_tables_of_vectors_of_their_own` and the others of
  `tblastx/lookup/x_pair_lut_wide_tests.rs`, `a_dropped_table_s_blocks_go_to_the_next_build` among them); reports:
  `tests/blastx_unit_cap.rs` (`four_letter_tables_give_the_report_without_their_cap`), `tests/blastp_redo_memory.rs`
  (`word_size_4_tables_give_their_blocks_to_the_next_block_s_build`).
- `LOSAT_X_BXCLUTPOOL=1` (BLASTX `-task blastx-fast` and `-word_size 5`, memory; in the strict set from the pull
  request that added it, 2026-11-01: on unless `=0`): the flat compressed lookup tables are built on vectors kept
  between builds: a table's starts, hits and pv when the table is dropped
  (`blastx::seed::Lookup`'s drop): the pv cleared and zero-filled as calloc gives it, the starts and hits only sized,
  since the bucket fill writes each of their entries before any is read (zero-filling them again cost the small
  searches 1-5 % of their user cycles); the hits grow to n + n/4 where short (`tblastx/lookup/x_clut_direct.rs`).
  A split query builds a table per chunk on whichever thread needs it, and each of those threads kept a table's worth
  and the build's record of the appends in its glibc arena after they were freed, about 20 MiB per thread
  (`MALLOC_ARENA_MAX=1` removed it). A set comes back only against one lent to a pooled build, so a table built
  without the pool (`LOSAT_X_BPFFILL=0`, a fill declined before it took a set) adds nothing, and the pool holds at
  most as many sets as pooled tables were alive at once (unit test `the_flat_pool_keeps_only_sets_it_lent`). The
  record of the appends is not kept (three builds side by side would hold three records through the search): on
  Linux with glibc its capacity is above glibc's largest mmap threshold, so it is always mapped and unmapped when
  dropped, and only the pages written are resident. Those pages are faulted in again on each build: EDL933 x AMRProt
  at one thread 873k minor faults against dev's 57k, sys +1.4 s, time x1.024 (user x0.988); keeping one record
  between builds removed the faults but raised ABRicate's call x AMRProt at 8 and 16 threads above dev (43.4 and
  45.6 against 40.0 and 39.5 MiB), so it was not taken. The table equals the unpooled one in every field (unit test
  `pooled_flat_tables_equal_the_unpooled_ones_on_kept_vectors`); reports: `tests/blastx_fast_flat.rs`.
  Since 2026-11-02 BLASTX's tables hold `u16` query offsets (`XBxCompressedLookup::Flat`; a query batch of more than
  65,536 letters in its contexts, which happens only when several queries share a batch whose last query is long,
  keeps `i32` ones and their own pool, `Wide`), and its bucket fill keeps no record: each append goes as it is made to
  64-entry chunks of its bucket, cut from one arena that is mapped as the record was, so a build's page faults are
  the record's (`x_bx_buckets_on`, `XBucketChunks`). A build holds the arena and the `u16` hits (6 bytes an append;
  the record and the `i32` hits held 8) and a table half its hits. Peak `RssAnon` at 16 threads, dev d955d8dfe ->
  5e0915ae9 (NCBI): Trinity x four_human_proteins 61.3 -> 51.3 (37.0), dmel200 cDNAs x Swiss-Prot 91.9 -> 74.7
  (56.6), Trinity x Swiss-Prot 71.9 -> 63.3 (57.2), ABRicate's call x AMRProt 40.9 -> 30.6 (33.9), EDL933 x AMRProt
  101.7 -> 97.6 MiB (124.4); time x0.96-0.99, at 1 thread x0.96-0.98 with 2.6-3.9 MiB less (ws, 3 rounds; the
  default path and blastp-fast / tblastn-fast at 1 and 8 threads: instructions x1.0000-1.0005, cycles within the
  null arm). The table equals `x_buckets_on`'s with its offsets narrowed (unit tests
  `pooled_flat_tables_equal_the_unpooled_ones_on_kept_vectors`, `blastx_tables_take_u16_offsets_up_to_their_letters`).
  Since #2310, on 64-bit Linux with glibc, a part's chunks are cut separately for 16 groups of consecutive buckets
  (`X_BX_GROUPS`), from slabs of 32 MiB, kept between builds within `LOSAT_X_POOLIDLE`; where the hits are made anew,
  an arena past that bound goes back to the system group by group while the hits fill (`x_bx_pay`), and the build then
  holds less than both.
  Since line NP SC9d / SC9e (2026-11-14) the tables built in parts (`LOSAT_X_BXBUILDPAR`) take their vectors
  from the same pool, and the pool keeps only vectors that a pool thread's arena would keep: on Linux with
  glibc a vector of more than its largest mmap threshold (32 MiB) is left to its table and returned to the system
  when the table is dropped (word size 7's tables, 40 MB of starts each, had stayed resident between builds: 800
  cDNAs x scer_pep at 8 threads 1.41-1.46 GB of maximum RSS with them in the pool, 1.06-1.15 GB without the pool).
- `LOSAT_X_BXENDMEM=1` (BLASTX, memory; in the strict set from the pull request that added it, 2026-11-01: on unless
  `=0`): at the end of a query batch, no table of word hashes per context for the near-identical test of
  composition-based statistics (8 bytes per letter of six frames: 84 MiB for a 5.6 Mb query)
  and no copy of the batch's residues in its results, which the report does not read (21 MiB). The test reads the
  same words from the context's residues: a hash is its word's letters in 5 bits each and residues are below 32, so
  two hashes are equal exactly where the 8 letters are; the table's last entry stays 0 as NCBI's loop leaves it
  (`redo_alignment::x_test_near_identical_on_residues`; unit test
  `near_identical_on_residues_equals_the_table`, also at ranges not starting at 0, where NCBI reads the table at the
  range's offsets). Other programs keep the table: their queries are proteins of a few thousand letters. With
  `LOSAT_X_BXCLUTPOOL`, EDL933 (5.6 Mb) x AMRProt, ABRicate's call, peak `RssAnon` at 1 / 4 / 8 / 16 threads
  151 / 224 / 312 / 466 -> 71 / 102 / 127 / 168 MiB (NCBI 111 / 124 / 124 / 124), time x1.024 / 0.976 / 0.991 / 0.995
  (ws node 1, 3 rounds, binary c31d3d586 against dev 88bd1240d).
- BXCHUNKSLICE (graduated 2027-01-01; no variable, no previous path): a chunk of a split BLASTX query is prepared from a
  record of the chunk's letters alone, not from a copy of the whole record (`blastx/split.rs` `x_chunk_record`).
- `LOSAT_X_BXCAPFILL=1` or `=f` (BLASTX, memory with few subjects; in the strict set from the pull request that
  added it, 2026-10-25: on unless `=0`; a value switch, f from 2 to 64 tasks per thread, otherwise 4; acts where
  `LOSAT_X_BXUNITCAP` caps, and for a reader batch searched whole, below): the capped units
  keep the threads busy with few subjects
  too (`blastx/x_bx_mem.rs`). A capped unit's subjects run as tasks of ceil(subjects / (f x ceil(threads / K)))
  subjects, at least 1 and at most the size without the cap (64 for the batch flow's subject flow, 16 for the
  chunk waves of a split query; a set keeps that size from 64 x f x ceil(threads / K) subjects, 512 at 16
  threads), and the cap holds wherever there are more threads than K: without this switch it also needed K units
  with a task for every thread, so with few subjects (fewer than 64 in the batch flow, where a batch had no subject
  flow) it stayed off and every thread searched its own batch with its own lookup table. And the capped batch flow
  prepares each query batch of at most two search units' letters (translation, query SEG, Karlin blocks:
  `reader_batch::prepare_lone_unit`, what `search_core` runs when a batch prepares itself) as a task of its own when
  the reader delivers it, as it prepares the units of a reader batch of several, so that the cap holds only the
  lookup table's build and the subject search to K at a time. Before, a batch of 64 subjects or fewer had no
  subject flow, so the cap left the batch flow alone and each thread searched its own batch with its own lookup
  table (about 6.5 MiB each): 800 cDNAs against 50 yeast proteins at 16 threads took 128 MiB, NCBI `-subject` (one
  thread) 80 MiB; with the cap forced on (`LOSAT_X_BXSUBJFLOW=4`) the preparation, about half of the work at one
  thread, ran on K threads: 68 MiB but x1.59. Exactness: schedule only; a batch prepared ahead is prepared by the
  statements its search runs otherwise, from the same records and options, and a preparation that fails is
  dropped, so the search prepares again and fails where it failed before (`tests/blastx_unit_cap.rs`: 40 proteins
  with K = 2 and 3, f = 2, 4 and 8, a split query of 10 proteins, all equal to every part `=0`). With
  `LOSAT_TIMING` the preparation ahead is not in the batch's `QuerySetup` clock. Measured 2026-10-25 on the
  workstation (node 0, CPUs 0-15 without siblings, untimed, 3 rounds in rotated order, medians, the same bytes in
  every arm; dev f24d161f against the pull request's first commit): 800 cDNAs x 50 proteins at 16 threads
  0.170 -> 0.167 s, 127.5 -> 70.9 MiB; x 200 proteins 0.310 -> 0.229 s (x0.739), 71 -> 74 MiB; AP027131 x 50 / 200
  proteins x0.958 / x0.997; the full sets (800 cDNAs x 6,600 proteins `-subject` and `-db`, AP027131 x 543) at 16
  threads x0.996-1.009, +2-3 MiB (the preparations held ahead); at 8 threads (no cap) x0.99-1.01. With the cap
  wherever threads > K, `LOSAT_X_BXBUILDPAR` and `LOSAT_X_BXCTXONCE` (workstation node 1, 2026-10-27, dev d40021ba
  against the pull request, 7-9 rounds in swapped order; peak = max(time %M, VmHWM), median of 3, untimed): peak
  MiB at 16 / 32 / 64 threads, 800 cDNAs x 2 proteins 97 / 164 / 284 -> 61 / 78 / 99, x 8 111 / 187 / 315 -> 64 /
  82 / 112, x 50 127 / 287 / 509 -> 67 / 90 / 131, x 200 71 / 93 / 304 -> 68 / 99 / 162; AP027131 x 2 / 10 proteins
  at 64 threads 222 / 229 -> 97 / 99; the full sets within 4 MiB. Time x0.48 (x 200 proteins at 32 threads) to
  x1.005, the full sets x0.991-0.998, except x 2 proteins at 32 threads x1.045 (0.100 -> 0.106 s).
  Since line NP item M4b-3b (fix round 7, 2026-11-23) a reader batch searched whole of several places
  (`query_setup::unit_places`: BATCH_SIZE above 10,002 with `-use_sw_tback` or a database whose hard-mask walk keeps
  a sequence apart), which the batch flow searches alone once its places exceed the threads, is left the threads of
  its places (`x_bx_mem::whole_batch_threads`: its places times the threads a unit of one place is left, 1 without
  the cap and ceil(threads / K) under it, at most the threads). Its subjects run as tasks of
  ceil(subjects / (f x that share)) subjects (at most 64) on at most ceil(subjects / f) of those threads (each
  holds a diagonal table of the batch's letters, 8 MiB for 1,000,000), its lookup table is built in that many parts
  (`LOSAT_X_BXBUILDPAR`, at most 8) and its contexts' Karlin blocks are computed on the pool, each by the statements
  of the serial loop, in context order. Before, a lone batch of 100,000 letters against the 40 proteins of `ov_atha`
  searched its subjects as one task on one thread. A unit of one place keeps its schedule.
- `LOSAT_X_BXBUILDPAR=1` (BLASTX, speed with few subjects at many threads; in the strict set from the pull request
  that added it: on unless `=0`; acts where `LOSAT_X_BXUNITCAP` caps): the lookup table of a capped unit (a batch of
  the capped batch flow, a chunk of the capped chunk waves) is built in ceil(threads / K)
  parts, at most 8, on the threads the cap leaves it (and a reader batch searched whole of several places in as
  many parts as the threads it is left, `LOSAT_X_BXCAPFILL` above) (`tblastx/lookup/x_lut_direct.rs` `x_partitioned_passes`,
  `x_counted_sources`, `x_claimed`). The present source cells (the exact backbone's cells, ascending, and their
  offsets in chain order) come from a stable counting sort of the words of `blast_lookup_index_query_exact_matches`'s
  loop instead of chains. They are cut into ranges of about equal appends. (a) Each range counts its appends per
  target cell. (b) Each stripe of target cells (a multiple of 32 cells) sums the counts, sets num_used and the pv
  bits, and adds up its overflow size and longest count. (c) After the overflow of the stripes before it, each
  stripe gives its overflow cells their cursors and each range its first position in every cell. (d) Each range
  writes its appends at its own positions. The entries of a cell come from the ranges in source order and, within a
  range, in the reference's order, so every cell holds the reference's entries in the reference's order (argument
  in the comments; `partitioned_tables_equal_the_reference` against the reference builder). The caller and the
  helpers it spawns claim the parts by an atomic counter, and the caller waits for parts others run without taking
  other work of the pool: with rayon's `join`, a waiting batch thread took other batches' searches and the build
  was no faster. Before, with K units at a time the builds were the part of a unit no other thread could take
  (2.7 ms of a 3.6 ms batch at 32 threads). Build alone (workstation node 0, a 10,002-base batch's six frames,
  threshold 11): 7.8 ms on one thread, 1.84 ms in 4 parts on 4 threads, 1.72 ms in 8 on 8 (a form by target stripes,
  where every stripe walks all source cells: x0.68 at 4). Measured (workstation node 1, against dev, 800 cDNAs x 8
  yeast proteins at 32 threads): the cap with serial builds x1.28 (2026-10-26, a probe), with this build x0.985
  (2026-10-27, 7 rounds in swapped order).
  The compressed lookup table (`-word_size` 6 and 7, and any table its bucket fill declines; line NP SC9b (2),
  2026-11-14) is built the same way, in ceil(threads / K) parts with K the compressed table's (`LOSAT_X_BXW4CAP`),
  by the parallel flat builder (`tblastx/lookup/x_clut_par.rs` `x_try_build_flat_in_parts`, the one-latch passes;
  the same table slot for slot, `blastx_tables_built_in_parts_are_the_one_part_tables`). Its build was 131 of 138
  thread-seconds of 800 cDNAs x scer_pep at word size 6 and 8 threads. Workstation node 1 against dev 51f974c26:
  word size 6 at 8 / 16 / 32 threads x0.41 / x0.29 / x0.21 of the time with 78 / 82 / 74 % of the memory, word
  size 7 x0.36 / x0.25 / x0.18, BLOSUM45 word size 6 at 8 threads x0.34. Since line NP SC9d (2026-11-14) the
  stripes write the table's `u16` offsets into a set of vectors that `LOSAT_X_BXCLUTPOOL`'s pool lends, and the pool
  keeps only vectors an arena would keep (a vector above glibc's largest mmap threshold is returned to the system
  when its table is dropped: kept, word size 7's 40 MB of starts per table stayed resident between builds). Word
  size 5's table (and BLASTX's other matrices' at word size 5) is built in parts by the bucket fill itself since
  line NP SC9e (2026-11-14; `tblastx/lookup/x_clut_direct.rs` `x_bx_buckets_with`): the query offsets in order cut
  into ceil(threads / K) runs, each run's appends into chunks of its own; a bucket's appends are its runs' in run
  order, and ranges of whole buckets are laid out and filled by the pool's tasks, so the work is the one-thread
  fill's but for a pass over each bucket's runs (unit test `blastx_bucket_fill_in_parts_is_the_one_part_fill`).
  The parallel flat builder in its place (SC9d's first form) took about 6 % more instructions (its appends and
  stripes passes touch each append about twice as often): at 4 threads, with 3 units on 4 threads and little idle,
  word size 5 and blastx-fast ran 2-4 % slower than dev. Its tasks' scratch, mapped there for word size 5, is in the
  pool threads' arenas again as in dev (mapped, every build faulted its pages again: blastp-fast -db at 8 threads
  +12,000 page faults, +0.05 s of system time and x1.02 of the wall time). Three cells of SC9d stayed up to 0.8 % slower
  than dev (BLOSUM45 word size 5 at one thread x1.008-1.017 with 25 % less memory, blastx-fast at one thread and
  800 cDNAs at 4 threads x1.000-1.008, +0.2 % instructions: the cost of the general form of the parts); the Owner
  accepted them as an exception to the rule that a memory fix costs no time on 2026-11-15 (Ready for review on pull
  request #1159, which named that as the answer).
  Item SC9i of line NP cuts the build of the tables of word sizes 6 and 7 into waves by the cells' last letter (the
  index's most significant digit: 8 waves of 2 letters for word size 6, 10 of 1 for word size 7; one wave for word
  size 5, blastp-fast and a build ahead of its block), each wave's appends sorted by stripe and filled before the next
  wave's are made, so that the packed appends held at once are one wave's (4 bytes per hit; for word size 7 they were
  twice the table's hits). The table is the same: a wave's appends are the serial order's for its cells
  (`XWords::for_each_word_in`; the first wave keeps each offset's word start for the later ones, `XWordStart`), the
  overflow cells are counted from each cell's number of appends (`x_overflow_cells_of`, recounted only where a stripe
  crosses a count range, and with one wave only when a table's appends can pass the capacity), and the waves' stripes
  partition the backbone in order. Each costs that it removed had a measured cause: the passes after the first run on
  one gang of helpers per build (`XGang`; each pass in a scope of its own woke the idle pool threads, which stole
  search jobs and held the pass's end), and a one-wave build's single stripes pass is a one-latch pass (on the gang,
  blastp-fast's peak RssAnon at 8 threads was +3.4 MB over 30 rounds); a one-wave build lists its words in
  `add_word_hits`' order (picking the last letter first mispredicted a branch per letter, blastp-fast x1.047); the
  segments of packed appends pass whole from one wave to the next (`XSegmentPool::keep_whole`; cut and freed after
  every wave, word size 6 with 800 cDNAs at 32 threads made 16,318 `mremap` and 13,784 `munmap` calls instead of 71
  and 2,412, each stopping every thread for its TLB: x1.05-1.12 of dev's time with the same instructions). ws node 1
  against dev 6a0a8719a: 50 cDNAs x scer_pep word size 7 at 8/16/32 threads 381-428 MB instead of 675-766 MB (NCBI
  434-435 MB), word size 6 286-299 MB instead of 395-514 MB (NCBI 367-369 MB), x0.79-0.93 of the time; 800 cDNAs
  x0.87-0.96 with 0.45-0.79 of the memory (medians); blastp-fast and blastx-fast as dev.
- `LOSAT_X_BXCTXONCE=1` (BLASTX, speed and memory; in the strict set from the pull request that added it: on unless
  `=0`; acts where the `LOSAT_X_BXDIAG` fused loop runs): the fused loop's context table of a query batch
  (`XContextTable`, the binary search's index at every query offset) is made once per lookup table and
  kept with it (`XKeptPresence`), instead of once per thread and batch. In the capped batch flow each batch's
  subjects run on several threads, and every thread made the table again: 7 % of cycles and 2.9 MiB of page faults
  at 32 threads (800 cDNAs x 8 yeast proteins). Exactness: the table is a function of the batch's contexts alone.
- BXDBSTREAM (graduated 2026-10-27, in the set from the pull request that added it, 2026-10-22; no variable
  (it was a value switch, the block size in KiB, 2 to 1,048,576), no `LOSAT_X_BXDBSTREAMSHADOW` and no
  `[X_SHADOW] BXDBSTREAM` line; always on, blocks of 256 KiB) (BLASTX `-db`, memory): the search reads
  the database's sequences where it searches them, a block at a time, instead of the copy of the whole database that
  `BlastxDatabase::read_stores` made before the first query batch (deleted; `blastx/x_db_stream.rs`, exactness
  argument in its header). The database is checked once before the first batch with the reads and checks of the copy
  (`x_check_stores`: the same error fails the same batch with the same text) and nothing of it is kept but the length
  of its longest sequence. Each pass of the preliminary search over the database (a query chunk searched on one
  thread, a query chunk searched side by side) reads blocks of 256 KiB in ordinal order and drops each before the next; a task of
  `LOSAT_X_BXSUBJFLOW` reads its subjects with one read per volume, a wave of the pool reads its subjects before its
  fork. The statistics of a subject's preliminary HSPs read its length and, for `-ungapped`, its residues from the
  block it was searched in (before the statistics moved to the searching threads, the sink read the lengths from the
  index and the residues in blocks of its own). The composition redo (speculated and serial), the traceback of `-comp_based_stats 0` and
  the reports' records read each subject they need with one read. Every read gives the stored bytes of the copy, so
  every report is the same. Before it graduated, a shadow mode (`LOSAT_X_BXDBSTREAMSHADOW=1`) made the copy too and
  compared every block, window of lengths and read with it, and the check's error with the copy's; it went with the
  copy (`tests/blastx_db_stream.rs` compares the reports across thread counts and schedules and the unit test of
  `x_db_stream.rs` compares each read with `SeqDb::read_sequence`).
  Measured 2026-10-22 (workstation, every report identical): peak RssAnon of `uniref50.03` x 201 reads at 8
  threads 49.3 MiB against 2,888.2 MiB with the copy (`=0`) (NCBI: 61 MiB at 1 thread), untimed. Timed on node 1, warmed 3 s,
  8 alternated pairs: against `=0` alone, Swiss-Prot x 201 reads x0.992 at 8 threads and x0.974 at 16,
  `uniref50.03` x 201 x0.996 and x0.992, but x1.0067 at 1 thread (7 of 8 pairs above 1: cycles:u +0.8 to +1.2 %
  at blocks of 16 KiB to 1 MiB, in the scan kernels, not in the new code). With `LOSAT_X_BXEVALEMPTY`, against the
  binary before both: Swiss-Prot x 201 x0.980 / x0.975 / x0.966 at 1 / 8 / 16 threads, `uniref50.03` x 201 x0.969 /
  x0.950 at 8 / 16, no pair above 1. Max RSS there: Swiss-Prot 15.6 / 31.3 / 38.4 MiB against 219.4 / 231.4 /
  239.9, `uniref50.03` 52.3 / 63.1 MiB against 2,825.7 / 2,835.7.
- BXEVALEMPTY (graduated 2026-10-27, in the set from the pull request that added it, with BXDBSTREAM, 2026-10-22; no
  variable, no `LOSAT_X_BXEVALEMPTYSHADOW` and no `[X_SHADOW] BXEVALEMPTY` line; gone since the statistics moved to
  the searching threads: a subject without preliminary HSPs no longer reaches the evaluation, and the preliminary
  stage makes the lookups once per query batch, `statistics::GappedBlocks`; what follows describes it as it was)
  (BLASTX, speed): the gapped evaluation of a subject without
  preliminary HSPs (`statistics::evaluate_gapped`, which the sink calls for every subject, and the composition redo
  and the traceback call for theirs) returns at once the list that both of its ways give for no input
  (`link_uneven`'s first lines, and its loop: no HSP, best e-value 0), without the Karlin and Gumbel lookups and the
  per-context vectors it built first. Most subjects of a database have no HSP: on Swiss-Prot x 201 reads at one
  thread the evaluation was 2.1 % of the run's user cycles (`perf record`, workstation). Before it graduated, a
  shadow mode (`LOSAT_X_BXEVALEMPTYSHADOW=1`) also evaluated every empty input the full way and compared; it went
  with the full evaluation of no input. Measured 2026-10-22 (workstation, with
  `LOSAT_X_BXDBSTREAM`, against the binary before both): Swiss-Prot x 201 reads `-db` at one thread, instructions:u
  x0.9877 and cycles:u x0.9835 (`perf stat`, 3 runs each; x0.9873 and x0.9878 against both switches `=0`), wall
  x0.980 (node 1, 8 alternated pairs, none above 1); `-subject` (201 reads x PemoMJNVA) instructions:u x0.9993.
- TBNDBSTREAM (graduated 2026-10-27, in the set since 2026-10-24 (#443); no variable, no `LOSAT_X_TBNDBSTREAMSHADOW`
  and no `[X_SHADOW] TBNDBSTREAM` line; always on; every `-db` search) (TBLASTN `-db`, memory): the search reads each
  database sequence where it searches it instead of the copy of
  the whole database that `TblastnDatabase::read_stores` made before the first query batch (`read_stores` is deleted;
  `common::database::read_nucleotide_stores` stays for TBLASTX; `common/x_db_stream.rs`, exactness argument in its header). The database is checked once before the first batch
  with the blocks and checks of the copy (`common::database::x_check_nucleotide_stores`: the same error fails the
  same batch with the same text; since 2026-12-21 from the index and the lengths of the sequence files, without a
  read of the sequences, `SeqDb::check_nucleotide_search_block`) and only the lengths of its sequences are kept. The preliminary search reads a
  subject when it makes the subject's plan and drops it once the plan is made (the plans of the short ones are made
  from the bytes of one block of 256 KiB per thread, without a store; a subject whose plan has no residues,
  `LOSAT_X_TBNUNITXLATE`, is read before its plan and held while its units translate it); the composition redo and the traceback of `-comp_based_stats 0` read each subject of their
  lists when they first align it and hold it until the stage has done its last match (`LOSAT_X_TBNSTAGEDROP` below;
  until the stage ends with `=0`); the reports read the sequences they show where a report reads their letters (outfmt 0, the XML family, the tabular rows), and only their lengths otherwise. A long
  sequence is read once while anything holds it: stages and batches that hold it at the same time share it, and a
  thread that asks for it while another thread reads it waits for that read. With more than one thread it is read
  into a buffer that glibc maps (taken from `utils::x_mapped::X_BYTES` when it holds one) and its store is that
  buffer cut to the 2-bit data; at one thread it is read into the heap. While a
  stream is open, the frames of 1 MiB or more of a dropped subject plan go to `X_BYTES` (idle bound
  `LOSAT_X_POOLIDLE`), and the next frames and long reads take them with their pages resident. A read that fails
  after the check fails its query batch with the check's error, after the reports of the batches before. Every
  read packs the stored bytes as the copy did, so every report is the same (the frozen NCBI `-db` fixtures hold the
  reports; `tests/tblastn_db_stream.rs` compares the reports across thread counts and query batches and the errors of a
  database that cannot be read). The shadow mode that compared the check's lengths and error and every read with the
  copy is gone with the copy. Measured 2026-10-24 (workstation, every report identical, against dev 4c9ba700):
  peak RssAnon (untimed, 2 runs) of 30 C. elegans proteins x the C. elegans genome (100 Mb in 7 sequences) 32 /
  87-89 / 139-140 MiB at 1 / 8 / 16 threads against 46 / 109-110 / 153-158 (NCBI 75 / 210 / 212), of 118 fly
  proteins x zebrafish cDNAs (57,776 sequences, `-max_target_seqs 5`) 22-23 / 55-56 / 86-87 against 52 / 81-82 / 112
  (NCBI 16 / 28 / 34), of one fly protein x the human genome (3.1 Gb) 563 against 832 MiB at one thread (NCBI 483).
  At one thread (`perf stat`, 3 runs) instructions:u x0.99990 / x1.00027 / x0.99960 on the three (x1.000002 /
  x1.000095 / x1.000005 with `=0`; on the cDNAs the check reads the database once more) and minor faults 12.7k /
  7.6k / 276k against 19.0k / 14.9k / 344k; cycles:u x0.9959 / x0.9983 / x0.9852. Timed against dev (node 1, warmed
  3 s, 8 alternated pairs): the C. elegans genome x0.991 / x0.986 (24 pairs at 8), the cDNAs x0.999 / x0.999,
  the human genome x0.790 / x0.673 at 8 / 16 threads.
- `LOSAT_X_TBNSTAGEDROP=1` (TBLASTN `-db`, memory; in the strict set from the pull request that added it: on unless
  `=0`): the composition redo and the traceback of `-comp_based_stats 0` of a `-db` stream let a subject's store go once
  the stage has done the subject's last match (redone, or passed by the early termination), instead of holding every
  subject they read until the stage ends (`tblastn/x_db_stream.rs` `XStageSubjects::done`; the number of matches of each
  subject is counted when the stage starts, so no subject is read again). With more than one thread a match redone by a
  worker is done when the worker ends it. It changes no value and no order of computation. NCBI's redo fetches each
  match's subject and releases it after the match (`blast_kappa.c`). Measured 2026-10-25 (workstation, every report
  identical, against the same binary with `=0`): peak RssAnon of one fly protein x the human genome (3.1 Gb) 112-115
  against 533-546 MiB at one thread (NCBI 483; the redo held the stores of 15 chromosomes, 2.3 Gb in 2 bits) and 421
  against 454-490 at 8 threads (697-702 against 691-700 at 16, where the peak is elsewhere); 30 C. elegans proteins x
  the C. elegans genome and 118 fly proteins x zebrafish cDNAs within the spread of their runs (their peaks are not in
  the redo). At one thread (`perf stat`, node 0) instructions:u x1.000000 / x0.999993 / x0.999920 on the three, cycles:u
  x0.9963 / x0.9991 / x0.9990 (8 and 3 rounds beside an A/A arm of `=0`: x0.9964 / x1.0035). Timed (node 1, warmed 3 s,
  alternating pairs): the human genome x0.984 / x0.980 at 8 / 16 threads (8 pairs, none above 1), the C. elegans genome
  x1.000 / x0.985 (16 / 8 pairs), the cDNAs x1.002 / x1.000 (8 pairs; x1.002 is one 10 ms step of 8.17 s).
- `LOSAT_X_BXDIAG=1` (BLASTX, speed; in the strict set since 2026-10-17, by the Owner's rule of that day
  that a speed-up lands on by default (DEFAULT_ON_POLICY_20261017 D4), with the rule below for few hits
  per cell: on by default where the cell test is `LOSAT_X_BXCROSS`'s (an x86-64 CPU with AVX2 and POPCNT) or
  `LOSAT_X_BXCROSS128`'s (the WebAssembly build, x86-64 with SSSE3, SSE4.1 and POPCNT; since 2026-11-17;
  `LOSAT_X_BXCROSS=0`, or neither, leaves the direct loop on every table), `=0` turns it
  off; set to a value it runs with any cell test (`LOSAT_X_BXCROSS`'s or
  `LOSAT_X_BXCROSS128`'s where one runs, otherwise `LOSAT_X_BPDEFER`'s cell test (`avx2-defer`) on a CPU with AVX2 and the per-hit loop
  elsewhere); acts
  in the two-hit stage with the standard lookup table,
  `-word_size 3`, when no diagnostic stage traces the seeds)
  the subject scan and the two-hit diagonal test in one loop, with the hits of one lookup cell tested in
  batches of eight (`blastx/x_seed_diag.rs`, exactness argument in its header): blastx calls blastp's
  fused scan of BPSEED with the cell test of `LOSAT_X_BPDIAG` (on an x86-64 CPU
  with AVX2 and POPCNT the AVX2 batch in the form of `LOSAT_X_BXCROSS`, or with that switch off (and a value of
  `LOSAT_X_BXDIAG`) `LOSAT_X_BPDEFER`'s cell test (`avx2-defer`); `LOSAT_X_BXCROSS`'s
  batches in 128 bits (`LOSAT_X_BXCROSS128`) in the WebAssembly build and on x86-64 with SSSE3, SSE4.1 and POPCNT
  but no AVX2; the per-hit loop elsewhere), and the
  hits that
  pass the test go to the reference's context
  check, extension, save and entry update unchanged (the context from blastp's `XContextTable`, made once
  per query batch and thread, which gives the binary search's index). It rests on blastx's entries being
  NCBI's `DiagStruct`, as blastp's are. `LOSAT_X_BXDIAG=per-hit` and `LOSAT_X_BXDIAG=scalar` force a cell test
  (diagnostics; the tests use them). The unit tests of `blastx/x_seed_diag.rs` compare every cell test with the
  reference: the hit lists and the diagonal tables. With
  `LOSAT_TIMING=1`: `[TIMING] blastx_diag: mode=<avx2-cross-defer|avx2-cross|w128-cross|avx2-defer|scalar|per-hit> subjects=
  cells= batched_hits= candidates= min_hits_per_cell= tables_fused= tables_other= hits_per_cell=LEAST-MOST`
  (until 2026-11-02 it also gave `defer_min_hits_per_cell=` and `tables_avx2=`, `LOSAT_X_BXDEFER`'s rule), and
  with `mode=avx2-cross`, `avx2-cross-defer` or `w128-cross` `cross_splits=` (the windows with a repeated entry,
  which `LOSAT_X_BXCROSS`'s AVX2 batches test in parts and `LOSAT_X_BXCROSS128`'s hit by hit). A query batch whose
  lookup table has fewer hits per used backbone cell than `LOSAT_X_BXDIAGMIN` (in hundredths; built-in 670 for
  every cell test since 2026-11-02, the fold of line SF S3 family bx-seed-loop, which had 670 with
  `LOSAT_X_BXCROSS`'s cell test and 900 with the others; a number set is the cutoff, `0` fuses every batch) is scanned by the direct loop instead, which is faster there; the
  choice is made once per thread and table and changes only the speed (the timing line counts the choices and
  gives the least and most hits per cell, in hundredths). The built-in value was 900 from the pull request
  perf/bx-diag-min (2026-10-23; 500 before, which `LOSAT_X_BXDIAGMIN=500` gives) to the fold of 2026-11-02: with `LOSAT_X_BXHITBF`'s
  branch-free hit test the direct loop is faster up to about 9 hits per used cell. The fused loop with the
  cell test it took then (the AVX2 batch below `LOSAT_X_BXDEFERMIN`, `LOSAT_X_BXDEFER`'s above) against the direct
  loop, user-space cycles, one core (workstation node 1, HT sibling idle, warmed 3 s, 8 rounds with the arm
  order reversed every other round, medians, dev cd8e0f89; every output the same bytes): 4.91 hits per used
  cell (the first 1,500 nt of a 2.1-kb fly cDNA x the fly proteome) x1.198, 5.79 (another cDNA) x1.187,
  6.77 (the whole cDNA) x1.133, then sets of two or three of 50 fly cDNAs: 7.34 x1.073, 8.38 x1.030, 8.63
  x1.006, 8.92 x0.994, 9.37 x0.981, 9.85 x0.975, 10.52 x0.965, 11.46 x0.946, 13.32 x0.899; 50 cDNAs x yeast
  (20-33 per batch) x0.781. Against Swiss-Prot (`-db`, 3 rounds) the loops break even later: 6.77 x1.178,
  8.92 x1.012, 9.81 x1.020, 11.46 x0.968, 13.32 x0.916; 900 lies between the fly proteome's break-even (about
  8.75) and Swiss-Prot's (about 10.7), within 2 % of the faster loop on either side. Against dev's default
  (the same runs; one thread): 5.79 x0.846 cycles (0.655 -> 0.555 s), 6.77 x0.883, 7.34 x0.931, 7.64
  x0.942, 8.38 x0.967, 8.63 x0.997, 8.92 x1.005, the cDNA x Swiss-Prot x0.847 (7.14 -> 6.06 s), 8.92 x
  Swiss-Prot x0.987, and x0.993-1.004 on the tables of 9 or more (the same loop as before).
  At 8 threads (node 1, 8 physical cores, 5 rounds): 6.77 x0.885 (0.125 -> 0.116 s), 8.38 x0.964, 8.92
  x1.007, 9.85 x0.999. With `LOSAT_X_BXCROSS`'s cell test (the default since 2026-10-23 on CPUs with
  POPCNT) the two loops break even lower, and the built-in value for it was 670 from the pull request
  perf/bx-diag-min-cross (2026-10-24; `LOSAT_X_BXDIAGMIN=900` gave the rule before; `LOSAT_X_BXCROSS=0` and
  CPUs without POPCNT kept 900 until the fold of 2026-11-02, which made 670 the one value). The fused loop with the cross cell test against the direct loop (the same
  setup, dev 0030a116, load 8-33; one cDNA or two of the 50 x the fly proteome, 8 rounds): 4.05 x1.135, 4.73
  x1.120, 5.34 x1.063, 5.79 x1.050, 6.33 x1.011, 6.63 x0.986, 6.77 x0.978, 7.34 x0.947, 7.64 x0.928, 8.38
  x0.902; against Swiss-Prot (4 rounds): 4.73 x1.157, 5.34 x1.109, 5.79 x1.079, 6.33 x1.040, 6.77 x1.013,
  7.64 x0.951. They broke even (measured 2026-10-24) at about 6.46 against the fly proteome and 6.95 against
  Swiss-Prot; 670 lies between, within 2 % of the faster loop on either side. Measured again on 2026-11-01 (the
  same setup: one core, user-space cycles, the fused loop against the direct loop, 6 rounds against the fly
  proteome and 3 against Swiss-Prot; plan line SF S3 s4), after `LOSAT_X_BXSCANBYTE` made the direct loop faster:
  fly proteome 6.33 x1.03, 6.77 x1.01, 7.34 x0.96; Swiss-Prot 6.33 x1.09, 6.77 x1.05, 7.34 x1.01, so the two
  loops break even near 6.9 and 7.5; the built-in value was not moved. Against dev's default (0030a116, the same setup, load
  7-28; every output the same bytes), 1 thread, cycles: 6.77 x0.979 (0.578 -> 0.565 s), 7.34 x0.949, 7.64
  x0.927, 8.38 x0.898 (0.738 -> 0.663 s), 8.63 x0.885 (0.886 -> 0.784 s); against Swiss-Prot 6.77 x1.013, 7.64
  x0.953, 8.38 x0.920 (7.17 -> 6.61 s); at 8 threads (node 1, 8 physical cores, 5 rounds) 6.77 x0.994, 7.34
  x0.960, 8.38 x0.911. Tables that take the same loop as before: 6.33 x0.999 and 6.63 x1.001 (the direct loop),
  9.81 x0.999 and 50 cDNAs x yeast x0.991 (fused; one node-0 core), the same instructions (x1.0000). The
  measurements below came before `LOSAT_X_BXHITBF`. Where the two loops break even (one thread, `-db`
  UniRef50 2026_03 volume 00, both with `LOSAT_X_BXSCANBF=1`, every batch fused against the direct loop, 2
  rounds each; pieces of one 2.1-kb fly cDNA): hits per used cell 1.76 (300 nt) x1.20 the direct loop's
  time, 2.34 (600 nt; 41.48-41.66 s against 34.49-34.74 s) x1.20, 3.56 (1,000 nt; 68.62-68.86 / 63.55-64.06)
  x1.08, 4.91 (1,500 nt; 90.08-90.69 / 90.53-90.54) x1.00, 6.77 (2.1 kb) x0.94; 800 cDNAs x yeast (4.52-68.09
  per batch) x0.72. With the rule (dev 7a5a7f87 and the rule, `LOSAT_X_BXDIAG=1` against the direct loop, both
  with `LOSAT_X_BXSCANBF=1`, 2 rounds): 300-nt case 21.28 / 21.42 s against 21.20 / 21.68 s (no batch fused;
  x1.20 before the rule), 2.1-kb cDNA 115.83 / 116.79 s against 124.72 / 125.10 s (x0.93), 800 cDNAs x yeast
  62.59 / 62.65 s against 87.55 / 88.18 s (x0.71; 185 of the 186 tables fused at 2 threads, the other one had
  4.52 hits per cell). As the default (the same pairs, the default against `LOSAT_X_BXDIAG=0`, the build before the
  short-subject fix): 300-nt case x1.00, 2.1-kb cDNA x0.93, 800 cDNAs x0.71-0.73, max RSS equal; at 8 threads
  (node 1 CPUs 56-63, rotated, 3 rounds, with `BXFLOW`) 800 cDNAs 7.93-8.18 s against 11.05-11.22 s (0.71-0.73), 50
  cDNAs 0.430-0.435 s against 0.582-0.585 s (0.74), 5 cDNAs 0.086-0.089 s against 0.097-0.098 s (0.89-0.91). Measured 2026-10-17 on the workstation (node 1, one pinned core per arm with its HT sibling
  idle, the two arms of a pair at once on two cores, swapped every round; 800 fly 2L cDNAs x yeast proteome
  `-db`, `-evalue 1e-5`, one thread; every output the same bytes as NCBI BLAST+ 2.17.0): off 87.21-87.42 s,
  on 64.83-65.41 s (x0.742-0.750; user-space cycles x0.743-0.750, instructions 723 -> 493 G; 4 rounds);
  NCBI `-db` 102.86 / 103.61 s beside on 66.55 / 64.99 s (2 rounds). The context table came after these
  rounds: against the same loop with the binary search, 63.75-64.43 s against 64.84-65.27 s (x0.977-0.994,
  cycles x0.98-0.99; 4 rounds). The shadow compared 1,214,400 subject scans with `-db` and with `-subject`
  (6 threads): identical. At 16 and 8 threads (same input, node 1 physical CPUs 32-47, 5 rounds rotated, with
  `LOSAT_X_BXFLOW=1`): 4.28 s against 5.80 s without it and NCBI's 7.06 s at 16 threads (0.61 of NCBI), 8.25 s
  against 11.33 s and 13.19 s at 8 threads (0.63). Where a lookup cell has few hits it is slower than the
  default loop: a 300-nt cDNA piece against the first UniRef50 volume (1.5 hits per cell) took 38.08-38.25 s
  against 35.76-36.00 s (one thread, 3 rounds, the build with LOSAT_X_BXSCANBF's const parameter; instructions
  250 G against 185 G); one 2.1-kb cDNA (4.6 hits per cell) 123.9-125.4 s against 140.4-140.7 s.
- `LOSAT_X_BXDEFER` and `LOSAT_X_BXDEFERMIN` (BLASTX; folded on 2026-11-02, line SF S3 family bx-seed-loop: both
  variables are gone, the timing line lost `defer_min_hits_per_cell=` and `tables_avx2=`, and
  `LOSAT_X_BXDIAGMIN` has one built-in value, 670, for every cell test). Results do not change anywhere, and
  paths do not change on x86-64 with AVX2 and POPCNT; what changes is that `LOSAT_X_BXCROSS=0`, or an AVX2 CPU
  without POPCNT, now takes the direct loop on every table when `LOSAT_X_BXDIAG` is not set, and that
  `LOSAT_X_BXDIAG=<value>` with `LOSAT_X_BXCROSS=0` has the cutoff 670 instead of 900. Why: since the built-in `LOSAT_X_BXDIAGMIN` became 900 (and 670 with `LOSAT_X_BXCROSS`'s cell test) the
  places this cell test acted fused tables from 9 hits per used cell, above its own rule's 7, so no default table
  reached the rule, and every CPU with AVX2 has POPCNT, so `LOSAT_X_BXCROSS`'s cell test took every default
  table. As of 2026-11-02 the masked AVX2 batch stayed (it is gone now: the same places take
  `LOSAT_X_BPDEFER`'s cell test, `mode=avx2-defer`): with a value of
  `LOSAT_X_BXDIAG` and `LOSAT_X_BXCROSS=0`, the fused loop takes it
  on every table it fuses; with
  `LOSAT_X_BXDIAG` not set and `LOSAT_X_BXCROSS=0` the direct loop scans every table. The plain AVX2 batch
  (`mode=avx2`, what `LOSAT_X_BXDEFER=0` gave) is no longer reachable from blastx (blastp has it). History of the
  switch (in the strict set from the pull request that added it, 2026-10-22; acted only where
  `LOSAT_X_BXDIAG`'s fused loop ran the AVX2 batch: not with `LOSAT_X_BXDIAG=per-hit` or `scalar`, not in the
  query batches `LOSAT_X_BXDIAGMIN` sent to the direct loop, not without AVX2 (aarch64, WebAssembly); since
  2026-10-23 only where `LOSAT_X_BXCROSS`'s cell test did not run (`LOSAT_X_BXCROSS=0`, or an x86-64 CPU with AVX2
  but without POPCNT); and only on lookup tables with at least `LOSAT_X_BXDEFERMIN` hits per used backbone cell,
  in hundredths, built-in 700, `0` every table) the AVX2 cell test of blastx's fused seed loop took
  `LOSAT_X_BPDEFER`'s form (a cell's candidates packed into a buffer and the closure called for the buffer after
  the cell's batches) with two changes
  (`blastp/x_seed_fused.rs`, `x_cell_avx2_defer_masked`, since removed): a batch of eight
  computes its lanes' entry coordinates from scalar loads of its hits instead of taking them out of the hits'
  register, and a cell's last batch of fewer than eight hits is one masked AVX2 batch (the missing lanes repeat
  the first hit, their candidate bits are dropped) whose candidates join the buffer, instead of the scalar batch
  after the calls. Exact because the coordinates are the same values, a repeated lane reads its entry before any
  lane of the batch stores and so stores what lane 0 stores, and the last batch's hits lie on entries no other
  hit or call of the cell touches, so the calls (the batches', then the last batch's lanes', each with the entry
  its test read) and the table are those of the AVX2 batch. The two changes come from line R's probes of
  blastp's cell test (v4-R R2); a tested blastx cell holds about 19 hits on the dense tables below (a blastp
  cell about 106), so its last batch weighs more than in blastp. On a table with few hits per cell the masked
  batch and the buffer cost more than they save, so a fused table below `LOSAT_X_BXDEFERMIN` took the AVX2
  batch (`XDiagMode::Avx2`); the choice was made with `LOSAT_X_BXDIAGMIN`'s, once per thread and table. Since
  `LOSAT_X_BXDIAGMIN`'s built-in value became 900 (above 700; perf/bx-diag-min; 900 still where `LOSAT_X_BXCROSS`'s
  cell test did not run, 670 where it did) every fused table that took
  `LOSAT_X_BXDEFER`'s choice took its masked batch, and the rule acted where `LOSAT_X_BXDIAGMIN` was set below 700. With the
  fused loop and the cell test forced on every table (`LOSAT_X_BXDIAGMIN=0` on the binary before the rule,
  the same as `LOSAT_X_BXDEFERMIN=0`; one core, medians of 3-8 per-round ratios against `=0`) the cycles were
  x1.256 at 1.76 hits per used cell (a 300-nt
  cDNA piece x UniRef50 volume 00), x1.071 at 3.56 (the first 1,000 nt of a 2.1-kb fly cDNA x the fly proteome),
  x1.033 at 4.91 (its first 1,500 nt), x0.996 at 6.77 (the whole cDNA), x0.946 at 9.85 and x0.918 at 13.32 (the
  first two and three of 50 fly cDNAs x the fly proteome), and x0.88-0.96 on the tables of 17 or more below.
  `LOSAT_X_BPDEFER`'s form alone was x1.040 at 6.77 and x0.984 on 201 reads x Swiss-Prot (v4-A14 probe 1, ratios
  of the medians of 3 rounds). blastp's hot loops keep their code (the new cell test has a scan function of its
  own, never inlined, and calls none of blastp's batch helpers): blastp's instructions equal those of the binary
  before the switch (x1.0000 on 300 yeast proteins x the fly proteome and on WSSV x PajaWSV; since 2026-10-24
  blastp's fused loop took the same cell test by default, the old `LOSAT_X_BPMASKED`). With `LOSAT_TIMING=1` the
  `blastx_diag` line named `mode=avx2-defer-masked` (`mode=avx2` with `=0`) and gave
  `defer_min_hits_per_cell=` and `tables_avx2=` (the fused tables that took the AVX2 batch).
  `tests/blastx_diag.rs` runs `avx2-defer` (a value of `LOSAT_X_BXDIAG` with
  `LOSAT_X_BXCROSS=0`) with every search; its cases of the switch and the rule's two ends went
  with the fold.
  Measured (history) 2026-10-22/23 on the workstation (perf stat, user-space cycles; one physical core of node 0 for 1 thread
  (load 29-83 on the other cores), 16 physical cores of node 1 for 8 and 16 threads; HT siblings idle, the booked
  cores warmed 3 s before every run, arm order reversed every other round, one warm-up round and 8 rounds (fewer
  where noted), medians of the per-round ratios; the arms the binary before the switch (dev 7cfec941), the
  default and `=0`, before the rule (every fused table of these cases has at least 7 hits per used cell: with
  the rule `tables_avx2=0` on all of them); every report identical between the arms, and those of the reads
  the same bytes as NCBI BLAST+
  2.17.0 on the same inputs (201 reads `-num_threads 1`; 1,000 reads the 16-thread runs of line E); max RSS
  equal within noise), the default against `=0`, wall time (cycles, instructions, mispredicted branches): at 1
  thread 201 150-nt reads (ENA DRR1003646) x Swiss-Prot (`-db`) x0.891 (59.19 -> 52.26 s; x0.881, x0.933,
  x0.730; 5 rounds), a 50-kb piece of the fly genome x the fly proteome (`-db`, `-evalue 1e-5`) x0.894 (11.44 ->
  10.23 s; x0.892, x0.948, x0.726), 800 cDNAs x the yeast proteome x0.899 (64.27 -> 56.53 s; cycles x0.884; 3
  rounds), 50 fly cDNAs x the yeast proteome x0.885, AP027131 x AP027133 proteins (`-subject`,
  `-query_gencode 4`) x0.964 (cycles x0.959); at 16 threads 1,000 reads x Swiss-Prot x0.887 (17.24 -> 15.28 s),
  1,000 reads x UniRef50 2026_03 volume 03 x0.882 against the binary before the switch (256.3 -> 226.0 s; 2
  rounds), the 50-kb piece x0.905; AP027131 x AP027133 at 8 threads x0.969. NCBI BLAST+ 2.17.0 on the same
  machine (v4-E): 201 reads x Swiss-Prot 79.6 s at 1 thread, 1,000 reads x Swiss-Prot 27.59 s and x UniRef50
  volume 03 385.94 s at 16 threads. The `=0` arm has the instructions of the binary before the switch (x1.000)
  and cycles x0.998-1.013 (the loaded node's spread). Query batches the direct loop takes by default (the
  first 1,000 nt of the 2.1-kb cDNA, 3.56 hits per used cell; the 300-nt piece, 1.76, no hit at `-evalue 1e-5`)
  run as before (instructions x1.000, cycles x1.001-1.003). With the rule (the same setup on one core, load
  9-38, 3-8 rounds, against the binary before the switch): the 2.1-kb cDNA (6.77 hits per used cell, the AVX2
  batch by the rule) cycles x1.001, instructions x1.000; cycles x0.939 and x0.922 for the first two and three
  of the 50 cDNAs, x0.963 for AP027131 x AP027133, x0.897 for the 50-kb piece and x0.883 for 201 reads x
  Swiss-Prot (wall 57.33 -> 50.10 s, x0.874); WSSV x PajaWSV (blastp) instructions x1.000.
- `LOSAT_X_BXCROSS=1` (BLASTX, speed; in the strict set since 2026-10-23, from the pull request that made it the
  default (it was an opt-in prototype the same day; v4-A14 DECISIONS 14): `=0` turns it off; acts where
  `LOSAT_X_BXDIAG`'s fused loop runs an AVX2 cell test on an x86-64 CPU with AVX2 and POPCNT, on every table
  that loop takes (a subject whose offsets reach 2^30 with the diagonal offset takes the per-hit loop,
  `XCellTest::in_range`), and since 2026-11-17 in 128 bits where the CPU has no AVX2 (`LOSAT_X_BXCROSS128`: the
  WebAssembly build, x86-64 with SSSE3, SSE4.1 and POPCNT); off, or on a CPU with neither (AVX2 without POPCNT,
  x86-64 without SSSE3, SSE4.1 or POPCNT, aarch64), `LOSAT_X_BXDIAG` not set leaves the direct loop on every table,
  and with a value the fused loop takes `LOSAT_X_BPDEFER`'s cell test (`mode=avx2-defer`,
  the per-hit loop without AVX2 and POPCNT; until 2026-11-02 the default took `LOSAT_X_BXDEFER`'s choice there).
  Which query batches the fused loop takes is `LOSAT_X_BXDIAGMIN`'s rule, a separate cutoff against the direct
  loop, whose built-in value is 670 (900 without this cell test until 2026-11-02)) the cell test of blastx's fused seed loop cuts its batches of eight
  across the cells' borders (`blastp/x_seed_fused.rs`, `x_scan_cells_avx2_cross`, exactness argument in its
  header): the scan's call for a cell only stages the cell's hits (coordinate and subject offset, in two arrays
  of one allocation; three masked 8-lane loads per 24 hits), and every 1,024 staged hits and at the end of the
  subject the stage is tested in windows of eight (the lanes of the old masked batch, once `LOSAT_X_BXDEFER`'s, with a subject offset
  per lane, each batch's candidates called before the next batch loads). A window on eight distinct diagonal
  entries is one batch; otherwise (out of line) it is tested in parts, each the hits before the first one that
  repeats an entry of the part (the batch's other lanes repeat the part's first hit and their candidate bits are
  dropped); the last fewer than eight hits of a subject take the hit-by-hit test, and those left by a chunk move
  to the front of the stage. The query offset is not staged: it is `(coord + s) & mask`, exact because the
  diagonal table has at least the query's length plus the window entries (`Diagonals::new`), so the mask is at
  least every query offset of the lookup (asserted once per subject scan). Exact because the stream is the scan
  order and a hit's test and call touch only its own entry. blastp's loops keep their code: the cross-cell test
  is a cell test of blastx's own (`XCellTest::Cross`), which blastx's entry runs, not one of the choice that
  blastp's loops share, and every function of it is its own (in the release build every blastp function
  disassembles as before but for the `x_reach!` indices of the switches after this one in the set). With
  `LOSAT_TIMING=1` the `blastx_diag` line names `mode=avx2-cross` and ends with
  `cross_splits=N` (the windows with a repeated entry, counted per subject scan with the other counts).
  Tests: `tests/blastx_diag.rs`
  runs the default with every search and `=0` (the direct loop with `LOSAT_X_BXDIAG` not set, `avx2-defer` with a value); the unit tests compare the program's chunk of 1,024
  and a test-only instance of 64 (drains inside a subject and inside long cells, the hits a drain leaves,
  windows in parts across drains) with the per-hit test. Measured 2026-10-23 on the
  workstation (`perf stat` user-space cycles, one physical core of node 0 with its HT sibling idle, warmed 3 s
  before every run, load 8-38 on the other cores; paired arms, arm order reversed every other round; medians of
  the per-round ratios, 3 rounds for the reads and 5 for the others), against `dev`'s default 7d7de94e
  (then `LOSAT_X_BXDEFER` with its rule, `LOSAT_X_BXUNGAPSENT`, `LOSAT_X_BXDIAGMIN` 900): 201 reads x Swiss-Prot
  (`-db`; 26-28 hits per used cell) x0.880, a 50-kb piece of the fly genome x the fly proteome (`-db`,
  `-evalue 1e-5`; 25-31) x0.899, AP027131 x AP027133 proteins (`-subject`, `-query_gencode 4`; 17-26) x0.966,
  50 fly cDNAs x the yeast proteome (20-33) x0.861, the first two of the 50 cDNAs x the fly proteome (9.85)
  x0.830; one 2.1-kb fly cDNA x the fly proteome (6.77) takes the direct loop in both arms (x1.002); `=0`
  x0.998-1.001 of `dev` (the same instructions); every report identical between the arms, max RSS unchanged.
  Against the `dev` before `LOSAT_X_BXDIAGMIN` 900 and `LOSAT_X_BXUNGAPSENT` (32a63700, the same setting),
  where every one of these tables was fused: x0.886, x0.916, x0.973, x0.882, the one cDNA x0.846, the two
  x0.847. `LOSAT_X_BXDIAGMIN`'s built-in 900 (perf/bx-diag-min; gone with the fold of 2026-11-02) was set
  against `LOSAT_X_BXDEFER`'s cell test, so in these runs a table below 9 hits per used cell, such as the one cDNA's (6.77), still took the
  direct loop; with this cell test the fused loop breaks even with the direct loop lower, and the pull
  request perf/bx-diag-min-cross (2026-10-24, v4-A10 bdm5) set the built-in value to 670 for it (the
  `LOSAT_X_BXDIAG` item). Timings: v4-A14 results/fab2
  (and results/fab against 32a63700). Design and timings: v4-A14 results/p2 (DESIGN_cross.md), results/p3
  (DESIGN_s3.md: round 2) and results/p4 (DESIGN_s4.md: round 3, r1's loops with a constant chunk, two arrays,
  the windows with a repeated entry out of line).
- `LOSAT_X_BXCROSS128=1` (BLASTX, speed; in the strict set since 2026-11-17, class platform, on by default; `=0`
  turns it off, `=2` runs it on any x86-64 CPU with SSSE3, SSE4.1 and POPCNT, AVX2 or not, as a diagnostic;
  `blastp/x_seed_fused.rs`, exactness argument in its header) `LOSAT_X_BXCROSS`'s cell test of blastx's fused seed
  loop in 128-bit vectors, for the targets without its AVX2 kernel: the WebAssembly build (simd128) and x86-64 with
  SSSE3, SSE4.1 and POPCNT but no AVX2, which ran the direct loop on every table before. With it `LOSAT_X_BXDIAG`'s
  fused loop runs by default there too, on the tables `LOSAT_X_BXDIAGMIN` gives it (670, as for the AVX2 kernel),
  and those tables take 16-bit hits. Both kernels run one driver (`XCrossKernel`: the stage, the drain and the
  batches are written once; a kernel gives a piece's stage, the conflict test, the test of eight lanes and its
  window with a repeated entry, and the AVX2 kernel also the deferral of `LOSAT_X_BXCROSSDEFER`). The 128-bit
  kernel holds a window's eight lanes in two vectors of four: the conflict test compares each half with itself one
  and two lanes round and the low half with the high one zero to three lanes round (all 28 pairs), the batch
  computes `x_test_hit`'s test by half and reads and stores the entries by lane, a cell's piece is
  staged as six vectors (`u16` hits by three 16-byte loads, the AVX2 stage's reads; `i32` hits without reading past
  the list), and a window with a repeated entry takes its eight hits one after the other (the reference's order)
  instead of the AVX2 kernel's parts (at 6.77 hits per used cell a fifth of the windows repeat an entry, and the
  parts cost the 128-bit kernel more than the scalar tests). It calls each batch's candidates at once (its drain
  refuses `DEFER` when it is compiled): `LOSAT_X_BXCROSSDEFER`'s deferral made the WebAssembly build slower (in the
  prototype build bx1 of v4-W W2 s3, whose windows with a repeated entry were still tested in parts, on the 50-kb
  piece of the fly genome of the timings below: x0.780 of `dev` with it against x0.749 without; on x86-64 with `=2`
  it was 3 % faster, which a CPU without AVX2 forgoes so that the kernel has one form). Its operations come from the
  128-bit layer of the X-drop kernel (`utils/xdrop_simd.rs` `arch`, one source for x86-64 SSE and wasm32 simd128;
  new there: `sub32`, `eq32`, `shl32`, `sra32`, `set32`, `mask32`, `any_set`, `rot32_1/2/3`, `zext_lo16/hi16`); on
  x86-64 it asks for SSSE3 as that layer does, though none of its operations needs it. The AVX2 kernel keeps its
  instructions, not all of its machine code: in the release build of rustc 1.92.0 (v4-W W2 s3 build bx6 against
  `dev` b59c21dc4; the review fixes left every seed-loop function as bx6's, build bx8) the functions of the seed
  loops, the scans, the X-drop kernels and the rest of BLASTX (880) disassemble as `dev`'s but for the AVX2 drain with the
  deferral (`x_cross_drain` with `DEFER`, the default: the same instructions, its blocks laid out otherwise and its
  frame 16 bytes smaller; its cycles are in the timings below), the closures that choose the cell test
  (`x_word_finder_fused*`) and the timing line's writer; rustc marks `#[inline(never)]` of a `#[target_feature]`
  function only at call sites in functions with those features, so the kernels call their out-of-line functions
  from methods compiled for their instructions (otherwise LLVM inlined the drain without the deferral into the
  scan), and the scan's closure, the windows with a repeated entry and the AVX2 unit are written in the kernels'
  functions. With `LOSAT_TIMING=1` the `blastx_diag` line names `mode=w128-cross` and ends with `cross_splits=` (the
  windows with a repeated entry, tested hit by hit). Tests: the unit tests run the 128-bit kernel natively (its SSE
  build) against the per-hit test with every cell test (random and edge tables, the chunks of 1,024 and 64, the
  tables of 16-bit hits, the conflict test on all 4,140 patterns of equal lanes), pin the choice of the cell test
  for every class of CPU (`the_cell_test_follows_the_cpu_and_the_switches`), and run in the WebAssembly build in CI
  (`.github/workflows/web.yml`, step "SIMD kernel tests on wasm32-wasip1": the unit tests of `x_seed_fused` and
  `x_seed_diag` under `web/tools/wasi-test-runner.mjs`); `tests/blastx_diag.rs`
  (`the_128_bit_cross_cell_batches_give_the_reports_of_the_reference`) runs `=2` end to end against the reference
  with every search, the shadow and `=0`.
  Timed on the workstation (node 0, one core, Node 26.8.2, the serial WebAssembly command; `dev` b59c21dc4 against
  the final build 1da1745f4 in one Node process, 7 rounds, rotating rounds after a warm-up; the same output in every arm): a
  50-kb piece of the fly genome x the fly proteome (`-db`, `-evalue 1e-5`; 25-31 hits per used cell) 14.420 -> 11.183 s, x0.748 [0.724-0.789] (7 of 7 rounds below 1),
  five fly cDNAs (19.5) x0.769 [0.756-0.787] (7 of 7), and by hits per used cell (one to three fly cDNAs): 6.77 (the fewest the fused
  loop takes) x0.992 [0.988-1.031] (5 of 7), 7.74 x0.943 [0.939-0.994] (7 of 7), 8.27 x0.901 [0.887-0.948] (7 of
  7), 9.85 x0.858 [0.852-0.886] (7 of 7), 13.32 x0.799 [0.780-0.809] (7 of 7); a 1.5-kb cDNA (4.91, the direct loop
  in both arms) x1.006 [0.996-1.054] (2 of 7), the spread of the rounds. Where the form pays least: at 6.77 hits per
  used cell the gain is within the spread; testing the windows with a repeated entry hit by hit cut their cycles
  there from 0.235 G (in parts) to 0.094 G (a build that tested them in parts was x1.023 [1.013-1.062]), and the
  untimed `perf` counts of the seed functions are 0.70 against the direct loop's 0.67 G (v4-W results/w2/bx128). Native x86-64 with AVX2 (the final build against `dev`, the same rounds): cycles
  x0.9967 [0.9872-0.9985] on the 50-kb piece and x0.9886-1.0003 on the cDNAs, instructions x1.0012-1.0035
  (x0.9998 on the 1.5-kb cDNA); `=2` (the 128-bit kernel in place of the AVX2 one; build e9fec94f8, whose
  kernels are the final build's machine code) x1.116 [1.113-1.119] of the default's cycles on the 50-kb piece and
  x1.049 [1.042-1.055] on the 2.1-kb cDNA, with the same output. Not timed: x86-64
  without AVX2, where the 128-bit kernel replaces the direct loop by default (no run compares the two there; `=2`
  on a CPU with AVX2 compares the 128-bit kernel with the AVX2 one, not with that class's direct loop).
- `LOSAT_X_BXCROSSDEFER=1` (BLASTX, speed; in the strict set since 2026-10-25, from the pull request that
  added it (perf/bx-cross-defer; v4-A14 DECISIONS 26-27): `=0` turns it off; acts where `LOSAT_X_BXCROSS`'s cell
  test runs, on every table blastx's fused loop takes on an x86-64 CPU with AVX2 and POPCNT) `LOSAT_X_BXCROSS`'s
  drain defers the candidate calls of each unit (a batch, or a part of a window with a repeated entry) to the
  unit that next reads one of their entries, or to the end of the drain (`blastp/x_seed_fused.rs`,
  `x_cross_drain` with `DEFER`, exactness argument in its header). A unit's candidate lanes store a marker
  (raw `0xFFFFFFFF`: flag 1, last_hit -1) in place of the entry they read, and the unit's entries, first
  staged hit and candidate lanes go to a record past the stage (written without a branch). A unit that reads the
  marker stops before it stores, the deferred calls are made in order (each entry first given back the value
  its unit read) and the unit runs again from the loop's head, so no value of the batch is live across the
  calls; the calls left are made after the drain's last window, before the last hits are tested or moved. A
  stored value equal to the marker (a flagged last_hit of -1, which a call writes only near offsets of 2^31)
  met with no call deferred is taken as a value: the unit runs with its calls at once, so any table gives the
  same calls. Why it pays: the candidate branch of each batch was the drain's main misprediction (28 of 127
  issued uops per batch squashed, v4-A14 s7); on dense tables a later unit reads a deferred candidate's entry
  0.017-0.029 times per batch and 5.5-7.2 candidates are deferred between two such reads (v4-A14 s8 probe,
  results/s8c). With `LOSAT_TIMING=1` the `blastx_diag` line names `mode=avx2-cross-defer` (`=0`:
  `mode=avx2-cross`). Tests: `tests/blastx_diag.rs` compares the default's and `=0`'s reports with the
  reference's (every search, the built-in `LOSAT_X_BXDIAGMIN` and every table fused) and checks the mode the
  timing line names; the unit tests compare both arms with the per-hit test (the chunks of 1,024 and 64,
  random and edge tables, which hold the marker's value) and count the units that met the marker with calls
  deferred and with none. Measured 2026-10-25 on the workstation (`perf stat` user-space cycles, one physical
  core of node 0 with its HT sibling idle, warmed 3 s before every run, load 13-109 on the other cores; paired
  arms, arm order reversed every other round, medians of the per-round ratios), against `dev` f24d161f: a 50-kb
  piece of the fly genome x the fly proteome (`-db`, `-evalue 1e-5`) x0.966 (0.956-0.970, 8 rounds), 201 reads x
  Swiss-Prot (`-db`) x0.968 (0.962-0.974, 6), 50 fly cDNAs x the yeast proteome x0.981 (0.973-0.991, 10), AP027131
  x AP027133 proteins (`-subject`, `-query_gencode 4`) x0.992 (0.984-0.999, 10), one 2.1-kb fly cDNA x the fly
  proteome (6.77 hits per used cell, fused by `LOSAT_X_BXDIAGMIN` 670) x0.985 (3), and 300 UniRef50 reads (the
  direct loop) x1.002 with the same instructions; instructions x1.003-1.009 and branch misses x0.83-0.94. `=0`
  x0.999-1.004 of `dev` with the same instructions (x1.000): its drain, window and scan functions disassemble as
  `dev`'s but for rip-relative displacements. Every report and every `blastx_diag` count identical between the
  arms, max RSS unchanged; the record space is 41 KiB per thread (the stage's 8 KiB without it). The prototype
  (v4-A14 s8ab2, against `dev` 4c9ba700): x0.961, x0.979, x0.983, x0.994, x0.982. Design and timings: v4-A14
  results/s8c, s8ab1 (a first form with the calls inside the loop: spills, x0.99-1.02), s8ab2 and s9ab1.
- BXSCANBF (graduated 2026-10-26; no variable; always on) (BLASTX, speed; in the strict set from 2026-10-17, by
  the Owner's decision of that day (perf-si-20261012 DECISIONS 175) on the timings below; the scan on the
  presence test went with the variable; acts where the standard lookup table is scanned by the
  direct loop or `LOSAT_X_BXDIAG`'s fused loop; the compressed table and the reference word finder keep their
  scans) the subject words with lookup hits found without a branch per word, by tblastn's loop of
  tblastn's TBNSCANBF (graduated; `tblastx/x_aascan_bf.rs`): the direct loop calls `x_scan_one_range_bf` (NCBI's pairs,
  stop and resume, and `scan_range` values, as for tblastn), and the fused loop lists the positions of 256 words
  with `x_block_candidates` and passes the listed cells to the cell test in position order
  (`blastp/x_seed_fused.rs` `x_scan_cells_bf`; blastp's own loop keeps the presence test). Tests: the fused
  scan's cell calls against the presence-test loop (word sizes 2-4, subjects across the block edges, letters
  1-27), blastp's batched-scan test, and the blastx direct and fused tests (the direct loop's arms, the fused loop's cell tests). The
  shadow switches of that time (`LOSAT_X_BXDIAGSHADOW`, `LOSAT_X_BXSCANSHADOW`; both gone) compared the loops
  with `word_finder`: 1,214,400 subject scans (800 fly cDNAs x yeast) and 2,178,834
  (a 300-nt piece x the first UniRef50 volume), identical. Measured 2026-10-17 on the workstation (node 1, one
  pinned core per arm with its HT sibling idle, the two arms of a pair at once, swapped every round; `-db`,
  `-evalue 1e-5`, one thread; every output the same bytes in both arms, and NCBI BLAST+ 2.17.0's where timed
  beside), time with the switch / without, the share of subject words with hits in brackets: a 300-nt fly cDNA
  piece x UniRef50 2026_03 volume 00 (2,178,834 sequences, 3.0 G residues) [34 %] default loop 21.73-22.01 s /
  35.63-36.41 s (x0.60-0.61; branch misses 1.84 G -> 0.46 G, cycles 108.9 G -> 64.3 G; 4 rounds), with BXDIAG
  26.08-26.32 / 38.09-38.61 (x0.68), NCBI `-db` 32.20 / 32.53 s beside 21.77 / 22.12 s (0.68); one 2.1-kb cDNA x
  the same volume [84 %] 125.64 / 126.05 against 140.41 / 140.72 (x0.89-0.90), with BXDIAG 117.68 / 118.63
  against 123.88 / 125.37 (x0.95), NCBI 145.69 / 146.47 beside 125.45 / 125.52 (0.86); 800 fly cDNAs x yeast
  proteome [98 %] 87.70-87.90 / 87.95-88.31 (x0.997), with BXDIAG 63.22 / 63.44 against 63.77 / 63.84 (x0.99).
  The switch is a const parameter of the fused loop's instances (`x_scan_two_hit_in_with::<BRANCH_FREE>`): with a
  run-time flag, blastx's instance had two scan loops calling the cell test, which the compiler then kept as a
  function called per cell (BXDIAG 41.3-42.3 s on the 300-nt case). The timings above are of the const form;
  BXDIAG without this switch then takes 0.96 of the time before this change on the 300-nt case (37.70-38.10 s
  against 39.20-40.01 s) and 0.99 on 800 cDNAs (63.04 / 63.05 s against 63.45 / 63.72 s). Timed again for the
  default set on the same day (dev 7a5a7f87, whose candidate loop has tblastn's constant shifts of #273; one build,
  the default against `LOSAT_X_BXSCANBF=0`, the pairs as above): 300-nt case 21.34-21.36 s against 35.46-35.54 s
  (x0.60, 3 rounds; it reports no hit at `-evalue 1e-5`, and at the default `-evalue` both give the same rows),
  NCBI `-db` 32.01 / 32.34 s beside 21.10 / 21.21 s (0.66); one 2.1-kb cDNA 125.24 / 129.20 s against 140.98 /
  144.30 s (x0.89), NCBI 146.17 / 145.90 s beside 124.73 / 124.64 s (0.85); 800 cDNAs x yeast 87.18 / 87.26 s against
  87.76 / 88.12 s (x0.99-1.00).
- `LOSAT_X_BXSCANBYTE=1` (BLASTX, speed; in the strict set from the pull request that added it, 2026-10-24;
  `=0` turns it off; `blastx/x_seed_scan.rs` module header, the scan is tblastn's `x_scan_one_range_byte` of
  `LOSAT_X_TBNSCANBYTE`, `tblastx/x_scan_byte.rs`, exactness argument in its header) the direct seed loop scans the
  standard lookup table on presence bytes: the table indexes of a block of 256 words made from the letters at once
  (16 at a time in the vector forms), the candidates listed from one byte per index (32 KB, built the first time the
  direct loop scans with the table and kept with it, in `Lookup::Standard`), the hits of a block copied with one capacity
  test, NCBI's test where the block could fill the offset array and from its first overflow chain on (`LOSAT_X_COPYTWO`); every call returns NCBI's pairs and scan range
  (unit test `x_scan_byte_gives_ncbi_scan_calls_on_blastx_tables` against `s_blast_aa_scan_subject_one_range` on
  `Lookup::new` tables, both forms; the direct-loop test with its arms). The offset array has `X_SCAN_BYTE_SLACK` (20) entries more. CPU
  policy of `LOSAT_X_TBNSCANBYTE`: the vector forms where the CPU has them (AVX2 and POPCNT; little-endian aarch64
  since perf/spd-arm-scanbyte and wasm32 since perf/spd-tbn-kwasm, 2026-12-31), the plain loops for sparse
  tables (at most three tenths of the backbone cells with hits) on every other CPU; `=2` the plain loops for every
  table, `=3` for sparse tables, on any CPU. Elsewhere the scans
  before run (the branch-free scan of BXSCANBF, always on). The fused loop of `LOSAT_X_BXDIAG` keeps its candidate
  loop, so on x86-64 with AVX2 the switch acts on batches with few hits per used cell (`LOSAT_X_BXDIAGMIN`: short
  queries, one to a few; with `LOSAT_X_BXCROSS=0` on every batch), and so on wasm32 and on x86-64 without AVX2 but with
  SSSE3, SSE4.1 and POPCNT (`LOSAT_X_BXCROSS128`); elsewhere the direct loop scans every batch. The switch acts on all
  tables of the direct loop with the vector forms, on its sparse ones without them.
  `LOSAT_X_REACH` records per subject of the direct loop whether the scan on presence bytes ran (`tests/blastx_scan_byte.rs`: reports
  equal `=0`'s for a 300-nt query (sparse table) and six pieces of 1.5-3.9 kb (not sparse), `-subject` and `-db`, 1
  and 3 threads). Timed on the workstation (node 1, one booked core with its HT sibling idle (8 for 8 threads),
  warmed 3 s, perf stat; dev 4c9ba700 against this change, the same output in every arm; medians of the per-round
  ratios): one 300-nt read x UniRef50 2026_03 volume 00 `-db` (2,178,834 sequences), one thread x0.828 (14.96 ->
  12.40 s; cycles x0.815, instructions x0.741), `-evalue 1e-5`
  x0.833, `=3` (the plain loops) x0.853, 8 threads x0.871 (2.53 -> 2.20 s); batches the fused loop takes keep their
  time: one 2.1-kb cDNA x fly proteins `-db` x1.002 (instructions x1.000), 200 and 1,000 short reads x SwissProt
  `-db` x0.998 (one thread) and x0.996 (8 threads); the policy without AVX2 (`=3` with `LOSAT_X_BXDIAG=0` against dev
  with `LOSAT_X_BXDIAG=0`) x1.004 on the cDNA (its table is not sparse; rounds x0.984-1.019) and x0.994 on 200 reads.
  Again on dev bf92a834 (the pull request's base): the read x0.822 at one thread and x0.869 at 8, the cDNA x0.999, 200
  reads x0.983. In WebAssembly with the plain loops, the default there until perf/spd-tbn-kwasm (2026-12-31; the serial
  WASI command under Node 26, one booked core, the default and `=0`
  alternating in one process, 12 rounds, process CPU): the 300-nt read x the first 3,000 UniRef50 records (43.7 M
  letters) `-db` x0.882 (`-subject` x0.981: there the FASTA parse dominates); 600-nt, 1-kb and 2.1-kb queries
  x0.997-1.001 (their tables are not sparse, the scan before ran); 50 cDNAs x yeast proteins x1.002, as much as an A/A
  arm (`=1`) against the default (arm order). With `=2` the plain loops take x0.963 on the 600-nt query's table and
  x1.026 on the 2.1-kb one there, so blastx keeps tblastn's boundary of three tenths for the plain loops (a boundary of
  its own is not measured yet). On Linux arm64 (Neoverse-N2, one core, 9 rounds, `=3` against the scan before, same
  output) a 300-nt query x four proteomes `-db` took x0.965 of the cycles, and queries of 1.5 to 50 kb, whose tables are
  not sparse, x0.998-1.001. The vector forms on aarch64 (2026-12-31): Linux arm64 runners, one core, wall against the tree
  before them (c025eab275), reports equal (Neoverse-N2; V3 in brackets where it ran): a 300-nt query x the four proteomes
  x0.94, 1.5 kb x0.93 (x0.89), 10 kb x0.95-0.96 (max RSS x1.02, with `=0` too).
  The vector forms on WebAssembly (2026-12-31; as measured for `LOSAT_X_TBNSCANBYTE`), pieces of E. coli MG1655 x
  SwissProt `-db`, reports equal: 300 nt (a sparse table) x0.992, 600 nt x0.867, 1 kb x0.889, 2.1 kb x0.900; with `=3`
  x0.998-1.001. A 10-kb query takes the fused loop there and does not reach the switch.
  Probe: `exp/a7-probe` bf65e9ba (v4-A s7, `DESIGN_A7.md`).
- `LOSAT_X_BXHITBF=1` (BLASTX, speed; in the strict set from the pull request that added it, 2026-10-20; `=0`
  turns it off) the direct seed loop (`blastx/x_seed_scan.rs`, exactness argument in its
  header) takes the two outcomes most hits of a flag-0 cell end in, too far (`diff >= window`: `last_hit = s +
  diag_offset`) and overlap (`diff < wordsize`: nothing), without a branch, as TBNHITBF (graduated) does for
  tblastn: with the packed cell `raw`, `d2 = 2 (s + diag_offset) - (raw << 1)` is twice the reference's `diff`
  (the shift brings the 31-bit field's sign; a cleared cell holds `-window`), a candidate is `(d2 - 2 wordsize)
  as u32 < 2 (window - wordsize)`, and the cell's next value is selected. A flag-1 cell or a candidate goes on
  to the reference's statements. Acts per subject where `1 <= wordsize < window`, `0 <= diag_offset` and
  `diag_offset + length + 2 window < 2^30` (otherwise the loop without the test runs: the one-hit search,
  and offsets near 2^30 at a `-window_size` near 2^29). The direct loop scans every subject where no cell test
  of batches across the cells' borders runs (`LOSAT_X_BXDIAG` is off by default there: aarch64, x86-64 without
  POPCNT, SSSE3 or SSE4.1, `LOSAT_X_BXCROSS=0`, and `LOSAT_X_BXCROSS128=0` on x86-64 without AVX2 and in
  WebAssembly), and elsewhere (x86-64, WebAssembly) the query batches whose
  lookup table has fewer hits per used cell than `LOSAT_X_BXDIAGMIN` (short queries); the fused loop of
  `LOSAT_X_BXDIAG` keeps its own tests. With `LOSAT_X_BXDIAG=0` 79-81 % of the hits of the three cases
  below are too far, 14.5-17.4 % overlap, 1.2-1.4 % meet a flag-1 cell and 2.1-2.8 % are candidates
  (v4-A10 probe bx1). The shadow (`LOSAT_X_BXSCANSHADOW=1`, which also printed `[X_SHADOW] BXHITBF
  subjects_compared=N`) went with BXSCAN's graduation; `LOSAT/tests/blastx_hitbf.rs` compares whole reports.
  Measured 2026-10-20 on the workstation (node 0: one physical core for 1 thread, 8 physical cores for 8
  threads, HT siblings idle, the booked cores warmed 3 s before every run, arm order reversed every other
  round, one warm-up round + 6 rounds (4 for the last two cases), medians of the per-round ratios against
  dev 7e73ec9c, the binary before the switch; every report identical between the arms, max RSS equal; a gate
  ran on other node-0 cores meanwhile). With `LOSAT_X_BXDIAG=0` (the direct loop on every subject, as
  without AVX2): AP027131 x AP027133 proteins (`-subject`, `-query_gencode 4`) 1 thread x0.912 (4.62 ->
  4.22 s) and 8 threads x0.949; 50 fly cDNAs x the yeast proteome (`-db`, `-evalue 1e-5`) x0.812 (4.06 ->
  3.30 s) and x0.824; one 2.1-kb fly cDNA x the fly proteome (`-db`, `-evalue 1e-5`) x0.812 and x0.886.
  By default with AVX2 the fused loop takes these three (x1.00-1.01, instructions x1.000). Where the direct
  loop takes a table by default: a 300-nt fly cDNA piece x UniRef50 2026_03 volume 00 (`-db`, 1.76 hits per
  used cell; no row at `-evalue 1e-5`) x0.839 (20.19 -> 17.19 s) and x0.887 at 8 threads (4.18 -> 3.73 s);
  the first 1,000 nt of the 2.1-kb cDNA x the fly proteome x0.833 and x0.916. Cycles x0.81-0.92,
  instructions x0.90-0.96, mispredicted branches x0.38-0.73. With `=0` the instruction counts equal those of
  the binary before the switch (x1.000), cycles x0.997-1.005. On WebAssembly (the serial WASI command,
  wasm32-wasip1, under Node 26 in one process: the module compiled once, a new instance per search, the
  default and `=0` alternating, one warm-up round + 8 rounds; the development machine's i9 at load 16-59, so
  the spread is wide): AP027131 x AP027133 x0.907 (6.11 -> 5.20 s, 7 of 8 rounds below 1), 50 cDNAs x the
  yeast proteome (`-subject`) x0.848 (CPU time x0.789, 8 of 8), the same output bytes. (blastx is not in
  LOSAT Web's ABI v2 yet.)
- `LOSAT_X_BXUNGAPSENT=1` (BLASTX, speed; in the strict set from the pull request that added it, 2026-10-23;
  `=0` turns it off) the two-hit ungapped extension of BLASTX's seed loops, the fused loop of `LOSAT_X_BXDIAG`
  and the direct loop (BXSCAN, graduated), for word size 2 to 4 (word size 3 until item SC9b-1 of line NP,
  2026-11-13: the walk is generic over the word length with a const, `two_hit_in::<TAIL, Q, W>`, and the seed
  loops take the instance of `-word_size` once per subject, never per candidate; the argument for `W` is in
  `blastx/x_ungap_sent.rs`'s header), with the walks of blastp's `LOSAT_X_BPUNGAPSENT`
  (`blastx/x_ungap_sent.rs`, exactness argument in its header; the extension is
  `blastp/x_ungapped_sent.rs`'s `two_hit_in`): no bound test in the walks, the extension inlined into a
  closure (fused loop) or a loop instance (direct loop) of its own. The six-frame query buffer has a sentinel
  before each frame and after the last, and each subject is read with a sentinel at each end (a database's
  bytes as they are stored, the sequence before ending with one; a FASTA subject encoded with one added
  before it), so a step on a sentinel (-128 in the byte table) stops each walk where the reference's
  sentinel or bound stops it (the left walk at the bound one step later, on the buffer's first byte), with
  the same best, length and stop. The checks of BPUNGAP's walks are made once: the word size, the window,
  residue codes below 32 and the sentinels per query batch, codes and sentinels per subject; the X-drop
  (1..=127) per candidate (the X-drops are the contexts' parameters). Off the path (the reference
  extension): a word size above 4 (`-word_size 5`, the compressed table), `-window_size 0` (one-hit), a query batch of more
  than `i32::MAX / 16` letters (another matrix: `i32::MAX / 32`), a candidate whose context's X-drop is
  outside 1..=127, and the searches where `word_finder` runs (the diagnostic stages that trace the seeds).
  Another matrix than BLOSUM62 (item SC6b of line NP, 2026-11-11) takes the same walks with the keys of its
  byte table (blastp's `x_ungapped_sent::keys_of`, which every matrix of BLASTX's table and IDENTITY has: the
  sentinel scores -128 against every code and the largest score is at most 31, so the argument holds with a
  query batch of at most `i32::MAX / 32` letters), and its reference is `extend_two_hit` with the matrix; the
  walks' matrix is a type (`XSent<S: BxScoring>`), so BLOSUM62's loops keep their code.
  The word size 2 and 4 instances add about 0.8 MB of machine code (text 16.27 -> 17.04 MB on dev 159c675a6);
  word size 3 runs the same instructions as before, but its peak memory can rise by up to about 0.25 MB, the
  added code's pages mapped with its own (50 cDNAs x yeast proteins, one thread: VmHWM +248 kB, +1.66 %, on dev
  716faaaaa; +57 to +163 kB on dev 159c675a6). The Owner accepted this as an exception to the rule that the
  memory may rise by no more than the time falls (2026-11-14).
  Measured 2026-10-23 on the workstation (node 1, CPU 40 with its HT sibling and CPUs 41-47 idle, warmed 3 s
  before every run, arm order reversed every other round, one warm-up round + 5 rounds (4 for the UniRef50
  case, 3 for SwissProt), medians of the per-round ratios against dev cd8e0f89, the binary before the switch;
  every report identical between the arms). One thread: a 50-kb fly genomic piece x the fly proteome (`-db`,
  `-evalue 1e-5`) x0.887 (10.08 -> 8.94 s, 5 of 5 rounds below 1; cycles x0.887, instructions x0.799);
  AP027131 x AP027133 proteins (`-subject`, `-query_gencode 4`) x0.965 (3.89 -> 3.76 s); one 2.1-kb fly cDNA
  x the fly proteome x0.940; 201 reads x SwissProt (`-db`) x0.944 (48.58 -> 45.85 s); a 300-nt fly cDNA piece
  x UniRef50 2026_03 volume 00 (`-db`, `-evalue 1e-5`; the direct loop, 1.76 hits per used cell) x0.960. In
  the 50-kb case the extension with the candidate closure went from 250 to 188 cycles per candidate (46.2
  million candidates; 36.0 % of dev's cycles in `perf record`). With `=0` the instruction counts equal dev's
  (x1.0000-1.0002) and the machine code of the loops without the switch is dev's (normalized `objdump`);
  cycles x0.996-1.008 (the same code at other addresses). Max RSS within the spread of repeated runs of one
  binary (14-15 MB on the 50-kb case). On WebAssembly (the serial WASI command, wasm32-wasip1, under Node 26
  in one process: the module compiled once, a new instance per search, the default and `=0` alternating, one
  warm-up round + 8 rounds, on one booked workstation core; the direct loop, as there is no AVX2): AP027131 x
  AP027133 x0.987 (5.63 -> 5.56 s, 8 of 8 rounds below 1), 50 fly cDNAs x the yeast proteome (`-subject`)
  x0.974 (4.28 -> 4.17 s, 8 of 8), the same output bytes.
- `LOSAT_X_BXKAONCE=1` (BLASTX, speed; in the strict set from the pull request that added it, 2026-10-26; `=0`
  turns it off): the Karlin blocks of a query batch that is not split are computed once, not twice, and the
  BLOSUM62 ideal block once per process. `search_core` takes the batch's blocks from `score_block` (in the query
  setup), runs `effective_lengths` on them and sets each context's `is_valid` to the block's `valid`;
  `split_queries` then returns, for a batch that is not split (one chunk, also without gapped), a chunk whose
  `prepared` is a clone of that batch, and the chunk loop called `score_block` on it again: the same compositions,
  so the same ungapped blocks (`valid` = `is_valid && block`, and `is_valid` is the first block's `valid`), and
  `effective_lengths` writes only `length_adjustment` and `search_space`, never `valid` or `ungapped` (it reads
  `ungapped` in ungapped mode). With the switch the serial chunk loop uses the blocks `score_block` gave, kept
  before `effective_lengths` (`search.rs`, `x_raw_params`); the chunks of a split batch have sequences of their
  own and keep `score_block`. NCBI computes the score block once in the query setup and creates a chunk's own only
  for a split query (`prelim_stage.cpp:243-246`). The ideal block (`Blast_ScoreBlkKbpIdealCalc`: the standard
  composition against itself) takes no input, and `score_block` computed it on each call; with the switch it is a
  `OnceLock` (`parameters.rs`; BLOSUM62's, a constant; another matrix's searches compute theirs in
  `score_block_of`, item SC6), which acts on every BLASTX search with BLOSUM62.
  Where: every batch that is not split (one chunk, which always runs through the serial chunk loop, at any thread
  count); class always since #2077, no reach record. A split query's chunks have letters of their own and
  compute their blocks (`score_block`, the computation itself, as NCBI), in the chunk loop, the chunk waves
  (`x_compute_chunk`) and the flow across chunks alike; the kept blocks are dropped where the batch is split.
  Exactness: a unit test (`kept_blocks_equal_score_block_of_the_unsplit_chunk`) compares the kept blocks with
  `score_block` of the chunk field by field, bit for bit, with invalid contexts among valid ones, for a batch of
  several queries and for one long query without gapped; `tests/blastx_unit_cap.rs` compares the reports of
  several queries with it on and off, at 1, 4, 8 and 16 threads, and of a split query at 1 thread, and
  `LOSAT_TIMING`'s `ka_once` (`blastx_batch_*`) shows the kept blocks taken by every batch of the several queries,
  by no chunk of the split query, and nowhere with `=0`.
  Measured on ws (2x Xeon 6338, node 1, one binary, default against `=0`, medians of paired rounds, byte-identical
  outputs): 800 fly cDNAs against 8 / 50 / 200 yeast proteins (`-subject`) at 1 thread x0.771 / 0.800 / 0.875
  (1.382 -> 1.066 s, 1.579 -> 1.264 s, 2.583 -> 2.261 s; instructions x0.690 / 0.723 / 0.820); against 50 and 200
  at 16 threads x0.863 / 0.860 (50 with `-seg no` x0.863); against 8 / 50 at 32 threads x0.875 / 0.918; the whole
  yeast proteome at 16 threads `-subject` / `-db` x0.993 / 0.995; a 660 kb genome (AP027131, split) against 50
  proteins x0.997 at 1 thread, x0.985 at 16. The gain is largest with many queries and few subjects; a split
  query saves only the ideal block.
- `LOSAT_X_BXPOOLN1=1` (BLASTX, memory; in the strict set from the pull request that added it, 2026-10-26; `=0`
  turns it off): a search on one thread (`-num_threads 1`) builds its word-size-3 lookup tables without the pool of
  the pooled build: `blastx::seed::Lookup::new` asks `x_bx_pooled_for(threads)` (`tblastx/lookup/x_lut_direct.rs`),
  builds with `x_build_direct` (its own neighbour memo, `vec!` vectors), as NCBI does, and
  marks the table unpooled (`XKeptPresence::pooled`), so the table's vectors are freed when the lookup drops; only
  tables built pooled go back to the pool. Searches of two threads or more build pooled as before. Why: the pool moves
  vectors between threads (no thread's glibc arena keeps a table's worth); at one thread it held a table and its
  build's temporaries through each query batch's end (the composition-based statistics and the traceback), whose own
  allocations came on top. Results do not change: both builders run `x_build_direct_in` (unit tests compare both with
  the reference builder); `=0` restores the previous choice. Reach: own = a search on one thread, ref = two threads or
  more (both required; the blastx fixtures run at 1 and 4 threads). Test: `tests/blastx_unit_cap.rs`
  (`queries_give_the_report_without_pool_n1`: 4 x 4 kb queries and one 45 kb split query, report equal to `=0` at one
  thread, reach sides at 1 and 4 threads).
  Measured on ws (2x Xeon 6338; dev f5326a59 against e85c95c3 and its `=0`; outputs byte-identical): peak `RssAnon`
  sampled every 50 ms (as v4-MEM), AP027131 (660 kb genome, 68 chunk tables) x 543 proteins (AP027133) `-subject` at
  one thread 26.0 / 22.7 / 26.0 MiB (dev / default / `=0`, 4 runs each; the MF floor is 22.5); sampled every 2 ms
  (one node-0 core): the same row 25.7-26.0 -> 24.1-24.6 (a 1 ms peak at the very end of the run, in every arm, is
  caught by some runs; 22.6-22.8 otherwise), `-db` 25.9-26.0 -> 23.9-24.8, t10 against Swiss-Prot `-db` 7.0 -> 5.7;
  the price is the `=0` form for many small batches: 800 fly cDNAs against 8 / 50 / 200 yeast proteins 12.8-13.2 ->
  13.8-14.1, against the whole proteome `-subject` / `-db` 21.1 -> 22.0 / 13.5 -> 13.9 (NCBI `RssAnon` 17 and more).
  Time at one thread (one node-0 core, TIMED under a node load of 30-95; default against `=0`, medians of paired
  rounds): wall x0.971-1.027 over eight cases (every round above 1.0 only for the proteome `-subject` x1.002 and
  `-db` x1.008, 3 rounds each; every round below for 200 proteins x0.971), cycles:u x1.001-1.006, instructions:u
  x0.999-1.000. 16 threads (node 1): AP027131 x 543
  proteins x1.004, 800 cDNAs x proteome `-subject` x1.000, peaks equal (65-66, 76-78 MiB).
  Forms not taken (line A DECISIONS 53, local): emptying the pool when the last batch leaves its chunk loop raised
  800 cDNAs x 50 proteins at one thread to 15.0-16.7 MiB (after the first free of a mapped table glibc's dynamic mmap
  threshold rises and each later table comes from the heap); freeing a table that lived alone raised AP027131
  `-subject` at 16 threads by 3-5 MiB (`LOSAT_X_BXCHUNKFLOW` builds chunk tables one at a time while other threads
  allocate).

Counters and tests: `LOSAT_X_STATS=1` (counters on stderr; DP and Newton counts need the
`xstats` cargo feature), `LOSAT_X_ADJMEMO_STATS=1` (diagnostic build; distinct composition-adjustment inputs),
`LOSAT_FUZZ_CASES=<n>` (random groups of the linking fuzz test; random problems of the X-drop DP
kernel tests).

X-drop DP capture and replay (diagnostics, not part of the strict set):

- `LOSAT_X_DPCAPTURE=<dir>` (diagnostic build) records every Nth call of each thread that reaches the vector X-drop
  DP as a self-contained problem (residues, matrix, gap costs, x_drop, result
  and edit script) in `<dir>/xdp-<pid>-t<k>.xdp`, one file per thread, appended
  (`utils/x_xdrop_capture.rs`, format in its header). `LOSAT_X_DPCAPTURE_EVERY=<n>` (diagnostic build) sets N
  (default 25). The search output does not change.
- `LOSAT_X_DPREPLAY=<dir>` input of the ignored test `replay_captured_problems`
  (`cargo test --release replay_captured_problems -- --ignored --nocapture`): every captured
  problem through the scalar loops, the DPW128 and the 256-bit kernels and
  the dispatch, compared with the recorded result, then the two kernels timed (median ns per cell
  and per call, traceback and score-only, 8- and 16-bit lanes). `LOSAT_X_DPREPLAY_REPS` (default 7),
  `LOSAT_X_DPREPLAY_OUT=<file>` (append the table to a file). The ignored test
  `w128_replay_captured_problems` does the same for the DPW128 kernels
  only and also runs in the wasm32-wasip1 test build (the libtest `.wasm` under a WASI host such
  as Node's `wasi` module with a root preopen), which times the simd128 kernels.
