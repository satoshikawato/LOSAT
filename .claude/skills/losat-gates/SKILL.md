---
name: losat-gates
description: Choose and run LOSAT verification by what a change touches - the quick, standard, and full tiers with their commands, run times, and when each is required for engine, adapter, app, and docs changes; the conditional full-gate items (Gate A, V-ABI full, option sweeps, capture, V-PERF, independent audit); and GitHub CI. Use before committing, before pushing, before a pull request to main, and when writing a session instruction's gate section.
---

# LOSAT verification tiers

Pick the tier from the paths the diff touches, not from the kind of session. A higher tier
includes the lower ones. A session instruction (`docs/losat_web_gui_sessions/*.md`) that
explicitly requires a gate wins over this table; when you write an instruction, choose its gates
from this table (Owner approval, 2026-10-08). Run times were measured on this machine in
2026-09/10 (sources: gate logs, file times, `gh`, transcripts). Every search-running step follows
the cap and lock in skill `losat-oracle-runs`. Hand runs longer than a few minutes to the
`losat-test-runner` agent, or run them through `.claude/scripts/run_quiet.py`, so the full output
stays in a log file.

`AGENTS.md` rule 10 still applies to parity work: do not run "maybe helpful" tests while known
NCBI divergences remain open. App commits follow `web/AGENTS.md`.

Notation: `$N` = the LOSAT release binary under test; all cargo calls use
`RUSTUP_TOOLCHAIN=1.92.0` and the worktree's `--target-dir "$BUILD_ROOT/wt-<topic>"` (skill
`losat-worktree`); run from the worktree root.

## Which tier

| Diff touches | Per commit | Before push | Before a PR (to `dev`) or a parity/performance claim |
| --- | --- | --- | --- |
| Docs, evidence records, instructions only | none | none | none (CI `rust` runs; fast regressions select no program) |
| `web/app` only | quick | standard (app) | `run_gate.sh` once at the end of the stage |
| `web/adapter` (ABI, reactors) | quick | standard + V-ABI quick + v1 WASI matrix | + V-ABI full for the touched programs |
| One program's directory under `LOSAT/src/algorithm/` | quick | standard, restricted to that program | full, restricted to that program |
| Shared engine code (`cli`, `report`, `blastinput`, `core`, `stats`, `utils`, readers, option parsing) | quick | standard, all programs | full, all programs |

## Quick (each commit during a step; under 5 minutes, no NCBI runs)

Engine:

```bash
cd LOSAT && cargo fmt --check                                                   # ~12 s
cargo build --release --locked --target-dir "$BUILD_ROOT/wt-<topic>"            # ~1 min warm
export LOSAT_BLASTX_WORKER_LOG="$BUILD_ROOT/blastx-worker.log"
cargo test --locked --all-features --lib --target-dir "$BUILD_ROOT/wt-<topic>" <module path>   # inline tests
cargo test --locked --all-features --test <suite> --target-dir "$BUILD_ROOT/wt-<topic>" <file>::<filter>   # integration, e.g. --test blastn blastn_strand::
cd .. && python3 docs/evidence/losat_web_e2a/check_losat.py --losat "$N" --threads 1 --programs <touched>   # ~26 s
```

plus the one focused fixture from the stage's `AUTHORITY.md`. Adapter: `cargo fmt --check` and
`cargo test --locked` in `web/adapter` (tests about 2 min, after a cold build of about 7 min on 4 CPUs). App: `cd web/app && npm run check` (median
77 s); `npm ci` only when `package-lock.json` changed.

- A bare `cargo test <filter>` builds and links every test binary before it filters: the lib tests, the bin, and the eight under `LOSAT/tests/` (the suites blastn, blastp, blastx, tblastn, tblastx and common in `tests/suites/`, plus blastn_report_stream_api and thread_memory). A plain `cargo test --test <suite>` runs all of that suite's files' tests at once, up to the CPU count, so a timing gate passes `-- --test-threads N`.
- `LOSAT/Cargo.toml` and `web/adapter/Cargo.toml` set `[profile.test] opt-level = 1`, so a local test build needs no `CARGO_PROFILE_TEST_OPT_LEVEL`. CI builds with the same profile (`LOSAT/Cargo.toml`: no line tables, which `~/.cargo/config.toml` keeps in local builds).

## Standard (end of a step and before every push; 10-25 minutes)

Engine, in addition to quick:

- clippy, the four LOSAT configurations of the gate script (`--all-targets --all-features -D warnings`,
  `--all-targets --no-default-features`, `--lib --target wasm32-wasip1 --no-default-features`,
  `--lib --target wasm32-wasip1-threads --features wasm-threads`): about 5 min warm;
- the whole `cargo test --locked --all-features`, started in the background and waited for once
  (count its tests with `cargo test --locked --all-features -- --list 2>/dev/null | grep -c ': test$'`;
  the time depends on the machine's load, so take it from the run's log, not from this file);
- `python3 LOSAT/tests/ci_fast_regressions.py --losat "$N" --out "$BUILD_ROOT/<task>/fast" --changed-from <base> --jobs 4`
  (S02 baseline hashes, Gate A and TLOSAN Stage G frozen hashes, outfmt 0 fixtures, and the
  BLASTN/TBLASTX frozen regressions of the selected programs; 1-2 min);
- `check_losat.py --threads 1`, `2`, and `4` (1.5 min); `python3 docs/evidence/losat_web_e2a/run_oracle.py --bin-dir "$NCBI_BIN" --out <dir>` when fixtures changed (49 s);
- `python3 LOSAT/tests/{blastn,tblastx,range}_regression_fixtures.py check --losat "$N" --jobs 4 --out <tsv>` for the touched programs (under 1 min).

When `web/adapter`, `web_api`, WASI, or threading changed: build the reactors
(`web/adapter/tools/build_reactors.py`), `check_build_identity.py`, V-ABI quick
(`v_abi_cases.py --suite quick` + `node web/adapter/tests/v_abi.js ...`, 4-10 min, run alone), and
the v1 WASI matrix (`LOSAT/tests/check_wasm_threading.py`, 2-3 min).

App: `cd web/app && npm ci && npm run check && npm run e2e` (FakeEngine build, about 3.5 min).
Add the engine-build E2E (`LOSAT_WEB_REACTORS=... LOSAT_WEB_NATIVE=... npm run e2e`, 2.5-4.4 min)
only when engine-worker, data-worker, or adapter-facing code changed.

## Full (before a PR to `dev` or a release-facing claim; one gate at a time)

The stage's gate script (copy of `docs/evidence/losat_web_e2d/gates/s11_gates.sh` with a new
`GATE=` prefix), restricted to the program groups the diff touches, run stage after stage under
`flock "$BUILD_ROOT/oracle.lock"`. Today's whole gate takes 112-273 min (median 193). Add each item
below only when its condition holds:

| Item | Time | Required when |
| --- | --- | --- |
| Capture, all 236 cases (`capture_outputs.py run ... --jobs 4`, then `compare` with the S02 baseline and the previous gate) | median 37 min | TBLASTX or shared code changed; otherwise the standard tier's fast regressions cover the same hashes |
| Gate A, 20 pairs (`LOSAT/tests/audit_tblastx_v010.py`) | 3-5.6 h when overlapped; run alone | TBLASTX or shared scoring, statistics, or reader code changed, unless the capture of the same commit matches the S02 baseline and the Gate A frozen hashes for all 20 TBLASTX pairs (a change proven byte-identical; the NCBI side is the fixed oracle; Owner 2026-10-10) |
| V-ABI full (`run_v_abi_parallel.py ... --jobs 4`) | median 167 min | ABI, adapter, `run_local`, or report layer changed; only the touched programs' cases |
| Option sweeps (`docs/evidence/losat_web_e2e/option_sweep.py`, TBLASTN/TBLASTX `--jobs 2`) | 30-34 min, up to 8.6 GB per case | option parsing, validation, or a program's defaults changed |
| Range and title sweeps (`docs/evidence/losat_web_e2d/range_sweep.py`, the latest stage's `title_sweep.py` and `check_inputs.py` under `docs/evidence/losat_web_e2*/`) | under 1 min each | range handling, FASTA reading, or defline reporting changed |
| V-PERF (`perf_cases.py run ... --repeat 3`; settle cases over +5% with `--repeat 5`, not 10, Owner 2026-10-01) | 2-3 min, quiet machine | hot loops, threading, or output writers changed (plan §6.2 limits the +5% rule to the S02-S04 and SX refactors) |
| Independent audit (`losat-reviewer`, one angle per agent, at most two running searches) | first round about 73 min | new NCBI-ported behavior or a release-facing claim; not for a change proven byte-identical by capture |
| App gate `docs/evidence/losat_web_w3/run_gate.sh` | 19.5 min; `LOSAT_WEB_GATE_STEPS=after-review` 11.8 min after a review fix | end of an app stage |
| Nightly (`gh workflow run nightly.yml`; do not rerun locally) | about 2 h on GitHub | release candidate, or `LOSAT/src` changed since the last green nightly of the branch (the schedule runs `main` and `dev`: `gh run list --workflow nightly.yml --branch dev`) |

## GitHub CI

A PR runs `ci.yml` (`rust` 10-12 min: lint, the test build in two parts, the unit tests in about
6 min and the rest in about 4, then six cargo-nextest shards of 3-5 min; `fast output regressions`
9-13 min with all programs; runs of 2026-11-13 after #1088, 15-18 min before #1082, #1083 and #1088)
and, when a changed path matches the `pattern` of the `changes` job of `web.yml` (`web/**`, the engine's
sources and build inputs among them), the jobs of `web.yml` (42 min, the median of 35 runs of 2026-12-29/30 with seven
browser-engine shards: reactors and native, then V-ABI
quick, one process per reactor, and ten browser-engine shards, beside the FakeEngine application's
tests in three browser jobs; 17 min p50 of 69 runs of 2026-11-12/13 before V-ABI's two processes,
#1075). A push to a branch without a PR starts none. Nightly runs `--all-cases` and the WASI
matrix (median 120 min). Do not rerun locally what CI runs for the same commit.
