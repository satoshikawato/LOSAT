# Adjusted-matrix table experiment

The candidate changes preparation of the score source used by the existing Rust DP.
It adds no NCBI executable, library, FFI, subprocess, or build dependency.

## Scope and exactness

- Baseline: `satoshikawato/LOSAT@f58753e096b9f7e2d7021c7cec650f79d821eca6`.
- Default is OFF. Only `LOSAT_X_DPADJTABLE=1` enables reuse. The value is read once.
- BLASTP, BLASTX and TBLASTN CBS redo already call the shared protein traceback wrapper.
- One entry per `GapAlignScratch` contains all 784 i32 scores and their prepared tables.
  Equality compares every score; an address or hash is never sufficient.
- `XdropScratch::reset` is unchanged. DP rows, sentinels, fence state, traceback operations,
  traversal directions, gap costs and X-drop remain per-call inputs/state.
- The cache rejects any score below -32768 or above MAX_M=2000, returning the original
  `Rows28` source. Exact -32768 values retain the existing wide-lane ambiguous-entry rejection.
- Maximum score is computed from the full original 28x28 matrix, without padding entries.
  Gap/X-drop lane eligibility is recomputed from that unchanged maximum on every call.
- Rejected keys are remembered only to avoid preparing them again; no DP result is cached.
- No unbounded per-matrix, per-HSP, per-query or global collection is introduced.

## Source provenance

The repository pin is `satoshikawato/ncbi-blast@598d8ae6a72b923127ba2fbfaffd48e4c83bfbf4`.
Connector reads of both `c++/src/...` and `src/...` in that repository returned HTTP 404.
The actual NCBI source inspected was the official public repository at
`ncbi/ncbi-cxx-toolkit-public@af393bc9ff24bdd0ac77a8d88a8adf66c887cacb`,
`src/algo/blast/core/blast_gapalign.c`, saved locally for source inspection only. The exact source hash and local research path are recorded in the provenance JSON; the external source is not a runtime or build dependency.
Its normal protein row/column accesses at 543/545/578 and 841/843/866 agree with the
locations cited by the existing LOSAT owner. This does not establish equality of whole
source files or trees to the private repository pin. The patch preserves the existing
kernel and its pinned owner references; this is pure reuse of its row-to-table conversion.

## Verification to run

`bash docs/evidence/adjusted_tables_20261129/run_adjusted_tables_gate.sh FULL_CHECKOUT FRESH_OUT` runs the new full-value
cache and DP differential tests, followed by the existing protein-wrapper/scalar test
with the experiment OFF and ON. All are ordinary in-crate tests with no runtime shadow.

For actual CBS workload reach and reuse frequency, build a separate diagnostic executable:

```sh
CARGO_TARGET_DIR=target-adjtable-diag cargo build --release --bin losat --features diagnostics,xstats
LOSAT_X_DPADJTABLE=1 LOSAT_X_STATS=1 target-adjtable-diag/release/losat blastp ...
```

Read `DP_ADJTABLE_BUILDS`, `DP_ADJTABLE_HITS`, `DP_ADJTABLE_DECLINED` from its stderr.
BUILDS counts changed keys, including rejected keys; HITS counts repeated usable keys;
DECLINED counts each call retaining the original Rows28 source. HITS>0 on a real CBS
search is evidence that the production path actually reused a table. OFF must leave all
three zero. Do not use instrumented timings as the formal performance result.

Formal performance uses the normal release build without xstats, fixed baseline plus the
same candidate binary with OFF and ON, one untimed warmup and exactly three measured
repetitions. Compare full output and stderr against baseline and the declared live/frozen
NCBI oracle; retain failures. Include all protein/translated modes and the fallback cases.
Shared native/Wasm kernel validation remains required before any release claim.

## Status at patch preparation

Source copies match their fixed Git blob IDs. Rust tools are unavailable in this local
environment, so this record does not claim a compile, executed Rust tests, speedup, or
complete NCBI parity. CI compilation, rustfmt, the integration gate, and performance
measurement are coordinated by the parent agent. Results must be recorded separately.
