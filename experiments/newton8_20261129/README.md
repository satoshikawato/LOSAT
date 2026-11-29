# Experimental eight-lane AVX-512 Newton batches

This stage continues the exact-composition work from LOSAT commit
`bbe7bb8e30dffed6deb3aa1f1b7a42498f83a038`. It is an opt-in experiment, not a
performance result or a release certification. The pair-join and prepared-composition
switches remain off in this experiment's formal comparisons.

## Structural change

The existing composition solver batches four independent Newton problems into AVX2
lanes on x86-64. Its eight-lane body already exists for AArch64 and for x86 unit tests,
but the x86 test wrapper compiles it as two 256-bit vectors. The existing
`LOSAT_X_NEWTONEXACT_LEVEL=2` selected AVX-512 only for the scalar solver; it did not
select AVX-512 for the batched solver.

This stage adds an AVX-512F compilation of the existing eight-lane body. It is selected
only when that existing level-2 option is set and runtime checks detect both AVX2 and
AVX-512F. The wrapper enables both features, including its four-lane tail. Level 1 and
the ordinary default retain the existing fresh four-lane allocation and arithmetic.
The fresh-four dispatch now explicitly checks AVX2 as well, avoiding an unsafe call on
a hypothetical feature set exposing AVX-512F without AVX2.

No Newton arithmetic body was changed. In particular, sums and stopping decisions
retain their per-problem order, logarithms still use the existing implementation,
outputs retain their original problem index, and the eight-to-four tail copies the
same persistent values. The 33,125-byte region from `trait LaneVec` through the lane
bodies is identical to the baseline; its hash is recorded in the source manifest.

## Bounded workspace reuse

A worker retains one four-lane state and, when an eight-lane batch first needs it,
one eight-lane state. Small level-2 batches reuse the same four-lane state used by the
eight-lane tail. Alternating batch sizes therefore never retain a third state.
AArch64's existing retained eight/four pair uses this equivalent container; ordinary
Wasm production dispatch remains four lanes with fresh allocation.

The test asserts that these retained payloads plus their wrapper fit within 384 KiB
per participating worker. On the expected 64-bit layout the payload is 359,152 bytes.
This is not the process's memory limit: allocator metadata, solver stack, input and
output batches, sequence data, HSPs and other search memory are additional. Full-process
RSS must be measured before making a memory claim.

## Source and tests

Only these repository files change:

- `LOSAT/src/core/composition_adjustment/x_newton_lanes.rs`
- `LOSAT/src/core/composition_adjustment/x_newton_lanes_tests.rs`

The `before` copies were checked against the exact GitHub blobs of the base commit.
`newton_avx512_workspace.patch` passes `git apply --check` against those copies.
`newton_source_manifest.json` records source, patch and unchanged-body hashes.
The source has not been built locally because this environment has no Rust compiler.

The existing five active module tests remain unchanged. Two focused tests were added:

1. `x_newton_workspace_reuse_matches_fresh_and_reference_bitwise` compares fresh F4,
   retained F4, and the retained F8/tail pair against the existing reference port.
   It alternates empty, short and larger batches, poisons prior storage with NaNs and
   negative zero, checks all 400 result bits and status, and verifies that the tail
   shares the existing F4 allocation.
2. `x_newton_avx512_matches_four_lanes_and_reference_bitwise` calls fresh AVX2 F4 and
   the AVX-512 F8 wrapper directly in the same process, independent of the process-wide
   option. It checks 23 batches with and without the tail transition, plus the existing
   forced-literal-factor mechanism on high lanes. This test is x86-64 only and reports
   a skip if either required CPU feature is absent. Its executed marker is required
   for native admission.

The native module therefore has seven active tests, serial WASI six, in addition to
the existing ignored benchmark. The inherited corpus includes failed solves; poisoning
reusable storage is not a universal malformed-input certification. Existing tests and
new tests must pass before whole-CLI parity and performance gates.

NCBI source remains the behavioral authority. The changed wrappers cite the same
`optimize_target_freq.c` functions as their unchanged bodies. The available official
C source inspected in this workspace is at `af393bc9ff24bdd0ac77a8d88a8adf66c887cacb`;
whole-tree equivalence to the repository's unavailable `598d8ae6` pin has not been
established. This stage adds no NCBI runtime or build dependency.

## Required execution evidence

A source attribute alone is insufficient to claim eight-wide execution. Native
admission requires all of:

- Both CPU features detected on the actual runner.
- The direct unit-test marker `[NEWTON512_TEST] avx512_executed=1`.
- Disassembly of the measured release executable's `solve_lanes8_avx512` wrapper
  containing ZMM floating-point arithmetic, rather than only wide loads or moves.
- A separate full-CLI diagnostic with positive `NEWTONLANES512 batches`.
- Exact whole-CLI output, stderr and exit status against the named NCBI oracle under
  both levels, with only the repository's existing approved wording mapping.

With `LOSAT_X_STATS=1`, the new diagnostic line is:

```
[X_STATS] NEWTONLANES512 batches=... pooled4_batches=... workspace_payload_cap_bytes=...
```

The existing `NEWTONLANES8` counters also report eight-lane and tail rounds. Diagnostics
are excluded from formal timings. The existing `LOSAT_PREPARED_TIMING=1` can time the
entire batched Newton solve in a separate run even while prepared reuse is disabled.
Its phases are nested; they must not all be added together.

## Formal comparison

Compare all four states on the same host. Set `LOSAT_X_NEWTONEXACT_LEVEL` explicitly
for every state, and keep pair-join and prepared-composition reuse disabled throughout.

| Revision | Level | Batched Newton path on the required AVX2/AVX-512F host | Scalar Newton path |
| --- | --- | --- | --- |
| Fixed baseline `bbe7bb8` | 1 | Existing fresh F4 | Existing level-1 path |
| Fixed baseline `bbe7bb8` | 2 | Existing fresh F4 | Existing AVX-512 path |
| Candidate | 1 | Existing fresh F4 with the explicit AVX2 safety guard | Existing level-1 path |
| Candidate | 2 | AVX-512 F8 with a shared F4 tail; retained F4 for small batches | Existing AVX-512 path |

The baseline level-2 state controls for the scalar AVX-512 dispatch that already
existed before this stage. Compare candidate level 2 against baseline level 2 to
measure the new batched path; candidate level 1 against baseline level 1 checks for
unintended changes to the ordinary path. Comparing the candidate's two levels alone
would also include the pre-existing scalar dispatch difference.

Use one warmup and exactly three retained repetitions per case/state. Report median
and full min-max wall time and RSS. Both baseline levels share one ordinary release
executable, and both candidate levels share one ordinary release executable. Database
creation remains outside search timings and is recorded separately. Use the same four
viral modes and E. coli BLASTP fixture as the preceding experiment; DIAMOND is only a
separately labeled throughput reference with different outputs.

The effect of this stage includes the eight-lane compilation and level-2 small-batch
workspace reuse. A larger all-F4 allocation-reuse experiment would require a separate
candidate and measurement; it is not silently included in level 1 here.
