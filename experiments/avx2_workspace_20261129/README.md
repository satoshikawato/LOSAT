# Experimental F4 Newton workspace reuse

This stage starts directly from LOSAT commit
`bbe7bb8e30dffed6deb3aa1f1b7a42498f83a038`. It follows the user's instruction to keep
AVX-512 out of this experiment. Native execution uses `LOSAT_X_NEWTONEXACT_LEVEL=1`;
WASI uses the existing plain four-lane body. No SIMD width, arithmetic body or scalar
solver is changed.

## Default and scope

`LOSAT_X_NEWTON_WORKSPACE=1` explicitly enables reuse of one four-lane Newton working
state per participating worker. The switch is read once per process. Unset, `=0` and
other values retain the existing fresh-allocation path; the default is **OFF**.
The decision is made after the existing small-batch and architecture dispatch:
batches smaller than three still use the scalar path, and AArch64's existing
eight-lane batches and retained F8/tail container remain unchanged.

The reuse path calls the existing AVX2 or plain F4 kernel with the same inputs and
result order. AVX2 is explicitly detected before the new pooled helper calls its
AVX2 kernel. The current call loads or mirrors persistent lane values, and the
existing scratch writes initialize temporary values before reading them. Reusing
the allocation does not change those operations. The 33,125-byte generic arithmetic
region is byte-identical to the baseline, as recorded in the source manifest.

Only these repository sources change:

- `LOSAT/src/core/composition_adjustment/x_newton_lanes.rs`
- `LOSAT/src/core/composition_adjustment/x_newton_lanes_tests.rs`

The original copies are the previously verified GitHub blobs of `bbe7bb8`.
`f4_workspace.patch` contains the complete source change, and
`f4_workspace_source_manifest.json` binds the sources, patch and this README.
This environment has no Rust compiler, so local source review and patch validation
must be followed by the native and WASI CI gates.

## Memory scope

The new retained payload is one `LaneState<F4>` plus its
`RefCell<Option<Box<...>>>` slot per participating worker. The expected 64-bit size
is 119,728 bytes (119,712 bytes of solver state and 16 bytes of slot storage).
The focused test requires the actual target's payload to fit within 128 KiB.
There is one allocation per worker that reaches the pooled path, independent of
how many batches or problems it subsequently handles.

This bound excludes allocator metadata, TLS runtime storage, inputs/results, the
solver stack, and other search data. On AArch64 the pre-existing F8/tail container
is additional and unchanged; this experiment's F4 allocation can also be retained
if that worker processes a three- or four-problem batch. Full-process RSS remains
part of the formal comparison.

## Differential test

The existing five active module tests remain unchanged. The new cross-platform test is:

`core::composition_adjustment::x_newton_lanes::tests::x_newton_f4_workspace_reuse_matches_fresh_and_reference_bitwise`

It compares fresh plain F4, retained plain F4, and the pooled production dispatch
against the existing reference port. When AVX2 is available it additionally calls
fresh and retained AVX2 F4 directly in the same process. It checks status and all
400 f64 result bit patterns. Batch sizes alternate through
`0, 1, 2, 3, 4, 5, 7, 16, 33, 3`; every reusable f64 array is poisoned with a NaN
payload or negative zero before reuse. The retained production allocation address
must remain constant. Three further batches force the existing literal-factor
fallback, for 101 checked problem positions overall.

The test prints:

```
[NEWTON_WORKSPACE_TEST] reuse_executed=1 avx2_executed=... checked_problems=101 workspace_payload_cap_bytes=...
```

Native and serial WASI each have six active module tests, plus the inherited ignored
benchmark. These scoped tests use the repository test profile's opt-level 1 with
line-tables-only debug information. Optimized execution is independently checked by
the ordinary release CLI gates and native F4 wrapper disassembly. The native AVX2 gate requires `avx2_executed=1`. Run the active module
tests with the workspace switch off and on in separate processes. Existing tests
exercise the dispatch boundary; the new direct calls isolate storage reuse without
mutating the process environment inside a test. The inherited corpus includes
failed solves, but it does not certify every malformed input.

## CLI diagnostics and formal comparison

With `LOSAT_X_STATS=1`, both switch states print:

```
[X_STATS] NEWTONWORKSPACE enabled=... pooled4_batches=... workspace_payload_cap_bytes=...
```

The OFF state must report `enabled=0` and `pooled4_batches=0`. A separate native
E. coli BLASTP diagnostic must report `enabled=1` and a positive pooled batch count
for the ON state. The counters and phase timers are excluded from formal timings.
The existing prepared-composition timer can measure whole Newton batches in a
separate run while prepared-composition reuse is disabled; its nested phases must
not all be added together.

Use three states on the same host:

| State | Source | Workspace switch | Newton level |
| --- | --- | ---: | ---: |
| Fixed baseline | `bbe7bb8` | 0 | 1 |
| Candidate OFF | Candidate | 0 | 1 |
| Candidate ON | Candidate | 1 | 1 |

Set `LOSAT_X_PAIR_JOIN=0` and `LOSAT_X_PREPARED_COMPO=0` throughout. The candidate's
two states share one ordinary release executable; baseline uses its own fixed
release executable. Record build flags and ensure they do not enable AVX-512
implicitly. No LEVEL2 process or AVX-512-specific test is part of this stage.

Require exact whole-CLI output, approved stderr wording and exit-status parity
before timing. Use the existing four viral modes and E. coli BLASTP case, one untimed
warmup and exactly three retained timed repetitions per case/state. Report median
and full min-max wall time and RSS. Prepare NCBI databases outside search timings
and retain that provenance separately. The prebuilt DIAMOND 2.2.9 comparator is
omitted from this experiment because its dispatch may automatically select AVX-512;
the user explicitly excluded that ISA. There is no new same-runner DIAMOND speed
comparison. This stage has no measured speed result.

## Source authority

NCBI remains the behavioral authority; the new storage wrappers cite the same
`optimize_target_freq.c` initialization and iteration functions as the unchanged
solver. No NCBI runtime or build dependency is added. The inspected official C files
available here are at `af393bc9ff24bdd0ac77a8d88a8adf66c887cacb`; whole-tree equivalence
to the repository's unavailable `598d8ae6` pin has not been established.
