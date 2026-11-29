# Experimental scalar logarithm slice dispatch

Base commit: `c5df90e6ec0054fca22d2174942b76112d6b3ac6`.

This isolated experiment changes how the existing logarithm implementation is
selected. `LOSAT_X_LOG_SLICE=1` explicitly enables native dispatch once per slice.
The default is **OFF**; unset, `=0` and all other values retain the old scalar-call
loop. The logarithm algorithm, tables, polynomials, FMA policies and scalar APIs
are unchanged. This stage does not change SIMD width or introduce AVX-512.

## Implementation and source authority

The original `x_logclone::log_slice` calls `x.glibc_ln()` for every zipped element.
In generic x86 builds, the existing scalar entry loads an `AtomicPtr` and indirectly
calls the Fused or Emulated implementation for each value. That opaque boundary is
intentional: a direct target-feature call can be inlined by rustc 1.92 despite
`inline(never)`, moving FMA instructions outside the allowed module.

The new slice entry uses the same pattern inside `utils::glibc_fma_libm`, with its
own `unsafe fn(&[f64], &mut [f64])` pointer. Resolution uses the identical independent
FMA CPU check. Both selected kernels walk zipped elements and call the unchanged
`ln_impl::<Fused>` or `ln_impl::<Emulated>` in order. A nonempty slice incurs one
pointer load and indirect call. Empty zipped input returns before native resolution.
The code pointer is immutable; there is no state payload or per-slice allocation.

Compile-time Fused portable targets retain a non-inlined entry. WASI retains the
existing scalar `ln` call loop and Emulated policy, with no assumed dispatch gain.
The public `x_logclone::log_slice` still checks equal lengths with `debug_assert_eq`
before looking up the switch. In release builds it retains zip/min-length behavior,
including the untouched suffix of a longer output.

The old scalar logarithm entry, `ln_impl`, `ln_poly`, `ln1_poly`, FMA implementations,
and tables are unchanged. Their source hashes are recorded in
`log_slice_source_manifest.json`. NCBI calls `log` element by element at
`optimize_target_freq.c:636,679`; this experiment retains the repository's existing
pure-Rust implementation and adds no NCBI runtime/build dependency.

Exact baseline Rust sources:

- [x_logclone.rs at c5df90e6](https://github.com/satoshikawato/LOSAT/blob/c5df90e6ec0054fca22d2174942b76112d6b3ac6/LOSAT/src/utils/x_logclone.rs),
  Git blob `0313b1599e34e81de7619f51b5614a7a682d1b26`.
- [glibc_fma_libm.rs at c5df90e6](https://github.com/satoshikawato/LOSAT/blob/c5df90e6ec0054fca22d2174942b76112d6b3ac6/LOSAT/src/utils/glibc_fma_libm.rs),
  Git blob `3845ff4b3cb805555962ae20fdb7af80617cf6f7`.

The existing NCBI pin citations are preserved. Available official C source in this
workspace is at `af393bc9ff24bdd0ac77a8d88a8adf66c887cacb`; whole-tree equivalence to
the repository's unavailable `598d8ae6` pin has not been established.

## Why this path is being tested

The prior E. coli F4 diagnostic reported 1,305,133 busy lane-rounds. With finite,
nonzero BLOSUM62 q values, each problem's initial 400 logs cancels its skipped
first-iteration log work, giving a source-derived 522,053,200 F4 log evaluations.
The current F4 diagnostic at c5df90e6 reports the same busy-round count. This is a
source-derived work count, not a direct dispatch count or exclusive log timing.

The current F4 OFF diagnostic measured roughly 5.01 seconds for all Newton work
inside a 29.63-second search. Its native gate is
[run 46251274032, job 141309820854](https://github.com/satoshikawato/LOSAT/actions/runs/46251274032/job/141309820854).
That Newton region includes other work and does not establish a dispatch-only
saving. There is no measured speed result for this slice experiment.

## Tests and diagnostics

Three new cross-platform tests are added:

- `utils::glibc_fma_libm::slice_tests::ln_slice_matches_scalar_bitwise`
- `utils::glibc_fma_libm::slice_tests::ln_slice_zip_semantics`
- `utils::x_logclone::tests::log_slice_dispatch_preserves_public_semantics`

The first compares the selected slice entry against the old selected scalar entry
on 40,088 values. Its corpus covers signed zero, infinities, negative values,
subnormal/normal boundaries, NaN payloads, near-one branch boundaries, every normal
power of two and neighbors, table-index boundaries, and deterministic raw-bit
inputs. Every result is compared by `to_bits`; NaNs are not canonicalized for the
comparison. The Emulated slice body is separately compared with Emulated scalar
calls on the same corpus, including on native FMA hosts. Repeated length-400 calls
exercise the production slice shape. The corpus is a focused gate, not a proof for
every possible bit pattern.

The other tests check empty and truncated slices, output guards and suffixes, and
both wrapper bodies without modifying process environment. Native unwinding debug
builds verify that the actual public length assertion fires before output changes.
WASI avoids intentional public-entry debug panics that could abort its test process;
its direct body/helper tests still exercise zip truncation and empty inputs.

With the inherited six Newton tests, the focused gate has nine tests per state on
native and serial WASI. Both states run in separate processes. The new corpus marker is:

```
[LOG_SLICE_TEST] exact_bits=1 selected_mode=fused fma_executed=1 cases=40088
```

WASI reports `selected_mode=emulated` and `fma_executed=0`. Native admission requires
an actual FMA-capable host and the Fused marker; feature detection is independent
of AVX2.

When `LOSAT_X_STATS=1`, the existing command-exit hook reports:

```
[X_STATS] LOGSLICE enabled=... slices=... values=... mode=...
```

Counters update once per nonempty enabled slice, only when statistics are enabled.
There is no per-value counter. Candidate OFF must report zero counts and `unused`.
A separate native ON CLI diagnostic must report positive counts and `fused`; WASI
ON reports `emulated`. Unit tests directly exercise the new helper even in an OFF
process, so reach assertions use separate CLI processes.

## Verification and formal comparison

The strict formatting preflight must pass before heavy builds. The existing source
and whole-binary `check_fp_contract.py` gates remain unchanged; no ledger exception
or new `mul_add` site is added. Native disassembly must show FMA inside the inspectable
`ln_slice_fused` entry and no EVEX/ZMM/opmask instructions in that kernel. The opaque
function-pointer boundary, not `inline(never)` alone, keeps FMA confined.

Compare fixed c5df90e6, candidate OFF and candidate ON on the same host. All states
use `LOSAT_X_NEWTONEXACT_LEVEL=1`, `LOSAT_X_NEWTON_WORKSPACE=0`,
`LOSAT_X_PAIR_JOIN=0` and `LOSAT_X_PREPARED_COMPO=0`. The candidate's two states share
one ordinary release binary; only `LOSAT_X_LOG_SLICE` differs. Preserve repository
generic target flags, remove inherited host-specific overrides, fix LEVEL1 and the
documented glibc hwcaps mask; inspect selected kernels separately. These controls
do not constitute a proof that every instruction in the whole process excludes
AVX-512.

Require exact whole-CLI output, exit status and approved stderr handling before
formal timing. Use the same five cases, one warmup and exactly three retained
repetitions per state/case; report medians and full min-max time/RSS ranges.
Diagnostics are separate from timed runs. NCBI database construction remains outside
search timing. DIAMOND is omitted under the user's ISA restriction.

## Source package and current limits

Four log files belong to this implementation: the two runtime files above and the
new siblings `glibc_fma_libm_slice_tests.rs` and `x_logclone_tests.rs`.
`log_slice_runtime.patch` contains those changes. Two additional Newton files carry
only the root-applied, exact prior CI formatting patch; see
`inherited_format_manifest.json` and `inherited_f4_rustfmt.patch`. Their arithmetic
region is unchanged and they are included in the final upload list.

This environment has no Rust compiler. Static source checks and the independent
review precede CI compilation, exact-bit execution, CLI parity and timing. No
runtime speed or universal parity claim is made by this staged source package.
