# Slice logarithm dispatch design

Base: `c5df90e6ec0054fca22d2174942b76112d6b3ac6`. The root approved this isolated,
default-off implementation after the read-only viability review. It does not modify
the active F4 experiment or use AVX-512.

## Existing work and attribution

`x_logclone.rs` (Git blob `0313b1599e34e81de7619f51b5614a7a682d1b26`) calls
`x.glibc_ln()` for each zipped value. In generic x86 builds,
`glibc_fma_libm.rs` (blob `3845ff4b3cb805555962ae20fdb7af80617cf6f7`) loads an
AtomicPtr and indirectly calls its selected scalar entry per value. This boundary
is deliberate: rustc 1.92 can inline direct target-feature calls despite
`inline(never)`, and FMA must stay within the allowed module.

The prior E. coli diagnostic had 1,305,133 busy F4 lane-rounds. For its finite,
nonzero BLOSUM62 input probabilities, 400 initial logs per problem cancel the
skipped first-iteration logs, giving a source-derived 522,053,200 F4 log evaluations.
This excludes scalar small-batch/miss work and is not an exclusive timing or a
machine-code dispatch count. The current F4 c5 diagnostic reported the same busy
round count and approximately 5.01 seconds for all Newton work within a 29.63-second
search. Only part of that region can be removed by dispatch changes.

## Selected implementation

The default remains the old element loop. `LOSAT_X_LOG_SLICE=1` enables the new entry.
Generic x86 uses a separate opaque `unsafe fn(&[f64], &mut [f64])` AtomicPtr inside
`glibc_fma_libm`, resolved with the identical independent FMA CPU check. Its Fused
and Emulated bodies iterate the unchanged `ln_impl` in input order. Empty zipped
input returns before resolving. The pointer publishes immutable code only.

Compile-time Fused portable targets keep a non-inlined entry. WASI retains its
existing scalar `ln` call loop and Emulated policy; no per-element dispatch gain is
assumed there. No tables, FMA implementations, logarithm branches, polynomials,
rounding behavior or scalar APIs are changed. No new allocation or per-value
counter is introduced.

The existing `debug_assert_eq` remains before selection. Release behavior remains
zip/min-length, including untouched output suffixes. The new bulk helper has the
same truncation behavior independently of assertion mode.

## Evidence gates

The bitwise test compares old and new selected paths and separately tests the
Emulated loop on 40,088 edge, reduction-boundary and deterministic raw-bit values.
All values, including NaN results, are compared with `to_bits`; there is no NaN
canonicalization in the assertion. Separate tests check empty/truncated slices,
output guards, both wrapper modes, and the native debug assertion. WASI avoids
intentional debug panics that could abort its test process.

Native evidence must show the actual selected mode as Fused, positive slice/value
counts in a separate CLI diagnostic, FMA in the opaque `ln_slice_fused` kernel,
and no AVX-512 instructions in that new kernel. Existing source and binary
`check_fp_contract.py` gates remain unchanged. Whole CLI comparisons and formal
measurements use ordinary release binaries; no diagnostic counters are enabled
in timed runs. No speed claim precedes those measurements.
