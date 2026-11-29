# Scalar logarithm-slice experiment harness

This is an isolated, default-OFF experiment on top of fixed commit
`c5df90e6ec0054fca22d2174942b76112d6b3ac6`. The planned branch is
`experiment/ncbi-log-slice-20261129`. These scripts are comparison and CI tools;
they are not LOSAT runtime dependencies. Local selfchecks execute no Rust,
ELF binary, NCBI search, or performance benchmark.

## Compared states

| State | Executable | `LOSAT_X_LOG_SLICE` |
|---|---|---:|
| `baseline` | Ordinary release from the fixed commit | `0` |
| `candidate-off` | Exact candidate ordinary release admitted by native gates | `0` |
| `candidate-on` | The same candidate executable | `1` |

Every state fixes `LOSAT_X_NEWTONEXACT_LEVEL=1`, `LOSAT_X_NEWTON_WORKSPACE=0`,
`LOSAT_X_PAIR_JOIN=0`, and `LOSAT_X_PREPARED_COMPO=0`. Inherited LOSAT,
host-specific Rust/code-generation, and Cargo profile overrides are removed.
The repository's target flags remain in effect. The glibc IFUNC mask from the
preceding AVX2 experiment remains fixed and preserves FMA. This mask does not
claim to override independent CPU dispatch in every dependency. DIAMOND is
omitted because the available prebuilt comparator has no verified runtime
AVX2 ceiling.

The speed hypothesis concerns removing native generic x86 per-value opaque
dispatch while keeping each scalar logarithm's arithmetic unchanged. WASI
keeps the existing Emulated arithmetic and provides a parity gate; it is not
a claim of the same dispatch speed opportunity.

## Job order and exact executable handoff

1. **Preflight** runs strict Rust 1.92 formatting and the bound source contract.
   A formatting failure preserves the exact `rustfmt.patch`, restores the
   committed files, and fails. No expensive build starts after that failure.
2. **Baseline build, native gate, and WASI gate run independently after
   preflight succeeds.** Baseline builds the pinned source in a detached
   worktree while the semantic gates build and validate the candidate.
3. **Formal measurement** requires all three jobs to pass. It downloads the
   baseline executable and the exact native-gated candidate from ordinary
   same-run Actions artifacts. It does not build or recover an executable
   from a cache.

Each executable artifact contains only `losat` and `manifest.json`. Formal
validates the producer's manifest SHA256 output, binary SHA256 and size,
repository, workflow branch/path, run ID and attempt, producer job, exact
source commit and runtime tree, Cargo/configuration hashes, toolchain text,
ordinary release command, fixed environment, and producing summary hash.
The native candidate binary hash comes from the validated native gate
summary; the candidate manifest hash comes from the native job output. An
identity mismatch stops formal before either executable runs. Downloaded
executable permissions are restored only after those checks.

The two `losat-log-slice-executable-*` artifacts have one-day retention and
are CI inputs, **not raw-evidence release assets**. Their hashes and complete
manifests are retained as text in `binary-handoff.json` and the formal receipt
files. The five possible archival text roles are preflight, baseline-build
evidence, native gate, WASI gate, and formal. Failed or skipped jobs do not
imply that their artifacts exist.

## Source, floating point, and unit gates

The harness pins the four reviewed log implementation/test files and the two
inherited Newton formatting-only files. The latter are bound to
`inherited_format_manifest.json` and the exact prior-CI formatter patch.
It compares `ln_impl`, `ln_poly`, `ln1_poly`, and the F4 arithmetic region with
the fixed baseline. Existing Newton scalar CPU selection, Cargo configuration,
and `check_fp_contract.py` remain byte-identical to the baseline.

Native requires AVX2 and FMA on the current runner. The unchanged repository
`check_fp_contract.py` checks both source and the complete ordinary release
binary, without expanding its FMA allowlist. Separate disassembly checks
inspect the existing F4 wrapper and the new `ln_slice_fused` wrapper: the
former must contain YMM floating-point operations, the latter scalar FMA,
and neither may contain EVEX/ZMM/opmask instructions. These wrapper checks
do not claim that every unused function in the baseline binary lacks wider
instructions. LEVEL2 is never selected.

Both OFF and ON execute the six existing Newton tests plus these three exact
log tests on native and serial WASI, for nine selected tests per state/target
and 36 successful executions if every gate passes:

- `utils::glibc_fma_libm::slice_tests::ln_slice_matches_scalar_bitwise`
- `utils::glibc_fma_libm::slice_tests::ln_slice_zip_semantics`
- `utils::x_logclone::tests::log_slice_dispatch_preserves_public_semantics`

The bitwise marker must report 40,088 cases, `selected_mode=fused` and
`fma_executed=1` on native, and `emulated`/`0` on WASI. Existing Newton
reuse/AVX2 test markers remain required even though production workspace
reuse is disabled. Tests use the repository opt-level 1 with line tables;
the production CLI checks use the separate ordinary release executable.
The ignored Newton benchmark is not run or counted.

## CLI parity, diagnostics, and formal samples

The native gate covers the same five pinned cases as formal: viral BLASTP,
BLASTX, TBLASTN, TBLASTX, and E. coli self-BLASTP. Serial WASI covers the four
viral modes, preserving the preceding experiment's bounded gate scope.
Every selected case has a fresh pinned NCBI 2.17.0 oracle. Candidate OFF/ON
each run once normally and once diagnostically, with full exit/output/stdout/
stderr equality after the existing wording mapping. Only declared diagnostic
stderr prefixes are removed for diagnostic comparisons.

Diagnostics are separate processes with `LOSAT_TIMING`, `LOSAT_X_STATS`, and
`LOSAT_PREPARED_TIMING`. Candidate OFF requires zero log-slice counts and
`mode=unused`. Reached ON calls require `mode=fused` on native and `emulated`
on WASI. Native E. coli must reach the new path with positive slice/value
counts. Workspace/pair/prepared experiments must remain disabled. Their
timers and log-slice counters are not formal samples or added to whole-CLI
time.

Formal uses CPU 0, one thread, a prebuilt NCBI database, one warmup followed
by exactly three retained trials for each of the three states. Trial order
rotates by case/trial index. The five cases therefore produce **65 searches:
five live oracles, 15 warmups, and 45 retained measurements**. It reports
median and full min/max, full-process wall/user/system time, and GNU time
peak RSS. Database construction is separately recorded, internal LOSAT
setup remains in every CLI sample, and separate memory peaks are never
added. Every warmup and retained output is compared exactly to the oracle.

Fixed-baseline versus candidate-OFF describes executable/dispatch-overhead
drift; candidate-OFF versus candidate-ON measures the new slice dispatch in
one executable. Differences of medians are descriptive. Three samples are
not a confidence interval, and these scoped gates are not full release or
unmeasured-platform certification.
