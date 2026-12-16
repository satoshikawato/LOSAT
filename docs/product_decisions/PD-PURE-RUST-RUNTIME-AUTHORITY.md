# Product Decision: Pure-Rust runtime authority

New entries go into `PD-PURE-RUST-RUNTIME-AUTHORITY.d/<pull request number>.md`, one file per pull request ([README.md](README.md)); this file takes none.

- Decision ID: `PD-PURE-RUST-RUNTIME-AUTHORITY`
- Version: 1.2
- Date: 2026-08-30 (1.0); 1.1 2026-09-02 (oracle line endings moved to Gate B of `PD-NCBI-PLATFORM-VARIANCE`); 1.2 2026-11-30 (approved exception 1, the `cleanup-blastdb-volumes.py` SIGXFSZ setting, Owner `Q-D2-XFSZ=A`)
- Status: Accepted

## Scope

This decision defines who owns the implementation of LOSAT's declared local
BLAST-compatible behavior. It governs project-authored production source,
project build logic, native and serial Wasm execution, and the sorting migration
recorded in [`docs/architecture/pure_rust_runtime_authority.md`](../architecture/pure_rust_runtime_authority.md).

It does not claim that Rust's standard library, allocator, compiler runtime,
filesystem, or thread implementation avoids operating-system ABIs.

## Authorities

Official NCBI BLAST+ source is the sole behavioral authority for supported
source-defined behavior. Official NCBI executables are external validation
oracles only. They may be used for tests, diagnostics, comparisons, and release
certification, but never as a LOSAT runtime, build, feature, fallback, FFI, or
subprocess implementation dependency.

LOSAT production behavior is owned by LOSAT Rust source. Project-authored
production and build code must not directly delegate supported BLAST behavior
to a host C/system function, native algorithm library, dynamically loaded
implementation, NCBI executable, or bundled C/C++ build.

Cargo `links` metadata is a review signal, not proof of delegation. Every
resolved normal/build dependency with `links` metadata must be traced and
classified. A new or changed finding blocks automatic acceptance until review;
only a demonstrated implementation path for supported BLAST behavior violates
the zero-delegation product boundary.

## Sorting policy

The NCBI source comparators, their fields and directions, and their invocation
timing remain authoritative. The migration changes only the project-owned sort
mechanism:

```text
existing NCBI-compatible comparator
+ existing invocation timing
+ Rust stable sorting
+ incoming-order preservation when the comparator returns Ordering::Equal
+ no additional comparison key
```

After the staged migration, native and serial Wasm paths use the same Rust
stable-sort semantics. Stable incoming-order preservation is a LOSAT
target-neutral implementation policy; it is not a claim that NCBI C `qsort`
defines a canonical order for comparator-equal elements.

No edit script, identity, alignment length, mismatch count, gap count, pointer,
address, hash iteration, accession, fixture, insertion ordinal, target, or
platform value may be added as an extra comparator key. Emulation of glibc,
MSVCRT, Apple libc, or another platform's `qsort` partition behavior is not
authorized.

## Existing compatibility decisions

[`PD-BLASTN-HSP-CANONICALIZATION`](PD-BLASTN-HSP-CANONICALIZATION.md) remains
controlling for BLASTN common-endpoint comparator-equal HSPs. Stable sorting
does not convert that narrow source-underdetermined class into an NCBI-defined
canonical representation, and a migration-induced representation change still
requires explicit review.

TBLASTX explicit non-default query genetic-code behavior remains exact against
NCBI. The only accepted TBLASTX product deviation is the existing local
`-s/--subject` non-default `--db-gencode` behavior, where LOSAT applies the
subject genetic code during translation, search, and reporting. This decision
does not broaden that deviation or permit any timing, ordering, scoring,
filtering, statistics, pruning, or formatting difference.

## Cross-platform output

LOSAT output across supported native platforms is a raw-byte contract. LOSAT
output must not be normalized or reordered after generation to make a
comparison pass.

[`PD-NCBI-PLATFORM-VARIANCE`](PD-NCBI-PLATFORM-VARIANCE.md) defines the
replacement dual release contract. LOSAT continues to match the frozen PR 5
raw bytes in Gate A, except for the cases listed in
`LOSAT/tests/frozen_mismatch_allowlist.json`, which must match their listed
output (`PD-NCBI-PLATFORM-VARIANCE` 1.1). Separately, each representative
official NCBI execution
must match its exact finite platform fingerprint in Gate B. A platform-local
NCBI fingerprint is never a LOSAT expected output, semantic tolerance, or
product exception, and it cannot compensate for a LOSAT canonical-hash failure.

Windows NCBI CRLF output and platform-local NCBI TBLASTX row order are exact
Gate B fingerprint data. They are not permission to normalize, reorder, or
make LOSAT platform-variable.

## Enforcement and migration

The production-boundary checker in
`LOSAT/tests/check_pure_rust_runtime_boundary.py` freezes the live native-sort
adapters exactly. PR 2 removes both BLASTN-owned adapter groups. PR 3 removes
the shared `Hit`/`SubjectGroup` output adapter. PR 4 removes the TBLASTX
`UngappedHit` search/linking adapter. The temporary production-delegation
allowlist must reach zero after PR 4, and ordinary CI must continue to reject
new delegation paths and stale entries.

Reviewed non-algorithm Cargo `links` entries are dependency-review baselines,
not production-delegation exceptions and are recorded in a separate reviewed
dependency inventory. A version, `links` value, dependency kind, or
dependency-path change requires review.

Changing this ownership boundary, equal-element policy, or exception scope
requires a new explicit Product Decision. A production fallback or a new
platform-specific sort path may not be introduced as an incidental bug fix.

Approved exception 1, one process signal setting that is not BLAST behavior (Owner 2026-11-30 20:55 JST `Q-D2-XFSZ=A`): on Unix, `cleanup-blastdb-volumes.py` calls libc's `signal(SIGXFSZ, SIG_IGN)` once at its start (`ignore_file_size_signal` in `LOSAT/src/cleanup_blastdb_volumes/mod.rs`), as Python's interpreter does when it starts, so a write past the file size limit fails with EFBIG as in NCBI's script; `libc` is a direct dependency for `cfg(unix)` for this call only, and the checker admits only this call, once, in the body of `ignore_file_size_signal` in this file (`REVIEWED_LIBC_CALL`), and reports every other `libc` token of production source (calls, imports, renames, `extern crate libc`) as before.

## Non-goals

- No production algorithm, comparator, pruning, linking, formatting, or output
  behavior changes in this decision.
- No generic BLAST, database-search, remote-search, or threaded-Wasm claim.
- No claim that LOSAT or Rust uses no operating-system ABI internally.
- No change to manifests, biological fixtures, expected outputs, or parity
  classifiers.
