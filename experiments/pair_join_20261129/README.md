# Occupied-pair seed join and prepared CBS experiment

This branch prototypes an alternative representation of the ordinary NCBI amino-acid two-hit
seed stream. It is not a performance graduation or a release-parity certification.

Base: `991cde25ce07dae44f038ca0ea3836558962dcfe`.
Branch: `experiment/ncbi-pair-join-20261129`.

## Two independent changes

* `LOSAT_X_PAIR_JOIN=1`: a shared occupied query-word-pair index for eligible BLASTP, BLASTX,
  TBLASTN, and TBLASTX scans. Both anchors use the original matrix threshold / exact-word rule.
  Every positive distance below the window is included, including overlapping words.
  Retained endpoints are deduplicated and restored to the original subject-position and LUT
  occurrence order before the existing two-hit/extension consumer runs.
* `LOSAT_X_PREPARED_COMPO=1`: a bounded BLASTP CBS preparation and Newton-result handoff between
  the existing prefetch and redo calls. Full input comparisons guard every reuse. Floating-point
  calculation order and normal failure paths are retained.

Both switches are OFF unless explicitly set to 1. The baseline and candidate OFF remain distinct
measurement states: the fixed baseline detects overhead even when the new switches are disabled.

## Seed scope and limits

The initial index accepts ordinary BLOSUM62, three-letter, window-40 scans. One-hit, compressed
tables, other matrices/windows, unsupported encodings, repeated query lookup positions,
nonmonotone/hard-mask subject walks, and integer-wrapping domains use the existing Rust engine.
TBLASTX query slices and reference-frame paths do not yet consume the pair index. The unit path
uses the existing extension consumer directly when a sidecar is present.

Query pair permutations are stored for occupied pairs only; no Cartesian product of neighbourhood
words is built. A subject block contains 256 core word starts with 39-word halos on both sides.
Each block is completed before it emits any endpoints, so an index/scratch/work limit can fall
back without partially changing search state. A failing block keeps all original hits.

The query index payload cap is 12 MiB, staging input cap 4 MiB, live-index/construction reservation
cap 32 MiB, and scratch cap 1 MiB per worker (plus the small subject halo buffers). Allocator
metadata, the original LUT, translated sequences, HSPs, and alignment memory are additional;
only measured full-process RSS can substantiate a low-memory claim. The original LUT is retained
for fallback in this first prototype.

Dropping isolated hits preserves observable extension arguments and HSPs. It does not promise
equality of stale diagonal-cell bits at subject end. Ordinary exit expiry is part of the proof;
unsafe lifetime domains are explicitly excluded.

## Authority and independent checks

NCBI is the behavioural authority. The project reference pin 598d8ae6 was unavailable through the
connected repository endpoint. The official NCBI source inspected for this experiment is
`ncbi/ncbi-cxx-toolkit-public@af393bc9ff24bdd0ac77a8d88a8adf66c887cacb`; whole-tree identity to the
unavailable project pin has not been established. Runtime code is pure Rust, with no NCBI
subprocess/FFI/build dependency.

Before Rust integration, unchanged extracted official C functions were checked in 42,752 cases:
3,303,046 input hits, 2,866,482 isolated hits removed, 877,409 ordered candidate-argument records,
and 60,117 HSP records matched. Normal exit and the following subject were included.
The intentionally wrong overlap filter fails the 0/1/40 negative control. This is a semantic
check, not a speed measurement or a check of the Rust implementation.

The focused CI runs sixteen new unit tests with both switches OFF and ON on native and serial
WASI. It then checks normal and separate diagnostic full-CLI output, stderr and exit status against
live pinned NCBI BLAST+ 2.17.0. Ordinary output is not sorted or truncated to obtain a match.
These cases do not replace the repository's full release gate.

## Measurement contract

Formal measurements run only after both correctness jobs pass and the relevant path is reached.
Successful seed-block reach in all four primary viral modes and actual CBS reuse are checked
independently. An all-fallback seed run is not reported as a new-engine speedup.

One unretained warm-up and exactly three retained runs are made per case/state, with median and
full min–max. The same ordinary release executable is used for OFF / seed / redo / both.
Diagnostics, tracing, isolation census and verification variables are excluded from formal runs.
Whole-CLI time includes index construction, translation and output. Database construction is
reported separately. RSS and time-resource records are preserved.

Primary cases: four viral modes plus E. coli proteome self BLASTP. Longer BLASTX, TBLASTN and
TBLASTX cases have predeclared time/memory admission caps recorded whether selected or rejected.
DIAMOND 2.2.9 default and sensitive are throughput references for E. coli BLASTP only; their
different output sets are not NCBI parity evidence.

No runtime benchmark result has been claimed by this initial implementation commit.

