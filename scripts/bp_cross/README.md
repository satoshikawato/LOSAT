# Cross-cell BLASTP experiment

This branch tests the standard BLASTP two-hit scan against f99197f51284984ddf2a02e3b1b6c914ca8bd052.
No index changes. The prior path is the default. The trial uses x86-64 AVX2 and POPCNT.
Use LOSAT_BP_CROSS=direct for the BLASTX 24-hit copy with immediate callbacks,
LOSAT_BP_CROSS=defer for deferred callbacks or LOSAT_BP_CROSS=small for deferred calls
with an 8-hit copy. Unset the variable for the control. LOSAT_TIMING=1 prints the
bp_cross counters. Compressed lookups, one-hit mode and PSI searches use the original path.

The workflow builds both revisions with the same settings, tests order and diagonal
state, prepares BLAST+ 2.17.0 comparison reports and records end-to-end CLI time
with one warm-up and three retained samples. The larger database repeats the
mixed protein input six times. Full reports, checksums and measurements are in
the bp-cross-results artifact. This experiment leaves the default unchanged.
