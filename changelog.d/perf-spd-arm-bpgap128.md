- On arm64 (Apple silicon, arm64 Linux) `blastp` computes the restricted gapped alignments of its
  preliminary stage eight cells at a time with NEON, as x86-64 and WebAssembly already did with their
  vector instructions; results do not change. It acts where matches must score well above the trigger
  of a gapped alignment, so with a strict `-evalue` or a large database: 100 E. coli proteins against
  the yeast proteins with `-evalue 1e-5` take x0.89-0.92 of the time on arm64 Linux (Neoverse-N2 and
  V3, one core). A search of a small database at the default `-evalue` 10 does not reach it.
