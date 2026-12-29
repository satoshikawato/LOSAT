- On arm64 (Apple silicon, arm64 Linux) `blastp` computes the restricted gapped alignments of its
  preliminary stage eight cells at a time with NEON, as x86-64 and WebAssembly already did with their
  vector instructions; results do not change. It acts with a strict `-evalue`: 16 yeast proteins
  against Swiss-Prot with `-evalue 1e-3` and 100 E. coli proteins against the yeast proteins with
  `-evalue 1e-5` take x0.90 of the time on arm64 Linux (Neoverse-N2, one core). At the default
  `-evalue` 10 the searches measured, up to Swiss-Prot, do not reach it.
