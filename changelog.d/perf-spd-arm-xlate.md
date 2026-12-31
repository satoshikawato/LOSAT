- On arm64 (Apple silicon, arm64 Linux) `tblastn` and `tblastx` translate the nucleotide subjects they hold
  as 2-bit bases (every `-db`, and `-subject` in ordinary searches) 64 codons at a time with NEON; the
  reports do not change. On arm64 Linux (Neoverse-N2, one core) `tblastn` of one protein against the fly
  genome takes 17 % less time, of 4 proteins 6 % and of 16 proteins 3 % less; `tblastx` of a 1.5 kb query
  against the same genome takes 2 to 3 % less.
