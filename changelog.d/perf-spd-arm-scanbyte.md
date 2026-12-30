- On arm64 (Apple silicon, arm64 Linux) `tblastn` and `blastx` scan every lookup table of word size 3 (the
  default) with the vector forms that x86-64 CPUs with AVX2 already had: a block's candidate words are listed
  eight at a time and their hits copied four at a time (until now only sparse tables took this scan there,
  with plain loops). `tblastx` takes them for long queries (about 60 kb or more), whose tables are mostly full.
  The reports do not change. On arm64 Linux (Neoverse-N2, one core) `tblastn` against the fly genome takes 18 to
  19 % less time with one protein, 15 % with 4 and 13 to 14 % with 16, and `blastx` against four proteomes 6 % less
  with a 300-nt query, 7 % with 1.5 kb and 4 to 5 % with 10 kb.
