- On arm64 (Apple silicon, arm64 Linux) `tblastn`, `blastx` and `tblastx` scan their lookup tables with the
  vector forms that x86-64 CPUs with AVX2 already had: a block's candidate words are listed eight at a
  time and their hits copied four at a time, for every table of the default word size (until now only
  sparse tables took this scan there, with plain loops). The reports do not change.
