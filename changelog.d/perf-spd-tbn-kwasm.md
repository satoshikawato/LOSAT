- In LOSAT Web and the WebAssembly command line, `tblastn` and `blastx` with word size 3 (the default) scan every
  lookup table with the vector forms that the native builds already had: a block's candidate words are listed eight at
  a time and their hits copied four at a time (until now only sparse tables took this scan there, with plain loops).
  The reports do not change. Under Node with one thread, `tblastn` of 20 proteins against 4 bacterial genomes takes
  14 % less time and of 100 proteins against E. coli 13 % less; searches whose time is in other steps take the same.
