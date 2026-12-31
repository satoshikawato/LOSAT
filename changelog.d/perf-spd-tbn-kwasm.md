- In LOSAT Web and the WebAssembly command line, `tblastn` and `blastx` with word size 3 (the default) scan every
  lookup table with the vector forms that the native builds already had: a block's candidate words are listed eight at
  a time and their hits copied four at a time (until now only sparse tables took this scan there, with plain loops).
  The reports do not change. Under Node with one thread, `tblastn` takes 14 % less time with 20 proteins against
  69 Mb of the fly genome and 13 % less with 100 proteins against E. coli; searches whose time is in other steps take
  the same.
