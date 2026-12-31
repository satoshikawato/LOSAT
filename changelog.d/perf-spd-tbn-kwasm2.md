- In LOSAT Web and the WebAssembly command line, `tblastn` and `blastx` with `-task tblastn-fast`, `-task blastx-fast`
  or `-word_size` 5 to 7 scan the compressed lookup table by blocks of the subject, eight words at a time, as x86-64
  CPUs with AVX2 already did. The reports do not change. Under Node with one thread, `-task tblastn-fast` takes 15 %
  less time with one protein and 25 % less with 20 proteins against 69 Mb of the fly genome, 18 % less with 300
  proteins against E. coli, `tblastn` 31 % less with `-word_size 6` and 25 % less with `-word_size 7`, and `-task
  blastx-fast` 1 to 2 % less with 400 genes against the proteins of E. coli.
