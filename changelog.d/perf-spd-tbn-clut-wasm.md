- In LOSAT Web and the WebAssembly command line, `tblastn` and `blastx` scan for words of 5 to 7 letters (`-task
  tblastn-fast`, `-task blastx-fast`, `-word_size` 5 to 7) by blocks of the subject with simd128, as they do with AVX2
  on x86-64 and NEON on arm64. The reports do not change. Under Node with one thread, `-task tblastn-fast` takes 27 %
  less time with one protein and 30 % less with 20 proteins against 69 Mb of the fly genome, and 21 % less with 300
  proteins against E. coli; `tblastn` with the same 20 proteins against the same fly sequences 35 % less with
  `-word_size 6 -threshold 21` and 31 % less with `-word_size 7 -threshold 23`; `-task blastx-fast` 12 to 18 % less
  with queries of 300 bases to 10 kb against SwissProt, and 5 % less with 400 resistance genes against the proteins of
  E. coli.
