- In LOSAT Web and the WebAssembly command line, `tblastn`, the direct seed loop of `blastx` (short queries) and
  `tblastx` with long queries scan every lookup table of word size 3 (the default) with the vector forms that x86-64
  CPUs with AVX2 already had: a block's candidate words are listed eight at a time and their hits copied four at a
  time (until now only sparse tables of `tblastn` and `blastx` took this scan there, with plain loops). The reports do
  not change. Under Node with one thread, `tblastn` takes 14 % less time with 20 proteins against 69 Mb of the fly
  genome and 13 % less with 100 proteins against E. coli, `blastx` 10 to 13 % less with queries of 600 nt to 2.1
  kb against SwissProt, and `tblastx` 8 % less with a 20-kb query against E. coli and 4 % less with a 100-kb query
  against a bacterial genome of 0.6 Mb; the other searches measured take from 3 % less to 0.5 % more (`tblastx` with
  two bacterial genomes of 0.7 and 0.6 Mb: 0.3 % more).
