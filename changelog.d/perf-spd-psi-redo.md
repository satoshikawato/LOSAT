- `psiblast` (rounds 2 and later, and `-in_pssm` and `-in_msa` searches) and `deltablast` (every round)
  redo the matches of a PSSM search with composition-based statistics on all `-num_threads` threads;
  before, that stage ran on one thread. Searches with many such matches (for example `-evalue 1000`
  against Swiss-Prot) finish 1.2 to 5 times sooner at 8 and 16 threads; one-thread runs are unchanged.
  With `-use_sw_tback` it still runs on one thread. The output is the same at every thread count.
