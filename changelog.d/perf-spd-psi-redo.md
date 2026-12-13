- `psiblast` (rounds 2 and later, and `-in_pssm` searches) and `deltablast` (every round) redo the
  matches of a PSSM search with composition-based statistics on all `-num_threads` threads; before,
  that stage ran on one thread. With `-use_sw_tback` it still runs on one thread. The output is the
  same at every thread count.
