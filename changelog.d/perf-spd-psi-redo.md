- `psiblast` and `deltablast` redo the matches of a PSSM round with composition-based statistics (rounds 2
  and later, `-in_pssm`) on all `-num_threads` threads; before, that stage ran on one thread, so rounds with
  many matches (such as `-evalue 1000`) did not get faster with more threads. The output is the same at every
  thread count.
