- blastp and psiblast database searches with prefetch off and two or more query
  batches in one call (psiblast's first round, blastp with `BATCH_SIZE=1`): where a subject's
  record differs between the batches (another sequence's Bioseq for its Seq-align id in some
  batches only), outfmt 0 to 4 write each batch's record, its letters and lengths, instead of
  refusing; the other formats still refuse it (line DBID hlb).
