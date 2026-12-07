- blastp and psiblast database searches with prefetch off (`PRE_FETCH_SEQS_LIMIT`) and two or
  more query batches in one call (psiblast's first round, blastp with `BATCH_SIZE=1`): where a
  subject's record differs between the batches (another sequence's Bioseq for its Seq-align id in
  some batches only), outfmt 0 to 4 (with or without `-html`) now give NCBI BLAST+'s output, each
  batch's record with its letters and lengths, instead of refusing; the other formats still refuse
  those subjects (line DBID hlb).
