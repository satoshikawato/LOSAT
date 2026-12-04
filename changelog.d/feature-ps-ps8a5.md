- blastp, psiblast and deltablast hold less memory where the compositional adjustment masks
  low-complexity regions of a long subject: the previous subject range of an alignment window is
  released before the next one is read, as NCBI BLAST+ does, so two copies of the window are no
  longer held together while the next one is masked; and the masking results kept for later
  queries now hold the masked intervals instead of a copy of the subject's letters (one byte per
  letter of every masked range less, and no copy when a result is stored). Outputs do not change.
