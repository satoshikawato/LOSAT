- `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` with `-db_soft_mask`, and `blastn` with `-db_hard_mask`: a
  database whose masks lie past the end of a sequence, so that NCBI BLAST+ 2.17.0 would read outside it, is refused
  with an error that names the sequence; before, the search could end in an internal error or a panic, or give other
  hits. NCBI reads another sequence's letters or unmapped memory there (`blastn`, `blastp`, `blastx`), or another
  reading frame's letters or memory outside the translation (`tblastn`, `tblastx`). Two cases more are refused:
  `blastn -db_soft_mask` in its one-hit search (the default of `megablast`, `blastn` and `blastn-short`) where a range
  that is searched ends past the sequence, as NCBI then loses hits of the next sequence depending on the threads; and
  a mask that ends before it starts, in a sequence of more than 5,000,000 letters, where it leaves a range past the
  piece it is searched in, and NCBI can crash. `makeblastdb` writes no such masks. Other masks past the end are searched as in NCBI, also where
  the search ended in a panic, or where `blastn` lost hits in the last letters of a sequence or in one shorter than a
  word.
