- `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` with `-db_soft_mask`, and `blastn` with `-db_hard_mask`: a
  database whose masks lie past the end of a sequence, so that NCBI BLAST+ 2.17.0 would read outside it, is refused
  with an error that names the sequence; before, the search could end in an internal error or a panic, or give other
  hits. NCBI reads another sequence's letters or unmapped memory there (`blastn`, `blastp`, `blastx`), or another
  reading frame's letters or memory outside the translation (`tblastn`, `tblastx`). `makeblastdb` writes no such
  masks. The other masks past the end give NCBI's output, also where the search ended in an internal error or a panic,
  or where `blastn` lost hits in the last letters of a sequence.
