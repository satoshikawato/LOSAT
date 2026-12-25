- `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` with `-db_soft_mask`, and `blastn` with `-db_hard_mask`: a
  database whose masks lie past the end of a sequence, so that the search would read past its letters (NCBI BLAST+
  2.17.0 reads another sequence's letters there or crashes; `makeblastdb` writes no such masks), is refused before any
  output with an error that names the sequence, where the search ended in an internal error or gave other hits. Masks
  past the end that NCBI searches within the sequence's own data give NCBI's output, also in `tblastn` and `tblastx`,
  where some of them ended in an internal error.
