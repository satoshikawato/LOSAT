- `blastn`, `tblastn` and `tblastx` with `-db`: a nucleotide database sequence whose ambiguity data
  hold fewer entries than their count (a damaged database) is refused where NCBI BLAST+ 2.17.0's
  reports read ahead past the stored entries: where a report that shows the aligned letters ends
  a read on a 65,536-base boundary (at an end of the alignment or at one of its gaps), NCBI reads
  the next parts too. Such alignments were printed where NCBI reads past its data.
- `blastn` and `tblastn` with `-db` and `-parse_seqids`: such a sequence whose Seq-id another
  sequence holds, whose letters NCBI's reports show in its place, is reported as NCBI reports it
  and no longer refused for reads of its own letters that NCBI does not make. A table that counts
  the identities of the search where the other sequence's letters differ is still refused, now
  also where the reported sequence's own data end before those letters.
