- `blastn`, `tblastn` and `tblastx` with `-db`: a nucleotide database sequence whose ambiguity
  runs are stored with decreasing offsets (a damaged database; makeblastdb writes them in order)
  is searched, traced back and reported with the letters NCBI BLAST+ 2.17.0 reads from it: the
  slices fetched after the preliminary stage and the 65,536-base slices read for the reports
  (tabular `sseq`, pairwise, XML, SAM and `blast_formatter` letters) each apply only the runs
  that NCBI's rebuild of that slice applies. Sequences with runs in order are read as before.
- `blastn` and `tblastn` with `-db`: a nucleotide database sequence whose ambiguity data hold
  fewer entries than their count (a damaged database) is searched, aligned and reported as NCBI
  BLAST+ 2.17.0 reads it wherever NCBI's reads end before the last stored entry (the parts fetched
  for the traceback and the 65,536-base parts read for the reports); it was refused at its first
  alignment. Reads that pass the stored entries, where NCBI reads past its data, are still
  refused with the same message.
