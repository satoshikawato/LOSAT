- `blastn`, `tblastn` and `tblastx` with `-db`: a nucleotide database sequence whose ambiguity
  runs are stored with decreasing offsets (a damaged database; makeblastdb writes them in order)
  is searched, traced back and reported with the letters NCBI BLAST+ 2.17.0 reads from it: the
  slices fetched after the preliminary stage and the 65,536-base slices read for the reports
  (tabular `sseq`, pairwise, XML, SAM and `blast_formatter` letters) each apply only the runs
  that NCBI's rebuild of that slice applies. Sequences with runs in order are read as before.
