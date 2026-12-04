- `-subject` with `-parse_deflines`: two subject records whose ids NCBI BLAST+ 2.17.0 takes for one sequence (one
  accession under two types, such as `emb||X` and `gb||X`) are now shown in one hit, as NCBI shows them (`blastp`,
  `blastn`, `blastx`, `tblastn`, `tblastx` and `psiblast`): one description line and heading with the first record's
  names and length, then the HSPs of both records; in the tables `qcovs` is the coverage of both records on the
  first record's rows and `N/A` on the other's, and `qcovus` is NCBI's. LOSAT showed each record as a hit of its own,
  with exit status 0. Refused by name instead (exit status 1): `-outfmt 11`, whose archive NCBI writes with one
  record in the other's place, and the reports in which NCBI shows one record in the other's place: where one record
  has hits in a query batch whose prefetch is off (`PRE_FETCH_SEQS_LIMIT`) or fails and the other has hits in that
  batch or an earlier one (NCBI keeps the records of the earlier batches). Where the later batch's prefetch is on,
  the records are shown each as itself, as NCBI shows them.
