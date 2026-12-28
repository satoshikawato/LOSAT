- `-subject` with `-parse_deflines`: two subject records of one accession with and without a version (such as `gb|X|`
  and `gb|X.1|`), or of one name with and without an accession (such as `gb|X.1|N` and `gb||N`), are now searched and
  shown as NCBI BLAST+ 2.17.0 shows them in every output format but in the cases below, in `blastp`, `blastn`, `blastx`, `tblastn`,
  `tblastx`, `psiblast` and `deltablast`, on the command line, in LOSAT Web and in the library API. LOSAT refused them
  but for the archive (`-outfmt 11`). Where NCBI's prefetch is off (`PRE_FETCH_SEQS_LIMIT`) or fails and its reports
  can show one record in the other's place, or where the archive cannot tell which record NCBI lists, LOSAT stops
  with a named error.
- `psiblast` and `deltablast` with `-db`: two reported sequences whose IDs are one sequence to NCBI's rounds (IDs that
  differ only in letter case, or one accession under `gb`, `emb` and `dbj`) are now counted as one, as in NCBI BLAST+
  2.17.0, where LOSAT refused the run. A report that shows the record of the second one is still refused.
