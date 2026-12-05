- `-parse_deflines` with `-query_loc` and `-db`: a database sequence whose display id is a query
  record that `-query_loc` skips (its interval starts past its end) is now shown in the pairwise
  report (`-outfmt 0`) of `blastn`, `blastp`, `psiblast` and `deltablast` as NCBI shows it, with
  the skipped record's title in the description line. NCBI's scope holds the skipped record too.
  `blastn` wrote the sequence's own title there; `blastp`, `psiblast` and `deltablast` refused it.
  With `-outfmt 1` to `4`, and in `blastx`, `tblastn` and `tblastx`, such a sequence is now refused
  (exit status 1), as a query found by its display id is there; `blastn`, `blastx`, `tblastn` and
  `tblastx` wrote the sequence's own title and exit status 0.
