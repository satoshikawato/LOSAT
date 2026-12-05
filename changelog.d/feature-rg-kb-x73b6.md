- `blastn`, `blastx`, `tblastn`, `tblastx` and `rpstblastn` with `-parse_deflines` and `-query_loc`: a database
  sequence whose display id is a query record that `-query_loc` skips (its interval starts past its
  end) is now refused in the pairwise report (`-outfmt 0` to `4`), as in `blastp`, `rpsblast`, `psiblast` and
  `deltablast`. NCBI's scope holds the skipped record too and shows its title in the description
  line; these programs wrote the sequence's own title and exit status 0.
