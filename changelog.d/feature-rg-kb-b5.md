- With `-parse_deflines`, query files repeating a database sequence's id (`blastp`, `blastn`) or
  pairing its versions (also `psiblast`) now match NCBI BLAST+ 2.17.0 instead of refusing. On exact
  repeats (two `lcl|abc` records from joined files), `blastp` uses the first record (`-outfmt 0` to
  `8`, `10` to `16`, `18`) and handles `-query_loc` skips (searched record if skipped later, NCBI's
  error if first); `blastn` exits with status 3 as NCBI does. Versions take the exact id (`gb|X|`
  over `gb|X.1|`) or higher version (`gb|X.2|` over `gb|X.1|`). Still refused (exit status 1):
  accession with and without version in `blastn`, name with and without accession, `pir||X` beside
  `gb|X.1|` in `blastp`, ids no rule ranks, and `psiblast` repeats past the query's end.
