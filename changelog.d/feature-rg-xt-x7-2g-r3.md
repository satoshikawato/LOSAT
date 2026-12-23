- Under `-parse_deflines`, when two or more queries read together (in one query batch, or in
  one run with `-subject` or `-outfmt 5`) hold the Seq-id of a `-subject` record or `-db`
  sequence (the same ID, its description-line ID such as `lcl|abc` of `gi|779|lcl|abc`, or IDs
  that NCBI BLAST+ matches to it weakly such as `gb|X.1|` and `gb|X.2|` for `gb|X|`), `blastp`,
  `psiblast`, `deltablast`, `blastn` and `tblastx` (not in `-outfmt 0`–`4`) now write what NCBI
  BLAST+ 2.17.0 writes instead of refusing the run, in every format where one such query was
  already written (including `-subject` `-outfmt 11` archives). The sequence is shown as the
  query NCBI BLAST+ takes: the first query that holds the ID itself, or else the first of the
  best weak match (the higher version of an accession, in either order). Runs still refused:
  where the queries' IDs do not tell NCBI's choice (such as two IDs of one accession version
  with different names, `gb|X.1|NAMEA` and `gb|X.1|NAMEB`, for `gb|X|`); where `-query_loc`
  skips records of the batch (with `-db` not for fields that read nothing of the sequence with
  `PRE_FETCH_SEQS_LIMIT` `0` or below or in `deltablast` domain sections with `-num_iterations`
  other than `1`, which are written; with `-subject` only where an alignment of the found
  record is reported: the `-outfmt 11` archive otherwise writes the query NCBI BLAST+ takes,
  also a skipped one); with `-subject`, where the query that the IDs choose is not in the first
  query batch (NCBI BLAST+ may keep an earlier batch's answer); and with `-db` and `-outfmt 5`
  in `blastp`, `psiblast` and `deltablast` in a query batch after the first where the ID is an
  accession, a number or a patent (such as `ref|NP_000001.1|` or `lcl|123`) or the queries
  match it weakly (there NCBI BLAST+ may keep an earlier batch's answer for the ID).
