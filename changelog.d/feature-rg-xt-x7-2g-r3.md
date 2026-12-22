- Under `-parse_deflines`, when two or more queries of one query batch hold the Seq-id of a
  `-subject` record or `-db` sequence (the same ID, its description-line ID such as `lcl|kcd8`
  of `gi|91008|lcl|kcd8`, or IDs that NCBI BLAST+ matches to it weakly such as `gb|KCW91004.1|`
  and `gb|KCW91004.2|` for `gb|KCW91004|`), `blastp`, `psiblast`, `deltablast`, `blastn`, and
  `tblastx` (except `-outfmt 0` to `4`) now write what NCBI BLAST+ 2.17.0 writes instead of
  refusing the run, in every format where a single matching query already ran (including
  `-subject` `-outfmt 11` archives). The sequence is shown as the query NCBI BLAST+ takes: the
  first query that holds the ID itself, or else the first of the best weak match (the later
  version of an accession). Runs still refused: where the queries' IDs do not tell NCBI's
  choice (such as two IDs of one accession version with different names, `gb|AB000011.1|NAMEQ`
  and `gb|AB000011.1|NAMER`, for `gb|AB000011|`); where `-query_loc` skips records of the batch;
  with `-subject`, where the query NCBI would show is not in the first query batch; and with
  `-db` and `-outfmt 5` (or another format beside it) in `blastp`, `psiblast`, and `deltablast`
  in a query batch after the first, where NCBI BLAST+ may keep an earlier batch's answer for
  the ID.
