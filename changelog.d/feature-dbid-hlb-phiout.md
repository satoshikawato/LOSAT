- PHI-BLAST (`psiblast -phi_pattern`) reports now match NCBI BLAST+ 2.17.0 in four places: BLAST XML
  (`-outfmt 5`) writes `<Hsp_identity>0</Hsp_identity>`, not -1, for a hit whose sequence lookup
  fails in round 1; in the query-anchored formats (`-outfmt 1` to `4`) the `pattern` line lines up
  with the rows where every shown id is shorter than 7 characters; and a subject whose Seq-id is
  the query's (the query read as its own subject with `-parse_deflines`) has its own `pattern` line
  below its row there, and below its `Sbjct` row in the pairwise format (`-outfmt 0`); and with
  `-query_loc`, a query-anchored alignment whose rows the pattern does not reach no longer gets a
  stray one-star `pattern` line.
