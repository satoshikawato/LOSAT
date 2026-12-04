- `losat blast_formatter`: the pairwise and query-anchored reports (`-outfmt 0` to `4`, also with
  `-html`) of an archive from a search of several queries where only a later query has masks
  (DUST, SEG, or lower case with `-lcase_masking`) and an earlier query hits a subject of that
  query's id (for example an all-against-all search with `-parse_deflines`) are now written as
  NCBI BLAST+ 2.17.0 writes them. NCBI's archive gives those masks to the earlier query, whose
  report shows them nowhere; LOSAT refused such an archive ("a query mask whose Seq-id matches the
  rows of an alignment otherwise than the query's Seq-align id does"). Still refused at
  `-outfmt 0` to `4`, as before: a tblastn archive whose database sequences carry the protein
  queries' own Seq-ids where a hit on such a sequence ends past the query's length. NCBI BLAST+
  writes these reports (a real search, exit status 0); LOSAT does not write them yet.
