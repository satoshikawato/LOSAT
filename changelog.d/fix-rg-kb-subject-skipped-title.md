- `blastp`, `psiblast` and `blastn` with `-subject`, `-parse_deflines` and `-query_loc`: the list
  of matches of the pairwise report (`-outfmt 0`) now names the same record as NCBI BLAST+ where
  a query that the range leaves out (one that ends before it) has the accession of a subject
  sequence that is given with a GI number, such as `gi|990001|gb|KCW91004|`, and is read in the
  same batch as the first searched query. LOSAT wrote the title of a searched query there, with
  exit status 0, where that query has the accession too, for example with a version
  (`gb|KCW91004.1|`), or stopped with an error. It still stops where several searched queries
  have the accession, and where a later batch would give another record than an earlier one.
