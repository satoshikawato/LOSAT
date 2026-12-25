- `blastp`, `psiblast` and `deltablast` with `-subject`, `-parse_deflines` and `-query_loc`: the
  list of matches of the pairwise reports (`-outfmt 0` to `4`) now names the same record as NCBI
  BLAST+ where a query that the range leaves out (one that ends before it) has the accession of a
  subject sequence, for example `gb|KCW91004|`, and a searched query has it with a version,
  `gb|KCW91004.1|`. LOSAT wrote the title of the searched query there, with exit status 0; the
  alignments, scores and headings were already NCBI's.
