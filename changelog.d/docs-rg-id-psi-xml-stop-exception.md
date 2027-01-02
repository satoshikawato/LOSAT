- `psiblast -outfmt 5` with several queries, `-parse_deflines` and two or more rounds: when a query
  of more than 1,024 letters has the ID of a database sequence that an earlier query has reported as
  a hit, LOSAT writes the complete report (exit status 0), where NCBI BLAST+ 2.17.0 stops after that
  query's first round with `Cannot get sequence data` (exit status 3). This is now recorded as an
  approved exception ([2513](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2513.md)), and the
  manual says so.
