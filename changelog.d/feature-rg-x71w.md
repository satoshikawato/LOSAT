- Database search: `blastp`, `psiblast` and `deltablast` with `-parse_deflines` now print and
  report a database sequence such as `sp||NAMEA_HUMAN` with its own ids where the query is
  `tr||NAMEA_HUMAN` or `gb||NAMEA_HUMAN`, as NCBI BLAST+ does; before, letter-free tables printed
  the query's ids for it. Searches whose database sequence and query share a name but not its
  release (`sp|P01001.1|NAMEA_HUMAN` against the query `tr||NAMEA_HUMAN`, or against
  `gb||NAMEA_HUMAN`) now write NCBI's output; before, LOSAT refused them.
