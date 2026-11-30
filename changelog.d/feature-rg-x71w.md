- Database search: `blastp`, `psiblast` and `deltablast` with `-parse_deflines` now print and
  report a database sequence such as `sp||NAMEA_HUMAN` with its own ids where the query is
  `tr||NAMEA_HUMAN` or `gb||NAMEA_HUMAN`, as NCBI BLAST+ does; before, letter-free tables printed
  the query's ids for it. Searches whose database sequence and query share a name but not its
  release (`sp|P01001.1|NAMEA_HUMAN` against the query `tr||NAMEA_HUMAN`, or against
  `gb||NAMEA_HUMAN`) now run; before, LOSAT refused them.
- `-subject` with `-parse_deflines`: `blastp`, `blastn` and `tblastx` now search a subject that
  NCBI BLAST+ keeps apart from the query, and report it with its own record, as NCBI BLAST+ does:
  `sp|P01001.1|NAMEA_HUMAN` beside the query `tr||NAMEA_HUMAN`, `sp||NAMEA_HUMAN` beside
  `tr||NAMEA_HUMAN`, or `ref|NP_000001.1|` beside the query `ref|NP_000001|`; before, LOSAT
  refused them. `blastx` and `tblastn` refuse the last pair in either order (NCBI BLAST+ stops
  with an error there). Two subjects `gb||LOCUSY` and `emb||LOCUSY` are now two records, as in
  NCBI BLAST+; a query `gb||LOCUSY` with the subject `emb||LOCUSY` (or `dbj||LOCUSY`) is still
  refused, because NCBI BLAST+ shows the query in the subject's place.
- Pairwise report (`-outfmt 0`) of such a pair: a query mask (`-seg yes`, `-lcase_masking`) is
  now drawn in lower case where NCBI BLAST+ draws it, also where it lies at the subject's
  places of the alignment, in `blastp`, `blastn`, `blastx`, `tblastn` and `tblastx`.
