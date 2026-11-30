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
  refused them. `blastx` and `tblastn` now run such pairs too (also `pir|ABCD|` beside
  `gb||ABCD`, which they refused for a while). Where the search aligns a query and a subject
  whose ids NCBI BLAST+ takes for one sequence when it maps their alignment to the subject
  (the query `ref|NP_000001|` with the subject `ref|NP_000001.1|`, or the query `emb|AB000005|`
  with the subject `gb|AB000005.1|`), they stop with NCBI BLAST+'s error and exit status 255, as
  NCBI BLAST+ does. Two subjects `gb||LOCUSY` and `emb||LOCUSY` are now two records, as in NCBI
  BLAST+; a query `gb||LOCUSY` with the subject `emb||LOCUSY` (or `dbj||LOCUSY`) is still
  refused, because NCBI BLAST+ shows the query in the subject's place, and so is the subject
  `ref|NP_000001|` beside the query `ref|NP_000001.1|`.
- Pairwise report (`-outfmt 0`) of such a pair: a query mask (`-seg yes`, `-lcase_masking`) is
  now drawn in lower case where NCBI BLAST+ draws it, also where it lies at the subject's
  places of the alignment, in `blastp`, `blastn`, `blastx`, `tblastn` and `tblastx`. The
  query-anchored reports (`-outfmt 1` to `4`) of `blastp` and `blastn` do the same, and those of
  `blastp` draw a database sequence's mask (`-db_soft_mask`) at the query's row where NCBI
  BLAST+ does.
