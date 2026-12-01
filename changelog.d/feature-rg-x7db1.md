- `-subject` with `-parse_deflines`: a subject now meets the queries only by its best-ranked id,
  the id by which NCBI BLAST+ looks it up, as in NCBI BLAST+. So `gi|123|gb|AB000017|` beside
  the query `gb|AB000017.1|`, or `gb|AB000003.1|ref|NP_000001.1|` beside the query
  `ref|NP_000001.1|`, is searched and reported with its own record in `blastp`, `blastn`,
  `blastx`, `tblastn`, `tblastx` and `psiblast`; before, LOSAT refused them. A subject whose
  best-ranked id is a query's id (`emb|AB000004.1|gb|AB000003.1|` beside the query
  `emb|AB000004.1|`) is still refused. With `-outfmt 0` to `4`, a subject whose description
  line's id finds a query (`gb|AB000017|` of `gi|123|gb|AB000017|` beside the query
  `gb|AB000017.1|`) is refused, because NCBI BLAST+ shows that query's title in the line;
  a query read in a later query batch than the first that shows the line leaves the subject's
  own title, as in NCBI BLAST+.
