- Database search reports (`blastp`, `blastn`, `tblastx`, `rpsblast`, `psiblast`, `deltablast`):
  where NCBI BLAST+ shows a query in place of a database sequence with that query's id (its own
  `-parse_deflines` id without `-query_loc`, its generated `lcl|Query_N` or PSSM query id, or another
  form of it that NCBI BLAST+ surely takes for it), BLAST XML (`-outfmt 5`), XML2 and JSON (`-outfmt 13` to
  `16`, with the side files of 13 and 14) now write the found query's ids, title, length and
  letters in that sequence's Hit as NCBI BLAST+ does, where they refused before (for `rpsblast`,
  `psiblast -in_pssm`, later `psiblast` rounds, and rounds that build a PSSM, for generated ids
  alone; `PD-LOSAT-NCBI-DEFECTS` 1.157). With `-outfmt 5`, where NCBI BLAST+ shows the queries of
  the earlier batches too, a later batch's hit on an earlier batch's query is written as NCBI writes it (a sequence with the
  id of a later batch's query stays refused there), and `psiblast` and `deltablast` `-outfmt 13` to
  `16` of a FASTA query that the database holds now write that database sequence for the query
  (a sequence that the lookup of the id gives but that does not hold it, such as `lcl|AB000001` for
  `gb|AB000001|`, is not taken: the query is then written as one that no database holds, as NCBI
  BLAST+ does),
  where NCBI BLAST+ writes the query's report after it has moved on to the next query (in `psiblast`
  every query, in `deltablast` the query of a batch's last report). In those reports, where a query's id (the one that
  `-parse_deflines` reads, or `lcl|Query_N`) differs from a database sequence's id in letter case
  alone, a run of one query batch is written as NCBI BLAST+ writes it (that sequence's Hit with its
  id and length only, without its accession and title), and a run of several batches is refused, as
  NCBI BLAST+ can then show the database sequence in the query's place; a reported database sequence
  with the id of a query of the next batch, which NCBI BLAST+ searches just before it writes the report (`psiblast`
  writes a query's report after it searches the next query), is refused, with or without
  `-parse_deflines`, as NCBI BLAST+ shows that query for it; `deltablast -show_domain_hits` writes
  a main-database sequence whose id the domain database holds as that domain sequence there too, as
  NCBI BLAST+ does, and refuses it where that id is also the id of a query of its batch (the one
  that `-parse_deflines` reads, or `lcl|Query_N`) and the domain database holds it, or holds it in
  another letter case.
  `deltablast -show_domain_hits` with `-outfmt 13` to `16` now writes a domain database sequence
  that has the query's id (or its form without the version) in the report that ends a query batch
  (its last query's; with `-num_iterations 0` and several queries read together, the first query's
  later rounds where its round 1 has alignments), as NCBI BLAST+ does, where it was refused.
