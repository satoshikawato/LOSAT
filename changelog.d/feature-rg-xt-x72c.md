- Database search reports (`blastp`, `blastn`, `tblastx`, `rpsblast`, `psiblast`, `deltablast`):
  when a database sequence's Seq-align id is found as a query in the reporting batch's scope (by its
  own `-parse_deflines` id without `-query_loc`, by its generated `lcl|Query_N` or PSSM query id, or
  weakly where NCBI's pair rule holds), BLAST XML (`-outfmt 5`), XML2 and JSON (`-outfmt 13` to
  `16`, with the side files of 13 and 14) now write the found query's ids, title, length and
  letters in that sequence's Hit as NCBI BLAST+ does, where they refused before (for `rpsblast`,
  `psiblast -in_pssm`, later `psiblast` rounds, and rounds that build a PSSM, for generated ids
  alone; `PD-LOSAT-NCBI-DEFECTS` 1.157). With `-outfmt 5`, whose scope NCBI keeps for the whole run,
  a later batch's hit on an earlier batch's query is written as NCBI writes it (a sequence with the
  id of a later batch's query stays refused there), and `psiblast` and `deltablast` `-outfmt 13` to
  `16` of a FASTA query that the database holds now write that database sequence for the dropped
  query. In `psiblast` and `deltablast` `-outfmt 13` to `16`, where a query's id (the one that
  `-parse_deflines` reads, or `lcl|Query_N`) differs from a database sequence's id in letter case
  alone, a run of one query batch is written as NCBI BLAST+ writes it (that sequence's Hit with its
  id and length only, without its accession and title), and a run of several batches is refused, as
  NCBI BLAST+ can then show the database sequence in the query's place; a reported database sequence
  with the id of a query of the batch searched just before NCBI BLAST+ writes the report (`psiblast`
  writes a query's report after it searches the next query) is refused, with or without
  `-parse_deflines`, as NCBI BLAST+ shows that query for it; `deltablast -show_domain_hits` refuses
  a main-database sequence whose id the domain database also holds.
