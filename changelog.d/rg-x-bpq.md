- BLASTP and blastp-fast: a search of a database with parsed Seq-ids (NCBI's own databases, such as
  swissprot, pdbaa and nr) now runs in blocks of queries, as a search of a database without them
  already did, so its memory no longer grows with the number of queries; the reports of the queries
  do not change.
  Where LOSAT refuses a sequence that a later block of queries reports, the reports of the blocks
  before are now written before the error
  ([database search](docs/product_decisions/PD-LOSAT-DATABASE-SEARCH.md)).
- psiblast with one round (`-num_iterations 1`) searches a database with parsed Seq-ids in the same
  blocks of queries, but not in `-outfmt` 13, 14, 15 and 16.
- psiblast with one round, more than 50,000 query letters and `-outfmt` 13, 14, 15 or 16 against a
  database made without `-parse_seqids` no longer ends with "the held report keeps 1 Hits where NCBI
  makes 0 with 0 answers" when its last query has a hit: the report is written whole, as NCBI BLAST+
  writes it.
- blastp, psiblast and deltablast with `-parse_deflines`: a hit of two database sequences whose
  Seq-ids match, of which one is the query itself, is written as one hit, as NCBI BLAST+ writes it;
  before, LOSAT refused most such searches. It still refuses some of them, such as where a query
  of another batch reports the sequence, and in psiblast's and deltablast's `-outfmt` 13 to 16.
- psiblast and deltablast, `-outfmt` 0 to 4, two rounds or more: in the two-part table of a later round each line has
  the name of its own first alignment's sequence, and two sequences with matching Seq-ids that follow
  each other in one part are one line, as in NCBI BLAST+; where LOSAT cannot write that line it now
  ends with an error in place of two lines.
