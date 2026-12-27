- BLASTP and blastp-fast: a search of a database with parsed Seq-ids (NCBI's own databases, such as
  swissprot, pdbaa and nr) now runs in blocks of queries, as a search of a database without them
  already did, so its memory no longer grows with the number of queries; the reports do not change.
  Where LOSAT refuses a sequence that a later block of queries reports, the reports of the blocks
  before are now written before the error
  ([database search](docs/product_decisions/PD-LOSAT-DATABASE-SEARCH.md)).
- psiblast with one round (`-num_iterations 1`), more than 50,000 query letters and `-outfmt` 13, 14,
  15 or 16 no longer ends with "the held report keeps 1 Hits where NCBI makes 0 with 0 answers" when
  its last query has a hit: the report is written whole, as NCBI BLAST+ writes it.
