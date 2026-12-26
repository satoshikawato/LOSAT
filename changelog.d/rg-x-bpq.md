- BLASTP and blastp-fast: a search of a database with parsed Seq-ids (NCBI's own databases, such as
  swissprot, pdbaa and nr) now runs in blocks of queries, as a search of a database without them
  already did, so its memory no longer grows with the number of queries; the reports do not change.
  Where LOSAT refuses a sequence that a later block of queries reports, the reports of the blocks
  before are now written before the error
  ([database search](docs/product_decisions/PD-LOSAT-DATABASE-SEARCH.md)).
