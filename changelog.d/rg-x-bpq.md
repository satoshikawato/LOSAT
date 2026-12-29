- BLASTP and blastp-fast: a search of a database with parsed Seq-ids (NCBI's own databases, such as
  swissprot, pdbaa and nr) now runs in blocks of queries, as a search of a database without them
  already did, so its memory no longer grows with the number of queries; the reports of the queries
  do not change, but for the entry on sequences of two databases below.
  Where LOSAT refuses a sequence that a later block of queries reports, the reports of the blocks
  before are now written before the error
  ([database search](docs/product_decisions/PD-LOSAT-DATABASE-SEARCH.md)).
- psiblast with one round (`-num_iterations 1`) searches a database with parsed Seq-ids in the same
  blocks of queries, but not in `-outfmt` 13, 14, 15 and 16.
- psiblast with one round, more than 50,000 query letters and `-outfmt` 13, 14, 15 or 16 against a
  database made without `-parse_seqids` no longer ends with "the held report keeps 1 Hits where NCBI
  makes 0 with 0 answers" when its last query has a hit: the report is written whole, as NCBI BLAST+
  writes it.
- blastn, blastp, blastx, tblastn, tblastx and psiblast against several databases or volumes: where the
  id of a hit is found first on another sequence that holds the id only without its version (such as
  `gb|X|` before `gb|X.2|` in its definition lines) and a query of another batch reports that other
  sequence, the report now shows the hit as NCBI BLAST+ does (`Unknown`, `no longer exists in
  database`). Before, it had the other sequence's name and values. In formats where NCBI BLAST+ stops
  at such a hit with an error (exit status 255, for example `-outfmt 6`), LOSAT now stops with its own
  error (exit status 1) after the same rows, where before it wrote rows of the other sequence with
  exit status 0 ([database search](docs/product_decisions/PD-LOSAT-DATABASE-SEARCH.md)).
