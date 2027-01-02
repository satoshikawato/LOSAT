- In `blast_formatter`, where a database sequence of a `-parse_deflines` archive has the id of a
  query of the same batch (or an id that NCBI BLAST+ takes for it) and NCBI cannot read the found
  query for an alignment, the line `Sequence with id ... no longer exists in database...alignment
  skipped` now names the Seq-align id of the database sequence, as NCBI does.
