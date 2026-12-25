- `-subject` with `-parse_deflines` and queries that fill more than one query batch: where a subject record has the id of
  a query without its version (subject `gb|KCW91004|`, query `gb|KCW91004.1|`) and a query of a later batch has the
  subject's own id, NCBI BLAST+ 2.17.0 shows the first of the two queries in the subject's place. LOSAT showed the
  subject itself there, with exit status 0; it now refuses the run by name (exit status 1). `blastn` and `tblastx` write
  the tables of the query batches before the later query first, as NCBI BLAST+ does; `blastp`, `psiblast` and
  `deltablast` stop before the first of the two queries' batch. A subject record that is found as several queries, none of
  them of the first batch, is refused at the first one's batch too. LOSAT also refuses a few such runs where NCBI BLAST+
  shows the subject itself, as where the versioned query is not of the first batch.
