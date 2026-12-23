- blastn, blastp, blastx, tblastn and tblastx against a database: when the database's files are not
  already in memory, a search that reports many subjects now reads the subjects' descriptions
  in the order they lie in the files, so the reads come from storage in a few large pieces and no
  longer one by one; that step takes 2.6 to 4 times less time (blastp, 1,000 and 3,000 queries
  against swissprot, 1 and 8 threads). The reports do not change.
