- `losat blast_formatter`: an archive of a `-db` search whose subject id is a `pir` or `prf`
  accession alone (such as `pir|AB12|`) that the database holds on a later definition line of a
  sequence whose first line has that name alone (`lcl|AB12|gb||AB12`) now gives the same report as
  NCBI BLAST+ 2.17.0 where NCBI BLAST+ finds that sequence by the name; before, LOSAT stopped with an
  error.
  Where two hits name one database sequence by ids whose description lines differ, NCBI BLAST+
  writes each hit's own line; there LOSAT's pairwise and query-anchored reports (`-outfmt 0` to
  `4`) stop with a named error.
