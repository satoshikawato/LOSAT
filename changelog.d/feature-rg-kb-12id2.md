- `losat blast_formatter`: an archive of a `-db` search whose subject id is a `pir` or `prf`
  accession alone (such as `pir|AB12|`) that the database holds on a later definition line of a
  sequence whose first line has that name alone (`lcl|AB12|gb||AB12`) now gives the same report as
  NCBI BLAST+ 2.17.0 where NCBI BLAST+ finds that sequence by the name; before, LOSAT stopped with an
  error.
  Where another hit's subject id is an id of that first line (`lcl|AB12`), NCBI BLAST+ writes the
  two hits of that one sequence with different description lines; there LOSAT's pairwise,
  query-anchored and organism reports (`-outfmt 0` to `4` and `18`) stop with a named error.
