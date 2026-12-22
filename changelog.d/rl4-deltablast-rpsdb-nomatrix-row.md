- `rpsblast` and `deltablast -rpsdb`: with a profile database whose `.aux` file has no matrix name
  (an empty file, or a first word that begins with a NUL byte), the error now lists every query's
  messages as NCBI BLAST+ does: a query with an `O` gets NCBI's warning that the `O` was replaced by
  `X` after its error, and `deltablast` now also writes the error of a query of `X` only, where
  LOSAT left these out. A `deltablast` run whose queries are all of `X` only now gets NCBI's error
  for each query (exit status 3), where LOSAT wrote `NULL alignments` for one such query and
  refused several. `deltablast -rpsdb` with a database without a `.wcounts` file now gets NCBI's
  error for the missing file (exit status 3) also when a query of `X` only is read with other
  queries, where LOSAT refused the run.
