- `rpsblast` and `deltablast -rpsdb`: with a profile database whose `.aux` file has no matrix name
  (an empty file, or a first word that begins with a NUL byte), the error now lists every query's
  messages as NCBI BLAST+ does: a query with an `O` gets NCBI's warning that the `O` was replaced by
  `X` after its error, and `deltablast` now also writes the error of a query of `X` only, where
  LOSAT left these out. With `-parse_deflines`, a query that repeats an earlier query's id and is
  longer now gets NCBI's warning that its letters cannot be read past the earlier query's end.
  `deltablast` now writes this error also when a batch holds a query without letters or such a
  repeated query, where LOSAT wrote `Bad argument to function detected` or `Gap found in query
  sequence`. With such a database, a `deltablast` run whose queries are all of `X` only now gets
  NCBI's error for each query (exit status 3), where LOSAT wrote `NULL alignments` for one such
  query and refused several. `deltablast -rpsdb` with a database without a `.wcounts` file now gets
  NCBI's error for the missing file (exit status 3) also when a query of `X` only is read with other
  queries, where LOSAT refused the run. When a `deltablast` batch holds a query without letters (or
  such a repeated query), LOSAT now first runs what NCBI BLAST+ runs before that error: the batch's
  domain search and the queries before it. It writes what NCBI writes there (the lines that a domain
  database alias writes, the errors of a `-rpsdb` without a `.wcounts` file or of a `-db` without
  its sequence file), refuses a query of `X` only read before it (NCBI BLAST+ crashes there) and
  refuses a `-rpsdb` of several volumes, as for any batch (except where NCBI meets an error in the
  first volume's files first, such as a first `.aux` file without a matrix name: that batch then
  writes NCBI's error, as NCBI does). With `-parse_deflines`, a
  `deltablast` batch with a query whose ids partly match an earlier query's is now refused also where
  NCBI BLAST+ fails that batch at a query without letters, or at a repeated query read past an earlier
  query's end, as `rpsblast` refuses it: NCBI's domain search reads letters there that LOSAT cannot
  know, and what it writes depends on them.
