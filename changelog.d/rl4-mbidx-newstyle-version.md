- `blastn -use_index true` now stops with NCBI BLAST+ 2.17.0's engine error, exit status 3, in two
  rare cases of a MegaBLAST index where LOSAT refused the search or, in the second, could write a
  normal report. First, a volume of a new-style index (`makembindex`'s default) that holds an index
  version other than 5 and 6 or, after the first volume, a header whose Nmer length word is over 15:
  `LOSAT engine error: wrong index version` (or `index header validation failed`, or `possible index
  endianness mismatch: ...`), when the search reaches the volume's first sequence; a volume that a
  sequence list never reaches no longer stops the search. Second, an old-style index
  (`-index_name`) of fewer sequences than the database, searched in more than one query batch or
  query chunk, a chunk of `N` alone (a gap of a long query) counted as NCBI counts it:
  `LOSAT engine error: Attempt to access NULL pointer.` This is NCBI's result at one thread, given at
  any `-num_threads`. The output before the error is NCBI's (the opening lines of `-outfmt 0`, the
  reports of earlier batches, the error archive of `-outfmt 11`).
