- `psiblast` and `deltablast` with a database volume whose sequence file is missing or cannot be read now
  fail where NCBI BLAST+ 2.17.0 does, with its exit status and message: at one thread only a volume that
  holds a sequence of the search is opened (for a missing file, `Error: File (<path>) not found.`), and at `-num_threads` above
  1 the scan opens every volume it reaches up to the first sequence of negative length (`Database memory
  map file error - Database memory map file error`, also for a database without sequences). Before, LOSAT
  reported the first missing file of the database at any thread count, also where NCBI completes the
  search. `tblastn -in_pssm` does the same at one thread. `psiblast -phi_pattern` reports these failures
  as NCBI's first PHI-BLAST round does (`LOSAT engine error: Database memory map file error`, exit status
  3), and `deltablast` at `-num_threads` above 1 with a query file of more than 200,000 bytes now also
  stops its scan at a sequence of negative length, as NCBI does (deltablast has no split by queries).
