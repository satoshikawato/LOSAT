- A search over a database whose total length is 0 (an alias file's `LENGTH 0`, or an index header
  that gives 0) now reads the length of the first sequence where NCBI BLAST+ 2.17.0 reads it: in the
  setup of the first query batch that has a valid context, not where the search opens the database.
  A run whose queries have no valid context (all `N` or all `X`) now completes as NCBI's does (exit
  status 0, its warning of the invalid query), where LOSAT refused the database; an empty query now
  gives NCBI's `Query is Empty!` warning (exit status 0) instead of the database's error; and a total
  of 0 over a volume without its sequence file now gives NCBI's `Database memory map file error`
  (exit status 3) after the outfmt 0 prolog, where LOSAT stopped with exit status 2 before any
  output. A volume whose offset arrays lie past the last 4,096-byte page of its index file no longer
  stops a search at the open where no query has a valid context; a search that reads it is refused
  there, as before (NCBI reads memory past its mapping).
