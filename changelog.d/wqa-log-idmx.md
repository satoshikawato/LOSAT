- Ungapped `blastp`, `blastx` and `tblastn` searches and `tblastx` with a `-matrix` that NCBI BLAST+'s
  tables do not have (a name that starts with `IDENTITY` but is not `IDENTITY`, or a matrix file found
  through `BLASTMAT`) now decide at each query batch, as NCBI BLAST+ 2.17.0 does, instead of refusing
  every search. A batch in which no query can be scored (only `X` or `N`, wholly masked, too short to
  translate) gives NCBI's report without hits and its warning, or its error `unsupported score matrix`
  in the XML and JSON formats; a file that is not a matrix gives NCBI's `Unknown error code 2`. A batch
  that can be scored, where NCBI BLAST+ crashes, is still refused, after the reports of the batches
  before it; `blastp` and `blastx` end that refusal with exit status 1 as the other two do, not 3 for a
  matrix file.
