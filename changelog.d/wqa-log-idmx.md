- Ungapped `blastp`, `blastx` and `tblastn` searches and `tblastx` with a `-matrix` that NCBI BLAST+'s
  tables do not have (a name that starts with `IDENTITY` but is not `IDENTITY`, or a matrix file found
  through `BLASTMAT`) now decide at each query batch, as NCBI BLAST+ 2.17.0 does, instead of refusing
  every search. A batch in which no query can be scored (only `X` or `N`, wholly masked, too short to
  translate) gives NCBI's report without hits and its warning, or its error `unsupported score matrix`
  with `-outfmt` 5 and 13 to 16; a file that is not a matrix gives NCBI's `Unknown error code 2`. A batch
  that can be scored, where NCBI BLAST+ crashes, is still refused, after the reports of the batches
  before it; `blastp` and `blastx` end that refusal with exit status 1 as the other two do, not 3 for a
  matrix file. At word sizes 5 to 7 (the `-fast` tasks), such a name or a well-formed matrix file is
  refused for every batch with letters, as NCBI BLAST+ crashes there.
