- A database whose index file (`.pin`, `.nin`) has a header that reaches past the last 4,096-byte page of the file
  (a title longer than the file) is now refused in the same words by every LOSAT program that opens it:
  "unsupported database: the index file ends inside its header (...): NCBI reads memory past its mapping there,
  whose bytes, or whether NCBI faults, depend on its memory map", the words `makeblastdb` already gave for the
  database it had just written. NCBI BLAST+ 2.17.0 reads memory past its mapping of the file there: it crashes
  (SIGSEGV) in most programs or prints values that are not in the file. Before, the searches, `blastdbcmd`,
  `blastdbcheck`, `blastdb_aliastool`, the maskers' `-infmt blastdb` and `makeblastdb -input_type blastdb` said
  "index file ends inside a field (...)". Exit statuses do not change.
- An index file whose title, date or LMDB file name has a length of 2^31 bytes or more now gives NCBI BLAST+'s
  error "Error: Could not construct all volumes." as NCBI does, where LOSAT refused the database before (exit status
  1): `LOSAT database error: ...` with exit status 2 in the searches, `blastdbcmd`, `blastdb_aliastool` and
  `makeblastdb -input_type blastdb`, exit status 3 in `dustmasker`, and a failed volume in `blastdbcheck`'s report.
