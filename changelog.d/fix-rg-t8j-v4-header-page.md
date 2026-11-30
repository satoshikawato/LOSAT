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
- A database whose index file (`.pin`, `.nin`) ends inside its first 4,096-byte page, with the header inside the page
  and the offset arrays past it, now opens in every LOSAT program as in NCBI BLAST+, which reads an entry of the arrays
  only when it reads that sequence or header. With no sequences every program now gives NCBI BLAST+'s result:
  `blastdbcmd -entry all`, `-info` ("0 sequences; 0 total residues") and `-list`, `makeblastdb -input_type blastdb` and
  the maskers' `-infmt blastdb` complete; the searches end with "LOSAT engine error: Database memory map file error"
  (exit status 3), `blastdb_aliastool -dblist` with "LOSAT database error: No seqs in GILIST were found in BLAST
  database" (exit status 2) and `blastdbcheck` reports an empty volume (exit status 1). With sequences, `blastdbcmd
  -info` and `-list` and `blastdb_aliastool -dblist` give NCBI BLAST+'s result, and a program that reads a sequence or
  title whose offsets lie past the page refuses the database: "unsupported database: the index file ends inside its
  offset arrays (...): NCBI reads memory past its mapping there, whose bytes, or whether NCBI faults, depend on its
  memory map" (NCBI BLAST+ 2.17.0 crashes with SIGSEGV there in some runs and completes in others). A nucleotide
  volume whose only offset past the page is the ambiguity start after its last sequence, which NCBI BLAST+ never
  reads, is read in full. Before, every LOSAT program refused these databases with "index file ends inside a field
  (...)".
