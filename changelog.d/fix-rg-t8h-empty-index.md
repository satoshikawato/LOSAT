- A database whose index file (`.pin`, `.nin`) has no bytes, as a failed build or a full disk leaves it, is now
  refused in the same words by every LOSAT program that opens it: "unsupported database: the index file has no
  bytes, which NCBI maps as a null pointer (NCBI crashes on it)", where NCBI BLAST+ 2.17.0 crashes (SIGSEGV) in each
  of them. Before, the searches, `blastdbcmd`, `blastdbcheck`, `blastdb_aliastool`, the maskers' `-infmt blastdb`,
  `makembindex -iformat blastdb` and `makeblastdb -input_type blastdb` said "index file ends inside a field (4 bytes
  wanted at offset 0, file has 0)", and only `makeblastdb`'s open of the database it had just written gave the
  reason. Exit statuses do not change.
