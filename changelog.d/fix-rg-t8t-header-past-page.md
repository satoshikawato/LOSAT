- A database whose index file (`.pin`, `.nin`) has a header that reaches past the last 4,096-byte page of the file is
  now refused only by the output that uses a field past the page, and every other output is NCBI BLAST+'s completed
  output, where LOSAT refused the database in every program before. The fields before the first one that passes the
  page are read from the file, and so are a title and a date whose bytes inside the page hold a NUL, where NCBI BLAST+
  cuts them. `blastdbcmd -list -list_outfmt "%f %p %t"` now lists such a database (with a title of 5,000 or 8,192 bytes,
  as NCBI BLAST+ 2.17.0 does; with 65,536 bytes NCBI BLAST+ crashes or fails with "Could not construct all volumes."
  from run to run, and LOSAT writes the same line). Where only the longest sequence length passes the page, every
  program now gives NCBI BLAST+'s result, the one it gives for a file whose offset arrays alone pass the page, and
  `blastdbcmd -info` refuses the database, whose longest length NCBI BLAST+ reads from memory past its mapping. The
  refusal keeps its words: "unsupported database: the index file ends inside its header (...)". Every program but
  `blastdbcmd -list` when a count of sequences or letters lies past the page, `-info`, a `-list` letter whose field
  lies past the page and a version 5 database whose title passes the page stay refused. Exit statuses of the refusals
  do not change.
