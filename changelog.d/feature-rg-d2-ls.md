- `blast_formatter` reads a BLAST archive (ASN.1 text, binary or XML) whose alignments hold a
  subject position of 2^31 or more (a Dense-seg start) or of 2^32 or more (a Dense-diag start, a
  Std-seg interval's `from` or `to`), and prints and writes the true positions in every output
  format, where NCBI BLAST+ stops with an error (`PD-LOSAT-NCBI-DEFECTS` exception 40). A subject
  Std-seg interval that starts from 2^31 to 2^32 - 1 is no longer refused in the tabular formats,
  and a subject range that crosses 2^32 ends past it. A subject whose start fits NCBI's 32-bit
  integer but whose aligned row ends at 2^31 or past is written with its true end, where NCBI
  BLAST+ reads the archive and writes the end as a negative number: the pairwise formats
  (`-outfmt` 0 to 4) change with this version, and the tabular formats (6, 7, 10) and XML already
  wrote the true end. Query positions, masks and the request are read as NCBI BLAST+ reads them.
  Searches still refuse a database sequence of 2^31 bases or more where they read its letters, and
  so does `blast_formatter` where it reads such a sequence's length or letters from the database
  (every output format except `-outfmt` 8, 9, 11 and 12), for now.
