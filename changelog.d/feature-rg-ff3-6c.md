- `losat blast_formatter -outfmt 11` now also writes archives whose queries are locations with a
  local or general id (`lcl|`, `gnl|`) that the archive's database holds: each query is written
  as NCBI BLAST+ 2.17.0 writes it, as the database's record of the sequence (its ids, title,
  definition lines and taxids, and its letters where the sequence is short), byte for byte in
  ASN.1 text, binary and XML. Before, such an archive was refused.
- `losat blast_formatter -outfmt 6`, `10` and `20` now also write archives whose queries are
  locations with a local id that neither the archive's database nor its `-subject` sequences
  hold, as NCBI BLAST+ 2.17.0 writes them: rows without the query's sequence, and NCBI BLAST+'s
  error with exit status 255 for the fields that NCBI BLAST+ cannot write without it. Before,
  such an archive was refused. Still refused by name, where NCBI BLAST+ follows a null pointer:
  the fields `qcovs` (and `qcovus` of a BLASTN search) and the query frame of a translated
  alignment on the query's minus strand.
- `losat blast_formatter -outfmt 6`, `7`, `10` and `20` now also write archives whose queries
  are two or more locations of one sequence (such as two intervals of one id that the database
  or a `-subject` sequence holds, or, in `6`, `10` and `20`, that no place holds), as NCBI
  BLAST+ 2.17.0 writes them: the rows of each are those of that one sequence. Before, such an
  archive was refused.
