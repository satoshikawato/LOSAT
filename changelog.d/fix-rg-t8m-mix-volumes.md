- A database of several version 4 volumes, one of whose index files (`.pin`, `.nin`) states 2^31 sequences or more
  beside volumes that hold sequences, is now read as NCBI BLAST+ 2.17.0 reads it, where LOSAT refused it before
  ("a volume of 2^31 sequences or more beside a volume that holds sequences", exit status 1). Each volume takes the
  OIDs NCBI gives it from the signed counts: such a count first starts the next volume below OID 0 (2^32 - 1 leaves
  its first sequence out), last it ends the volumes before it short, and 2^31 leaves no OID wherever it is.
  `blastdbcmd -entry all`, `-info`, the searches and the other readers list and search those OIDs, and an accession
  gives the OID NCBI gives it (one of a volume that holds none names the sequence at that OID, as NCBI's does). Where
  such a count makes the OIDs of a volume overlap those of an earlier one, which NCBI then reads from either volume
  from run to run, LOSAT refuses the database (the Owner's decision of 2026-12-01;
  PD-LOSAT-NCBI-DEFECTS 1.146): "a volume of 2^31 sequences or more before it makes its OIDs overlap those of an
  earlier volume" (exit status 1). An id list (`-seqidlist`, `-negative_seqidlist`, `-gilist`, `-negative_gilist`,
  `-ipglist`, `-negative_ipglist`) or alias filter that reaches a negative OID or goes outside NCBI's allocated OID
  bit set on such a database, where NCBI BLAST+ 2.17.0 crashes (SIGSEGV), runs out of memory, or writes past its bit
  set buffer, is likewise refused ("an id list or alias filter over a database with a volume of 2^31 sequences or more
  reaches a negative OID or goes outside the OID bit set", exit status 1); every in-bounds list and alias filter where
  NCBI returns a deterministic result without memory errors (including databases whose trailing volume of 2^31
  sequences or more cuts an earlier volume short, positive lists translating to OID -1 or 0 and above, and alias
  `FIRST_OID`/`LAST_OID` ranges over non-negative totals) matches NCBI byte-for-byte. A search whose reported subject's accession has a candidate that no OID names (in
  such a volume, or left out by an alias file's `FIRST_OID`/`LAST_OID`) and whose header holds a UTF8String title now
  writes NCBI's warning (803.10) at its lookup, where LOSAT missed it, refused the search ("ordinal id ... is outside
  the database"), or, in a database restricted by `FIRST_OID`/`LAST_OID`, read the next included sequence instead.
