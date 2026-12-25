- A version 5 database whose taxonomy or seqid lookup file (`.nto`/`.pto`, `.not`/`.pot`,
  `.nos`/`.pos`) is missing, or is a directory, now gives NCBI BLAST+ 2.17.0's error and exit status
  where an option reads that file: `-taxids` and `-taxidlist`, and `-negative_taxids` and
  `-negative_taxidlist`, each with the taxonomy file `taxonomy4blast.sqlite3` or
  `-no_taxid_expansion`; `-negative_seqidlist` when an id of the list is in the database; and
  `blastdbcmd -tax_info` or `-metadata` of an alias that selects a range of OIDs. The search
  programs, `blastdbcmd -tax_info` and `blastdbcmd -metadata` write the C++ exception report
  `... To be memory mapped the file must exist: '<path>'` and exit with status 255, and
  `blastdbcmd -taxids` or `-taxidlist` writes `Error: [blastdbcmd] To be memory mapped the file must
  exist: '<path>'` and exits with status 1. Before, the search programs and `blastdbcmd -tax_info`
  and `-metadata` wrote `LOSAT database error: Error: File (<path>) not found.` with exit status 2,
  and `blastdbcmd -taxids` wrote `Error: [blastdbcmd] Error: File (<path>) not found.` with exit
  status 1.
- A `.ptf`/`.ntf` taxonomy file without its taxid table is now named with its extension, as in NCBI
  BLAST+ (`No taxonomy info found in tfe_p.ptf`, where LOSAT wrote `tfe_p`).
- A taxid, OID-to-taxid or OID-to-seqid list of a lookup file that runs past the end of the file,
  but not past the end of its last 4 KiB page, now reads the zeros there as NCBI BLAST+ does (an
  OID 0, a taxid 0, an empty seqid), where LOSAT refused the database.
