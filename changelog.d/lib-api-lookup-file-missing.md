- A version 5 database whose taxonomy or seqid lookup file (`.nto`/`.pto`, `.not`/`.pot`,
  `.nos`/`.pos`) is missing, or is a directory, now gives NCBI BLAST+ 2.17.0's error and exit status
  where an option needs that file (`-taxids` and `-taxidlist` with the taxonomy file
  `taxonomy4blast.sqlite3` or `-no_taxid_expansion`, `-negative_taxids`, `-negative_taxidlist`,
  `-negative_seqidlist`): the search programs write the C++ exception report `... To be memory
  mapped the file must exist: '<path>'` and exit with status 255, and `blastdbcmd -taxids` or
  `-taxidlist` writes `Error: [blastdbcmd] To be memory mapped the file must exist: '<path>'` and
  exits with status 1, where LOSAT wrote `LOSAT database error: Error: File (<path>) not found.`
  with exit status 2 (`blastdbcmd`: the same text after `Error: [blastdbcmd] `). When both files
  of `-negative_taxids` are missing, the taxid-to-sequences file is named, as in NCBI BLAST+.
