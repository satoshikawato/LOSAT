- `-taxids`, `-taxidlist`, their `-negative_` forms and `blastdbcmd -taxids` and `-taxidlist` read
  the index of a damaged or edited `taxonomy4blast.sqlite3` as NCBI BLAST+ 2.17.0 does. A file whose
  index is defined otherwise than NCBI's `ON TaxidInfo(parent,taxid)`, or whose index row has no
  statement, now expands the taxids through the taxonomy table, as NCBI BLAST+ does; before, a
  search stopped with "Invalid taxidlist file" and `blastdbcmd` said that the descendants are not
  readable. A later row of the index's name without a statement now sets the index's root page, as
  in NCBI BLAST+, and a root page there that is not a number, a row without a name, a row whose text
  is neither empty nor a `CREATE` statement, or an index of NCBI's form on a taxonomy table that no
  earlier row defines now gives the message that the option needs additional data files, as NCBI
  BLAST+'s does. Of two indexes of NCBI's form the one defined last is read, as in NCBI BLAST+.
  Tables and indexes are now known by the names in their statements, as in NCBI BLAST+: a file whose
  taxonomy table is defined by a row of another name works, where LOSAT gave the message that the
  option needs additional data files before, and a file that defines no taxonomy table and no index
  on it stops with "[1] no such table: TaxidInfo" before "Invalid taxidlist file" (`blastdbcmd`:
  exit status 255), as NCBI BLAST+'s does. An index whose entries differ from the taxonomy table,
  which SQLite's own check reports as damaged, can still give other descendants than NCBI BLAST+,
  which may read another index there.
