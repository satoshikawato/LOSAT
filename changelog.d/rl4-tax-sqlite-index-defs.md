- `-taxids`, `-taxidlist`, their `-negative_` forms and `blastdbcmd -taxids` and `-taxidlist` read
  more damaged or edited `taxonomy4blast.sqlite3` files as NCBI BLAST+ 2.17.0 does. A file whose
  index is defined otherwise than NCBI's `ON TaxidInfo(parent,taxid)`, or whose index row has no
  statement, now expands the taxids through the taxonomy table, as NCBI BLAST+ does, with taxids
  and parents of any type (an integer, a real, a text, a blob or NULL) compared and read as SQLite
  compares and reads them; before, a search stopped with "Invalid taxidlist file" and `blastdbcmd`
  said that the descendants are not readable. The index's definition is read word by word as
  SQLite reads it, so a comment, a string or a second statement that holds NCBI's form no longer
  passes for it. The taxonomy table's own
  definition now says which columns hold the taxid and the parent, so a table whose columns are in
  another order expands as in NCBI BLAST+, and one without them stops with "[1] no such column" as
  NCBI BLAST+'s does. A taxonomy table made `WITHOUT ROWID` is read by its index of NCBI's form,
  by its primary key or by the index that SQLite chooses, as in NCBI BLAST+; where the key has a
  collation that SQLite does not have and no index will do, the message is NCBI BLAST+'s "[257] no
  such collation sequence" or "[1] no query solution". A virtual table of the taxonomy table's name
  stops with "[1] no such module", as in NCBI BLAST+. A later row of the index's name without a
  statement now sets the index's root
  page, as in NCBI BLAST+, and a root page there that is not a number, a row without a name, a row
  whose text is neither empty nor a `CREATE` statement, a name defined twice (a view or a virtual
  table of a table's name included), or an index on a name that is not a table now gives the
  message that the option needs additional data files, as NCBI BLAST+'s does. A temporary table
  named like the taxonomy table, which SQLite finds first, now ends as on a damaged file, as in
  NCBI BLAST+. Of two indexes of NCBI's form the one defined last is read, as in NCBI BLAST+.
  Tables and indexes are now known by the names in their statements, as in NCBI BLAST+: a file whose
  taxonomy table is defined by a row of another name works, where LOSAT gave the message that the
  option needs additional data files before, and a file that defines no taxonomy table and no index
  on it stops with "[1] no such table: TaxidInfo" before "Invalid taxidlist file" (`blastdbcmd`:
  exit status 255), as NCBI BLAST+'s does. An index whose entries differ from the taxonomy table,
  which SQLite's own check reports as damaged, can still give other descendants than NCBI BLAST+,
  which may read another index there; a view named like the taxonomy table, which NCBI BLAST+
  reads, is refused with a message that LOSAT does not read it.
