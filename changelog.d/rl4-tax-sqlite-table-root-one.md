- `-taxids`, `-taxidlist`, their `-negative_` forms and `blastdbcmd -taxids` and `-taxidlist` now
  give the message that the option needs additional data files, as NCBI BLAST+ 2.17.0 does, for a
  `taxonomy4blast.sqlite3` whose schema table puts the taxonomy table, or any other table, view or
  virtual table, on page 1 (the page of the schema table itself), unless its statement says
  `IF NOT EXISTS`. The SQLite of NCBI BLAST+ cannot open such a file; a search then runs without
  the taxid filter, and `blastdbcmd` finds no taxid. Before, LOSAT read the file. A file with an
  index or a trigger on page 1, or with `IF NOT EXISTS` on such a table other than the taxonomy
  table, gives the same results as before, as in NCBI BLAST+.
