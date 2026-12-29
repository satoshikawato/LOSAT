- `-taxids`, `-taxidlist`, their `-negative_` forms and `blastdbcmd -taxids` and `-taxidlist` now
  give the message that the option needs additional data files, as NCBI BLAST+ 2.17.0 does, for a
  `taxonomy4blast.sqlite3` whose schema table puts a table, view or virtual table on page 1 (the
  page of the schema table itself), or puts the taxonomy table there with a statement that says
  `IF NOT EXISTS`. The SQLite of NCBI BLAST+ cannot open such a file; a search then runs without the
  taxid filter, and `blastdbcmd` finds no taxid. Before, LOSAT read the file. A file with an index
  or a trigger on page 1, or with another table, view or virtual table on page 1 whose statement
  says `IF NOT EXISTS`, gives the same results as before, as in NCBI BLAST+.
