- `-taxids`, `-taxidlist` and their `-negative_` forms read the database's `taxonomy4blast.sqlite3`
  as NCBI BLAST+ 2.17.0 does in more cases of a damaged file. A file in which the continuation
  pages of a record are longer than the file, or come back to a page already read, now works as in
  NCBI BLAST+, and so does a file with auto-vacuum whose pointer map lets SQLite skip pages; before,
  LOSAT said that the option needs additional data files. A file that NCBI BLAST+ cannot open
  because an entry of its pointer map, or the header of a record in its schema table, is damaged
  now gives that message too, where LOSAT read it before. An index entry whose continuation pages
  end early now stops the search with "[11] database disk image is malformed" before "Invalid
  taxidlist file", as in NCBI BLAST+, where LOSAT searched without it before; `blastdbcmd -taxids`
  then exits with status 255, as NCBI's does. Damaged index entries that NCBI BLAST+ reads past
  without stopping (where the search for a taxid with no children ends, or just after the last
  child of a taxid) are read past in the same way.
