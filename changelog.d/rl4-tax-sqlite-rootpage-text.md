- `-taxids`, `-taxidlist`, their `-negative_` forms and `blastdbcmd -taxids` now read a
  `taxonomy4blast.sqlite3` whose schema table stores the root page of the taxonomy table or of its
  index as text, as a blob or as a floating-point number, as NCBI BLAST+ 2.17.0 does: the root page
  is the whole number that the value's text starts with (for a floating-point number, the text that
  NCBI BLAST+ writes for it), and 0 when the text starts with none. Before, LOSAT refused such a
  file in its own words. A floating-point root page that is not a number now gives the message that
  the option needs additional data files, as in NCBI BLAST+, which cannot open that file.
