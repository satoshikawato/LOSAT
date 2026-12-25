- `-taxids`, `-taxidlist`, their `-negative_` forms and `blastdbcmd -taxids` now read a
  `taxonomy4blast.sqlite3` whose schema table stores the root page of the taxonomy table or of its
  index as text, as a blob or as a floating-point number, as NCBI BLAST+ 2.17.0 does: the root page
  is the whole number at the start of the value's text (a floating-point number written with 15
  significant digits), and 0 when that text starts with no number or with one outside the 32-bit
  range. Before, LOSAT refused such a file in its own words when the index's root page was stored
  so, or when the table's was and the index's root page was 0 or below. A floating-point root page
  that is not a number now gives the message that the option needs additional data files, as in
  NCBI BLAST+, which cannot open that file.
