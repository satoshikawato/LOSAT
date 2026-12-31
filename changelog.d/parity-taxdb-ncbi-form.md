- `-taxids`, `-taxidlist`, their `-negative_` forms and `blastdbcmd -taxids` and `-taxidlist` stop with
  an error that names the file when `taxonomy4blast.sqlite3` is damaged or is not in the form in which
  NCBI distributes it (a file rebuilt with other SQL, for example), and say where to get NCBI's file.
  Before, LOSAT either read such a file or, as NCBI BLAST+ 2.17.0 does with a file that it cannot
  open, warned and searched without the taxid filter. Results with NCBI's file are the same. Without
  the file, the warning of NCBI BLAST+ stays.
