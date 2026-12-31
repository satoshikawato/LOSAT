- `-taxids`, `-taxidlist`, their `-negative_` forms and `blastdbcmd -taxids` and `-taxidlist` stop
  with an error (exit status 1) that names the file and gives the address of NCBI's `taxdb.tar.gz`
  when `taxonomy4blast.sqlite3` is not in the form in which NCBI distributes it (its table or index
  made with other SQL statements, for example), or when the run comes upon damage in it. Before,
  LOSAT either read such a file or, as NCBI BLAST+ 2.17.0 does with a file that it cannot open,
  warned and searched without the taxid filter. Results with NCBI's file are the same. Without the
  file, the warning of NCBI BLAST+ stays.
