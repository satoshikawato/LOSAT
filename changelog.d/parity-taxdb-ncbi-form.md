- `-taxids`, `-taxidlist`, their `-negative_` forms and `blastdbcmd -taxids` and `-taxidlist` stop
  with an error (exit status 1) that names the file and gives the address of NCBI's `taxdb.tar.gz`
  when the table or index of `taxonomy4blast.sqlite3` was made with other SQL statements than
  NCBI's, or when the run comes upon damage in the file. Before, LOSAT either read such a file or,
  as NCBI BLAST+ 2.17.0 does with a file that it cannot open, warned and searched without the taxid
  filter. Results with NCBI's file are the same. Without the file, the warning of NCBI BLAST+
  stays.
