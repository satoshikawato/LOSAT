- `blastdbcmd` and `blastdbcheck`: `-logfile` naming a file of a database that `blastdbcmd -list`
  opens for its `-list_outfmt` letters (with `-remove_redundant_dbs` also an alias file that it
  finds), that `blastdbcheck -dir` checks, or of `blastdbcmd`'s default `-db` (`nr`), including a
  new file that the walk of the directory would take as a database, is now refused with exit
  status 1 before the file is created or changed, as for the files of `-db`.
- `blastdbcmd`: `-recursive`, `-remove_redundant_dbs` or `-list_outfmt` without `-list` now ends
  with NCBI BLAST+ 2.17.0's argument error (`Argument "db". The value is excluded by other
  arguments.`, exit status 1) instead of opening the database `nr`.
