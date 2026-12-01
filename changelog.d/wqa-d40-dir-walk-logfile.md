- `blastdbcmd` and `blastdbcheck`: `-logfile` naming a file of a database that `blastdbcmd -list`
  opens for its `-list_outfmt` letters (with `-remove_redundant_dbs` also an alias file that it
  finds), that `blastdbcheck -dir` checks, or of `blastdbcmd`'s default `-db` (`nr`), including a
  new file that the walk of the directory would take as a database, is now refused with exit
  status 1 before the file is created or changed, as for the files of `-db`.
- `blastdbcmd`: `-recursive`, `-remove_redundant_dbs` or `-list_outfmt` without `-list` now ends
  with NCBI BLAST+ 2.17.0's argument error (`Argument "db". The value is excluded by other
  arguments.`, exit status 1) instead of opening the database `nr`.
- `-logfile` naming an input file is no longer refused where the run ends before it reads any
  input: where its configuration load ends it (a `-conffile` that names no file, or a registry
  file that NCBI BLAST+ 2.17.0 reports as malformed), and where the program's reading of the
  arguments ends it: an argument error (including a `blastdb_aliastool -gi_file_out` file that
  cannot be made, such as one in a missing or read-only folder, or on Linux another user's FIFO
  in a shared folder such as `/tmp` that `fs.protected_fifos` guards), `-h`, `-help`, `-help-full`
  or `-xmlhelp`. The run ends as it does with any other `-logfile`, as NCBI BLAST+ 2.17.0's does:
  the configuration's message appended to the `-logfile` file, exit status 255 or 2; an argument
  error's usage, its lines appended to the `-logfile` file, exit status 1; a help request's help
  on the standard output, the file unchanged, exit status 0. One such FIFO still counts as one
  that the run opens, and its `-logfile` stays refused (exit status 1, no file changed): on Linux
  6.4 and later, a FIFO that the user may write but not read, where LOSAT cannot tell its owner
  from the folder's or the user's (both shown as the overflow ID, as in a user namespace that
  maps neither) or cannot read `/proc/sys/fs/protected_fifos`.
