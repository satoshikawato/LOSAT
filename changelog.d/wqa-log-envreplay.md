- `blastdbcheck` with a malformed `blastdbcheck.ini` or `-conffile` file, or with a `-conffile ./FILE`
  that cannot be opened, now prints the report once, on the standard error or in its `-logfile`, as
  NCBI BLAST+ does (exit status 2). Before, LOSAT printed it twice.
