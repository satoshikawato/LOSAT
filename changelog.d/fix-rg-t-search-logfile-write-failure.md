- A failed write to the `-logfile` of a search program (`blastn`, `blastp`, `blastx`, `tblastn`,
  `tblastx`, `psiblast`, `deltablast`, `rpsblast`, `rpstblastn`; on the command line, in the library
  and in LOSAT Web), such as `-logfile /dev/full`, a disk that fills up during the run, a file at its
  size limit, or `-logfile /dev/stdout` whose reader has closed the pipe, now ends the run with an
  error ("BLAST failed to write output", exit status 6), unless the run already ends with an error.
  Before, the run ended with exit status 0. A run that posts nothing to a failing `-logfile`, and a
  run whose writes succeed, are unchanged.
