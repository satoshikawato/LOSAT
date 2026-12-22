- LOSAT Web's `blast_formatter` reads its archive once, as NCBI BLAST+ does, where it read it three
  times, so the other formats that LOSAT Web makes from a search's archive come sooner on large
  searches. A run whose `-logfile` names a file still reads the archive as before, to refuse a log
  named like a file that the run reads: twice more on LOSAT Web (once when it checks the options,
  once before the run) and once more on the command line.
