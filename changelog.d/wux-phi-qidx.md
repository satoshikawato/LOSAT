- `blast_formatter -sorthits` now refuses, by name, the description table of an archive whose query has length 0: its
  Query cover divides by that length, and NCBI BLAST+ 2.17.0 writes `-2147483648%` and then spaces without end. LOSAT
  wrote `99%`.
