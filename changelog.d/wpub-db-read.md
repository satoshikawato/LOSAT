- LOSAT Web: a TBLASTN or TBLASTX search of a large database starts at once and is faster with
  several threads. One thread read the whole database for a check before the search, and then
  the threads waited for each other at every read of its files; the check now takes the
  database's index only, and the threads read at the same time.
