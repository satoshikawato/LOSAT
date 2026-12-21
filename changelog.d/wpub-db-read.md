- TBLASTN and TBLASTX read a large nucleotide database once, not twice: before the search one
  thread read every sequence for a check while the others waited, and the check now takes the
  database's index. In LOSAT Web the threads of a `-db` search also read the database's files at
  the same time, where they waited for each other at every read. A TBLASTN search of 10 billion
  bases with 8 threads in Chromium takes 6 to 7.5 s, before 12.5 s.
