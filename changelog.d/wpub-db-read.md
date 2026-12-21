- TBLASTN and TBLASTX searches of a database (`-db`) no longer read its sequences before the search.
  One thread read them for a check, all but very long ones, while the others waited; the check now
  reads the database's index. In LOSAT Web the threads of a `-db` search also read the database's
  files at the same time, where they waited for each other at every read. A TBLASTN search of
  10 billion bases with 8 threads in Chromium takes about 6 s (5.9 to 7.5 s) instead of about
  12.5 s (12.2 to 14.5 s).
