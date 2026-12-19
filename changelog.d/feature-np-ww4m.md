- LOSAT Web searches a `-db` database with several threads in fewer reads of the user's files: the threads of a
  run now share what they read ahead, so a database that the threads read in turn is read ahead as one stream, not
  once for each thread. A blastp search of a 600,000-protein database reads the database about 120 times with 8
  threads (about 850 before), about 110 times with 4 threads (about 600) and with 2 threads (about 380); with 8
  threads it ran 1.6 to 2.2 times as fast in Chromium, Firefox and WebKit. Searches with one thread read as before.
  A run keeps at most 8 MiB of what it read for each thread, the shared part included, and frees it when the run
  ends.
