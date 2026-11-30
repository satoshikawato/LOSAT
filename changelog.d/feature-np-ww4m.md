- LOSAT Web reads a `-db` database's files fewer times when a search runs with several threads: the
  threads of a run now share the bytes they have read from the user's files, and keep at most 8 MiB of
  them per run instead of 8 MiB per thread. `blastp` against a protein database with 4 threads in
  Chromium read the files about 100 times instead of 600.
