- LOSAT Web reads a `-db` database's files far fewer times when a search runs with several threads: the
  threads of a run share the bytes they have read from the user's files, so bytes that one thread read are
  not read again by another. A run keeps at most 8 MiB of them in all instead of 8 MiB per thread, and
  frees them when the run ends.
