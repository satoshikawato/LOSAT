- LOSAT Web reads a `-db` database's files far fewer times when a search runs with several threads: the
  threads of a run share what they read ahead from the user's files, so a database that the threads read in
  turn is read ahead as one stream, not once per thread. Each thread still keeps at most 8 MiB of what it read,
  the shared part is at most 8 MiB per run, and a single-thread search reads and keeps exactly as before. The kept
  bytes are freed when the run ends.
