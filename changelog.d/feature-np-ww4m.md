- LOSAT Web reads a `-db` database's files far fewer times when a search runs with several threads: the
  threads of a run share what they read ahead from the user's files, so a database that the threads read in
  turn is read ahead as one stream, not once per thread. A run still keeps at most 8 MiB of what it read per
  thread, the shared part included (at most 8 MiB of it), and a single-thread search reads and keeps exactly as
  before. The kept bytes are freed when the run ends.
