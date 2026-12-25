- megablast keeps less private memory on large subjects at several threads: the one-byte copy of a
  subject chunk that the preliminary greedy alignment makes when a call needs more than its window
  (1-32 MiB for subjects of 1 Mbp or more) now comes from, and goes back to, the shared pool of
  BLASTN's large buffers (`LOSAT_X_BNMAPPED`), instead of leaving its space in a worker thread's
  heap; output is unchanged ([diagnostics](docs/agents/diagnostics.md)).
