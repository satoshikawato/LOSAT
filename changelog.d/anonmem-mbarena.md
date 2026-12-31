- megablast on 64-bit Linux (glibc): the one-byte copy of a subject chunk that the preliminary greedy alignment
  makes when a call needs more than its window (one chunk, at most 5,000,000 bases; from 1,048,573 bases, 1 MiB)
  now comes from, and goes back to, the shared pool of BLASTN's large buffers (`LOSAT_X_BNMAPPED`), instead of
  leaving its space in a worker thread's heap; output is unchanged. Other platforms are
  unchanged ([diagnostics](docs/agents/diagnostics.md)).
