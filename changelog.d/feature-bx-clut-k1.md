- BLASTX searches its compressed lookup tables (`-word_size` 5 to 7 and `-task blastx-fast`) one
  query unit at a time with all threads inside that unit (`K = 1`, folded into `LOSAT_X_BXW4CAP`),
  as the 4-letter table already does; `LOSAT_X_BXCLUTCAP` and its few-subjects rule are removed.
  To keep small-batch throughput at `K = 1`, bucket-fill chunk arenas are reused through a bounded
  mapped pool (`X_BX_ARENAS`), per-worker chunk link tables map above glibc's threshold so large
  builds do not strand multi-MiB blocks in worker arenas, query-unit scoring runs on idle pool
  workers, batch ends overlap with the next unit's lookup build, and the flow writer wakes when a
  result or new work arrives instead of at a 1 ms poll (still its longest sleep).
  On Linux (ws node 1, 5 rounds), every measured
  large compressed-table case stays at or below NCBI BLAST+ maximum RSS while running 1.7 to 3.0
  times faster than before (4 large queries `-word_size 5 -threshold 5`, 8 threads: 3.14 s and
  3,219 MiB vs 9.36 s and 6,411 MiB, NCBI 30.78 s and 3,253 MiB; 8 large queries, 8 threads:
  5.92 s and 3,221 MiB vs 9.93 s and 12,741 MiB, NCBI 63.59 s and 3,253 MiB), and every small
  `-task blastx-fast` case matches or beats the previous wall time (0.52x to 1.00x). Every output
  is byte-identical.
