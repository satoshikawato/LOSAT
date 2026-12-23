- Less memory for runs that free large blocks and request them again across threads on 64-bit Linux
  with glibc, most with many threads: LOSAT maps its blocks of 128 KiB and more itself and keeps the
  freed ones for reuse only within what the run has itself needed, and gives them back when a
  search's threads finish, so freed large blocks no longer stay resident in glibc's per-thread
  arenas. A tblastx search with `-subject` between two sets of three bacterial genomes (1.9 Mbp
  each) peaked at 361 MiB instead of 573 MiB at 16 threads (37 % less), 289 MiB instead of 431 MiB
  at 8 threads (33 % less) and 142 MiB instead of 162 MiB at 1 thread (12 % less), in the same time.
  Outputs do not change. The Python module `pylosat` uses the same allocator; macOS, Windows, musl
  and LOSAT Web keep the system allocator.
