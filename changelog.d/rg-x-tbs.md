- Less memory on 64-bit Linux with glibc, most with many threads: LOSAT maps its blocks of 128 KiB
  and more itself and keeps the freed ones for reuse only within what the run has itself needed, and
  gives them back when a search's threads finish, so freed large blocks no longer stay resident in
  glibc's per-thread arenas. A tblastx search with `-subject` between two sets of three bacterial
  genomes (1.9 Mbp each; measured on the prototype of this change) peaked at 338 MiB instead of
  585 MiB at 16 threads (42 % less), 269 MiB instead of 424 MiB at 8 threads (37 % less) and
  135 MiB instead of 162 MiB at 1 thread (17 % less), in the same time. The Python module `pylosat`
  takes the same allocator. Outputs do not change; macOS, Windows, musl and LOSAT Web keep the
  system allocator.
