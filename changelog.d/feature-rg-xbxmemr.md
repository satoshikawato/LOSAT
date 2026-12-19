- `blastx`, `tblastn` and `blastp` (including `-task blastp-fast`) use less memory and finish faster on large
  compressed lookup tables at `-word_size` 5 to 7, both on one thread and in parallel runs, with byte-identical
  outputs. On Linux (medians against `dev` and NCBI BLAST+ 2.17.0): `blastx -word_size 6 -threshold 10`
  (`BATCH_SIZE=1`, two queries of 93 and 8,714 bases) drops from 6,072 MiB to 4,566 MiB of maximum RSS (NCBI
  4,694 MiB) in 0.51 of the time at 1 thread, and from 6,065 MiB to 4,565 MiB in 0.51 of the time at 4 threads;
  `tblastn -word_size 6 -threshold 11` on an 18,960-letter query batch at 1 thread drops from 5,083 MiB to
  2,624 MiB (NCBI 3,971 MiB) in 0.42 of the time; `blastp -word_size 6 -threshold 11` on the same batch drops
  from 5,450 MiB to 2,819 MiB (NCBI 2,346 MiB) in 0.44 of the time at 1 thread, and from 3,230 MiB to 3,158 MiB
  at 16 threads; `-word_size 7 -threshold 13` at 1 thread drops from 2,293 to 1,715 MiB (`blastx`, 0.55x wall;
  NCBI 1,857 MiB), 2,130 to 1,103 MiB (`blastp`, 0.51x wall; NCBI 1,006 MiB) and 2,005 to 1,039 MiB (`tblastn`,
  0.51x wall; NCBI 1,649 MiB); and `blastp -task blastp-fast -threshold 8` drops from 1,060 to 595 MiB at 4
  threads and 1,062 to 592 MiB at 16 threads. Very low-threshold `-word_size 6 -threshold 0.1` searches peak at
  3,433-3,525 MiB (`blastp`, `tblastn`) and 5,122 MiB (`blastx`), below NCBI BLAST+'s 5,245 MiB.
