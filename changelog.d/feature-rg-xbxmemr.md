- BLASTX, TBLASTN and BLASTP use less memory and less time for the compressed lookup table at `-word_size 6` and
  `7`. With more than one thread, BLASTP also uses less memory where it builds the compressed table on the search's
  threads (4 bytes per word instead of 8), except its tables built ahead of their query block (query sets of more
  than 50,000 letters), which keep 8; TBLASTN builds its table on one thread. Where BLASTX builds its table on the
  search's threads, its tables of query batches of 65,537 to 4,194,303 letters in their six frames are now built
  there too, instead of on one thread. On Linux, against NCBI BLAST+ 2.17.0: BLASTX `-word_size 6 -threshold 10` on two
  queries of 93 and 8,714 bases searched one at a time (`BATCH_SIZE=1`), 1 thread: 4,567 MiB of maximum RSS instead
  of 6,072 MiB (NCBI 4,694 MiB) in 0.66 of the time (4 threads: 4,566 MiB instead of 6,065 MiB in 0.54 of the time);
  TBLASTN `-word_size 6 -threshold 11` on an 18,960-letter query
  batch, 1 thread: 2,579 MiB instead of 5,083 MiB (NCBI 3,971 MiB) in 0.59 of the time; BLASTP `-word_size 6
  -threshold 11` on the same batch, 1 thread: 2,820 MiB instead of 5,450 MiB (NCBI 2,346 MiB) in 0.46 of the time
  (16 threads: 3,167 MiB instead of 3,201 MiB in 0.95 of the time);
  `-task blastp-fast -threshold 8` on it at 4 threads: 597 MiB instead of 1,061 MiB (NCBI 490 MiB) in 0.97 of the time. The
  searches that need more than NCBI BLAST+'s 1024 overflow banks (`-word_size 6 -threshold 0.1`) peak at 3,433 MiB
  (BLASTP, TBLASTN) and 5,121 MiB (BLASTX), below NCBI BLAST+'s 5,245 MiB on the query that it survives. Every
  table and output is the same as before.
