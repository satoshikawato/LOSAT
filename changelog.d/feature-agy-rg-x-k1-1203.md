- BLASTX with a compressed lookup table (`-word_size` 5 to 7, or `-task blastx-fast`) now stays at or below NCBI
  BLAST+'s maximum memory on every measured run, and large low-threshold searches run up to 3.4 times faster. On
  Linux (one 32-core node, 4 to 32 threads, medians of 5 runs, reports byte-identical to before and to NCBI BLAST+
  2.17.0): 4 or 8 large queries at `-word_size 5 -threshold 5` use 0.99 times NCBI's maximum RSS instead of 2.0 to
  3.9 times, in 0.29 to 0.98 times the time (4 queries at 8 threads: 2.99 s and 3,219 MiB instead of 9.32 s and
  6,416 MiB, NCBI 31.92 s and 3,252 MiB; 8 queries at 8 threads: 5.54 s and 3,221 MiB instead of 9.94 s and
  12,784 MiB, NCBI 63.90 s and 3,253 MiB); 4 large queries at `-threshold 11` use 0.50 to 0.57 times the memory
  (0.87 to 0.89 times NCBI's) in 0.24 to 0.92 times the time. `-task blastx-fast` runs of many cDNAs take 0.57 to 1.00 times the
  time with 0.42 to 0.70 times the memory; a 400 kb genome against yeast proteins takes 0.90 times the time with
  1.08 times the memory (0.37 times NCBI's). BLASTX at `-word_size` 2 and 3 keeps its time and memory.
  `LOSAT_X_BXCLUTCAP` is removed; `LOSAT_X_BXW4CAP` now covers these tables.
  <!-- W4 numbers: parent adds after the -word_size 4 A/B -->
