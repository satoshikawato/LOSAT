- LOSAT Web and the npm package `losat`: many `-db` searches in the browser are faster, most of all
  those that go through the database once for each batch of many queries, and most take less memory.
  A run keeps what it read in one shared store of 64 KiB pages (8 MiB per thread, growing up to
  1 GiB where reads that more memory would have saved take a larger share of the threads' time than
  the added memory is of the browser's, never past the files' size), so a database that fits stays
  whole across many short batches, while reading it once or computing for long between reads stays
  at the starting size; with few threads the store grows more seldom. Files read in order are read
  ahead up to 2 MiB at a time, threads that would wait for bytes another thread is reading read
  ahead after them side by side, and each read's array is given back to the browser once copied. On
  a workstation (16 threads, files in the OS file cache), against Swiss-Prot,
  `blastp -task blastp-fast` (3,000 proteins) took 33 instead of 92 s in Chromium and 51 instead of
  119 s in Firefox, and `blastp` (250 proteins) 33 instead of 56 s and 40 instead of 88 s; megablast
  (210 contigs, 27 GB prokaryotic genome database) took 60 instead of 77 s and 80 instead of 84 s
  (peak browser memory 2.3 instead of 6.1 GB and 2.2 instead of 7.1 GB). The reports do not change.
