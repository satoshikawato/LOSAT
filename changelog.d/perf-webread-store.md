- LOSAT Web and the npm package `losat`: many `-db` searches in the browser are faster, most of all
  those that go through the database once for each batch of many queries, and most take less memory.
  A run keeps what it read in one shared store of 64 KiB pages: 8 MiB per thread at first, and up to
  1 GiB (never more than the files' size) where reads that more memory would have saved take a
  larger share of the threads' time than the added memory is of 8 GiB, with any number of threads.
  So across many short batches a run keeps most or all of a database that fits, and a search that
  reads it once, or computes for long between its reads, stays at about the starting size. Files
  read in order are read ahead up to 2 MiB at a time, a thread that would wait for another thread's
  read reads the next part of the file meanwhile, and the memory of each read is given back to the
  browser once it is copied. On a workstation (16 threads, files in the OS file cache), against
  Swiss-Prot, `blastp -task blastp-fast` (3,000 proteins) took 33 instead of 91 s in Chromium and 50
  instead of 119 s in Firefox, and `blastp` (250 proteins) 33 instead of 57 s and 41 instead of
  89 s; megablast (210 contigs, 27 GB prokaryotic genome database) took 60 instead of 77 s and 80
  instead of 84 s (peak browser memory 2.3 instead of 6.1 GB and 2.2 instead of 7.1 GB). With 4
  threads, `blastp -task blastp-fast` (1,000 proteins, Swiss-Prot) took 27 instead of 56 s in
  Chromium and 34 instead of 76 s in Firefox. The reports do not change.
