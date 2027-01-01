- LOSAT Web and the npm package `losat`: many `-db` searches in the browser are faster, most of all
  those that go through the database once for each batch of many queries, and most take less memory.
  A run keeps what it read in one shared store of 64 KiB pages (8 MiB per thread, growing up to
  1 GiB when what had to make room is read again, never past the files' size), so a database that
  fits stays whole from one batch to the next. Files read in order are read ahead up to 2 MiB at a
  time, threads that would wait for bytes another thread is reading read ahead after them side by
  side, and each read's array is given back to the browser once copied. On a workstation (16
  threads, files in the OS file cache), against Swiss-Prot, `blastp -task blastp-fast` (3,000
  proteins) took 33 instead of 93 s in Chromium and 49 instead of 123 s in Firefox, and `blastp`
  (250 proteins) 33 instead of 55 s and 39 instead of 89 s; megablast (210 contigs, 27 GB
  prokaryotic genome database) took 60 instead of 76 s and 79 instead of 81 s (peak browser memory
  2.3 instead of 6.2 GB and 2.2 instead of 7.0 GB). The reports do not change.
