- LOSAT Web runs `-db` searches that fetch many of the database's sequences, and blast_formatter on
  the archive of a `-db` search, faster: a read of a few bytes that does not go on in order takes
  the whole 64 KiB page that holds it, which costs no more to read, and what a run read stays,
  while there is room, for all of its threads. With the database read for the first time, on a
  laptop, a BLASTN search of 10 16S rRNA queries against a 99 MiB database took 7.0 s instead of
  23.8 s in Chromium and 6.8 s instead of 13.5 s in Firefox with `-max_target_seqs 1000`, and 5.3 s
  instead of 6.3 s in Chromium with `-max_target_seqs 100` (6.1 s in Firefox, as before); one query
  against the 16S rRNA database took 0.74 s instead of 1.07 s in Chromium and 0.82 s instead of
  1.05 s in Firefox, and blast_formatter (`-num_descriptions 0 -num_alignments 500`) of its archive
  0.22 s instead of 1.66 s in Chromium and 0.27 s instead of 0.76 s in Firefox. On a workstation,
  blast_formatter (`-num_descriptions 0 -num_alignments 1000`) of the archive of the 10-query
  search with `-max_target_seqs 1000` took 9.9 s instead of 71 s in Chromium and 17 s instead of
  205 s in Firefox. The reports do not change.
