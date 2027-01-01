- `blastn` with `-subject`: a sequence of 1 Mi bases or more is decoded for the alignments only where the
  hits lie, not whole for every batch of queries, as with `-db`: up to 1.3 times as fast at 16
  threads (`-ungapped`, `-subject_loc`), 6 to 7 % less time for `megablast` on one thread, and 64 % less memory for
  all fruit fly cDNAs against seven chromosome arms (272 MiB, was 761)
