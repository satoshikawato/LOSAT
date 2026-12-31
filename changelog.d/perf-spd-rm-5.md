- `blastn` with `-subject`: a sequence of 1 Mi bases or more is decoded for the alignments only where the
  hits lie, not whole for every batch of queries, as with `-db`: up to 1.3 times as fast at 16
  threads (`-ungapped`), 8 % less time for `megablast` on one thread, and 41 % less memory for all fruit fly cDNAs
  against seven chromosome arms (434 MiB, was 744)
