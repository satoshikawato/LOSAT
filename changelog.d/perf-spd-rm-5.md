- `blastn` with `-subject`: a sequence of 1 Mi bases or more is decoded for the alignments only where the
  hits lie, not whole for every batch of queries, as with `-db`: up to 1.3 times as fast at 16
  threads (`-ungapped`, `-subject_loc`), 4 to 7 % less time for `megablast` with many short queries on one thread,
  and 64 % less memory for all fruit fly cDNAs against seven chromosome arms (275 MiB, was 771). `megablast` with
  many queries on several threads against less than about 97 Mb also prepares each later batch's lookup table on all
  of them (1.5 % less time for 200,000 reads)
