- `rpsblast` and `rpstblastn` with three or more databases or volumes keep two copies of one profile together in the hit
  list, as NCBI BLAST+ 2.17.0 does, when their E-values differ (one profile made with two matrices). A profile with an
  E-value between the two was written between them, and the copies then counted as two hits for `-max_target_seqs`.
  This needs databases with sequence IDs, `makeprofiledb`'s default.
