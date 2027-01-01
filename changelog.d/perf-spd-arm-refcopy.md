- `tblastn`, and `blastx` with short queries, take less time with `-word_size 2` or `4` on x86-64 and arm64: the scan of
  the subject's words copies the hits from the query's lookup table without a branch on where the table keeps them
  (`LOSAT_X_TBXCELLCOPY`, which `tblastx` had for short queries). The reports do not change.
