- `tblastn` and `blastx` with `-word_size 2` or `4` take less time on x86-64 and arm64: the scan of the subject's words
  copies the hits from the query's lookup table without a hard-to-predict branch (`LOSAT_X_TBXCELLCOPY`, which `tblastx`
  had for short queries). The reports do not change.
