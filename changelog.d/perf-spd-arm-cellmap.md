- `tblastx` with short queries takes less time on x86-64 and arm64: the scan of the subject's words finds a word's
  place in the query's lookup table with a single read, and copies its hits without a hard-to-predict branch
  (`LOSAT_X_TBXCELLMAP`, on by default). The reports do not change.
