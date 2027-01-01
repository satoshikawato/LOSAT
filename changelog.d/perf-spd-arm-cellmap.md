- `tblastx` with short queries takes less time on every CPU: the scan of the subject's words finds a word's place in the
  query's lookup table with one read instead of four, and copies its hits without a hard-to-predict branch
  (`LOSAT_X_TBXCELLMAP`, on by default). The reports do not change.
