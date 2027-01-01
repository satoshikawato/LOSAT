- `tblastx` with short queries takes less time on x86-64 and arm64: the scan of the subject's words copies the hits
  from the query's lookup table without a hard-to-predict branch (`LOSAT_X_TBXCELLCOPY`, on by default). The reports
  do not change.
