- `tblastn` with several proteins and `blastx` with short queries take less time on x86-64 and arm64: the scan of the
  subject's words copies the hits from the query's lookup table without a hard-to-predict branch (`LOSAT_X_COPYTWO`, on
  by default; it takes the place of `LOSAT_X_CHAINRUN`, which is gone). The reports do not change.
