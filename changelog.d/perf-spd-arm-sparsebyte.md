- `tblastx` at the default word size takes less time with short queries on x86-64 and arm64, with mid-sized ones on arm64,
  and a little less with genome-long ones there: the scan of the subject's words looks up 16 words at a time for short queries
  too, and on arm64 for all, as it did for long ones on x86-64 (`LOSAT_X_TBXSCANBYTE`), and goes on inside a block of
  words where it stopped. The reports do not change.
