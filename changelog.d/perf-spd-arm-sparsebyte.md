- `tblastx` at the default word size takes less time with short queries on x86-64 and arm64, with mid-sized ones on arm64,
  and a little less with genome-long ones: every scan of the subject's words looks up 16 words at a time, as that for long
  queries on x86-64 did (`LOSAT_X_TBXSCANBYTE`), and goes on inside a block of words where it stopped. The reports do not
  change.
