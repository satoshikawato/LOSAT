- `tblastx` at the default word size takes less time with short queries on x86-64 and with short and mid-sized ones on
  arm64: the scan of the subject's words looks up 16 words at a time, as it did for long queries on x86-64
  (`LOSAT_X_TBXSCANBYTE`). The reports do not change.
