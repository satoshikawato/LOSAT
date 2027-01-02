- `tblastx` with short queries takes less time on x86-64 and arm64: the scan of the subject's words looks up 16 words at
  a time, as it did for long queries on x86-64 (`LOSAT_X_TBXSCANBYTE`). The reports do not change.
