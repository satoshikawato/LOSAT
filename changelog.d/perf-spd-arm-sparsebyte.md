- `tblastx` with short and mid-sized queries takes less time on x86-64 and arm64: the scan of the subject's words looks
  up 16 words at a time for every query, as it did for long ones on x86-64 (`LOSAT_X_TBXSCANBYTE`). The reports do not
  change.
