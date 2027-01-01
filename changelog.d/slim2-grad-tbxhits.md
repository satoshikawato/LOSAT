- `tblastn` and `tblastx`: the variables `LOSAT_X_TBNLUTLEAN` and `LOSAT_X_TBXHITSTEP` no longer have an effect; what
  they chose, `tblastn` lookup tables that need less memory and a faster `tblastx` hit loop, both on by default since
  v0.2.0, is the only path. Reports do not change.
