- `blastx`, `rpstblastn`: the variables `LOSAT_X_BXCLUTPOOL` (`blastx` only) and `LOSAT_X_BXENDMEM` no longer have an
  effect; what they chose, less memory for the lookup tables of `-task blastx-fast` and at the end of a query batch, on
  by default since v0.2.0, is the only path. Reports do not change.
