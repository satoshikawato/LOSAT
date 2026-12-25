- `blastn` with many queries against many subjects (`-db` or `-subject`) is faster: adding a subject's final hits no
  longer makes and visits a list per query of the batch (`LOSAT_X_BNHITGROUP=0` runs the previous path of both the
  preliminary and the final hit lists). Reports do not change.
