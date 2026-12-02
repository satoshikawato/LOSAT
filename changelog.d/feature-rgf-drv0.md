- CI: a ratchet (the family `batch-driver` of `LOSAT/tests/check_owner_sites.py`, run by `rust lint`) freezes, per
  source file under `LOSAT/src`, the loops over the query batches, the readers and planners that produce them, the
  programs' prolog writers and the constructions of `ErrorAfterBatchReports` (and the helpers that make it), listed
  in `LOSAT/tests/owner_sites.tsv`. A count above its row, or above its frozen number with no case, fails the check;
  a count below its row is printed as a warning and does not fail. It guards the move of every program onto one
  batch driver (no change of any output).
