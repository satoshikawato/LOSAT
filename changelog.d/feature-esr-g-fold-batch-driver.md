- CI: the batch-driver ratchet is now the family `batch-driver` of `check_owner_sites.py`; it replaces
  `check_batch_driver.py` (script, unit tests, `batch_driver_sites.tsv`, `batch_driver_exempt.tsv` and their two CI
  steps are gone). Its rows and its exemptions (`#exempt` lines) are now in `LOSAT/tests/owner_sites.tsv`. Matching
  and counts are the same (204 sites, the same file:line for each); the `report_write.rs` loop row is lowered from 3 to
  2, where the code now stands (the old check already warned about it). No program output changes.
