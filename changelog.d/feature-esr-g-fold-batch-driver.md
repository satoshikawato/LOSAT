- CI: the batch-driver ratchet is now the family `batch-driver` of `check_owner_sites.py`, one script, one list and
  one module walk for every owner-site family. Its rows and its exemptions (`#exempt` lines) are in
  `LOSAT/tests/owner_sites.tsv`; matching and counts are the same as before (the same 204 sites, file:line for
  file:line), and the rows keep their counts, frozen numbers and cases. A `use<'a>` bound in `impl Trait + use<'a>`
  is no longer read as an import by any family (it hid the sites up to the next `;`), nor is a raw identifier
  `r#use`. No program output changes.
