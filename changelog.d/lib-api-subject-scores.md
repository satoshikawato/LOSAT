- Rust library (`losat::api`) and Python (`pylosat`): a search can now give each subject the values
  of its row in NCBI's description table, those that `-outfmt 0 -sorthits` writes for the same
  search (Max Score, Total Score, Query Cover, E value, Per. Ident), whatever formats it writes.
  Ask with `Inputs::subject_rows()` in Rust (`run_collect`, `run_batches`) or `subject_rows=True`
  in Python (`Search.run`, `Search.batches`); `SubjectHits::row` (Rust) and `SubjectHits.row`
  (Python) then hold a `TableRow` of unrounded values, and `TableRow::text()` / `TableRow.text()`
  gives them as the table writes them. In `psiblast`, each round's subject has that round's values;
  copies of one database record shown in one row each have that row's values. The row is empty
  (`None`) where the search was not asked, in the PHI-BLAST round of a pattern search, and where
  NCBI's table has no row for the subject. A search that does not ask runs as before. See
  [Python (`pylosat`)](docs/manual/src/libraries/python.md#results).
