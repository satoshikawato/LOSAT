- Rust library (`losat::api`) and Python (`pylosat`): a search can now give each subject the values
  of its row in NCBI's description table (Max Score, Total Score, Query Cover, E value and Per.
  Ident; `-outfmt 0 -sorthits` writes them as Score (Bits), Total Score, Query cover, E Value and
  Max Ident), whatever formats it writes. Ask with `Inputs::subject_rows(true)` in Rust
  (`run_collect`, `run_batches`) or `subject_rows=True` in Python (`Search.run`, `Search.batches`);
  `SubjectHits::row` (Rust) and `SubjectHits.row` (Python) then hold a `TableRow`: `max_score`,
  `total_score`, `e_value` and `percent_identity` unrounded, `query_cover` a whole percent (99 where
  the rounded value is above 100), and `TableRow::text()` / `TableRow.text()` gives them as the
  engine writes them. Query Cover divides by the query record's length, not by a `-query_loc` range
  as `qcovs` does; where the table shows in one row subjects whose Seq-ids match but which are not
  one FASTA id (`-subject` records under `-parse_deflines`, such as `emb||X` and `gb||X`), each has
  the row's cover, where `qcovs` is `N/A` on the rows of the later ones. In `psiblast`, each
  round's subject has that round's values; copies of one database record shown in one row each
  have that row's values. One case is not NCBI's: with
  `-sorthits` 1 to 4, copies of one record (`-db` with the record in two databases) that only the
  sort puts next to each other keep a row each, where NCBI joins them into one row, so their Total
  Score and Query Cover are not NCBI's. A search that asks against a database whose following
  sequences have Seq-align ids that NCBI BLAST+ takes for one sequence but are not copies of one
  record (shown in one row of the table) is refused as `-outfmt 0` is, whatever its formats; LOSAT
  Web's tabular search of such a database is refused so too. The row is empty (`None`) where the search was not asked,
  in the PHI-BLAST round of a pattern search, and where NCBI's table has no row for the subject. A
  search that does not ask runs as before. See
  [Python (`pylosat`)](docs/manual/src/libraries/python.md#results).
