- Rust library (`losat::api`) and Python (`pylosat`): a search can now give each subject the values
  of its row in NCBI's description table (Max Score, Total Score, Query Cover, E value and Per.
  Ident; `-outfmt 0 -sorthits` writes them as Score (Bits), Total Score, Query cover, E Value and
  Max Ident), whatever formats it writes. Ask with `Inputs::subject_rows(true)` in Rust
  (`run_collect`, `run_batches`) or `subject_rows=True` in Python (`Search.run`, `Search.batches`);
  `Outcome::subject_row(&subject)` and `Batch::subject_row(&subject)` (Rust, a reference into the
  result, for a subject of its `QueryHits::subjects()`) and `SubjectHits.row` (Python) then give a
  `TableRow`: `max_score`, `total_score`, `e_value` and `percent_identity`
  unrounded, `query_cover` a whole percent (99 where the rounded value is above 100; `None`, with
  the text `N/A`, for a query record without letters, which the PHI-BLAST round of `psiblast` names
  where such a record comes before the query it searched), and
  `TableRow::text()` / `TableRow.text()` gives them as the engine writes them. Query Cover divides
  by the query record's length, not by a `-query_loc` range as `qcovs` does; where the table shows
  in one row subjects whose Seq-ids match but which are not one FASTA id (`-subject` records under
  `-parse_deflines`, such as `emb||X` and `gb||X`), each has the row's cover, where `qcovs` is `N/A`
  on the rows of the later ones. In `psiblast`, each round's subject has that round's values, and in
  the PHI-BLAST round of a pattern search, which has a table per pattern occurrence, those of its
  occurrence (`percent_identity` is 0 there: NCBI's PHI-BLAST search counts no identities for the
  table to read). Subjects that the table shows in one row each have that row's values, whatever the
  formats: those whose HSPs follow each other in the order in which the table reads them (the
  search's, or in `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` that of `-sorthits` and
  `-sorthsps`), and whose Seq-align IDs NCBI BLAST+ takes for one sequence (copies of one record in
  two databases, or, in `psiblast`, different sequences such as `gb|X00001|` and `gb|X00001.1|`). In
  `blastn`, `blastp`, `blastx`, `rpsblast`, `rpstblastn`, `tblastn` and `tblastx`, only copies of
  one database record that follow each other share a row; different database sequences and
  `-subject` records (where the program takes `-subject`) each have a row of their own. A subject
  whose HSPs are in more than one row has the first of them. LOSAT Web's description table
  has these values too. The row is empty (`None`) where the search was not asked and where NCBI's table has no
  row for the subject. In the PHI-BLAST round, `QueryHits::subjects()` / `QueryHits.subjects()` now
  give a subject one entry for each occurrence, whether the search asks or not; before, two
  occurrences' entries that follow each other were one. Otherwise a search that does not ask runs as
  before. See
  [Python (`pylosat`)](docs/manual/src/libraries/python.md#results).
