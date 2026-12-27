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
  table to read); copies of one database record shown in one row each have that row's values. One
  case is not NCBI's: with `-sorthits` 1 to 4, subjects whose Seq-align ids match (copies of one
  record, as of `-db` with the record in two databases, or two that NCBI takes for one sequence,
  such as `-subject` records `emb||X` and `gb||X` under `-parse_deflines`) and that only the sort
  puts next to each other keep a row each (but for the refusal below), where NCBI joins them into
  one row, so their Total Score and Query Cover are not NCBI's. Where two database sequences that
  follow each other in a query's hits have Seq-align ids that NCBI BLAST+ takes for one sequence but
  are not copies of one record (NCBI's table shows them in one row), a search that asks is refused
  as `-outfmt 0` is, whatever its formats. LOSAT Web, whose tabular search asks for these values,
  now refuses such a search as a whole: before, where `-outfmt 0` had a search of its own (as with
  `-num_descriptions` or `-num_alignments`) or, in `blastp` and its relatives, was written apart, it
  wrote NCBI's `-outfmt 6` and `7` and the archive and failed in `-outfmt 0` alone, while the
  description table's values it gave were those of each sequence alone, not NCBI's one row, without
  a word; it stays refused until LOSAT joins such rows as NCBI does. A search that asks is also
  refused, as `-outfmt 0` is, where `-sorthits` 1 to 4 puts a sequence that NCBI's reports show as
  `Unknown` (its lookup of the id finds another sequence) next to one whose id matches it. The row
  is empty (`None`) where the search was not asked and where NCBI's table has no row for the
  subject. In the PHI-BLAST round, `QueryHits::subjects()` / `QueryHits.subjects()` now give a
  subject one entry for each occurrence, whether the search asks or not; before, two occurrences'
  entries that follow each other were one. A `blastx` search of several formats in one call is now
  refused also where its first format is a table or XML and its `-outfmt 0` is refused for
  `-sorthits`; before, it wrote `-outfmt 0` with two rows where NCBI has one, without a word.
  Otherwise a search that does not ask runs as before. See
  [Python (`pylosat`)](docs/manual/src/libraries/python.md#results).
