- `psiblast -outfmt 5` with several queries, `-parse_deflines` and two or more rounds: where NCBI
  BLAST+ 2.17.0 stops with `Cannot get sequence data` at a query of more than 1,024 letters that is
  the exact record (same Seq-id, title and letters; one definition line without a taxid) of a database
  sequence that an earlier query has reported as a hit, LOSAT writes the whole report (exit status 0).
  This is now recorded as an approved exception
  ([2513](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2513.md)), and the manual says so. Where the
  Seq-id is the same but the database record has another title, a taxid or a second definition line,
  LOSAT refuses the run (exit status 1, no output). LOSAT's behaviour does not change.
