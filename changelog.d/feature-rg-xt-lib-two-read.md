- Rust library (`losat::api`): with `-parse_deflines`, when queries and subjects are read with two
  `read_inputs` calls (one for queries, one for subjects) and searched together with `Inputs::new`,
  where a query record is also a subject record (the same definition line and letters),
  query-anchored reports (`-outfmt 1` to `4`) in `tblastx`, and in `blastp` and `psiblast` with
  `-query_loc` and `-subject_loc`, now match one `read_inputs` call, LOSAT's command line and NCBI
  BLAST+ 2.17.0. Before, `tblastx` wrote the subject's rows apart from the query's instead of
  stacked on them and those `blastp` and `psiblast` reports differed; in `blastp` and `psiblast`,
  the two-call form now also refuses `-outfmt 1` to `4` where NCBI BLAST+ 2.17.0 aborts on the
  record's alignments with itself (as on some that `-seg yes` splits into two pieces), as the
  command line and one `read_inputs` call already do, instead of writing a report. In `tblastx`,
  where NCBI BLAST+ 2.17.0 stops with an error on the record's alignments with itself in
  `-outfmt 1` to `4`, the two-call form now also writes the report up to that point and then gives
  NCBI BLAST+'s error, as the command line and one `read_inputs` call already do, instead of
  writing the whole report.
