- Rust library (`losat::api`): with `-parse_deflines`, when queries and subjects were read
  separately (two `read_inputs` calls, or the fields of `read_input_records` passed to
  `Inputs::new`) and a subject record holds a query's ID with other letters or another definition
  line, the call (outside `blastn`, `blastp` and `tblastx`) now refuses that query where the search
  reaches it, rather than before the search. An option or format error now comes first, as on the
  command line and in NCBI BLAST+ 2.17.0 (e.g. `blastx -outfmt 17`, since SAM is written only by
  `blastn`), and only the query batches before the refused query's batch are searched, as with a
  query that fails to read. Before the refusal, `run` writes those batches' reports to its writers,
  `run_batches` gives those batches first, `run_to_file` makes its output file where the command
  line makes `-out` (after subjects are read, before options are checked) and leaves it holding what
  the run wrote (which may be nothing; before, it made no file), and reader messages about earlier
  queries and the refused query go to the diagnostics of `run` and `run_to_file` (for `tblastx` with
  `-logfile`, to that file; before, none did). The error's kind is now `Error::Search` instead of
  `Error::Input`, with the same message; reading both together (`read_input_records` and its
  `inputs()`) keeps the IDs, so the search treats such a query as the command line does.
