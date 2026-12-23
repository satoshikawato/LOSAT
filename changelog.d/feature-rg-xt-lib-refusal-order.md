- Rust library (`losat::api`): with `-parse_deflines`, when queries and subjects were read
  separately (two `read_inputs` calls, or the fields of `read_input_records` passed to
  `Inputs::new`) and a subject record holds a query's ID with other letters or another definition
  line, the call now refuses that query where the search reaches it, rather than before anything
  else. An option or format error now comes first, as on the command line and in
  NCBI BLAST+ 2.17.0 (for example, `blastx` with `-outfmt 17`, since SAM is written only by
  `blastn`), and the queries before the refused one are searched (`run` writes their reports and
  then fails with the refusal; `run_batches` gives their batches and then the refusal). The
  error's kind is now `Error::Search` instead of `Error::Input`, with the same message; reading
  both together with `read_input_records` and its `inputs()` still avoids this refusal.
