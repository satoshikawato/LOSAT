- Rust library and pylosat: `rpsblast` runs in your process (`losat::api::Program::Rpsblast`,
  `pylosat.Search("rpsblast")`), against a profile database such as CDD, with the command line's options and
  output bytes, also in a session (`open_session`). In Rust, `Program::ALL` is now a slice
  (`&'static [Program]`), so that a new program no longer changes its type.
- `deltablast -show_domain_hits` with `-lcase_masking`: `num_ident` of the domain hits in
  `-outfmt 8`, `9` and `12` is now that of NCBI BLAST+, which leaves out the masked letters.
