- Rust library and pylosat: `rpsblast` runs in your process (`losat::api::Program::Rpsblast`,
  `pylosat.Search("rpsblast")`), against a profile database such as CDD, with the command line's options and
  output bytes, also in a session (`open_session`). In Rust, `Program::ALL` is now a slice
  (`&'static [Program]`), so that a new program no longer changes its type.
- `rpsblast` with a masked query (`-seg`, `-lcase_masking`) and `deltablast -show_domain_hits` with
  `-lcase_masking`: two rare counts of identities are now those of NCBI BLAST+, which leave out the masked
  letters: `num_ident` of deltablast's domain hits in `-outfmt 8`, `9` and `12`, and the identities that
  rpsblast's XML and JSON (`-outfmt 5` and `13` to `16`) give for a hit whose sequence the report cannot find
  by its id.
