- Rust library and pylosat: `rpsblast` runs in your process (`losat::api::Program::Rpsblast`,
  `pylosat.Search("rpsblast")`), against a profile database such as CDD, with the command line's options and
  output bytes. In Rust, `Program::ALL` is now a slice (`&'static [Program]`), so that a new program no longer
  changes its type.
