- Rust library and pylosat: `deltablast` runs in your process (`losat::api::Program::Deltablast`,
  `pylosat.Search("deltablast")`), against a database or sequences, with the command line's options and output
  bytes, its rounds (`-num_iterations`) and its PSSM files. The database of conserved domains is named by `-rpsdb`,
  as on the command line; a session (`open_session`) keeps it open between its calls.
