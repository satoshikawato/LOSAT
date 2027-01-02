- Rust library and pylosat: `rpstblastn` runs in your process (`losat::api::Program::Rpstblastn`,
  `pylosat.Search("rpstblastn")`), with nucleotide queries against a profile database such as CDD, the command
  line's options and output bytes, also in a session (`open_session`).
- Where an `.aux`, `.loo` or `.rps` file of the profile database changes during a long `rpstblastn` run, the parts
  that the later windows of queries use are checked again: a damaged part is an error, where some damage went unseen
  before.
