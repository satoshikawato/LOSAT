- Rust library and pylosat: `rpstblastn` runs in your process (`losat::api::Program::Rpstblastn`,
  `pylosat.Search("rpstblastn")`), with nucleotide queries against a profile database such as CDD, the command
  line's options and output bytes, also in a session (`open_session`).
- `rpstblastn` with `-outfmt` 5 or 13 to 16: where a subject cannot be read, so that its hit is written without
  the alignment, the number of identities is now that of NCBI BLAST+, which leaves out the masked letters of the
  query (`-seg yes`, `-lcase_masking`).
- Where an `.aux`, `.loo` or `.rps` file of the profile database changes during a long `rpstblastn` run, the parts
  that the later windows of queries use are checked again: a damaged part is an error, where some damage went unseen
  before.
