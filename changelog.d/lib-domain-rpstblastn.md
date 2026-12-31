- Rust library and pylosat: `rpstblastn` runs in your process (`losat::api::Program::Rpstblastn`,
  `pylosat.Search("rpstblastn")`), with nucleotide queries against a profile database such as CDD, the command
  line's options and output bytes, also in a session (`open_session`).
- `rpstblastn` with `-outfmt` 5 or 13 to 16: where a subject cannot be read, so that its hit is written without
  the alignment, the number of identities is now that of NCBI BLAST+, which leaves out the masked letters of the
  query (`-seg yes`, `-lcase_masking`).
- `rpstblastn` checks an `.aux`, `.loo` or `.rps` file of the profile database whole again when it changes during a
  run: a damaged file is an error, where some damage went unseen before.
