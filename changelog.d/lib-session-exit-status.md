- Library API and pylosat: an error tells the exit status with which the `losat` command ends for the
  same failure, `losat::api::Error::exit_status()` and the attribute `exit_status` of every pylosat
  exception: NCBI BLAST+'s for a failure that NCBI BLAST+ reports, 1 for LOSAT's own refusals. The
  kind of an error did not tell it (`Error::Argv` is 1 for an unknown option and 255 for an
  `-outfmt` value out of range), so a program that replaced a call of the command could not act on
  it. The message of an `Error` is now an `ErrorMessage` in place of a `Vec<u8>`: it reads as
  `[u8]`, is made from text or bytes with `into()`, and `Vec::from` takes the bytes, so code that
  matches the kinds, calls `message()` or makes an error from text with `into()` compiles as before;
  code that makes an `Error` from a `Vec<u8>`, or takes the `Vec<u8>` out of one, adds `.into()`.
