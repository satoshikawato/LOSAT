- LOSAT Web and the WebAssembly build of the `losat` command: a `blastp`, `blastx` or `tblastn` search with
  `-task blastp-fast`, `blastx-fast` or `tblastn-fast`, or with `-word_size` 5 to 7, whose lookup table needs more
  memory than the browser or the WebAssembly runtime can give now ends with "BLAST ran out of memory" where it crashed
  before; LOSAT Web shows that message, and the `losat` command exits with code 4. Reports of searches that fit do not
  change.
