- LOSAT Web and the WebAssembly build of the `losat` command: a `blastp`, `blastx` or `tblastn` search with
  `-word_size` 5 to 7 and a low `-threshold` whose lookup table grows past the memory that WebAssembly can address now
  ends with "BLAST ran out of memory" (exit code 4 for the command) where it crashed before. Reports of searches that
  fit do not change.
