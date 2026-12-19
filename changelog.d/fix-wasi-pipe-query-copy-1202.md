- The WASI command (`losat.wasm`) now also accepts a piped query (`-query -` when standard input is a
  pipe) for `blastx` and `rpstblastn` with `-outfmt 5`, `13`, `14`, `15` or `16` and writes what
  NCBI BLAST+ 2.17.0 writes for it, as the native programs do, where it stopped with `unsupported
  BLASTX query input for -outfmt N: use a regular file` (`RPSTBLASTN` for that program). It has no
  temporary directory, so it copies such a query into its working directory.
