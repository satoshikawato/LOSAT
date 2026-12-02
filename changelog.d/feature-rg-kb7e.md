- `blastx` with `-outfmt 5`, `13`, `14`, `15` or `16` now accepts a query that is not a regular
  file (`-query -` from a pipe, `-query /dev/stdin`, a named pipe, `<(...)`) and writes what NCBI
  BLAST+ 2.17.0 writes for it, where it stopped with `unsupported BLASTX query input for -outfmt N:
  use a regular file`. The query is copied into an unnamed temporary file before the search, as
  `rpstblastn` already did; a regular file is read in place, as before.
- `rpstblastn` with `-outfmt 5`, `15` or `16` and an empty pipe as the query (`: | rpstblastn ... -query -`)
  now writes the empty document that NCBI BLAST+ 2.17.0 writes (1, 24 and 288 bytes) with exit status 0,
  where it wrote nothing and `Query is Empty!`.
