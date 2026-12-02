- LOSAT on WASI (the Web build and `wasm32-wasip1` commands): a piped query for BLASTX and RPSTBLASTN
  with `-outfmt 5` and `13` to `16` is accepted again, as NCBI accepts it. A recent change had the
  command copy such a query to a temporary file, which WASI could not make, and refused it with
  "use a regular file"; the copy is now made in the current directory there.
