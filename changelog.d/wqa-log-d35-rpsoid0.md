- `rpsblast` over a database whose alias file gives a `LENGTH` of 0 and whose index LOSAT cannot
  read at its first sequence now ends an empty query with `Query is Empty!` (exit status 0) and a
  search at `-outfmt 13` or `14` without a file `-out` with the error of the format (exit status
  1), as NCBI BLAST+ does, in place of LOSAT's database error: its search units now read the
  database's statistics where the other searches read them, after these two ends. A search that
  goes on gives the same output.
