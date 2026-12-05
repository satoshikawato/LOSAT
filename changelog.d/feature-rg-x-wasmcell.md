- `blastp`, `blastx` and `tblastn` with a large `-word_size` and a low `-threshold`: when the lookup table of the query
  words grows past what the machine can hold (in the Web version, past about 107 million overflow cells of the
  compressed table), the search now ends with "BLAST ran out of memory" and exit code 4, as other searches that run out
  of memory do, instead of a Rust "capacity overflow" panic. Reports of searches that fit do not change.
