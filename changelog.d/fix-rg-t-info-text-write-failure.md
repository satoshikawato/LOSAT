- Every program's, but `cleanup-blastdb-volumes.py`'s (it ends as NCBI's script does, with exit status 120), `-version`, `-help`, `-h` and `-xmlhelp` (and their full forms), and `losat --help` and
  `losat --version`, now end with an error (`BLAST failed to write output`, exit status 6) when their text
  cannot be written, for example on a full disk or into a pipe whose reader has gone, as the search programs
  do; before, they ended with exit status 0. The library's tool calls (`losat::api::run_makeblastdb` and the
  others) return that error in the same case, where they returned success.
