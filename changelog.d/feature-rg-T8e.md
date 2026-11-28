- The search programs write their report to standard output and to `-out` at the points where NCBI BLAST+ 2.17.0
  writes it, each of NCBI's writes as one write. On a non-blocking standard output pipe whose reader falls behind, a
  run now leaves NCBI's bytes on the pipe and ends with NCBI's exit status and message; it could leave other bytes,
  and in some runs end with exit status 6 where NCBI aborts, the opposite, or 0 where NCBI fails. Outfmt 8, 9, 11,
  12, 15 and 16 also write the failed part of a Seq-annot or report again at its close, as NCBI does, and post
  `Cannot close serializing output stream` only where that write fails too. When the reader of a pipe closes it, a
  short report no longer reaches the pipe before the close in one late write: the run fails at the write where
  NCBI's is ended.
