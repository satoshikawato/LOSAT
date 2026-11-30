- The search programs write their report to standard output and to `-out` at the points where NCBI BLAST+ 2.17.0
  writes it. On a non-blocking standard output pipe whose reader falls behind, a run now leaves NCBI's bytes on the
  pipe and ends with NCBI's exit status and message; it could leave other bytes, and in some runs end with exit
  status 6 where NCBI aborts, the opposite, or 0 where NCBI fails. Outfmt 8, 9, 11, 12, 15 and 16 in a `-out` file
  (also blast_formatter's 8, 9, 11 and 12) and the side files of outfmt 13 and 14 are written in
  NCBI's write calls. Outfmt 8, 9, 11, 12, 15 and 16 also write the
  failed part of a Seq-annot or report again at its close, as NCBI does, and post `Cannot close serializing output
  stream` only where that write fails too. When the reader of a pipe closes it while the run goes on (`| head`), the
  run meets the closed pipe at the first of NCBI's writes after the close; a short report could reach the pipe whole
  in one write before and end with status 0.
- With `-export_search_strategy`, a report that cannot be written (standard output or `-out` on a full device) leaves
  the strategy file as NCBI does: empty where NCBI's first write of the report fails before its first request, and
  without the requests of the batches after the batch whose report failed.
