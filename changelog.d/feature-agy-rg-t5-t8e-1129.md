- The search programs write their report to standard output at the points where NCBI BLAST+ 2.17.0 writes it, in
  every format. In a `-out` file, outfmt 5, 8, 9, 11, 12, 15, 16 and 17, outfmt 6 and 7 with their default fields,
  and the side files of outfmt 13 and 14 are written in NCBI's write calls (blast_formatter's outfmt 5, 8, 9, 11, 12,
  15 and 16 and side files too); the writes around LOSAT's own program and version words differ from NCBI's by the
  length of those words. The other formats write the same bytes to a `-out` file, in write calls that can differ in
  size. On a non-blocking standard output pipe whose reader falls behind, a run now leaves NCBI's bytes on the
  pipe and ends with NCBI's exit status and message; it could leave other bytes, and in some runs end with exit
  status 6 where NCBI aborts, the opposite, or 0 where NCBI fails. Outfmt 8, 9, 11, 12, 15 and 16 also write the
  failed part of a Seq-annot or report again at its close, as NCBI does, and post `Cannot close serializing output
  stream` only where that write fails too. When the reader of a pipe closes it while the run goes on (`| head`), the
  run meets the closed pipe at the first of NCBI's writes after the close; a short report could reach the pipe whole
  in one write before and end with status 0.
- A query's large outfmt 8, 9 or 12 document (search programs and blast_formatter) is now handed to the output as it
  is written instead of being held whole: in a tblastx run whose one query writes 238 MB of outfmt 8 or 547 MB of
  outfmt 12, the peak memory falls from 322 MiB to 112 MiB (35 %) and from 615 MiB to 115 MiB (19 %); blast_formatter
  writing the same reports falls from 972 MiB to 520 MiB (53 %) and from 1,040 MiB to 519 MiB (50 %).
- With `-export_search_strategy`, a report that cannot be written (standard output or `-out` on a full device) leaves
  the strategy file as NCBI does: empty where NCBI's first write of the report fails before its first request, and
  without the requests of the batches after the batch whose report failed.
