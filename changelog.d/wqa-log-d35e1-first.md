- `tblastn` now writes its prolog before it reads its queries, as NCBI BLAST+ does: a search that
  ends at its prolog (a failed write such as `-out /dev/full`, or the error of a malformed
  `./.ncbirc` under `-html`) no longer reads its whole query input first, so a query on standard
  input is left unread. The same holds with `BATCH_SIZE=0`. A search that goes on gives the same
  output.
- `tblastx` with a matrix that LOSAT refuses (an `IDENTITY` matrix without its statistics, or a
  `BLASTMAT` matrix file) and a first batch without a query or without letters (blank lines on a
  pipe, every record cut by `-query_loc`, or records without residues) now ends as NCBI BLAST+
  does, with NCBI's error and exit status 3, not with the refusal. With a query that has letters the
  refusal is as before (exit status 1), after the batch's messages, the start of an XML2 or JSON
  report and the search strategy file, which are written as NCBI writes them. This holds on the
  command line and in the library, which LOSAT Web runs.
