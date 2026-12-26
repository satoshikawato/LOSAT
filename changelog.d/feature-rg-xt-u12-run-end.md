- `blastp`, `psiblast` and `tblastx`: when `-db` names a list of databases (`-db "a b c"`) that
  holds a version 5 database made without an accession table, and a sequence ID lookup in that list
  fails while prefetching a query batch's reported sequences or, with prefetch off
  (`PRE_FETCH_SEQS_LIMIT=0`), in a report, NCBI BLAST+ 2.17.0 stops the run with exit status 2
  and a database error (in LOSAT's words, `LOSAT database error: DB contains no accession info.`),
  never searching later query batches and never writing reports after the one whose lookup failed.
  Previously, for `blastp` and `psiblast` (and for `tblastx` with prefetch off), LOSAT
  stopped with an error of its own and exit status 1, having written nothing or only the
  first lines of the report, when a sequence that NCBI BLAST+ never reads had a title
  LOSAT does not support (a byte outside the printable range `' '` to `'~'`, a UTF8String title, or
  a sequence ID with such a byte): either a sequence reported only by a later query batch (with
  `BATCH_SIZE` or a long query file), or, with prefetch off where a report's lookup fails and ends
  the run, a sequence shown only by the later reports of the same query batch or by hits after the
  hit whose lookup failed. LOSAT now writes what NCBI BLAST+ writes (the reports before that point,
  then the error) and exits with status 2. Where NCBI BLAST+'s run reaches the batch or the report
  (for example `blastp` and `psiblast` with `-outfmt 8`, `9`, `11` or `12`, which prefetch nothing,
  or the query batch whose own lookup stops the run), LOSAT still stops with its own error for what
  it does not support, as before. In a search restricted by a taxid or sequence ID list (or an
  alias database's ID list or mask), LOSAT still stops with its own error for such a title of a
  sequence shown only by a later query of the same query batch or by hits after the point where the
  report ends; for a later query batch, it writes what NCBI BLAST+ writes.
- `blastp`, `psiblast`, `tblastx`, `blastn`, `blastx` and `tblastn`: in the same database-list
  setting, with prefetch off (`PRE_FETCH_SEQS_LIMIT=0`), where a sequence ID lookup fails and ends
  the run at the first alignment of a report (NCBI BLAST+ writes that report's description lines,
  then the error), LOSAT previously stopped with an error of its own and exit status 1, having
  written nothing or only the first lines of the report, and now writes what NCBI BLAST+ writes and
  exits with status 2 in two cases: in `-outfmt 0` to `4` for `blastp` (also with `BATCH_SIZE=1`),
  `psiblast`, `tblastx`, `blastn` and `blastx`, a title that NCBI BLAST+ makes from the taxonomy
  IDs of another copy of the sequence when only a report after the run's end shows it; and in
  `-outfmt 0` for `blastp`, `blastx`, `blastn`, `tblastx` and `tblastn`, a description line that
  LOSAT refuses (such as one with a description ID longer than 65 bytes) when only a report after
  the run's end describes that sequence. Where NCBI BLAST+'s run reaches the report, LOSAT still
  stops with its own error as before; other searches are unchanged.
