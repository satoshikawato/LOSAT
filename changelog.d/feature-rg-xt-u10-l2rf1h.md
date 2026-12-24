- `tblastn`: when searching a list of databases (`-db "a b c"`) that holds a version 5 database
  without an accession table, where prefetching a query batch's reported sequences stops while
  looking up a sequence ID in that list, and a later query batch that NCBI never searches (as with
  `BATCH_SIZE` or a long query file) holds a sequence title LOSAT does not support (a byte outside
  the printable range `' '` to `'~'`, a UTF8String title, a title NCBI's reader cannot read, or a
  Seq-id with such a byte), LOSAT now writes what NCBI BLAST+ 2.17.0 writes (the reports of the
  earlier batches, the error messages for the titles the stopping batch reads, and the error in
  LOSAT's words, `LOSAT database error: DB contains no accession info.`) and exits with status 2;
  before, it stopped with an error of its own (exit status 1) and wrote nothing. Where the
  stopping batch itself, or a batch the run reaches before the stop, holds what LOSAT does not
  support, LOSAT still stops with its own error. Where NCBI's run ended at an earlier batch with
  prefetch on, LOSAT previously wrote, before the database error, the title error messages of a
  later batch that NCBI never searches; it no longer does. With prefetch off
  (`PRE_FETCH_SEQS_LIMIT=0`), where the lookup fails in the report instead (ending the run with
  exit status 2 before later queries in a table that reads the sequence's length such as
  `-outfmt "6 qseqid slen"`, or ending that query's report at that hit and continuing to the next
  query in `-outfmt 15` and `16`), LOSAT previously stopped with its own error for unsupported
  titles of sequences that only later queries, later batches, or hits after that point show; it
  now writes what NCBI writes there too, except in a search restricted by a taxid or sequence ID
  list (or an alias database's ID list or mask), where LOSAT still stops with its own error for
  such a title of a sequence shown only by a later query of the same query batch or by hits after
  the point where the report ends. In `-outfmt 0` with prefetch off, where the lookup fails in the
  report and ends the run with exit status 2, LOSAT previously stopped with its own error for a
  title that NCBI makes from the taxonomy IDs of another copy of the sequence when only a report
  after the run's end shows it; it now writes what NCBI writes there too.
