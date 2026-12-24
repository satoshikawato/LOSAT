- `tblastn`: when searching a list of databases (`-db "a b c"`) that holds a version 5 database
  without an accession table, and prefetching a query batch's reported sequences stops while
  looking up a sequence ID in that list, LOSAT now writes what NCBI BLAST+ 2.17.0 writes (the
  reports of the earlier batches, the error messages for the titles the stopping batch reads, and
  the error in LOSAT's words, `LOSAT database error: DB contains no accession info.`) and exits
  with status 2. Before, if a later query batch that NCBI never searches (as with `BATCH_SIZE` or a
  long query file) held a sequence title LOSAT does not support (a byte outside the printable range
  `' '` to `'~'`, a UTF8String title, a title NCBI's reader cannot read, or a Seq-id with such a
  byte), LOSAT stopped with an error of its own (exit status 1) and wrote nothing. Where NCBI's run
  ended at an earlier batch with prefetch on, LOSAT previously wrote, before the database error,
  the title error messages of a later batch that NCBI never searches; it no longer does. With
  prefetch off (`PRE_FETCH_SEQS_LIMIT=0`), where the lookup fails in the report instead (ending the
  run with exit status 2 before later queries in a table that reads the sequence's length such as
  `-outfmt "6 qseqid slen"`, or ending that query's report at that hit and continuing to the next
  query in `-outfmt 15` and `16`), LOSAT previously stopped with its own error for unsupported
  titles of sequences that only later queries, later batches, or hits after that point show and, in
  `-outfmt 0`, of sequences that only a report after the run's end shows; it now writes what NCBI
  writes there too.
