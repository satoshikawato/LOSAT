- `tblastn`: when searching a list of databases (`-db "a b c"`) that holds a version 5 database
  without an accession table, where prefetching a query batch's reported sequences stops while
  looking up a sequence ID in that list, and a later query batch that NCBI never searches (as with
  `BATCH_SIZE` or a long query file) holds a sequence title whose reading there LOSAT does not
  support (a byte outside the printable range `' '` to `'~'`, a UTF8String title, a title NCBI's
  reader cannot read, or a Seq-id with such a byte), LOSAT now writes what NCBI BLAST+ 2.17.0
  writes (the reports of the earlier batches, the error messages for the titles the stopping batch
  reads, and the error in LOSAT's words, `LOSAT database error: DB contains no accession info.`)
  and exits with status 2. Before, it either stopped with an error of its own (exit status 1) and
  wrote nothing, or exited with status 2 after also writing that later batch's title error messages
  (below). Where the stopping batch itself, or a batch the run reaches before the stop, holds a
  read that LOSAT refuses (such as the order of the UTF8String warning among the batch's error
  messages, a Seq-id with a byte outside `' '` to `'~'`, or the prefetch's error messages in a list
  of databases with parsed sequence IDs), LOSAT still stops with its own error. Where NCBI's run
  ended at an earlier batch with prefetch on, LOSAT previously wrote, before the database error,
  the title error messages of a later batch that NCBI never searches; it no longer does. With
  prefetch off (`PRE_FETCH_SEQS_LIMIT=0`), where the lookup fails in the report instead (ending the
  run with exit status 2 before later queries in a table that reads the sequence's length such as
  `-outfmt "6 qseqid slen"`, or ending that query's report at that hit and continuing to the next
  query in `-outfmt 15` and `16`), LOSAT previously stopped with its own error for some titles of
  sequences that NCBI's run never reads in a report, and now writes what NCBI writes there too: in
  such a table, unsupported titles of sequences that only later query batches show, and titles with
  a byte outside `' '` to `'~'` of sequences that only later queries of the same batch or hits
  after that point show; in `-outfmt 15` and `16`, titles with such a byte of sequences that only
  hits after that point show (later queries and later batches still load their own sequences).
  LOSAT still stops with its own error for a title with such a byte of a sequence shown only by a
  later query of the same batch or by hits after that point in a search restricted by a taxid or
  sequence ID list (or an alias database's ID list or mask), and where the query batch whose report
  fails holds a Seq-id with such a byte, or holds both a title with such a byte and a read that
  posts NCBI's warning about a UTF8String title. In `-outfmt 0` with prefetch off, where the lookup
  fails in the report and ends the run with exit status 2, LOSAT previously stopped with its own
  error for a title that NCBI makes from the taxonomy IDs of another copy of the sequence when only
  a report after the run's end shows it; it now writes what NCBI writes there too.
