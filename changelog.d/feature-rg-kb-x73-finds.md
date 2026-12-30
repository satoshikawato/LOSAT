- `blastx`, `rpstblastn` and `tblastn` with `-parse_deflines` now write NCBI BLAST+ 2.17.0's report
  where a query has the id of a reported database sequence and NCBI cannot look that id up in the
  database (such as `gnl|PIG|x001`): NCBI takes the query's own record and never makes the lookup.
  LOSAT refused the pairwise and query-anchored formats (`-outfmt 0` to `4`) for such a run. The
  tables and other formats of `rpstblastn` for such a query are still refused.
  Where another query batch reports the same sequence without having its id (`BATCH_SIZE=1`), LOSAT
  now writes that batch's report up to the place where NCBI stops, and ends with NCBI's error and
  exit status 255. `blastp`, `psiblast`, `deltablast`, `blastn` and `tblastx` already did this.
  Where the run ends in this way at another sequence, before a later query batch that also reports
  the first one, `tblastn` and `blastp` refused the whole run; they now write NCBI's report up to
  that end.
- `tblastn` and `blastp` with `-parse_deflines`, several query batches (`BATCH_SIZE=1`) and
  `PRE_FETCH_SEQS_LIMIT=0`: where one batch has the id of a reported database sequence, another
  batch reports the sequence too, and NCBI finds the id in the database but cannot build that
  sequence's record from it (a PDB id of some version 4 databases), NCBI writes the whole of a table
  that shows no field of the sequence but its length (`-outfmt "6 qseqid slen"`). `tblastn` refused
  that run and `blastp` could; both now write it.
- `blastx`, `rpstblastn` and `tblastn` no longer refuse a reported database sequence that has a tax
  id and the id of a query because the taxonomy database (`taxdb.bti`, `taxdb.btd`) is damaged: NCBI
  takes the query's record and reads no taxonomy for it, as `blastp`, `blastn` and `tblastx` already
  did. The same holds where the sequence's description line has a field of the ASN.1 type
  `UTF8String`.
- `blastx` with `-parse_deflines` now writes NCBI's report where a query has the id of a database
  sequence that also carries a reported sequence's id as a second entry (`-outfmt 0`, `18`, and tables
  such as `-outfmt "6 qseqid sseqid stitle"`). LOSAT refused it. The table with the default fields is
  still refused, and so is a run whose later query batch has that id (`BATCH_SIZE=1`).
- `blastx` and `rpstblastn` with `-query_loc`, without `-parse_deflines`: where the range starts past
  the end of a query and leaves that query out, and the database (made with `-parse_seqids`) has a
  sequence whose id is the one that BLAST+ gives to a query of the file (`Query_2` for the second),
  LOSAT 0.2.0 could write a wrong report with exit status 0. NCBI takes the query for the sequence
  and writes the query's record, or stops with an error; LOSAT 0.2.0 wrote the sequence's own title,
  length or tax id. This was so in the tables (`-outfmt 6`, `7`, `10`), the JSON and XML2 formats
  (`13` to `16`) and the organism report (`18`), and, where the id is that of the query left out,
  also in the pairwise and query-anchored formats (`0` to `4`) and in BLAST XML (`5`). LOSAT now
  refuses such a run with a message that names the sequence, as it does without `-query_loc`.
- `blastx` and `rpstblastn` with `-parse_deflines` now write NCBI's report where two hits that NCBI
  shows as one (such as `gb|X|` and `gb|X.1|`) are a sequence with the id of a query and another
  sequence of the database (`-outfmt 0` to `4`; in `blastx` also tables with `qcovs`). LOSAT refused
  such a hit. Where the sequences follow each other before any `-sorthits` or `-sorthsps`, it still
  refuses a hit of two different sequences besides those with the id of a query, and in `-outfmt 0`
  to `4` a hit with a sequence whose id cannot be looked up in the database.
