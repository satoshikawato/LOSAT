- `losat blast_formatter`: with `PRE_FETCH_SEQS_LIMIT=0`, or a limit that a query's hits pass, a hit
  that neither `-num_descriptions` nor `-num_alignments` shows no longer stops the pairwise and
  query-anchored reports (`-outfmt 0` to `4`) where LOSAT cannot look its subject up: a subject that
  the database or the `-subject` sequences no longer hold, or a database record that LOSAT does not
  read. NCBI BLAST+ 2.17.0 never looks such a hit up and writes the report of the hits before it;
  LOSAT now gives the same report, also under `-sorthits` and `-sorthsps`.
