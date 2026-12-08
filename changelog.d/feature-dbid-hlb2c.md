- blastp and psiblast database searches with prefetch off (`PRE_FETCH_SEQS_LIMIT`) and two or
  more query batches in one call (psiblast's first round, blastp with `BATCH_SIZE=1`): where a
  subject's record differs between the batches, the tables (outfmt 6, 7 and 10, and custom field
  lists) now give NCBI BLAST+'s output, the ids, titles, lengths and taxids of each batch's record,
  instead of refusing; tables with taxonomy name fields (`sscinames`, `scomnames`, `sblastnames`,
  `sskingdoms` and their single forms), outfmt 18, BLAST XML, XML2 and JSON (outfmt 5, 13 to 16),
  the Seq-align formats and the archive (outfmt 8, 9, 11 and 12) still refuse those subjects (line
  DBID hlb).
