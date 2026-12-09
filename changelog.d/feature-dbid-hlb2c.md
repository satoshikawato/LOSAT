- blastp and psiblast database searches with prefetch off (`PRE_FETCH_SEQS_LIMIT`) and two or
  more query batches in one call (psiblast's first round, its PHI-BLAST search with `-phi_pattern`
  too, and blastp with `BATCH_SIZE=1`): where a subject's record differs between the batches, the
  tables (outfmt 6, 7 and 10, and custom field lists) now give NCBI BLAST+'s output, the ids,
  titles, lengths and taxids (`staxid`, `staxids`) of each batch's record, instead of refusing, and
  the PHI-BLAST reports (pairwise and tables) of each query's pattern occurrences give the record of
  that query's batch with the identities of its letters; tables with taxonomy name fields
  (`sscinames`, `scomnames`, `sblastnames`, `sskingdoms` and their single forms), outfmt 18, BLAST
  XML, XML2 and JSON (outfmt 5, 13 to 16), the Seq-align formats and the archive (outfmt 8, 9, 11
  and 12) still refuse those subjects (frozen NCBI BLAST+ 2.17.0 rows `db.hlb.ps.o2.q12.6`,
  `db.hlb.ps.o2.q12.c6`, `db.hlb.ps.o2.q12.tx`, `db.hlb.ps.phi.o2.q12.0`, `db.hlb.ps.phi.o2.q12.6`,
  `db.hlb.ps.phi.o2.q12.c6`, `db.hlb.ps.phi.o2.qe12.6`, `db.hlb.bp.o2.b1q21.6` and
  `db.hlb.bp.o2.b1q21.7`) (line DBID hlb).
