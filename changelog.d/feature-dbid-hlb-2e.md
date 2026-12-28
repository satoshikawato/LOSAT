- tblastn database searches with two or more query batches in one call (`BATCH_SIZE`) where a
  subject's record differs between the batches: with prefetch off (`PRE_FETCH_SEQS_LIMIT`), and also
  with the default prefetch where a sequence is `Unknown` in one query batch and written as itself in
  a later one. The pairwise report (outfmt 0) and the tables (outfmt 6, 7 and 10, and custom field
  lists without taxonomy fields) now give NCBI BLAST+'s output, the ids, titles, lengths, letters and
  identities of each batch's record, instead of refusing (where NCBI BLAST+ stops at an `Unknown` row
  of the default fields, LOSAT stops after NCBI's rows); the Seq-align formats and the archive
  (outfmt 8, 9, 11 and 12) read no subject record and give NCBI BLAST+'s output as before; outfmt 1 to
  4, XML2 and JSON (outfmt 13 to 16), outfmt 18 and tables with taxonomy fields still refuse those
  subjects (frozen NCBI BLAST+ 2.17.0 rows `db.hlb.tn.o2.q12.0`, `db.hlb.tn.o2.q21.0`,
  `db.hlb.tn.o2.q12.6`, `db.hlb.tn.o2.q12.7`, `db.hlb.tn.o2.q12.10`, `db.hlb.tn.o2.q12.c6`,
  `db.hlb.tn.o2.q21.6`, `db.hlb.tn.o2.q12.p0.6`, `db.hlb.tn.o3.q21.0`, `db.hlb.tn.nv6.bib.*` and
  `db.hlb.tn.nv6m.bdb.*`; guard rows
  `db.hlb.tn.o2.q12.8`, `db.hlb.tn.o2.q12.9`, `db.hlb.tn.o2.q12.11` and `db.hlb.tn.o2.q12.12`)
  (line DBID hlb).
- tblastn library and LOSAT Web calls of outfmt 5 beside a table (outfmt 6, 7, 10 or 20) or outfmt 18
  over two or more query batches: where the run's scope of outfmt 5 and the batch's scope of the
  other format give a subject different records, each format now ends as its own run does: with its
  run's output, or with the refusal of outfmt 18, outfmt 20 and tables with taxonomy fields, whose
  own runs LOSAT refuses there (the library call then fails; in LOSAT Web that format alone does,
  unless it is the command's own format).
  Before, the other format could be written with the record of outfmt 5's scope without a message.
  Command lines, which have one output format, are not affected (line DBID hlb).
