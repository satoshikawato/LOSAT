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
- blastp, psiblast and tblastn `-db` searches with `-outfmt 0 -html` now number the links of the
  subject headings (`blast_rank`) as NCBI BLAST+ does. Before, a number could be one too low, without
  a message, in a report that writes a found query's record or another sequence's record for one of
  its subjects (rows `db.hlb.bp.rank.html`, `db.hlb.ps.rank.html` and `db.hlb.tn.rank.html`) (line
  DBID hlb).
- tblastn `-db` searches with `-parse_deflines` no longer load a subject that NCBI BLAST+ finds as one
  of the queries. NCBI BLAST+ does not load it, so another sequence that it shows as `Unknown` stays
  `Unknown`; before, LOSAT wrote that sequence's ids and an alignment, without a message (rows
  `db.hlb.tn.found2.*` and `db.hlb.tn.found3.*`) (line DBID hlb).
