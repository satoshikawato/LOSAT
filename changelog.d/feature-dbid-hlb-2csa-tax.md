- blastp and psiblast library calls of several output formats with prefetch off
  (`PRE_FETCH_SEQS_LIMIT`) and two or more query batches: the Seq-align formats and the archive
  (outfmt 8, 9, 11 and 12) beside a report that writes another database sequence's record for a
  subject in some batches now write the subject's own ids, as their command lines do, instead of
  refusing the call (frozen NCBI BLAST+ 2.17.0 rows `db.hlb.ps.o2.q12.8`, `.9`, `.11`, `.12` and
  `db.hlb.bp.o2.b1q21.8`).
- blastp and psiblast (`-phi_pattern` too) with prefetch off (`PRE_FETCH_SEQS_LIMIT`) and two or
  more query batches, where some batches write another database sequence's record for a subject:
  the taxonomy-name fields (`sscinames`, `scomnames`, `sblastnames`, `sskingdoms` and their
  singular forms, in outfmt 6, 7 and 10) and the organism report (outfmt 18, with `-html` too) now
  show, in each batch, the organism of the record that batch writes, instead of refusing the run
  (frozen NCBI BLAST+ 2.17.0 rows `db.hlb.ps.o2t.*`, `db.hlb.ps.o2tr.q12.nm`,
  `db.hlb.ps.phi.o2t.*` and `db.hlb.bp.o2t.*`).
