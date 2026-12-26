- blastp and psiblast (`-phi_pattern` too) with prefetch off (`PRE_FETCH_SEQS_LIMIT`) and two or
  more query batches, where some batches write another database sequence's record for a subject:
  the taxonomy-name fields (`sscinames`, `scomnames`, `sblastnames`, `sskingdoms` and their
  singular forms, in outfmt 6, 7 and 10) and the organism report (outfmt 18, with `-html` too) now
  show, in each batch, the organism of the record that batch writes, instead of refusing the run
  (frozen NCBI BLAST+ 2.17.0 rows `db.hlb.ps.o2t.*`, `db.hlb.ps.o2tr.q12.nm`,
  `db.hlb.ps.phi.o2t.*` and `db.hlb.bp.o2t.*`).
