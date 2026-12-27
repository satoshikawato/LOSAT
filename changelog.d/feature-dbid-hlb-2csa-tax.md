- blastp and psiblast (`-phi_pattern` too) with prefetch off (`PRE_FETCH_SEQS_LIMIT`) and two or
  more query batches, where some batches write another database sequence's record for a subject: the
  taxonomy-name fields (`sscinames`, `scomnames`, `sblastnames`, `sskingdoms` and their singular
  forms, in outfmt 6, 7 and 10) and the organism report (outfmt 18, with `-html` too) now show, in
  each batch, the organism of the record that batch writes, instead of refusing the run (frozen NCBI
  BLAST+ 2.17.0 rows `db.hlb.ps.o2t.*`, `db.hlb.ps.o2tr.q12.nm`, `db.hlb.ps.phi.o2t.*` and
  `db.hlb.bp.o2t.*`). With the default prefetch too, the same reports of blastp (two or more query
  batches) and psiblast now write a sequence that is `Unknown` in one batch and written with a
  record in a later one; before, LOSAT refused the taxonomy-name fields there and could write a
  wrong organism report without a message (rows `db.hlb.bp.pv6*` and `db.hlb.ps.pv6*`).
