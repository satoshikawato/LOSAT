- psiblast `-phi_pattern` searches of `-subject` records read with `-parse_deflines`, with prefetch
  off (`PRE_FETCH_SEQS_LIMIT`), where a query has two or more pattern occurrences and one subject's
  Seq-id finds another subject's record (as `pir|ABCD|` finds `pir||ABCD`): the reports now read the
  subjects' records in NCBI BLAST+'s order (the tables by pattern occurrence, the first occurrence
  first; the pairwise reports the description lines of every occurrence before the alignments, also
  with `-num_descriptions` below `-num_alignments`, and no record where the first occurrence finds
  nothing), so they show the records NCBI BLAST+ shows where each subject shows its own record, and
  refuse those subjects by name where NCBI BLAST+ shows the other subject's record in a subject's
  place; before, LOSAT could write the subject's own record there (another length and identity, exit
  status 0) or refuse where NCBI BLAST+ answers. The same holds for `-outfmt 11`, which PHI-BLAST
  writes as its outfmt 0 report, with the prefetch unset or `PRE_FETCH_SEQS_LIMIT` below 2147483647,
  where NCBI BLAST+ reads the records one by one for it (before, LOSAT wrote the subject's own
  record there). Tables whose only field that reads the subject is `nident` (0 in PHI-BLAST) no
  longer refuse those subjects (frozen NCBI BLAST+ 2.17.0 rows `db.hlb.ps.phi.sp.yx.6`,
  `db.hlb.ps.phi.sp.yx.0`, `db.hlb.ps.phi.sp.yx.11pfu`, `db.hlb.ps.phi.sp.xy.ni6`,
  `db.hlb.ps.phi.sp.yx.ni6`, `db.hlb.ps.phi.sp.nd_yx.0.d1a3` and `db.hlb.ps.phi.sp.ne_xy.0`; refusal
  rows `db.hlb.ps.phi.sp.xy.6`, `db.hlb.ps.phi.sp.xy.0`, `db.hlb.ps.phi.sp.xy.11`,
  `db.hlb.ps.phi.sp.xy.11pfu` and `db.hlb.ps.phi.sp.nd_xy.0.d1a3`) (line DBID-HLB).
