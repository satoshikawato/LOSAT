- The search programs with `-subject` and `-parse_deflines` now read a subject record named
  `gnl|BL_ORD_ID|<n>` as NCBI BLAST+ 2.17.0 does, where LOSAT refused it: it is a sequence of its own (the number
  names no database sequence and no other subject), shown by the first word of its title (`s1` of
  `>gnl|BL_ORD_ID|7 s1 subject one` in `sseqid`, `sacc`, `saccver` and the outfmt 0 description) with
  `gnl|BL_ORD_ID|7` kept in `sallseqid`; beside another Seq-id (`gb|AB000001.1|`) that Seq-id is shown. A query so
  named is still refused.
