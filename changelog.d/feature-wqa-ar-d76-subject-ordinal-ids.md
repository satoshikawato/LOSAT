- The search programs with `-subject` and `-parse_deflines` now read a subject record named
  `gnl|BL_ORD_ID|<n>` as NCBI BLAST+ 2.17.0 does, where LOSAT refused it: it is a sequence of its own (the number
  names no database sequence and no other subject). Named so alone, it is shown by the first word of its title in the
  id's place (`s1` of `>gnl|BL_ORD_ID|7 s1 subject one` in `sseqid`, `sacc` and `saccver`) with `gnl|BL_ORD_ID|7` kept
  in `sallseqid`, and outfmt 0 shows its title without an id; beside an accession or a local id, that id is shown,
  and beside a GI, `sseqid` shows `gi|5|s1` and `sallseqid` `gi|5|gnl|BL_ORD_ID|7`, and `sacc`, `saccver` and outfmt 0
  are as alone. With `-db`, a query so named is still refused.
