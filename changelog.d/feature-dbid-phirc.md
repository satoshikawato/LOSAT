- psiblast `-phi_pattern` (PHI-BLAST) with `-db`, where another database sequence holds a reported subject's Seq-id
  and NCBI BLAST+ shows that sequence's letters for the subject: the percent identity, mismatches and identities of
  the tabular reports (`-outfmt 6`, `7` and `10`, default or custom fields) were counted on the subject's own letters
  while the rows showed the other sequence's. They are now counted on the letters shown, as NCBI BLAST+ counts them.
  For example, NCBI BLAST+'s `3.333` percent identity and `58` mismatches, where LOSAT wrote `98.333` and `1`.
- psiblast `-phi_pattern` with `-outfmt "6 ... nident"` where no other field reads the alignment (such as
  `6 qseqid sseqid nident`): NCBI BLAST+'s PHI-BLAST counts no identities in its alignments and prints `0`; LOSAT
  printed the count of identical letters. LOSAT now prints `0` too.
  Such a table is no longer refused where a database sequence has the id that NCBI BLAST+ gives a query read without
  `-parse_deflines` (such as `lcl|Query_1`).
