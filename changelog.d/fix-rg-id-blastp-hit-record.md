- Library: where two sequences share an id, the subject id and length of an HSP record are now those
  that the report writes for the hit. They could be another sequence's for BLASTP and PSI-BLAST
  (databases), for BLASTX (databases, and `-subject` with `-parse_deflines`) and for TBLASTN
  (`-subject` with `-parse_deflines`). The written reports do not change.
