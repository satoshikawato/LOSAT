- A database sequence whose Seq-align id `gnl|BL_ORD_ID|n` names another sequence of the database whose
  header holds only its own ordinal id (such as a sequence of a later volume of an alias):
  `blastp`, `psiblast`, `deltablast`, `blastx`, `tblastn`, `tblastx` and `blastn` with `-db` now write
  that sequence's names, taxids and letters for it, with its own coordinates and scores, as NCBI
  BLAST+ 2.17.0 does, in every format that reads its sequence (such as outfmt 0, 5, 6, 7, 15 and 18),
  where they stopped with a message (exit 1). (5 new frozen rows `db.kb12i.blastp.pordt.*`; 2 rejection
  rows made frozen rows; line RG-KB, item 12i-b.)
