- A database sequence whose Seq-align id is a `pdb|` id with a blank chain (`pdb|1ABC| `) that follows
  a sequence with a chain of the same entry (`pdb|1ABC|AB`) in the database: `blastp`, `psiblast`,
  `deltablast`, `blastx`, `tblastn`, `tblastx` and `blastn` with `-db` now stop
  with a message (exit 1) in the reports that read its sequence (such as outfmt 0, 5 and 6), where they wrote a report that differs from NCBI BLAST+ 2.17.0 with exit 0.
  NCBI BLAST+'s lookup of that id gives the other sequence first, and its scope has no Bioseq for it.
  The organism report (outfmt 18), which does not read the sequence, is written as NCBI writes it
  (8 new frozen rows `db.kb12i.*.f18`; 12 rejection rows with the new message) (line RG-KB, item 12i).
