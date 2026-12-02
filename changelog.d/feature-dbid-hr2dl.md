- Pairwise `-db` reports (outfmt 0 to 4; blastn, blastp, blastx, tblastn, tblastx and psiblast) no
  longer refuse a run where the sequence that NCBI's lookup of a Seq-align id gives is not itself a
  hit. NCBI BLAST+ 2.17.0 writes the description line of such a subject from the title of the line
  that loaded that sequence (a second lookup by the display id finds it); LOSAT looked for that
  line among the reported subjects only, did not know it, and stopped with "database sequence 2 has
  the Seq-align id ... for which NCBI BLAST+ 2.17.0 writes the record of database sequence 0". The
  walk now reads the lines of such a sequence from the database and writes the description line
  NCBI writes.
- BLASTP and psiblast query-anchored reports (outfmt 1 to 4) now write, for a subject whose Seq-align
  id NCBI's lookup answers with another database sequence that holds the same id, that sequence's
  letters, as NCBI BLAST+ 2.17.0 does. LOSAT wrote the subject's own letters there when that other
  sequence was itself a hit, without an error.
- With `-parse_deflines`, a query whose id is the id that a subject's description line shows (the
  id of the line of the other sequence that NCBI's lookup gives) is now refused in every program,
  with the error that LOSAT already gives where a subject's own id is a query's ("database
  sequence N has the display id ... NCBI BLAST+ shows that query's title in its description line
  (outfmt 0 to 4)"): NCBI writes the query's title on that subject's line. BLASTP and psiblast
  wrote the other sequence's title there without an error when that sequence was a hit. A query
  whose id is only the subject's own id, which that description line does not show, is no longer
  refused by BLASTP and psiblast: LOSAT writes NCBI's report. The row of such ids in the database
  search product decision (PD-LOSAT-DATABASE-SEARCH) now names the id of that other sequence's line.
- BLASTP and BLASTX reports of a `-db_soft_mask` or `-db_hard_mask` search now show a subject's
  stored masks in lower case where NCBI's lookup of its Seq-align id gives another database
  sequence that holds the same id (outfmt 0, 1 and 3, `-html`), as NCBI BLAST+ 2.17.0 does: NCBI
  keeps the masks under the subject's own first Seq-id. LOSAT read them under the first id of the
  other sequence's record and wrote those rows in upper case without an error, including where
  that other sequence is itself a hit of the report (which LOSAT answered before line DBID hr2dl).
- BLASTN query-anchored reports (outfmt 1 to 4) of a minus-strand alignment with such a subject,
  whose other sequence is shorter than the alignment's range, now write gaps for each segment of
  the subject's row that reaches past that sequence's end, as NCBI BLAST+ 2.17.0 and LOSAT's
  outfmt 0 do. LOSAT wrote letters there without an error.
  The tabular `qseq` and `sseq` follow the same rule; an HSP of length 0 still shows no letters.
- BLASTN reports of a `-db_soft_mask` or `-db_hard_mask` search over several databases whose
  sequences share a first Seq-id (`-db "a b"`) now show, on every row of those sequences, the masks
  of the later of them in the query's hit list (outfmt 0 to 4, `-html`), as NCBI BLAST+ 2.17.0 does
  and as LOSAT's BLASTP and BLASTX already did: NCBI keeps a query's subject masks in one table by
  Seq-id. LOSAT's BLASTN showed each sequence's own masks there without an error.
