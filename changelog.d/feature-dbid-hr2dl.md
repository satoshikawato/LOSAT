- Pairwise `-db` reports (outfmt 0 to 4; blastn, blastp, blastx, tblastn, tblastx and psiblast) no
  longer refuse a run where the sequence that NCBI's lookup of a Seq-align id gives is not itself a
  hit. NCBI BLAST+ 2.17.0 writes the description line of such a subject from the title of the line
  that loaded that sequence (a second lookup by the display id finds it); LOSAT looked for that
  line among the reported subjects only, did not know it, and stopped with "database sequence 2 has
  the Seq-align id ... for which NCBI BLAST+ 2.17.0 writes the record of database sequence 0". The
  walk now reads the lines of such a sequence from the database and writes the description line
  NCBI writes.
