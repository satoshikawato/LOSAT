- BLASTN: searches with `-task blastn` on several threads against a database of long sequences, or of contigs of about
  20,000 letters and more, are faster: LOSAT no longer searches most of these sequences a second time to give the hits
  of one thread. Searches against shorter contigs take the same time as before. The reports do not change.
