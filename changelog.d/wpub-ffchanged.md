- LOSAT Web: a FASTA file that changed on the disk between choosing it and the first "Run LOSAT" with it
  is not searched as if it were the file that the page read. Firefox reads such a file as it is now, cut at
  its old size: an edit that kept the names and lengths of the records was searched without a word, and
  other edits ended the run with a message about the record table. That search now stops in each browser
  with one sentence: "The file q.fa was changed, moved or deleted after it was chosen. Choose it again."
- LOSAT Web: a changed list file of a database search (`-seqidlist`, `-taxidlist` and their like), PSSM,
  alignment or PHI pattern file (`-phi_pattern`) is read whole as it is when its search starts, or the
  search stops with the same sentence where the browser refuses to read it. Firefox cut a longer list at
  its old size, so that IDs at its end were left out without a word.
