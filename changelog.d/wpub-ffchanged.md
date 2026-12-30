- LOSAT Web: a FASTA file that changed on the disk after it was chosen, a `.gz` too, is not searched as if it
  were the file that the page read. Firefox reads such a file as it is now, cut at its old size: an edit that
  kept the names and lengths of the records was searched without a word, and other edits ended the run with a
  message about the record table. A second "Run LOSAT" after an edit searched the old text in each browser.
  Each "Run LOSAT" now reads its files again, and stops with one sentence: "The file q.fa was changed, moved
  or deleted after it was chosen. Remove it and choose it again." Where the page has the text of the files
  already, the search runs beside that reading, and gives no results if a file has changed.
- LOSAT Web: "Make database" on the Subject FASTA makes no database of a file that changed on the disk after it
  was chosen, also while its run waits or reads the file, and says the same sentence. In Firefox the
  database was made without the sequences appended since, or of the edited text, without a word.
- LOSAT Web: a changed list file of a database search (`-seqidlist`, `-taxidlist` and their like), PSSM,
  alignment or PHI pattern file (`-phi_pattern`) is read whole as it is at "Run LOSAT", also when the search
  waits for another one, or the search stops with "Choose it again." where the browser refuses to read it.
  Firefox cut a longer list at its old size, so that IDs at its end were left out without a word.
