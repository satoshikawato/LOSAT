- LOSAT Web: a FASTA file that changed on the disk after it was chosen, a `.gz` too, is never searched as if it
  were the file that the page read. Firefox reads such a file as it is now, cut at its old size: an edit that
  kept the names and lengths of the records was searched without a word, and so were records appended to a
  file of which some records were left out. A second "Run LOSAT" after an edit, or after a `.gz` was replaced,
  searched the old text in each browser, and "Make database" left out appended sequences in Firefox. The file
  is now read again beside each search and "Make database": a change stops the press where it lies in the
  first block that the run uses or the browser refuses to read the file, and otherwise the run fails and keeps
  no outputs, each with one sentence: "The file q.fa was changed, moved or deleted after it was chosen. Remove
  it and choose it again." A FASTA file found changed stays refused until it is chosen again, in every
  browser, also when the edit is undone. Of a FASTA file too large to search, which only "Make database"
  takes, each press checks the length: Firefox makes no database of it once it is longer than when it was
  chosen.
- LOSAT Web: a list file of a database search (`-seqidlist`, `-taxidlist` and their like), PSSM or alignment
  file is read whole as it is at "Run LOSAT", also when the search waits for another one, or the search
  stops with "Choose it again." where the browser refuses to read the changed file. Firefox cut a longer list
  at its old size, so that IDs at its end were left out without a word.
- LOSAT Web: where the browser cannot read a whole FASTA file at once, the message gives the file's size and
  the browser's reason.
