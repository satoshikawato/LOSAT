- LOSAT Web: a FASTA file, a `.gz` too, that changed on the disk after it was chosen no longer gives results of its old text,
  or of a part of its new text, without a word. The search ends with "The file q.fa was changed, moved or deleted after it was
  chosen. Remove it and choose it again." A second "Run LOSAT" searched the old text in each browser. It now reads the files
  again beside the search, and shows the results once they were found unchanged. So a second search also ends when the
  file was only moved or deleted, or, in Chromium and WebKit, saved again with the same text. Only Firefox searches a file
  again that was put back as it was. Where a file cannot be read again for another reason (a busy disk, no memory), the
  search keeps its results, and they say "The file q.fa could not be checked for changes."
- LOSAT Web: "Edit Search" keeps a file in the form only when the file is still the one that the run searched. For each reading of
  a file it waits at most 15 seconds and the time that a slow disk (50 MB/s) needs. After that the form gets the text that the run
  searched, and says so: "The file q.fa could not be read in time, so the query is now the text that Run 1 searched. To use the
  file, remove that text and choose it again." The same holds for a search strategy file. A list, a PSSM or another file of an
  option is asked for again. Where it is not known in time whether any run searched a query or a subject file, "Edit Search" asks
  before it replaces the file. A wait of more than a moment shows "Reading the files…" under the button, with Cancel, which leaves
  the form as it is. A file or a folder that the form still reads for the first time is waited for without a limit, but only where
  a run can have searched it: about a file more than 64 KiB larger than every input of the runs, "Edit Search" asks at
  once.
- LOSAT Web: "Make database" on the Subject FASTA makes no database of a file that changed on the disk after it was read, also
  while its run waits or reads the file; the run is then a failed one in Results, with the same sentence. In Firefox the
  database was made without the sequences appended since, or of the edited text, without a word. (Sequences appended there after
  the run has read the file go unnoticed; the database is that of the file as it was chosen.) A file over 2.1 GB, which is too
  large to search, is read whole once when it is chosen, and "Make database" waits for the end of that reading. It starts no run
  when the form has another subject, or a program for the other kind of sequence, by then.
- LOSAT Web: a list file of a database search (`-seqidlist`, `-taxidlist` and their like), a PSSM, an alignment or a PHI
  pattern file (`-phi_pattern`) is read whole as it is at "Run LOSAT", also when the search waits for another one, or the
  search stops with "Choose it again." where the browser refuses to read it. Firefox cut a list that had become longer at
  its old size, so that IDs at its end were left out without a word. A search strategy file (`-import_search_strategy`) is
  searched as it was when it was chosen, as the form shows it, and is read again beside the search as a FASTA file is: where it
  is another one on the disk by then, the search ends without results.
- LOSAT Web: while "Run LOSAT" says "Starting…" for more than a moment, as with a file on a network share that does not answer,
  a Cancel stands beside it, and beside "Load settings…" until the form is filled. A settings file on such a share kept that
  button, "Save settings" and "Edit Search" off until a reload. "Load settings" with a subrange waits for a `-conffile` file on
  such a share no longer than "Edit Search" does, and then names the subrange under "Not applied". A search waits only for the
  files that it uses: not for one that was removed from the form, for a database when "FASTA sequences" is chosen, or for a file
  whose option was taken out. Files on such a share, once removed, no longer keep the next ones at "Reading the records…".
- npm package `losat`: a run can be told what the page read of a file (`DirectoryFile.blocks`, made with `blockMark`). `run`,
  `runTool` and `validateTool` then reject with a `RunFileChangedError`, whose `cause` is the browser's error where it gave
  one, when the file has other bytes or cannot be read any more.
