- blastdbcmd, blastdbcheck and the search programs keep one copy of a database title for all of
  its `Bad char` error messages (803.7, one for each byte of the title outside ' ' to '~'), where
  they kept a copy for each message, and make each message's text when they write it: a long
  title with many such bytes no longer needs memory for every message's text at once. Every
  message is written, as NCBI BLAST+ writes it.
- The searches' taxid options (`-taxids`, `-taxidlist` and their negative forms) and blastdbcmd
  read a taxonomy4blast.sqlite3 in which a long record goes on to a page past the page count in
  the file's header, or past the end of the file, as NCBI BLAST+ reads it. LOSAT took such a file
  as damaged: it warned that the option needs more data files and went on without the taxonomy,
  or it stopped with an error.
