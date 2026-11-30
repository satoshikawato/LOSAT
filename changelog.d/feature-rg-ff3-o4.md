- Alias databases (`.pal`, `.nal`) whose `SEQIDLIST` file holds a token made only of form feeds or
  vertical tabs (a line that looks blank) are no longer refused: every program that opens such a
  database drops the token and uses the list's other ids, writing BLAST+'s
  `WARNING:  <token> is not a valid seqid string.` line to standard error at the same places and as
  many times as BLAST+ 2.17.0 does, for version 4 and version 5 databases.
