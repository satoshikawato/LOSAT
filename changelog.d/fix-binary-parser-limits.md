- blastdbcmd, blastdbcheck and the search programs keep one copy of a database title for all of
  its `Bad char` error messages (803.7, one for each byte of the title outside ' ' to '~'), where
  they kept a copy for each message, and make each message's text when they write it: a long
  title with many such bytes no longer needs memory for every message's text at once. Every
  message is written, as NCBI BLAST+ writes it.
