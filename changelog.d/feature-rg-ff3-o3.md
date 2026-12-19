- Search programs with `-outfmt 11` and `-seqidlist` or `-negative_seqidlist`: a list token made
  only of form feeds or vertical tabs (a line that looks blank) no longer adds its
  `WARNING:  <token> is not a valid seqid string.` line to the BLAST archive, which BLAST+ writes to
  standard error only; standard error is unchanged. A post of several lines, such as the error of
  a taxonomy file read that fails during `-taxidlist`, is now one message of the archive, as in
  BLAST+, instead of one message per line.
