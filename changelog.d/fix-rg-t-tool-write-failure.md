- `losat blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `blastdbcheck` (its
  report), `rpsbproc` and `blastdb_aliastool` now end with an error (`BLAST failed to write output`, exit status 6) when their output, a file
  they write or their `-logfile` cannot be written, for example on a full disk, as the search programs do; before,
  they ended with exit status 0. So do `blastdbcmd` (but not yet `-metadata`), `blastdbcheck` and the masking tools when the program
  reading their output stops early (`| head`), and these tools, `blastdbcheck`, `makembindex` and `makeprofiledb` at
  their first message to a `-logfile` or a standard error that is a pipe whose reader has gone (no text where the
  standard error is that pipe). `blastdb_aliastool` ends so too at the text of `-seqid_file_info` and at a list written
  to `-seqid_file_out /dev/stdout` when the standard output is a full device or a pipe whose reader has gone.
  `losat blast_formatter` also ends so when its `-logfile` cannot be written (it ended with exit status 0).
