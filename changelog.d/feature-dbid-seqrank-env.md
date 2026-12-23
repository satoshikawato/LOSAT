- `SEQ_ID_PREFER_ACCESSION_OVER_GI` and `SEQ_ID_AVOID_GI` work as in NCBI BLAST+: a true value puts a gi after
  the other ids of a sequence, so `-subject` searches and searches of a `-db` built with `-parse_seqids` write the
  accession in the Seq-align ids of `-outfmt 11`, `15` and `16`, and name a database entry with several definition
  lines by its accession's line (also in `-outfmt 0` and the tabular `sseqid` and `sacc`); `blast_formatter` names
  the `-subject` sequences of `-outfmt 15` and `16` the same way. A value that NCBI BLAST+ cannot read (`junk`)
  ends the program where NCBI BLAST+ ends it, at its first rank of a gi, with NCBI BLAST+'s message (naming the
  environment variable) and exit status; runs that rank no gi complete. `blast_formatter` goes on where NCBI
  BLAST+ goes on: it writes the message and completes the report with exit status 0 (`-outfmt 0`, `1`, `3`, `5`,
  `13` to `16` and `18`). In the mask-information formats, `convert2blastmask`, `dustmasker`, `segmasker` and
  `windowmasker` write the message before the empty document that NCBI BLAST+ still writes.
