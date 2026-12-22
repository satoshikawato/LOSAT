- `SEQ_ID_PREFER_ACCESSION_OVER_GI` and `SEQ_ID_AVOID_GI` work as in NCBI BLAST+: a true value puts a gi after
  the other ids of a sequence, so `-subject` searches and searches of a `-db` built with `-parse_seqids` write the
  accession in the Seq-align ids of `-outfmt 11`, `15` and `16`, and name a database entry with several definition
  lines by its accession's line (also in `-outfmt 0` and the tabular `sseqid` and `sacc`); `blast_formatter` names
  the `-subject` sequences of `-outfmt 15` and `16` the same way. A value that NCBI BLAST+ cannot read (`junk`)
  ends the program where NCBI BLAST+ ends it, at its first rank of a gi, with NCBI BLAST+'s message (naming the
  environment variable) and exit status; runs that rank no gi complete.
