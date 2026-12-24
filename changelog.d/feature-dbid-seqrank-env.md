- `SEQ_ID_PREFER_ACCESSION_OVER_GI` and `SEQ_ID_AVOID_GI` work as in NCBI BLAST+: a true value puts a gi after
  the other ids of a sequence, so `-subject` searches and searches of a `-db` built with `-parse_seqids` write the
  accession in the Seq-align ids of `-outfmt 11`, `15` and `16`, and name a database entry with several definition
  lines by its accession's line (also in `-outfmt 0` and the tabular `sseqid` and `sacc`); `blast_formatter` names
  the `-subject` sequences of `-outfmt 15` and `16` the same way. A value that NCBI BLAST+ cannot read (`junk`)
  is reported where NCBI BLAST+ reports it, at the first rank of a gi (with several query batches, in NCBI BLAST+'s
  order: a gi query of a later batch is ranked after the reports of the batches before it), with a message that
  names the environment variable; the program stops there with NCBI BLAST+'s exit status, except
  `blast_formatter` `-outfmt 0` to `5`, `13` to `16` and `18` where the gi is a subject's, which go on as NCBI
  BLAST+ does and complete the report with exit status 0. A `-parse_deflines` query with a gi is skipped as NCBI
  BLAST+'s reader skips it: the reader then stops at the query's sequence line with exit status 1, and goes on
  where the query has none.
  Runs that rank no gi complete as without the value. In the mask-information formats, `convert2blastmask`,
  `dustmasker`, `segmasker` and `windowmasker` write the message before the empty document that NCBI BLAST+
  still writes. With such a value, `blast_formatter`
  refuses an `-outfmt 0` to `4` report only where the description line whose rank of a gi fails would print a
  Seq-align id longer than 65 bytes, which NCBI BLAST+ pads with spaces without end.
