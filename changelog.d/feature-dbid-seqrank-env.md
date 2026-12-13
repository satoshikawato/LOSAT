- `SEQ_ID_PREFER_ACCESSION_OVER_GI` and `SEQ_ID_AVOID_GI` work as in NCBI BLAST+: a true value puts a gi after
  the other ids of a sequence, so `-subject` searches and `blast_formatter` write the accession in the Seq-align
  ids of `-outfmt 11`, `15` and `16`. A value that NCBI BLAST+ cannot read is refused; a `-db` built with
  `-parse_seqids` still refuses a true value.
