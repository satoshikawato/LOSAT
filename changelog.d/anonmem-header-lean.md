- Searches of a database with parsed Seq-ids (`makeblastdb -parse_seqids`, NCBI's databases, CDD) hold less
  memory for each reported subject until its report is written: the definition lines are kept without unused
  room, and BLASTP, PSI-BLAST, DELTA-BLAST, RPS-BLAST, BLASTX and `blast_formatter` no longer keep a second
  copy of each title. Reports are not meant to change.
