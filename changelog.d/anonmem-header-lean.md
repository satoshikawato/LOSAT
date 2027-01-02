- Searches of a database with parsed Seq-ids (`makeblastdb -parse_seqids`, NCBI's databases, CDD) hold less
  memory for each reported subject until its report is written: the lists of definition lines and of Seq-ids
  are kept without unused room, and BLASTP, PSI-BLAST, DELTA-BLAST, RPS-BLAST, BLASTX and `blast_formatter` no
  longer keep a copy of each title beside the record that holds it. BLASTX keeps one copy fewer of the titles
  of the other databases too. Reports are not meant to change.
