- makeprofiledb: an existing database of the relative `-out` name is replaced only where the
  working directory holds it. One that only a `BLASTDB` directory or the registry's
  `[BLAST] BLASTDB` directory holds is kept as it is, and nothing is written about it; NCBI BLAST+
  2.17.0 removes its volume files there (of a profile database the RPS files stay, and rpsblast
  then cannot open it) and prints "Deleted existing BLAST database with identical name."
  (`PD-LOSAT-NCBI-DEFECTS` exception #2082).
  In a working directory of 4095 bytes or more, an `-out` name from the root is looked for as NCBI
  BLAST+ looks for it, in the directories of `BLASTDB` and of the registry's entry.
