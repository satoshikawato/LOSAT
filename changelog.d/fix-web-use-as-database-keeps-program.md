- LOSAT Web: "Use as Database (-db)" on a makeblastdb run keeps the program chosen in Search when it
  searches that kind of database (TBLASTN and TBLASTX a nucleotide one, BLASTX and PSI-BLAST a
  protein one), with its options; before, it always switched to BLASTN or BLASTP. A program that
  searches the other kind still switches to BLASTN for a nucleotide database and BLASTP for a
  protein one.
