- makeblastdb: builds databases faster, and builds nucleotide databases from genomes with less peak memory; the
  databases and messages do not change. At one thread, a proteome (Arabidopsis thaliana TAIR10, 48,321 proteins) builds
  1.17 to 1.23 times as fast, a cDNA set (3,285 Drosophila melanogaster transcripts) 1.07 to 1.11 times, 50,000 primers
  1.18 to 1.37 times and 50,000 peptides about 1.46 times. Genomes build 1.02 to 1.08 times as fast, with 14 to 32 %
  less peak memory from line-wrapped FASTA (Drosophila melanogaster BDGP6 14 to 18 %, GRCh38 chromosome 1 32 %) and
  about 8 % less from FASTA with each sequence on one line.
