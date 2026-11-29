- makeblastdb: builds databases faster and with less peak memory by removing thrown-away
  header serializations, converting sequence data in place during publication, and encoding
  ambiguity runs directly: about 1.2 times as fast on a proteome (1.17 to 1.18 times with
  `-mask_data`), 1.07 to 1.11 times on cDNA, about 1.35 to 1.37 times on 50,000 primers
  (1.18 times with `-parse_seqids`), about 1.46 times on 50,000 peptides, and 1.03 to 1.08
  times faster on genomes with 14 to 32 % lower peak memory on line-wrapped FASTA
  (D. melanogaster genome 14 to 18 % lower, GRCh38 chr1 32 % lower; about 8 % lower on
  one-line D. melanogaster FASTA). The databases and messages do not change.
