- makeblastdb: builds databases faster and with less peak memory by removing thrown-away
  header serializations and converting sequence data in place during publication: about 1.2
  times as fast on a proteome (1.15 times with `-mask_data`), 1.06 to 1.10 times on cDNA,
  1.38 to 1.49 times on files of 50,000 primers or peptides (1.15 times with `-parse_seqids`),
  and 1.02 to 1.07 times faster on genomes with 14 to 32 % lower peak memory (D. melanogaster
  genome 14 to 17 % lower, GRCh38 chr1 32 % lower). The databases and messages do not change.
