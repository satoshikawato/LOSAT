- Runs that look up the type of an accession (GenBank, RefSeq, and others) start about 1 to 3 ms
  faster: searches with a text report (`-outfmt 0`, the default, to `4`) whose hits have accessions
  in a database made with `-parse_seqids`, searches with `-seqidlist` or `-parse_deflines`,
  `blastdbcmd -entry` with an accession, and `makeblastdb -parse_seqids`. NCBI's table of accession
  types is now in the program ready to use, not built in memory at the first lookup of each run. An
  EMBL protein accession with seven digits, such as `CAA1234567.1`, saves more: `makeblastdb
  -parse_seqids` of 20,000 of them takes 131 ms instead of 157 ms, and its peak memory is 10.5 MiB
  instead of 15.0 MiB (measured against the development version just before this change). Runs
  without such a lookup, such as a search with `-outfmt 6` and no list of IDs, start as before, and
  on a long search the saving does not show. The output does not change.
