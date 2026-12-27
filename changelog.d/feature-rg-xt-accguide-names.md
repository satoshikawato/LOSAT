- Short searches and `makeblastdb -parse_seqids` on small files start faster (saving milliseconds
  per run), because the NCBI table for looking up accession types (GenBank, RefSeq, and others) is
  now in the program ready to use instead of built in memory on the first lookup of a run. Long
  searches are unchanged: the saving is a fixed amount per run. Measured against the development
  version of 2026-12-28: a small `blastn -db` search needs 81 % fewer instructions (median 6.1 ms
  to 4.4 ms); `makeblastdb -parse_seqids` of a small file goes from median 5.3 ms to 4.4 ms; and
  peak memory for `makeblastdb -parse_seqids` of 20,000 proteins with EMBL-style accessions such as
  `CAA1234567.1` goes from 15.0 MiB to 10.5 MiB. The output does not change.
