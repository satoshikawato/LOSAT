- `blastn -task blastn` finds which query a hit belongs to only when the hit is extended, as NCBI BLAST+
  does, so hits that are dropped earlier cost less: one-thread searches take 8 % less time at the defaults and
  22 % less with `-window_size 40` (300 zebrafish cDNAs against a database). The results do not change.
