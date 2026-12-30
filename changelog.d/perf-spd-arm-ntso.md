- On arm64 (Apple silicon, arm64 Linux) `blastn`, `blastn-short`, `rmblastn` and `dc-megablast` searches
  (and `megablast` with `-no_greedy`) run the first gapped extension of each hit on the leaner vector
  loop of x86-64 (`LOSAT_X_DPNTSO`) too. On arm64 Linux `blastn` takes 7 % less time for two bacterial
  genomes of 0.6 Mb and 4 % less for E. coli Sakai against EDL933, `dc-megablast` 2 to 3 % less; the
  reports do not change.
