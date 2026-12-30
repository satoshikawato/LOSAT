- On arm64 (Apple silicon, arm64 Linux) `blastn`, `blastn-short`, `rmblastn` and `dc-megablast` searches
  (and `megablast` with `-no_greedy`) run the first gapped extension of each hit on the leaner vector
  loop of x86-64 (`LOSAT_X_DPNTSO`) too; the reports do not change. On arm64 Linux (Neoverse-N2, one
  core) `blastn` takes 7 % less time for two bacterial genomes of 0.66 and 0.61 Mb and 4 % less for
  E. coli Sakai against EDL933, and `dc-megablast` 2 to 3 % less for the latter pair.
