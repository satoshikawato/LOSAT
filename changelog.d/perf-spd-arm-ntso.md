- On arm64 (Apple silicon, arm64 Linux) `blastn`, `blastn-short`, `rmblastn` and `dc-megablast` searches
  (and `megablast` with `-no_greedy`) run the first gapped extension of each hit on the leaner vector
  loop that x86-64 already had; results do not change. TIMES
