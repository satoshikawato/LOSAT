- `blastn` with a `-reward` above 2000 (up to 32766, the largest it accepts) runs its gapped extensions
  on the vector code that smaller rewards use, instead of on the slower code of one cell at a time: tasks
  `blastn`, `blastn-short` and `dc-megablast`, and `megablast` with `-no_greedy`. The reports do not
  change.
