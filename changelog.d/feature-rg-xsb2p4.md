- `blastp` (`-task blastp` and `blastp-fast`) searches a query batch that it splits into pieces (a batch
  of 19,800 letters or more with the default `CHUNK_SIZE`, such as a titin, or any batch past a smaller
  `CHUNK_SIZE`) only piece by piece, as NCBI BLAST+ 2.17.0 does, instead of also searching it whole first:
  the longest human titin against PDB's `pdbaa` (one thread) takes 45 s instead of 81 s with `-task blastp`
  and 5.2 s instead of 8.8 s with `blastp-fast`, and with lowered thresholds (`-threshold 1`,
  `blastp-fast -threshold 12`) such searches now use less memory than NCBI BLAST+ 2.17.0 instead of up to
  3.4 times as much. Results are unchanged.
