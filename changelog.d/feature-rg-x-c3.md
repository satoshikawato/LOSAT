- `blastx`, `blastp`, `tblastn` and `tblastx` searches with `-word_size 4` that build many lookup tables (many
  query batches or database blocks) need less memory at their peak on 64-bit Linux: the memory of each lookup
  table build is reused by the next build or returned to the system, where it used to pile up from one build to
  the next (`blastx` of 800 cDNAs against the yeast proteins at 16 threads: 166 MiB instead of 218 MiB). The
  results do not change.
