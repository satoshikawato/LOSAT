- WebAssembly `megablast` with query batches of about 150 kb or more against a large database or subject (from about
  17 million letters plus 16 per base of the batch) takes about a third less time against 4 billion letters with 8 and
  16 threads, and 5 to 20 % less against 25 to 120 million letters with one thread, with peak resident memory within 4
  % or lower: its lookup tables use the compact layout that native LOSAT has used since v0.2.0. The smaller lookup
  tables of `megablast` and `blastn` no longer write up to 16 MiB of zeros they do not use in WebAssembly. The reports
  are the same.
