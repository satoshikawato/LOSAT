- `blastp`, `psiblast` (including `-phi_pattern`), and `deltablast` database searches with
  subjects of 1 MiB or more now read those subjects during composition-based redo and traceback
  into an idle buffer of the shared byte-buffer pool (`X_BYTES`, whose pages the preliminary
  stage already made resident) and return the buffer on drop, instead of allocating a fresh
  buffer per read. On long-subject protein databases (5 to 12 million residues per subject),
  peak resident memory drops by 4.1 to 16.9 MiB (for example, `blastp -db` 150.6 to 138.6 MiB
  at 1 thread and 162.2 to 150.1 MiB at 8 threads; 3-query `blastp -db` 423.1 to 406.2 MiB at
  8 threads; 3-round `psiblast -db` 116.8 to 111.8 MiB at 1 thread) with equal or shorter wall
  time and identical outputs.
