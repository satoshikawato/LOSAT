- `blastp`, `psiblast` and `deltablast` use less memory where the compositional adjustment masks
  low-complexity regions of long subjects, with the same output. Against a database with three
  long proteins (12, 7.5 and 5 million residues), with one thread, `blastp` and `psiblast` peak at
  132-133 MiB instead of 152-153 (NCBI BLAST+ 2.17.0: 150-151), or at 128-129 MiB instead of 139-140 with another
  query (NCBI: 150-151); with 8 threads at 139-144 MiB instead of 150-165 (NCBI: 255-256). The
  previous subject range of an alignment window is released before the next one is read, as
  NCBI BLAST+ does, and the masking results kept for later queries hold the masked intervals
  instead of a copy of the subject's letters.
