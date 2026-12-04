- Pairwise (`-outfmt 0` to `4`) and XML reports of `blastp`, `psiblast` and PHI-BLAST
  (`psiblast -phi_pattern`) are faster on long subjects, with the same output: each alignment's
  letters are checked for pyrrolysine (O) over the alignment alone, no longer over the whole subject
  once per alignment. Against a database with three long proteins (12, 7.5 and 5 million residues),
  with one thread, a PHI-BLAST search with a pairwise report takes 1.1 s instead of 3.0 s (NCBI
  BLAST+ 2.17.0: 1.8 s), and `blastp` and `psiblast` take 1.75 s instead of 2.9 s (NCBI: 3.7 s).
