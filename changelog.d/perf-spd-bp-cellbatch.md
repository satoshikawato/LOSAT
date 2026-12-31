- `blastp`, `psiblast` and `deltablast` on CPUs with AVX2 test the word hits of a lookup cell in one form
  for every query size (word sizes 5 to 7, `blastp-fast`'s default among them, use other tables and do not change). On one
  thread, `blastp` with two or three query proteins (350 to 1,000 residues in all) against the fruit fly
  proteome takes 11-12 % less time, with smaller gains for one query of 50 residues (5 %), six proteins
  (6 %) and fifteen (3 %); a query set of hundreds of proteins takes about the same time. The reports are the same and no more
  memory is used.
