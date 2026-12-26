- `blastp` on CPUs with AVX2 tests the word hits of a lookup cell in one form for every query size. On
  one thread, a query of 350 to 1,000 residues against the fruit fly proteome takes 10-12 % less time,
  with smaller gains for shorter and longer queries (50 residues 6 %, 2,000 residues 4 %). The reports
  are the same and no more memory is used.
