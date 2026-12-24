- rpstblastn: a query longer than about 15 Mbp (a translated frame above 5,000,000 residues) is
  now searched in the same 5,000,000-residue pieces as NCBI BLAST+, so a hit with a gap that
  crosses a piece boundary gets NCBI's score and e-value (before, its score could differ by one
  and its e-value slightly).
