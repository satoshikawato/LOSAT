- `blastn`, `blastp` and `psiblast` with `-db` and two or more threads on a damaged database: where a
  sequence of negative length ends the search of the database, the sequences after it no longer reach
  the run (an error of their masks, ambiguity data or headers, the size of the next query batch, the
  number of pattern hits in the e-values of `-phi_pattern`), as in NCBI BLAST+.
