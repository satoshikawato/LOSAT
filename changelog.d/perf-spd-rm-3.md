- `blastn`, `blastp` and `psiblast` with `-db` and two or more threads on a damaged database: where a
  sequence of negative length ends the search of the database, what the search of the sequences after
  it met no longer counts (an error of their masks, ambiguity data or headers, a volume of the
  MegaBLAST index that fails there, the size of the next query batch, the number of pattern hits in
  the e-values of `-phi_pattern`), as in NCBI BLAST+.
