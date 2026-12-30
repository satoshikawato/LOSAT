- `rpstblastn` with `-parse_deflines` and `-max_target_seqs`: where a profile reported past the limit
  also holds the id of a shown one, the hit now has the title, length and ids that NCBI BLAST+ 2.17.0
  writes; LOSAT 0.2.0 wrote the shown profile's own, with exit status 0, or refused the search. LOSAT
  refuses it where the order in which NCBI BLAST+ loads the two profiles is not decided by their ids
  (equal accession numbers), and in `-outfmt 5` where a query of a later batch has the id of a profile
  past the limit, at which NCBI BLAST+ stops with an error.
