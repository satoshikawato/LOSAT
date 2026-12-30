- `blastn -ungapped` no longer writes alignments that NCBI BLAST+ 2.17.0 does not write, with exit status 0. An alignment whose
  e-value is over `-evalue` with the score of its first extension is now removed there, as NCBI BLAST+ does, and not only by the
  score computed again on its best stretch. Extra rows were most frequent where subjects have ambiguity letters (such as R, Y or N),
  for alignments close to the `-evalue` threshold, and with `-off_diagonal_range` above 0, which could write the same alignment
  twice. Rarely, a search with neither wrote an alignment close to the threshold twice.
