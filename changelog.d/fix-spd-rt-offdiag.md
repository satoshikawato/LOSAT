- `blastn -ungapped` no longer writes alignments that NCBI BLAST+ 2.17.0 does not write, with exit status 0. An alignment whose
  e-value is over `-evalue` with the score of its first extension is now removed there, as NCBI BLAST+ does, and not only by the
  score computed again on the subject's own letters. Two kinds of searches had such extra rows: those whose subjects have ambiguity
  letters (such as R, Y or N), for alignments close to the `-evalue` threshold, and those with `-off_diagonal_range` above 0,
  which could write the same alignment twice.
