- `blastn -ungapped` with `-off_diagonal_range` above 0 (and a `-window_size`, with `-subject` or `-db`) no longer writes some
  alignments twice. LOSAT wrote rows that NCBI BLAST+ 2.17.0 does not write, with exit status 0, mostly with word sizes 4 and 5.
  An ungapped alignment over the `-evalue` threshold is now removed before its score is computed again on the subject's letters,
  as NCBI BLAST+ does.
