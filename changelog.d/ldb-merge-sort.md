- `blastn` on a sequence longer than 5,000,000 letters gives BLAST+'s hits in these searches too: where an alignment
  crosses the place at which such a sequence is cut for the search and nothing else is found after it, the alignments
  before it were left out of order, and `megablast`, `-subject_besthit` and `-culling_limit` could then report other
  hits than BLAST+.
