- `blastn` against a database or `-subject` sequence longer than 5,000,000 letters gives BLAST+'s hits in these
  searches too: such a sequence is searched in pieces, and where an alignment crosses from one piece to the next and
  the next piece has no other alignment, the alignments found so far were left out of order. `megablast`,
  `-subject_besthit` and `-culling_limit` could then report other hits than BLAST+.
