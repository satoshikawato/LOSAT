- `blastx`, `rpstblastn` and `rpsblast`: with an e-value threshold so large that a sequence stays in the hits
  with alignments of score 0 alone, its title is read as NCBI BLAST+ reads it, although no report shows the
  sequence. NCBI BLAST+'s message about a byte in the title that is not printable text is written as often as there
  (before, `blastx` and `rpstblastn` left it out, and `rpsblast` left some of them out over several query batches or
  database volumes), and `blastx`, `rpstblastn`, and `rpsblast` over several volumes, end with exit status 2, not 0,
  where a title file is missing.
- `deltablast`: with a very large `-domain_inclusion_ethresh`, an alignment of score 0 with a conserved domain no
  longer goes into the PSSM, as in NCBI BLAST+ (before, the hits and their scores could differ).
