- `blastx`, `rpstblastn` and `rpsblast`: with an e-value threshold so large that a sequence stays in the hits
  with alignments of score 0 alone, its title is read as NCBI BLAST+ reads it, although no report shows the
  sequence. NCBI BLAST+'s message about a byte in the title that is not printable text is written as often as there
  (before, `blastx` left it out, and `rpsblast` and `rpstblastn` left some of them out over several query batches or
  database volumes), and `blastx` ends with exit status 2, not 0, where the title file is missing.
