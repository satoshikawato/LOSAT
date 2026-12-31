- `blastn`: an alignment whose score is 2147483647 or more ends the run with an error that says what to change
  (a smaller `-reward`, with `-penalty` and the gap costs in proportion). Before, the alignment was lost without a
  message, or was written with a wrong score and bit score, at exit status 0; an alignment across two chunks of a long
  sequence gave another error, at exit status 1. `megablast` keeps alignments of a score from 1073741824 on that NCBI
  BLAST+ 2.17.0 can lose or cut short (default gap costs, or gap costs with an odd `-reward`). Ordinary rewards (1 to 5)
  reach neither below 200 million bases in one alignment.
