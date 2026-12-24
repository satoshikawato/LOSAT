- `losat blastn`'s dynamic programming (`-task blastn`, `-task dc-megablast`,
  `-task blastn-short` and `-task megablast -no_greedy`) now writes the alignments of the exact
  calculation when `-gapopen` and `-gapextend` are so large that
  `2 * (gapopen + gapextend) + gapextend` is above `2^31` (2147483648), for example
  `-gapopen 500000000 -gapextend 500000000`, `-gapopen 1073741823 -gapextend 1073741824` or
  `-gapopen 2147483647 -gapextend 2147483647`. In those settings NCBI BLAST+ 2.17.0's 32-bit
  arithmetic overflows: it writes no hits, and on some inputs at `1073741823`/`1073741824` it
  stops with `realloc(): invalid next size` (exit status 134). Before, LOSAT wrote no hits for
  some of these values and hits for others, or stopped with an error at
  `1073741823`/`1073741824`. Where NCBI BLAST+'s arithmetic does not overflow (for example
  `-gapopen 1000000000 -gapextend 4`), LOSAT writes NCBI BLAST+'s output as before.
- In rare `losat blastn` dynamic-programming settings on alignments of more than about 32,768
  matched bases (gap costs between about `3.6e8` and the 32-bit overflow above together with
  very large scores, or ordinary gap costs with scores near NCBI BLAST+'s limit for one letter,
  for example `-reward 30000 -penalty -40000`, and an `-xdrop_gap_final` of about 60,000 bits
  or more), NCBI BLAST+'s alignment step reads one byte of memory that its own loops did not
  write in that alignment, so its result depends on what earlier work left in memory and can
  change from run to run. There LOSAT writes the one alignment that exact 64-bit arithmetic
  gives, the same in every run. Before, LOSAT could stop with an internal error, write an
  alignment read from its own leftover memory without a warning, or not finish.
