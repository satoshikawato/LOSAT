- A nucleotide database whose index gives a sequence of 2^31 bases or more (a hand-made or damaged index; no `makeblastdb`
  writes one): LOSAT counts that length in 64 bits, a new approved difference from NCBI BLAST+ (`PD-LOSAT-NCBI-DEFECTS`
  exception 40). `blastdbcmd -info` (with a GI, taxid or Seq-id list, and with `-exact_length`) prints the true total and
  longest length, `-outfmt %l` the true length, and a search with such a list computes its E-values with the true database
  length, where NCBI BLAST+ prints and uses its 32-bit wrapped values (negative, short, or near 2^64). At `-num_threads` 2 or
  more, a search whose list leaves such a sequence out no longer stops before it and writes the `-num_threads 1` result.
- `blastdbcmd -info` of a nucleotide database whose index file stores a longest length of 2^31 or more prints
  `Longest sequence: 0 bases`, as NCBI BLAST+ does.
