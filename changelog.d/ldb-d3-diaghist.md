- `blastn` megablast (and any one-hit search whose query batch has more than 8,000 letters over both strands) at two or
  more threads writes the bytes it writes at one thread, which are NCBI BLAST+ 2.17.0's with `-num_threads 1`: the
  diagonal hash keeps cells of the sequences searched before, and a thread that had not searched them could count one
  ungapped extension more or less, which changed the size of the next query batch (seen in `-outfmt 11`, which has one
  record per batch: a query moved from one batch into the one before). Each sequence is now checked, in database or
  subject order, against the one-thread table, and the few whose decisions depend on it are searched again.
