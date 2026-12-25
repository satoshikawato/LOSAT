- `-parse_deflines`: a query or `-subject` record whose Seq-ids are taken from its definition line
  without a range on the first word now holds those Seq-ids in only the space they need, rather
  than reserving space for at least four (128 bytes per Seq-id in the 64-bit programs). While a
  search holds the record, in the 64-bit programs this saves 384 bytes for one Seq-id, 256 bytes
  for two, 128 bytes for three, and nothing for four; no record uses more memory than before. A
  record with a blank definition line or a range on the first word (for example `>lcl|q1:1-10`)
  saves nothing. This matters in searches that hold many records with one to three Seq-ids from the
  definition line (without a range) at once: under `-parse_deflines`, BLASTN reads every query
  before searching, so its peak memory is lower with many such queries. The reports do not change.
