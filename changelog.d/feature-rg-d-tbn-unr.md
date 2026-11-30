- `tblastn` with `-db`: the refusal of a database whose sequences cannot be read (such as a sequence
  file shorter than its index says) now comes after the reports of the query batches before the
  first batch that reads the database, and after that batch's query messages, as NCBI BLAST+ writes
  its errors of a batch and as `tblastx` does. Before, the run stopped there without the reports of
  those batches. The refusal's words and exit status are unchanged.
  The same holds for the NCBI-worded errors that a failed database read of `tblastn` carries: they too
  now come after the reports of the earlier batches, as NCBI BLAST+ writes them.
