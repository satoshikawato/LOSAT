- `losat blastn -subject` with `-outfmt 15` or `16` on standard output and `-export_search_strategy`,
  queries read in more than one batch, standard output and standard error in one file or pipe
  (`2>&1`): when a later batch's only message is the search strategy's notice of a query title byte
  it cannot write (`Error: (803.7) ... Bad char`), the start of the JSON or XML document now comes
  before that message, as in NCBI BLAST+ 2.17.0. Before, the message came first. Separate files
  and `-out` are unchanged.
