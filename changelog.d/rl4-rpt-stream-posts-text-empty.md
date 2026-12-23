- `losat blastn -subject` with `-outfmt 15` or `16` on standard output and
  `-export_search_strategy`, when the first query batch is one query without messages: when the
  second batch's first message is the search strategy's notice of a query title byte it cannot write
  (`Error: (803.7) ... Bad char`) or an error writing the strategy file (for example at the file's
  size limit), the start of the JSON or XML document now comes before that message where standard
  output and standard error go to one file or pipe (`2>&1`), as in NCBI BLAST+ 2.17.0. Before, the
  message came first. With `-export_search_strategy /dev/stdout` and standard output on a pipe,
  standard output alone changes the same way: the start now comes between the first batch's strategy
  and the second's, as in NCBI BLAST+. Other runs, `-out` and strategy files are unchanged.
