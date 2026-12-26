- losat library and pylosat: a call that searches a database now opens it once. The query batches of `run_batches` and pylosat's
  `Search.batches`, the output formats that need a search of their own (`-num_alignments` with formats
  0 and 6, for example) and the searches of an archive read that one opening, where each opened the
  database again. The batches of a call also share one thread pool of `-num_threads` threads, which ends
  with the iterator. The reports do not change.
