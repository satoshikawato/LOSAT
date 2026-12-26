- losat library and pylosat: a call that searches a database now opens it once. The query batches of `run_batches` and pylosat's
  `Search.batches`, the output formats that need a search of their own (`-num_alignments` with formats
  0 and 6, for example) and the searches of an archive read that one opening, where each opened the
  database again. The batches of a call also share one thread pool of `-num_threads` threads, which ends
  with the iterator. The reports do not change.
- losat library and pylosat: what `losat` writes once per run about a damaged taxonomy database when it opens the files (a wrong
  magic number, a wrong number of entries) now comes once per `run_batches` or `Search.batches` call, not
  with every batch.
- losat library and pylosat: the archive (`-outfmt 11`) that a `psiblast -in_pssm` call writes after another output format holds
  the whole warning about a `-seqidlist` file, as the command line's does. It could hold the warning's
  first words alone.
- LOSAT Web: a run with several output formats opens its database, and the one of `-filtering_db`, once.
