- losat library and pylosat: a call that searches a database now opens it once. The query batches of `run_batches` and pylosat's
  `Search.batches`, the output formats that need a search of their own (`-num_alignments` with formats
  0 and 6, for example) and the searches of an archive read that one opening, where each opened the
  database again. The batches of a call also share one thread pool of `-num_threads` threads, which ends
  with the last batch.
- losat library and pylosat: what `losat` writes once per run about the files of a damaged taxonomy database (a wrong
  magic number, a wrong number of entries), about a title stored as a UTF8String or about an alias
  file's id list now comes once per `run_batches` or `Search.batches` call, not with every batch. On a
  database whose titles hold bytes outside printable ASCII, a later batch can now end with the error
  that `losat` gives there for the same queries.
- losat library and pylosat: the archive (`-outfmt 11`) that a `psiblast -in_pssm` call writes after another output format holds
  the whole warning about a `-seqidlist` file, as the command line's does. It could hold the warning's
  first words alone.
- LOSAT Web: a run with several output formats opens its database, and the one of `-filtering_db`, once.
- losat psiblast: with several queries against a database whose titles hold bytes outside printable ASCII, the number of
  `803.7` messages about these titles follows the sequences that the queries before read, as in NCBI
  BLAST+.
