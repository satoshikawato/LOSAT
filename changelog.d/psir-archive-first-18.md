- A library call (`api::run`) of psiblast or blastp whose formats take more than one search
  (psiblast's archive or its XML, XML2 and JSON reports beside other formats, or
  `-num_descriptions` and `-num_alignments` beside a table) writes each format as its call alone.
  It failed some of them before: psiblast's outfmt 0 to 4 after the archive (`-outfmt 11`) where a
  subject's Seq-align id is held by another database sequence ("cannot list whether database
  sequence N ... is loaded before it"), and calls where a subject's lookup throws with the prefetch
  off (`PRE_FETCH_SEQS_LIMIT`), which a format alone writes. A library call that fails gives the
  error of its first format, in list order, that fails, also where its formats are searched apart
  (it gave the error of its first search that failed). The command line is unchanged.
