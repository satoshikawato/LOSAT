- A library call (`api::run`) of psiblast, blastp or deltablast whose formats take more than one
  search (psiblast's archive or its XML, XML2 and JSON reports beside other formats, or
  `-num_descriptions` and `-num_alignments` beside a table) writes each format as its call alone.
  It refused some of them before any byte: psiblast's outfmt 0 to 4 after the archive (`-outfmt 11`)
  where a subject's Seq-align id is held by another database sequence ("cannot list whether
  database sequence N ... is loaded before it"), and calls where a subject's lookup throws with the
  prefetch off (`PRE_FETCH_SEQS_LIMIT`), which a format alone writes. The command line is unchanged.
