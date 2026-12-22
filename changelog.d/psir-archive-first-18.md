- A library call (`api::run`) of psiblast or blastp whose formats take more than one search
  (psiblast's archive or its XML, XML2 and JSON reports beside other formats, or
  `-num_descriptions` and `-num_alignments` beside a table) writes each format as its call alone.
  It failed some of them before: psiblast's outfmt 0 to 4 after the archive (`-outfmt 11`) where a
  subject's Seq-align id is held by another database sequence ("cannot list whether database
  sequence N ... is loaded before it"), and calls where a subject's lookup throws with the prefetch
  off (`PRE_FETCH_SEQS_LIMIT`), which a format alone writes. A library call of any program whose
  formats are searched apart and fail it gives the error that one search of them in list order
  gives: at the first check met (a refusal before psiblast's next PSSM comes first), the error that
  the first format it refuses, in list order, gives alone (it gave the error of its first search
  that failed). Where `-num_descriptions` or `-num_alignments` leaves every hit list size equal, the
  call is one search with the tables first, and its error stays that of the first of them that
  fails (a known difference). The command line is unchanged.
