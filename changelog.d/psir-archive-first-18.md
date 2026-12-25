- A library call (`api::run`) of psiblast or blastp whose formats take more than one search
  (psiblast's archive or its XML, XML2 and JSON reports beside other formats, or `-num_descriptions`
  and `-num_alignments` beside a table) writes each format as its call alone. It failed some of them
  before: psiblast's outfmt 0 to 4 after the archive (`-outfmt 11`) where a subject's Seq-align id
  is held by another database sequence ("cannot list whether database sequence N ... is loaded
  before it"), and calls where a subject's lookup throws with the prefetch off
  (`PRE_FETCH_SEQS_LIMIT`), which a format alone writes. A library call of any program whose formats
  are searched apart and fail it gives, of the errors with which its searches fail (each search's as
  its formats alone give it, at its own first check that refuses one), that of the first format in
  list order, a refusal before a round's reports before one that psiblast's next PSSM makes after
  them; it gave the error of its first search that failed. Where the formats meet their refusals at
  different checks, this can differ from the error of one search of them in list order. Where
  `-num_descriptions` or `-num_alignments` gives every format one hit list size (`-num_descriptions`
  alone where the larger of it and 250 is the tables' size, 500 by default; `-num_alignments` alone
  of 500 or more; both, with `-num_alignments` at least `-num_descriptions`), a search holds its
  formats above 4 before 0 to 4, and its error stays that of the first of them, in that order, that
  fails (a known difference). The command line is unchanged.
