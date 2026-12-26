- A library call (`api::run`) of psiblast or blastp whose formats take more than one search
  (psiblast's archive or its XML, XML2 and JSON reports beside other formats, or `-num_descriptions`
  and `-num_alignments` beside a table) writes each format as its call alone. It failed some of them
  before: psiblast's outfmt 0 to 4 after the archive (`-outfmt 11`) where a subject's Seq-align id
  is held by another database sequence ("cannot list whether database sequence N ... is loaded
  before it"), and calls where a subject's lookup throws with the prefetch off
  (`PRE_FETCH_SEQS_LIMIT`), which a format alone writes. As a rule, a library call of any program
  that fails gives the error of the first format in the call's list that fails alone; before this
  version it gave the error of its first search that failed. This holds also with
  `-num_descriptions` or `-num_alignments`, where the searches fail at different checks, and where a
  later format's error comes earlier in the run. In rare cases, a format that fails alone is written
  all the same and gives no error; a failed call then gives the error of a later format that fails.
  Some errors of a format's own document (for example `-outfmt 5` at a query title that its XML
  cannot hold) end the search at once; then an error that a format before it in the list would meet
  only later in the run does not come first. The command line is unchanged.
