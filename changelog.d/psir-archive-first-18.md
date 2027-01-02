- A library call (`api::run`) of psiblast or blastp whose formats take more than one search
  (psiblast's archive or its XML, XML2 and JSON reports beside other formats, or `-num_descriptions`
  and `-num_alignments` beside a table) writes each format as its call alone. When a library call of any program fails,
  it now gives, as a rule, the error of the first format in the call's list that fails on its own
  command line; before this version it gave the error of its first search that failed. This is also
  so with `-num_descriptions` or `-num_alignments`, when the searches fail at different checks, and
  when a later format's error comes earlier in the run. In rare cases, a format that fails on its
  own command line is written all the same and gives no error; a failed call then gives the error of
  a later format that fails. Some errors of a format's own document (for example `-outfmt 5` at a
  query title that its XML cannot hold) end the search at once; then an error that a format before
  it in the list would meet only later in the run may not come first. The command line is unchanged.
