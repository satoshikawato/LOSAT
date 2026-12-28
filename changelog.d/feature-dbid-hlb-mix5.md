- blastn, blastx, tblastn and tblastx library and LOSAT Web calls of several formats whose first is
  outfmt 8, 9, 11 or 12, with `-db`: a table (outfmt 6, 7, 10, 18 or 20) or XML (outfmt 5) after it
  now shows each sequence with the id, title, length and identities of its own run, as NCBI BLAST+
  writes them. Before, where two databases (or two records) of the search hold one accession, it
  could show the other record's without a message, with default settings too. No format is searched
  twice for this (line DBID hlb-mix5-scope).
- blastn, blastx and tblastx library and LOSAT Web calls of outfmt 5 beside a table (outfmt 6, 7, 10
  or 20) or outfmt 18 over two or more query batches: where the run's scope of outfmt 5 and the
  batch's scope of the other format give a subject different records, each format now ends as its own
  run does, as in tblastn. Before, the other format could be written with the record of outfmt 5's
  scope without a message. Command lines, which have one output format, are not affected (line DBID
  hlb-mix5-scope).
