- blastn, blastx, tblastn and tblastx library and LOSAT Web calls of several formats whose first is
  outfmt 8, 9, 11 or 12, with `-db`: a table (outfmt 6, 7, 10, 18 or 20) or XML (outfmt 5) after it
  now shows each sequence with the id, title, length and identities of its own run, as NCBI BLAST+
  writes them, and ends with the error of its own run where that run stops at a sequence of the
  database. Before, where two databases (or two records) of the search hold one accession, it could
  show the other record's without a message, with default settings too (line DBID hlb-mix5-scope).
- blastn, blastx, tblastn and tblastx library and LOSAT Web calls of outfmt 5 beside another format
  over two or more query batches: each format now ends as its own run does. Before, the other format
  could be written with the record of outfmt 5's scope (not in tblastn), or past the point where its
  own run stops, without a message. Where two reported sequences of the database share an id, or the
  lookup of one fails or finds nothing, such a call now searches once for each format
  (line DBID hlb-mix5-scope).
- blastn, blastx, tblastn and tblastx library and LOSAT Web calls of outfmt 0 to 4 beside another
  format, with `-db`: where NCBI BLAST+ looks the title of a description line up by an id that
  another reported sequence also has, and finds that sequence, outfmt 0 to 4 now fails as its own
  run does (LOSAT does not support that case). A library call then fails with that error, as does a
  LOSAT Web run whose own `-outfmt` is 0 to 4 or that gives none; another LOSAT Web run shows the
  error for that format and writes the others. Before, the description line could have another title
  than NCBI BLAST+ writes, without a message. Where two reported sequences share such an id, the
  call searches once for each format. Command lines, which have one output format, are not affected
  by these changes (line DBID hlb-mix5-scope).
