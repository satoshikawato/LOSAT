- `blast_formatter` writes the XML2 and JSON reports (`-outfmt 13`, `14`, `15` and `16`) of an
  archive with many queries in a time that grows with the number of queries, no longer with its
  square: for 10,000 queries of 100 letters it takes about 0.7 s instead of 2 s, for 20,000 about
  1.3 s instead of 6 s. LOSAT Web makes these formats of a search with many queries the same way,
  so they are ready sooner after the search.
