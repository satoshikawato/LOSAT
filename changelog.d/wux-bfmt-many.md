- `blast_formatter` writes the XML2 and JSON reports (`-outfmt 13`, `14`, `15` and `16`) of an
  archive with many queries in a time that grows with the number of queries, no longer with its
  square: about 3 times as fast for 10,000 queries and 5 times for 20,000. LOSAT Web makes these
  formats of a search with many queries the same way, so they are ready sooner after the search.
