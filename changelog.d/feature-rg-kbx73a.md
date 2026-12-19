- `blast_formatter -archive`, pairwise output (outfmt 0, also with `-html` or `-show_gis`) and
  outfmt 1 to 4: where the id that a database sequence's description line shows (for example
  `lcl|x` of a sequence stored as `gi|N|lcl|x`) is also the id of a query of the archive, the line
  now writes the query's title after that id, as NCBI BLAST+ 2.17.0 does; it wrote the database
  sequence's own title. The `>` heading, `Length=` and the alignment rows stay the database
  sequence's. A query title made only of punctuation that NCBI BLAST+ crashes on there is
  refused, except in blastn archives, where it stops at the end of the title as in the search
  programs.
