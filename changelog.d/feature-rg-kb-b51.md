- `losat blast_formatter`: in pairwise reports (`-outfmt 0`, also with `-html`, `-show_gis` and
  `-parse_deflines`) of a `blastn` archive, when an alignment row runs past the end of the database
  record read for its sequence id and shows `-` there, a query mask in that stretch is now placed
  on those `-` columns as in NCBI BLAST+ 2.17.0; previously, LOSAT moved the mask onto the row's
  last real letter, writing it in lower case and, with `-html`, also inside the mask's font tag.
