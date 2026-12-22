- The search programs' XML and JSON report formats (`-outfmt 5` and `13` to `16`) now also make the
  text of each `Bad char` error message (803.7) of a hit's title when they write it, as the other
  report formats do, so a query whose hits have long titles with many bytes outside ' ' to '~' no
  longer needs memory for the texts of all those messages at once. Every message is written where
  and as before, as NCBI BLAST+ writes it.
