- `psiblast -phi_pattern` in the Python and Rust libraries: a search of many queries (more than 50,000
  letters in all) against subject sequences now gives each hit the pattern occurrence it belongs to,
  as a smaller search does. In a search of one round (the default) the occurrence was missing before,
  and hits of a query that follows a record without letters had that query's number instead of the one
  the report shows. The reports themselves were right.
