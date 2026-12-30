- `psiblast -phi_pattern` in the Python and Rust libraries: a search of long queries (50,000 letters
  or more in all) against subject sequences now gives each hit the pattern occurrence it belongs
  to, as a search of short queries does. The occurrence was missing before, and hits of a query
  that follows a record without letters had that query's number instead of the one the report
  shows. The reports themselves were right.
