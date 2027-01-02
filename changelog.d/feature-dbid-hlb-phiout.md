- PHI-BLAST (`psiblast -phi_pattern`) reports now match NCBI BLAST+ 2.17.0 in two places: in the
  query-anchored formats (`-outfmt 1` to `4`) the `pattern` line lines up with the rows where every
  shown id is shorter than 7 characters; and with `-query_loc`, a query-anchored alignment whose
  rows the pattern does not reach no longer gets a stray one-star `pattern` line.
