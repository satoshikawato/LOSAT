- `deltablast -show_domain_hits` with `-outfmt 11` and `-num_iterations` other than 1 writes the domain section and
  the archives as NCBI BLAST+ does in three more cases. A query's warnings of the domain search, such as that of a
  letter O or U in the query, were missing on the standard error and in the archives. With `-line_length`, the
  section's alignment rows took that width where NCBI BLAST+ keeps 60 letters. Where an id list of
  the domain database names an invalid sequence id, the archives held the warning about it, which NCBI BLAST+ writes
  on the standard error only.
- `deltablast -show_domain_hits` with `-num_iterations` other than 1, in every output format: the warnings about an
  invalid sequence id in an id list of the domain database come after the first query's own warnings on the standard
  error, as NCBI BLAST+ writes them, not before.
- `psiblast -phi_pattern -outfmt 11 -line_length N` writes the alignment rows of its first round 60 letters wide, as
  NCBI BLAST+ does, not N.
