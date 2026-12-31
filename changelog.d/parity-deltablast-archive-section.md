- `deltablast -show_domain_hits` with `-outfmt 11` and `-num_iterations` other than 1 writes the domain section and
  the archives as NCBI BLAST+ does in three more cases. A query's warnings of the domain search, such as that of a
  letter O or U in the query, were missing on the standard error and in the archives. With `-line_length`, the
  section's alignment rows took that width where NCBI BLAST+ keeps 60 letters. Where an id list of
  the domain database holds an entry of form feeds or vertical tabs only, the archives held the warning
  about it, which NCBI BLAST+ writes on the standard error only.
- `deltablast -show_domain_hits` with `-num_iterations` other than 1: where an id list of the domain database holds an
  entry of form feeds or vertical tabs only and the first query has domain hits, the warning about that entry comes
  after the query's own warnings on the standard error, as NCBI BLAST+ writes them, not before, in `-outfmt` `0` to
  `4` and `11`, and in `6`, `7`, `10`, `18` and `20` with their default fields.
- `deltablast -show_domain_hits` with such an id list writes the last of these warnings also where only the PSSM reads
  the subjects, such as with `-num_iterations` other than 1 and `-outfmt 8`, `9` or `12`; it was missing.
- `psiblast -phi_pattern -outfmt 11` writes the report of its first round as NCBI BLAST+ does in two more cases: with
  `-html` it has the links and the bold text of `-outfmt 0`, which were missing, and with `-line_length N` its
  alignment rows are 60 letters wide, not N.
