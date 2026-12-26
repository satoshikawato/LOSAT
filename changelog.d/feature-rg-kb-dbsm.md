- `losat blastn` pairwise HTML (`-outfmt 0 -html`): a subject mask that meets a subject row only on
  its `-` columns is now drawn there as in NCBI BLAST+ 2.17.0, on both strands. This concerns a
  subject row that shows fewer letters than the alignment spans, for example when (with
  `-parse_deflines`) the query has the sequence id of a database record, so that the row shows the
  query's letters and `-` where they do not reach. Previously, LOSAT drew no font tag for a mask
  lying wholly on those columns and closed the tag of a mask straddling them at the row's last
  letter. On a gapped row of the minus strand, plain `-outfmt 0` lower case follows the same rule.
