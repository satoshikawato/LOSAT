- `blast_formatter -archive` of an archive whose query Bioseq-set holds a set of queries (more queries than
  top-level entries; a hand-made archive, no BLAST+ program writes one) and whose query masks name no more queries
  than those top-level entries (including archives without masks): LOSAT's report of the same archive with every query
  at the top level, which it already wrote, is now a recorded difference from NCBI BLAST+, which crashes on such an
  archive (`PD-LOSAT-NCBI-DEFECTS` approved exception 41; archives whose masks name more queries than top-level
  entries stay refused). Tests pin both unmasked and partially masked shapes at `-outfmt` 0 to 18 and 20. No change
  in behavior.
