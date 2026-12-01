- `blast_formatter -archive` of an archive without masks whose query Bioseq-set holds a set of queries (more queries than
  top-level entries; a hand-made archive, no BLAST+ program writes one): LOSAT's report of the same archive with every query
  at the top level, which it already wrote, is now a recorded difference from NCBI BLAST+, which crashes on such an archive
  (`PD-LOSAT-NCBI-DEFECTS` approved exception 41). Tests pin it at `-outfmt` 0 to 16 and 20. No change in behavior.
