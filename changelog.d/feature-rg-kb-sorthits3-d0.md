- `blast_formatter` now writes the pairwise report (`-outfmt 0`) of an archive in which one sequence
  of an alignment is a gap over the alignment's whole length (as in ungapped `tblastx` archives),
  where the description table does not read that alignment, for example with `-num_descriptions 0`:
  as NCBI BLAST+ 2.17.0, it writes the line `...alignment skipped` in its place and shows the other
  alignments. With `-html`, where the gap is in the subject, the report ends before the first
  alignment with an error, also as NCBI BLAST+. Previously, LOSAT refused these archives with exit
  status 1, as it still does for `-outfmt 1` to `4`.
