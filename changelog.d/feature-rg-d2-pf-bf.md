- `blast_formatter` on an archive whose database has a nucleotide sequence with ambiguity data
  that hold fewer entries than their count (a damaged database): every output format that NCBI
  BLAST+ 2.17.0 fetches ahead (all but `8`, `9`, `11` and `12`, BLASTN's tables included) is
  refused before its first byte where that fetch reads past the stored entries, as `blastn`,
  `tblastn` and `tblastx` refuse it, and so is a report that reads the aligned letters of an
  alignment on the minus strand where the parts at the same distance from the end of the
  sequence read past them. LOSAT printed those results; elsewhere the output is unchanged.
