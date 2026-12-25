- `blastn` and `tblastx` BLAST XML, XML2 and JSON (`-outfmt 5`, `13` to `16`) of `-subject` with
  `-parse_deflines`: where two subjects with matching ids are shown in one `Hit` and one of them
  has the id of the query (`pdb|1ABC|A` beside `pdb|1ABC|`), each HSP now shows its own
  subject's letters, identities and midline, as NCBI BLAST+ does; before, LOSAT read all of the
  `Hit`'s HSPs with the letters of its first subject's record.
