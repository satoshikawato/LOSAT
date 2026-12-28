- `blastn` and `tblastx` BLAST XML, XML2 and JSON (`-outfmt 5`, `13` to `16`) of `-subject` with
  `-parse_deflines`: where two subjects with matching ids are shown in one `Hit` and one of them
  has the id of the query (`pdb|1ABC|A` beside `pdb|1ABC|`), each HSP is now read by its own
  subject's id, as in NCBI BLAST+: letters, identities, midline and, in `tblastx`, the frame of a
  minus strand. Before, the `Hit`'s first subject decided for all of its HSPs whether they were
  read as the query's sequence.
