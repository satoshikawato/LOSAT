- `losat blast_formatter`: writes the structured XML and JSON output formats (`-outfmt 5`, `13`,
  `14`, `15`, `16`) and the organism report (`-outfmt 18`) from archives of the translated
  searches too (`blastx`, `tblastn`, `tblastn -in_pssm`, `tblastx`, `rpstblastn`; `-subject` and
  `-db`, other genetic codes, both strands, masked queries), matching NCBI BLAST+ 2.17.0 bytes,
  messages and exit statuses: each HSP's frames, nucleotide positions and translated rows with
  the search's genetic codes, as the search programs write them. Archives whose queries are given
  as locations stay refused by name (NCBI BLAST+ reads them from its servers), and so do the
  structured formats of an archive with a Std-seg interval that starts past 2^31 - 1, where
  NCBI BLAST+ stops with an error of its own on the segment lengths.
