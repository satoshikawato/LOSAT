- `losat blast_formatter`: writes the structured XML and JSON output formats (`-outfmt 5`, `13`,
  `14`, `15`, `16`) and the organism report (`-outfmt 18`) from archives of the translated
  searches too (`blastx`, `tblastn`, `tblastn -in_pssm`, `tblastx`, `rpstblastn`; `-subject` and
  `-db`, other genetic codes, both strands, masked queries), matching NCBI BLAST+ 2.17.0 bytes,
  messages and exit statuses: each HSP's frames, nucleotide positions and translated rows with
  the search's genetic codes, as the search programs write them. Archives whose queries are given
  as locations stay refused by name (NCBI BLAST+ reads them from its servers).
- `-outfmt 14`, `15` and `16` of an archive that holds the results of two programs (such as a
  `blastp` search followed by a `blastx` one) write the frames of each HSP as NCBI BLAST+ does:
  only for a nucleotide sequence of a translated alignment.
