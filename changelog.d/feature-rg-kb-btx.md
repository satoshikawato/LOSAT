- `losat blast_formatter` now reads TBLASTX archives with an HSP one of whose rows holds no
  letters (only a gap) as NCBI BLAST+ 2.17.0 does: the XML and JSON formats (`-outfmt 5`, `15`
  and `16`) print NCBI's error for that query and go on with the next one; the tabular formats
  (`-outfmt 6`, `7` and `10`) print the rows where the fields asked for do not read that row, and
  otherwise stop at that HSP with NCBI's error and exit status 255. Before, LOSAT refused these
  archives.
