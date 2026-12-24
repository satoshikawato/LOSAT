- `losat blast_formatter` now reads TBLASTX archives with an HSP one of whose rows holds no
  letters (only a gap) as NCBI BLAST+ 2.17.0 does: the XML and JSON formats (`-outfmt 5`, `15`
  and `16`) print NCBI's error for that query and go on with the next one; `-outfmt 13` and `14`
  stop at that query with NCBI's error and exit status 255; the tabular formats (`-outfmt 6`, `7`
  and `10`) print the rows where the fields asked for do not read that row, and otherwise stop at
  that HSP with NCBI's error and exit status 255. A row of such an HSP whose subject no Bioseq of
  the archive holds prints, as NCBI's does, where a field asked for reads that subject. Before,
  LOSAT refused these archives.
