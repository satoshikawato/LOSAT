- `losat blast_formatter -outfmt 11` now also writes archives whose queries a `-parse_deflines`
  search kept as locations (`seq-loc-list`, as NCBI BLAST+'s and LOSAT's searches write them for
  queries with accession ids), when the archive's database or its `-subject` sequences hold each
  location's id: the locations are written again as read, with `RequiredStart` and `RequiredEnd`
  where the first location is a part of its sequence (`-query_loc`), in ASN.1 text, binary and
  XML, byte for byte as NCBI BLAST+ 2.17.0 writes them. Before, every such archive was refused.
  Still refused by name: a location whose id neither holds (NCBI BLAST+ then asks NCBI's servers
  for its sequence), and in archives that no BLAST program writes, a local or general id that
  names a database sequence or that nothing holds.
