- `losat blast_formatter -outfmt 11` now also writes archives whose queries are locations with a
  local or general id (`lcl|`, `gnl|`) that the archive's database holds: each query is written
  as NCBI BLAST+ 2.17.0 writes it, as the database's record of the sequence (its ids, title,
  definition lines and taxids, and its letters where the sequence is short), byte for byte in
  ASN.1 text, binary and XML. Before, such an archive was refused.
