- `-import_search_strategy` now reads a strategy whose queries are Bioseq-sets inside the query set
  (hand-made strategies; NCBI BLAST+ never writes one) as NCBI BLAST+ 2.17.0 does, where LOSAT
  refused a nested set with descriptors before. The descriptors of every set of a query's entry join
  the query's own in its title: a set's BioSource names the organism (`unnamed protein product
  [Homo sapiens]`), a set's title is used only for a PDB query, and molinfo, keywords, comments and
  the Unverified and Unreviewed user objects count as on the query itself. Descriptors of the query
  set itself still change nothing. A query's own molinfo, source, GenBank, EMBL, comment and PDB
  descriptors and its user objects (other than `CFastaReader` and `OriginalID`), refused before,
  are now read the same way. Still refused: annotations in a query's entry, and a nucleotide
  query with an `AutodefOptions` user object.
