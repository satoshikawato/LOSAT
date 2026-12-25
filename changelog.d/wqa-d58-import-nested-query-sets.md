- `-import_search_strategy` now reads a strategy whose queries are Bioseq-sets inside the query set
  (hand-made strategies; NCBI BLAST+ never writes one) as NCBI BLAST+ 2.17.0 does, where LOSAT
  refused a nested set with descriptors before. The descriptors of every set of a query's entry join
  the query's own in its title: a set's BioSource names the organism (`unnamed protein product
  [Homo sapiens]`), a set's title is used only for a PDB query, and molinfo, keywords, comments and
  the Unverified and Unreviewed user objects count as on the query itself. Descriptors of the query
  set itself still change nothing. A query's own molinfo, source, GenBank, EMBL, comment and PDB
  descriptors and its user objects (other than `CFastaReader` and `OriginalID`), refused before,
  are now read the same way. A delta query's title counts the pieces of its map as NCBI BLAST+
  does (`, 2 unordered pieces`, after `*** SEQUENCING IN PROGRESS ***` for an HTGS-1 or HTGS-2
  query, also where a set holds the molinfo or the `UNORDERED` keyword). A Bioseq whose `ref`
  extension refers to another Bioseq of its entry, as a query or in `makeblastdb` input, is titled
  through that Bioseq too, as NCBI BLAST+ 2.17.0 does: its molinfo, its title where the referring
  Bioseq has none, and on through its own reference, but not its BioSource. An `AutodefOptions`
  user object that only a reference reaches changes no title (a titled Bioseq, one titled through
  its reference, and TLS and RefSeq contig Bioseqs are titled as NCBI BLAST+ 2.17.0 titles them),
  except where NCBI BLAST+ makes the title from it, which is refused. Still refused: annotations in
  a query's entry, a nucleotide query without a title whose title NCBI BLAST+ makes from an
  `AutodefOptions` user object (a titled query with one keeps its title, as in NCBI BLAST+
  2.17.0), a segmented or map query without a title, a query whose title depends on which of two
  Bioseqs of its entry a reference's Seq-id finds, and a query whose references come back to a
  Bioseq (NCBI BLAST+ 2.17.0 stops with a segmentation fault). A query entry whose nested sets
  repeat a non-negative integer set `id` ends with NCBI BLAST+ 2.17.0's `duplicate Bioseq_set id`
  exception, checked in the same order as repeated Seq-ids (LOSAT ran the search before where the
  sets had no descriptors). `makeblastdb` reads ASN.1 input whose `AutodefOptions` user-object
  fields nest to any depth, and feature locations nested to any depth where the input holds no
  `AutodefOptions` user object, where it stopped with a stack overflow before (NCBI BLAST+ 2.17.0
  stops with a segmentation fault there).
