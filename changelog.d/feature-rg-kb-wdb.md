- `makeblastdb` with ASN.1 input: where a feature location's Seq-id is held by no Bioseq of the
  entry but matches Seq-ids of several of them, and one of those Seq-ids has a name or a release
  (`emb|X.1|NAME` or `tpg|X.1|NAME` beside `gb|X.1|`; a name alone, `gb||NAME`, that the
  location's name matches; a `prf` name alone, `prf||NAME`, that a `prf` accession alone
  matches), the titles made from the features are now NCBI BLAST+ 2.17.0's instead of a refusal
  ("a title made from the features that changes with the Bioseq NCBI's object manager finds").
  NCBI goes through those Seq-ids, the ones that hold an accession alone first, and takes each
  one unless the one it took before is of the same Seq-id tree (GenBank, EMBL and DDBJ are one)
  with a higher version, or with a version where this one has none; it reads the location on the
  Bioseq of the last one taken. So a Seq-id with a name after `gb|X.1|` is taken, and after
  `gb|X.2|` the Seq-id `emb|X.1|NAME` is passed over. NCBI goes through Seq-ids of one kind (two
  that hold an accession alone, or two with a name) in the order of their places in memory: where
  that order decides (`gb|X.1|` beside `ref|X.1|`), LOSAT writes the title where every Bioseq
  NCBI may end at gives the same title, and keeps the refusal where the titles differ.
