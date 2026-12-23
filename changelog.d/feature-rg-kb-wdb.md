- `makeblastdb` with ASN.1 input: where a feature location names an accession without a version
  and two Bioseqs of the entry hold it with one version (or none), one as the accession alone and
  the other with a name too (`gb|X.1|` beside `emb|X.1|NAME` or `tpg|X.1|NAME`), the titles made
  from the features are now NCBI BLAST+ 2.17.0's instead of a refusal ("a title made from the
  features that changes with the Bioseq NCBI's object manager finds"): NCBI takes the Bioseq with
  the name. Two Bioseqs that hold the accession alone in two Seq-id trees (`gb|X.1|` beside
  `ref|X.1|`) keep the refusal: NCBI's pick there follows the order of its handles in memory.
