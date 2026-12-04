- `deltablast -show_domain_hits` with a `-rpsdb` that is not `-db`: a reported sequence whose Seq-align id the
  domain database holds (one of the domain sequence's ids is that id) is now written as the domain sequence,
  as NCBI BLAST+ 2.17.0 writes it (its ids, title, taxid, taxonomy names, length and letters, in every output
  format), and the PSSM of the next round (`-num_iterations 2` and more) reads the domain sequence's letters
  (with NCBI's `Failed to retrieve sequence` warning where they end before the alignment); LOSAT wrote the
  `-db` sequence's. Where NCBI's load of such a domain sequence reads an empty `taxdb.btd` (NCBI crashes),
  LOSAT stops with the taxonomy database's error at that query batch. LOSAT refuses by name where the domain
  database's lookup does not answer as NCBI's, where the scopes of two queries answer the id differently,
  where the domain sequence's header holds a UTF8String before NCBI's `(803.10)` warning was written, where
  the reported or the domain sequence has no parsed Seq-ids, and where only the PSSM reads such a sequence and
  a taxonomy database writes texts or throws. A taxonomy database's error (such as its wrong magic number) is
  now written once, as NCBI writes it, where it was written twice.
