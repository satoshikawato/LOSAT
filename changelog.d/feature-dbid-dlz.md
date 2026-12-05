- `deltablast -show_domain_hits` with a `-rpsdb` that is not `-db`: a reported sequence whose Seq-align id the
  domain database holds (one of the domain sequence's ids is that id) is now written as the domain sequence,
  as NCBI BLAST+ 2.17.0 writes it (its ids, title, taxid, taxonomy names, length and letters, in every output
  format), and the PSSM of the next round (`-num_iterations 2` and more) reads the domain sequence's letters
  (with NCBI's `Failed to retrieve sequence` warning where they end before the alignment); LOSAT wrote the
  `-db` sequence's. Where NCBI's load of such a domain sequence reads an empty `taxdb.btd` (NCBI crashes),
  LOSAT stops with the taxonomy database's error at that query batch. A domain sequence whose ids hold the id where
  the definition line that NCBI builds its Bioseq from does not stays the `-db` sequence, as NCBI writes it;
  the other way round, a domain section's hit whose own domain sequence does not give its Bioseq that way is
  now written as the `-db` sequence that holds the id, as NCBI writes it (LOSAT refused it).
  Where neither `-db` nor the domain database has parsed Seq-ids, the domain sequence N is now written in place
  of each reported `gnl|BL_ORD_ID|N` (its title, taxid, length and letters, and the next round's PSSM reads its
  letters), as NCBI writes it (LOSAT refused it).
  LOSAT refuses by name where the domain database's lookup does not answer as NCBI's, where the scopes of two
  queries answer the id differently, and, where the domain database serves the sequence, where its header
  holds a UTF8String before NCBI's `(803.10)` warning was written, where none of its definition lines holds
  the id or its local form, where the one side holds `gnl|BL_ORD_ID|n` as a parsed Seq-id and the other as
  the ordinal id of a sequence without parsed Seq-ids, where neither has parsed Seq-ids and a title on either side
  holds a byte outside printable ASCII, and where only
  the PSSM reads it and a taxonomy database writes texts or throws. The warnings of a `-rpsdb` alias with
  `NSEQ` whose id list NCBI reads at the scope's first ask (such as `WARNING:  ... is not a valid seqid
  string.`) are now written once where the main report asks for a sequence before any domain section read
  one; LOSAT wrote none. A taxonomy database's error (such as its wrong magic number) is
  now written once, as NCBI writes it, where it was written twice.
