- `deltablast -show_domain_hits` with a `-rpsdb` that is not `-db`: a reported sequence whose Seq-align id the
  domain database holds is now written as the domain sequence, as NCBI BLAST+ 2.17.0 writes it (its ids, title,
  taxid, taxonomy names, length and letters, in every output format), and psiblast's PSSM of
  `-num_iterations 2` and more reads the domain sequence's letters (with NCBI's `Failed to retrieve sequence`
  warning where they end before the alignment); LOSAT wrote the `-db` sequence's. LOSAT refuses by name where
  the domain database's lookup does not answer as NCBI's, where the scopes of two queries answer the id
  differently, and where only the PSSM reads such a sequence and a taxonomy database writes texts or throws.
