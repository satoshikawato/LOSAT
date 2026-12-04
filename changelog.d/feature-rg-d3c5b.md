- `losat makeblastdb` (`-input_type asn1_txt` and `-input_type asn1_bin`): a title made by
  NCBI's automatic definition line (an `AutodefOptions` user object) for a feature on the minus
  strand over the origin of a circular sequence, with two or more genes that hold it, is now
  written as NCBI BLAST+ writes it; LOSAT refused it before.
- `losat makeblastdb` (`-input_type asn1_txt` and `-input_type asn1_bin`): the list of refusals
  and LOSAT's message for a title made from a feature picked by its ranges now say what LOSAT
  refuses: they no longer name a CDS location on a Seq-id that has no Bioseq (not refused), and
  they name the feature an automatic title looks up the gene of, a location that goes back on a
  linear sequence, and the mRNA or segment a CDS names as its parent.
