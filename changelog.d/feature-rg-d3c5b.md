- `losat makeblastdb` (`-input_type asn1_txt` and `-input_type asn1_bin`): a title made by
  NCBI's automatic definition line (an `AutodefOptions` user object) for a feature on the minus
  strand over the origin of a circular sequence, with two or more genes that hold it, is now
  written as NCBI BLAST+ writes it; LOSAT refused it before where the genes gave different
  titles.
- `losat makeblastdb` (`-input_type asn1_txt` and `-input_type asn1_bin`): the list of refusals
  and LOSAT's message for a title made from a feature picked by its ranges no longer name a CDS
  location on a Seq-id that has no Bioseq (not refused); both now name the gene lookup of an
  automatic title and the source lookup of a CDS on the strand `both`, and the list also names
  a location that goes back on a linear sequence and the mRNA or segment a CDS names as its
  parent.
