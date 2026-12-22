- `blast_formatter`'s XML and JSON reports (`-outfmt` 5 and 13 to 16) write the length of a
  subject of 2^31 letters or more, nucleotide or protein (`Hit_len`, `len`), at its true value, as
  LOSAT's search programs write it in the same reports and as the tabular `slen` of
  `blast_formatter` (and of NCBI BLAST+) already did, where NCBI BLAST+'s `blast_formatter` writes
  it as a negative number (`-1` for a `-subject` sequence that declares 4294967295 letters, with
  the prefetch off, `PRE_FETCH_SEQS_LIMIT=0`; `PD-LOSAT-NCBI-DEFECTS` exception 40). A subject
  that no sequence of the archive holds keeps NCBI's `-1`.
