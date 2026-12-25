- `-subject -parse_deflines`: when two subject records share a Seq-id, the reason in LOSAT's error
  message now says what NCBI BLAST+ 2.17.0 does with the later record. Where an earlier record has
  the Seq-id NCBI BLAST+ uses for the later record and that id has no accession (as for two records
  `lcl|a`), it says NCBI BLAST+ shows the earlier record of that id in the later one's place, or
  stops with an error where the earlier record is shorter; where an earlier record has that id's
  accession and version (as for one accession under two names, `gb|X.1|A` and `gb|X.1|B`), it says
  NCBI BLAST+ may show the earlier record in the later one's place or the other way round, or stop
  with an error where the earlier record is shorter; otherwise, where no earlier record has that
  id, it says NCBI BLAST+ may show one in the other's place. Before, the message said
  `NCBI BLAST+ shows the first for both` for every such pair, which was wrong for many of them. The
  refusal and its exit status are unchanged.
