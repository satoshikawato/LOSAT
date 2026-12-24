- `-subject -parse_deflines`: when two subject records share a Seq-id, the reason in LOSAT's error
  message is now `NCBI BLAST+ shows the first for both` only for pairs where NCBI BLAST+ 2.17.0
  does so (as for two records `lcl|a`), and `NCBI BLAST+ may show one in the other's place` for
  other pairs (as for one accession under two names, `gb|X.1|A` and `gb|X.1|B`). Before, the
  message said `NCBI BLAST+ shows the first for both` for every such pair, which was wrong for many
  of them: depending on both records' ids, NCBI BLAST+ 2.17.0 can instead show the second record
  for both, one hit with the first record's heading, or each record as its own. The refusal and its
  exit status are unchanged.
