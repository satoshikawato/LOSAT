- LOSAT Web: the Descriptions table has NCBI's columns Max Score, Total Score, Query Cover, E value and
  Per. Ident, with the values as NCBI writes them, and sorts by each of them. The column of the number
  of HSPs is gone; the Alignments show that number as Number of Matches. A subject that NCBI's table
  writes no row for has empty cells that say so (also to screen readers). The filters E value ≤ and
  Bit score ≥ compare each HSP's values as the HSP table shows them (outfmt 6), while from 1e-180 up to
  0.0009 the Descriptions round the E value further, as NCBI's table does. A bound between the two decides by the HSP table's
  value: with outfmt 6 `8.24e-18` and the table `8e-18`, E value ≤ 8e-18 hides that HSP (and a subject
  with no other HSP); with `8.60e-18` and `9e-18`, E value ≤ 8.8e-18 keeps the row that shows `9e-18`.
