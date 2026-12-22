- LOSAT Web: the Descriptions table has NCBI's columns Max Score, Total Score, Query Cover, E value and
  Per. Ident, with the values as NCBI writes them, and sorts by each of them. The column of the number
  of HSPs is gone; the Alignments show that number as Number of Matches. A subject that NCBI's table
  writes no row for has empty cells that say so (also to screen readers). The filters E value ≤ and
  Bit score ≥ compare each HSP's values as the HSP table shows them (outfmt 6), so a bound between an
  HSP's E value and the rounder one of the Descriptions (outfmt 6 `8.24e-18`, the table `8e-18`) hides
  that HSP, and a subject with no other HSP.
