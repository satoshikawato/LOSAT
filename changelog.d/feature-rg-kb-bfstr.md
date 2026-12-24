- `losat blast_formatter -outfmt 0` to `4` (and `-html`) now read BLASTX, TBLASTN and TBLASTX
  archives whose translated rows carry a strand other than plus and minus (unknown, both,
  both-rev, other, or none) and run from their low end, and write what NCBI BLAST+ 2.17.0
  writes: such a row is shown in the plus frame of its low end, and the query-anchored formats
  group a BLASTX or TBLASTX query row of that kind under the minus frame of its high end. Before,
  LOSAT refused these archives. A gapped row of that kind whose segments run from its high end
  (the order of a minus-strand HSP) is still refused.
