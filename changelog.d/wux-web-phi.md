- LOSAT Web and the npm package `losat`: PSIBLAST takes a PHI pattern file (`-phi_pattern`), as the command line does,
  and writes what the command line writes for that PHI-BLAST search. Before, they refused `-phi_pattern`. In LOSAT Web,
  check "PHI pattern" under Task Selection, next to Iterations, and choose the file whose `PA` line holds the pattern.
  On the results page, the first round, PHI-BLAST's, has a description table for each occurrence of the pattern in the
  query, as NCBI's report has: each is headed "for pattern occurrence N at position P" and lists its own subjects in its
  own order, with the columns of every other description table (Max Score, Total Score, Query Cover, E value,
  Per. Ident) taken from that occurrence's HSPs, and an occurrence that found nothing shows "No hits found for this
  pattern occurrence.". Per. Ident is 0.00 % in every row of that round, as NCBI's description table gives it:
  PHI-BLAST's search keeps no identity count, which that table reads (the HSP table and the alignments count each HSP's
  identities). If the first occurrence found nothing and outfmt 0 is written by the same search as outfmt 6 and 7, the
  page says that outfmt 0 then writes "No hits found" for the query, while outfmt 6 and 7 hold the HSPs of the later
  occurrences. The Graphic Summary, the Alignments and the Dot Plot show the whole round. Outfmt 0 holds the alignments
  of `-num_alignments` subjects for each occurrence (250 by default): a subject past them keeps its values and its HSPs on
  the page, and a notice says why its description and alignments are not shown (blast_formatter cannot read a PHI-BLAST
  search's `-outfmt 11`, from which the page makes them for other searches). For the same reason Outputs and Download All
  give such a run's outfmt 0, 6, 7 and 11 and its own `-outfmt`, and say of the other formats to run the search again
  with that `-outfmt` in Additional options (psiblast writes no 8, 9 or 12 for a PHI-BLAST search); Format Archive does
  not list the run. In the npm package, the HSP
  records of that round name the pattern occurrence that found each HSP (`occurrence`) and the positions of every
  occurrence in the query (`occurrences`), and the subjects' table values of that round (stream 15) name their
  occurrence too.
