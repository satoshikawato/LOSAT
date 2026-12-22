- LOSAT Web and the npm package `losat`: PSIBLAST takes a PHI pattern file (`-phi_pattern`), as the command line does,
  and writes what the command line writes for that PHI-BLAST search. Before, they refused `-phi_pattern`. In LOSAT Web,
  check "PHI pattern" under Task Selection, next to Iterations, and choose the file whose `PA` line holds the pattern.
  On the results page, the first round, PHI-BLAST's, has a description table for each occurrence of the pattern in the
  query, as NCBI's report has: each is headed "for pattern occurrence N at position P" and lists its own subjects in
  its own order, with the columns of every other description table (Max Score, Total Score, Query Cover, E value,
  Per. Ident) taken from that occurrence's HSPs, and an occurrence that found nothing shows "No hits found for this
  pattern occurrence.". The Graphic Summary, the Alignments and the Dot Plot show the whole round. In the npm package,
  the HSP records of that round name the pattern occurrence that found each HSP (`occurrence`) and the positions of
  every occurrence in the query (`occurrences`), and the subjects' table values of that round (stream 15) name their
  occurrence too.
