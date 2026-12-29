- LOSAT Web has a "Candidates" tab, where you collect HSPs of several runs. "Add to candidates" is in
  the Descriptions (for the subjects you mark), beside each Range of the Alignments and in the Dot
  Plot's popup; "Add all matches to candidates" in the Alignments takes every HSP of the subject shown.
  In the tab you can write a note for each candidate, sort them by run or by subject, move them by
  hand, and go back to each one in its results. From the candidates you select, the tab writes two
  FASTA files: their sequences, of the subjects or of the queries (the range of the hit, with flanks
  of the lengths you give, or the complete sequence; one sequence for each HSP, or one region over the
  HSPs on the same sequence), in the direction of their records; and their gapped alignments. It
  lists the HSPs that a file does not have, with the reason, and the sequences that are shorter than
  asked because the record ends there. Candidates are not saved: a reload of the page clears them and
  their notes, and your browser asks before you leave the page.
- LOSAT Web: in the Dot Plot, Firefox could cut the query's ID in the title of the axis although there
  was room for it. The plot is now as wide as that title needs.
