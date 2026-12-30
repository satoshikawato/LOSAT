- LOSAT Web: in WebKit on macOS, a BLASTP, BLASTX, TBLASTN or PSI-BLAST search no longer stops with "Maximum call stack size
  exceeded" where one subject has several hundred alignments (found with `-task blastp-short`): the engine frees its list
  of alignments in a loop, no longer by one nested call per alignment. The outputs do not change.
