- LOSAT Web: a BLASTP, BLASTX or TBLASTN search in WebKit on macOS no longer stops with "Maximum call stack size exceeded"
  when one subject has many alignments (about 700 in the case found, `-task blastp-short`): the engine frees its list of
  alignments in a loop instead of one call inside the other for each alignment. The outputs do not change.
