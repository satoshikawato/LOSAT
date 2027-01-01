- `blastp -task blastp-fast`, and `blastp` with words of 5 to 7 letters: the variable `LOSAT_X_BPCLUTSCANBF` no longer
  has an effect; the scan that finds the subject's words with lookup hits without a branch per word, on by default since
  v0.2.0, is the only form. Reports do not change.
- `blastp -task blastp-fast`, and `blastp`, `blastx` and `tblastn` with words of 5 to 7 letters: the variable
  `LOSAT_X_CLUTPAIRS` no longer has an effect; the neighbouring words of their lookup table always take their last two
  letters from a table of letter pairs, the default since v0.2.0. Reports do not change.
