- `psiblast`, `deltablast`, `tblastn -in_pssm` and `makeprofiledb`: the word lookup table of a
  position-specific scoring matrix is built in less time; `psiblast -word_size 4`, and
  `makeprofiledb` with many profiles and a low `-threshold`, can also take less memory. The results
  do not change.
