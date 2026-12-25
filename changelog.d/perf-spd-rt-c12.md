- `psiblast`, `deltablast`, `tblastn -in_pssm` and `makeprofiledb`: the word lookup table of a
  position-specific scoring matrix is built in its final layout, the first three query positions
  of each word in the table itself and the rest in blocks that are never moved, so the build no
  longer keeps a list for every word and a second copy of the table; the build is faster and takes
  less memory (`makeprofiledb` with a negative `-threshold` most of all), and the results do not
  change.
