- `rpsblast`, `rpstblastn` and `deltablast -rpsdb`: a BLOSUM62 profile database made with
  `makeprofiledb -scale` at one of the few scales where NCBI BLAST+'s Lambda moves by a rounding
  step (such as 531 or 1033; 257 of the scales up to 100000, not the default 100) is now searched
  with NCBI BLAST+'s output, where LOSAT refused it.
