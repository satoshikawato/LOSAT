- `rpsblast`, `rpstblastn` and `deltablast -rpsdb`: a BLOSUM62 profile database made with
  `makeprofiledb -scale 531` is now searched with NCBI BLAST+'s output, where LOSAT refused it.
  Lambda moves by a rounding step there, as at 256 other scales up to 100000 (1033 and larger),
  which only PSSMs that carry their own scores at that scale reach; not at the default 100.
