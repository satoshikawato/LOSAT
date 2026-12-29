- `rpsblast`, `rpstblastn` and `deltablast -rpsdb` search profile databases of every matrix and gap cost that
  `makeprofiledb` takes (BLOSUM45, 50, 62, 80 and 90, PAM30, 70 and 250), with NCBI BLAST+'s output. LOSAT refused any
  other than BLOSUM62 11/1, such as a database made from the PSSMs of `psiblast -matrix BLOSUM45`. Still refused: a
  database whose volumes differ in the matrix or the gap costs.
