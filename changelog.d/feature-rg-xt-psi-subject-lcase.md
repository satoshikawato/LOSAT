- `psiblast` and `deltablast` with `-subject` and `-lcase_masking`: the rounds that search with a PSSM
  (round 2 and later, `-in_pssm`, deltablast's first round) no longer start alignments inside a
  subject's lower-case letters. They wrote hits that NCBI BLAST+ does not.
