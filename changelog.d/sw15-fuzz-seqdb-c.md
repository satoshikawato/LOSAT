- `losat rpsblast`, `losat rpstblastn` and `losat deltablast -rpsdb` refuse a profile database whose
  damaged `.rps` file holds scores that overflow 32-bit alignment scores, for which they reported
  meaningless bit scores, as NCBI BLAST+ does. `losat blastn -use_index true` ends in the usual time
  with a MegaBLAST index whose word size hint is damaged, which took minutes to hours, as in NCBI
  BLAST+; the results are those of NCBI BLAST+.
