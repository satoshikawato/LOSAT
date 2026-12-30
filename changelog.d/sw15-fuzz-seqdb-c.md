- Two kinds of damaged database files now end a search with a message. `losat rpsblast`,
  `losat rpstblastn` and `losat deltablast -rpsdb` refuse a profile database whose `.rps` file holds
  scores that overflow 32-bit alignment scores, for which they reported meaningless bit scores, as
  NCBI BLAST+ does. `losat blastn -use_index true` refuses a MegaBLAST index whose word size hint is
  above 1,048,576: with a damaged hint a short query took minutes to hours, as in NCBI BLAST+.
