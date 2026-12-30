- `losat rpsblast`, `losat rpstblastn` and `losat deltablast -rpsdb` refuse a profile database whose
  `.rps` file holds a score below -195,225,786, and a search with a gapped alignment that overflows 32-bit
  scores (above 1,073,741,823 on one side of its start): for damaged scores they reported meaningless bit
  scores, as NCBI BLAST+ does. `losat blastn -use_index true` ends in the usual time
  with a MegaBLAST index whose word size hint is damaged, which took minutes to hours, as in NCBI
  BLAST+; the results are those of NCBI BLAST+. `losat deltablast` refuses a domain database whose
  `.obsr` file states more data than it holds without first asking for memory of the stated size (up
  to 8 GB).
