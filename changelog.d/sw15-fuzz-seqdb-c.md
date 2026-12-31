- `losat rpsblast`, `losat rpstblastn` and `losat deltablast -rpsdb` refuse a profile with a score
  below -195,225,786 in the `.rps` file, where a query first has a gapped alignment to it: for such
  damaged scores they could report meaningless bit scores, as NCBI BLAST+ can. `losat blastn -use_index true` ends in the usual time with a MegaBLAST
  index whose word size hint is damaged, which took minutes to hours, as in NCBI BLAST+; the results
  are those of NCBI BLAST+. `losat deltablast` refuses a domain database whose `.obsr` file states more
  data than it holds without first asking for memory of the stated size (up to 8 GB).
