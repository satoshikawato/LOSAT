- blastn with several threads uses less memory where more database sequences match than `-max_target_seqs` keeps: an
  alignment that the query's full hit list would reject is dropped when it is found, instead of waiting until the
  sequences before it are done. 100 rRNA sequences against SILVA, `-task blastn -max_target_seqs 10`, 16 threads: 30 MB
  instead of 45 MB at the peak. Results are unchanged.
