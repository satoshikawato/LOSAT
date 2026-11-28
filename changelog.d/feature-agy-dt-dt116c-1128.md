- BLASTN megablast is faster: the score-only greedy extension that starts each gapped alignment runs
  fewer instructions. At one thread the search takes 8.7 % fewer CPU cycles on a QIIME 2 mock-community
  search, 8.3 % fewer on rBLAST's 16S rRNA example and 4.5 % fewer on an ECTyper search (instructions
  10.4 %, 10.5 % and 5.7 % fewer); with `-reward 4 -penalty -5` the QIIME 2 and rBLAST searches run
  11.7 % and 12.3 % fewer instructions. Reports and peak memory do not change.
